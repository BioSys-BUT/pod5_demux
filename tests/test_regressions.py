import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from typer.testing import CliRunner

from pod5_demux.cli import app
from pod5_demux.utils import find_mapping_files, iter_input_files
from pod5_demux.mapping import load_barcode_map_parallel, parse_single_mapping_file
from pod5_demux.pod5_core import merge_pod5_files
from pod5_demux.stats import write_tables


class RegressionTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)

    def load(self):
        return load_barcode_map_parallel(str(self.root), None, 2)

    def test_skip_missing_read_names(self):
        from pysam import AlignedSegment

        reads = []
        for name in (None, "*", "read1"):
            read = AlignedSegment()
            if name is not None:
                read.query_name = name
            read.set_tag("BC", "barcode01")
            reads.append(read)
        with patch("pod5_demux.mapping.pysam.AlignmentFile") as file:
            file.return_value.__enter__.return_value.fetch.return_value = reads
            result = parse_single_mapping_file("reads.bam", "bam", None, None)
        self.assertEqual(result, ({"read1": "barcode01"}, 0))

    def test_shared_directory_arguments(self):
        runner = CliRunner()
        path = str(self.root)
        with patch("pod5_demux.cli.run_demultiplexing") as run:
            result = runner.invoke(app, ["-sp", path, "--map-format", "BAM"])
            self.assertEqual(result.exit_code, 0, result.output)
            self.assertEqual(run.call_args.args[:2], (path, path))
            self.assertEqual(run.call_args.kwargs["map_format"], "bam")
            run.reset_mock()
            for args in [[], ["-s", path], ["-p", path], ["-sp", path, "-s", path],
                         ["--shared", path, "-p", path]]:
                self.assertNotEqual(runner.invoke(app, args).exit_code, 0)
            run.assert_not_called()

    def test_mixed_directory_requires_explicit_format(self):
        nested = self.root / "nested"
        nested.mkdir()
        for file in (nested / "calls.FQ.GZ", self.root / "reads.fastq"):
            file.touch()
        path = str(self.root)
        self.assertEqual(len(find_mapping_files(path)[1]), 2)
        bam = nested / "calls.bam"
        bam.touch()
        with self.assertRaisesRegex(ValueError, "bam, fastq.*--map-format"):
            find_mapping_files(path)
        self.assertEqual(find_mapping_files(path, "bam"), ("bam", [str(bam)]))
        with self.assertRaisesRegex(ValueError, "No sam"):
            find_mapping_files(path, "sam")
        with self.assertRaisesRegex(ValueError, "No fastq"):
            find_mapping_files(str(bam), "fastq")

    def test_recursive_search_skips_previous_and_current_outputs(self):
        source = self.root / "source"
        previous = source / "old_run"
        current = self.root / "current"
        (previous / "barcode01").mkdir(parents=True)
        current.mkdir()
        (previous / "demux_stats.tsv").touch()
        (previous / "calls.sam").touch()
        (source / "calls.bam").touch()
        for folder in (source, previous, previous / "barcode01", current):
            (folder / "run.pod5").touch()
        self.assertEqual(find_mapping_files(str(self.root)), ("bam", [str(source / "calls.bam")]))
        files = list(iter_input_files(str(self.root), str(current)))
        self.assertEqual([p for p in files if p.endswith(".pod5")], [str(source / "run.pod5")])
        self.assertIn(str(previous / "run.pod5"), list(iter_input_files(str(previous))))

    def test_missing_parent_shared_by_two_barcodes(self):
        parents = {"p": [{"child_id": "a", "barcode": "barcode01", "sp": 0, "ns": 10},
                         {"child_id": "b", "barcode": "barcode02", "sp": 10, "ns": 10}]}
        mapped = {"barcode01": 1, "barcode02": 1}
        for target, expected in [(None, ["a", "b"]), ("barcode02", ["b"])]:
            with self.subTest(target=target):
                summary = write_tables(self.root, [], parents, mapped, {}, target, 0, 0, True)
                self.assertEqual(summary["parents_missing"], 1)
                self.assertEqual(summary["subreads_missing_parent"], len(expected))
                self.assertEqual(summary["total_written"], 0)
                with (self.root / "missing_parents.tsv").open() as stream:
                    rows = csv.DictReader(stream, delimiter="\t")
                    self.assertEqual([row["child_id"] for row in rows], expected)
                with (self.root / "subread_validation.tsv").open() as stream:
                    rows = list(csv.DictReader(stream, delimiter="\t"))
                    self.assertEqual([r["status"] for r in rows], ["missing_parent"] * len(expected))

    def test_split_metrics_distinguish_disabled_from_zero(self):
        children = {"mapped_subreads", "written_subreads", "subreads_missing_parent"}
        parents = {"mapped_parents", "parents_found", "parents_missing"}
        headers = {}
        for enabled, expected in [(False, "NA"), (True, "0")]:
            write_tables(self.root, [], {}, {"barcode01": 1}, {}, None, 0, 0, enabled)
            for name, fields in [("demux_stats.tsv", children | parents), ("barcode_stats.tsv", children)]:
                with (self.root / name).open() as stream:
                    row, = csv.DictReader(stream, delimiter="\t")
                self.assertEqual(headers.setdefault(name, list(row)), list(row))
                for field in fields:
                    self.assertEqual(row[field], expected)
                self.assertNotIn("NA", [value for key, value in row.items() if key not in fields])

    def test_optional_reports(self):
        parents = {"p": [{"child_id": "a", "barcode": "barcode01", "sp": 2, "ns": 8}]}
        mapped = {"barcode01": 1, "barcode02": 1}
        for enabled, target, groups in [(False, None, parents), (True, "barcode02", parents), (True, None, {})]:
            write_tables(self.root, [], groups, mapped, {}, target, 0, 0, enabled)
            self.assertEqual({p.name for p in self.root.iterdir()}, {"demux_stats.tsv", "barcode_stats.tsv"})
        result = {"parent_lengths": {"p": 10}, "subreads": {"barcode01": 1},
                  "processed": 1, "unclassified": 0}
        write_tables(self.root, [result], parents, mapped, {"barcode01": 1}, None, 0, 1, True)
        self.assertFalse((self.root / "missing_parents.tsv").exists())
        with (self.root / "subread_validation.tsv").open() as stream:
            row, = csv.DictReader(stream, delimiter="\t")
            self.assertEqual((row["start_sample"], row["end_sample"], row["signal_samples"], row["status"]),
                             ("2", "10", "8", "valid"))

    def test_fastq_warns_once_across_files(self):
        record = "@a barcode=barcode01 parent_read_id=p\nAC\n+\nII\n"
        (self.root / "a.fq").write_text(record * 2)
        (self.root / "b.fq").write_text(record.replace("@a", "@b") + record.replace("@a", "@p"))
        with patch("builtins.print") as log:
            direct, parents, ignored = self.load()
        self.assertEqual((set(direct), parents, ignored), ({"a", "b", "p"}, {}, 1))
        warnings = [str(c) for c in log.call_args_list if "FASTQ map" in str(c)]
        self.assertEqual(len(warnings), 1)
        self.assertIn("2 unique split reads", warnings[0])

    def test_adapter_and_disabled_splitting(self):
        import pod5
        from uuid import uuid4

        source = Path(__file__).resolve().parents[1] / "example_data/pod5/run1.pod5"
        with pod5.Reader(source) as reader:
            records = reader.reads()
            parent = next(records).to_read()
            direct = next(records).read_id
        child = uuid4()
        sam = self.root / "reads.sam"

        def line(rid, pid, bc="barcode01"):
            return (f"{rid}\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tBC:Z:{bc}\tpi:Z:{pid}"
                    "\tsp:i:2\tts:i:3\tns:i:8\n")

        sam.write_text("@HD\tVN:1.6\n" + line(child, parent.read_id) * 2)
        args = ["-s", str(sam), "-p", str(source), "-t", "1", "--bc", "barcode01"]
        out = self.root / "split"
        result = CliRunner().invoke(app, args + ["-o", str(out)])
        self.assertEqual(result.exit_code, 0, result.output)
        with pod5.Reader(out / "barcode01/run1.pod5") as reader:
            read, = reader.reads()
            self.assertEqual(read.read_id, child)
            self.assertEqual(read.start_sample, parent.start_sample + 2)
            self.assertEqual(read.signal.tolist(), parent.signal[2:10].tolist())
        with (out / "subread_validation.tsv").open() as f:
            row, = csv.DictReader(f, delimiter="\t")
        self.assertEqual((row["start_sample"], row["signal_samples"]), ("2", "8"))

        with sam.open("a") as f:
            f.write(line(direct, parent.read_id) + line(uuid4(), uuid4()))
            f.write(line(uuid4(), parent.read_id, "barcode02"))
        out = self.root / "direct"
        result = CliRunner().invoke(app, args + ["-o", str(out), "--no-split-reads"])
        self.assertEqual(result.exit_code, 0, result.output)
        for text in (result.output, (out / "demux_stats.txt").read_text()):
            self.assertIn("Unmatched subreads with parent present: 1\n", text)
            self.assertIn("Unmatched subreads with parent missing: 1\n", text)
        self.assertFalse((out / "subread_validation.tsv").exists())
        with pod5.Reader(out / "barcode01/run1.pod5") as reader:
            self.assertEqual(reader.read_ids, [str(direct)])

    def test_fastq_duplicates(self):
        record = "@read1 barcode=barcode01\nAC\n+\nII\n"
        (self.root / "a.fastq").write_text(record * 2)
        (self.root / "b.fq").write_text(record)
        self.assertEqual(self.load(), ({"read1": "barcode01"}, {}, 2))
        conflict = record.replace("barcode01", "barcode02")
        (self.root / "b.fq").write_text(conflict)
        with self.assertRaisesRegex(ValueError, "Conflicting assignments for read read1"):
            self.load()
        (self.root / "a.fastq").write_text(record + conflict)
        with self.assertRaisesRegex(ValueError, "Conflicting assignments for read read1"):
            self.load()

    def test_fastq_rejects_invalid_quality_and_truncated_records(self):
        source = self.root / "reads.fastq"
        for quality in ("I ", "I", "I\x7f"):
            with self.subTest(quality=quality):
                source.write_text(f"@read1 barcode=barcode01\nAC\n+\n{quality}\n")
                with self.assertRaises(ValueError):
                    self.load()

    def test_subread_duplicates(self):
        header = "@HD\tVN:1.6\n"
        child = "child1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tBC:Z:barcode01\tpi:Z:parent1\tsp:i:10\tns:i:20\n"
        (self.root / "a.sam").write_text(header + child * 2)
        other = self.root / "b.sam"
        other.write_text(header + child)
        direct, parents, ignored = self.load()
        self.assertEqual(direct, {})
        self.assertEqual(ignored, 2)
        self.assertEqual([r["child_id"] for r in parents["parent1"]], ["child1"])
        for field in ("parent1", "barcode01", "sp:i:10"):
            with self.subTest(field=field):
                other.write_text(header + child.replace(field, field + "2"))
                with self.assertRaisesRegex(ValueError, "Conflicting assignments for read child1"):
                    self.load()

    def test_failed_merge_reports_input_and_preserves_output(self):
        good = Path(__file__).resolve().parents[1] / "example_data/pod5/run1.pod5"
        bad = self.root / "broken.pod5"
        bad.write_bytes(b"invalid")
        output = self.root / "merged.pod5"
        with self.assertRaisesRegex(RuntimeError, "broken.pod5"):
            merge_pod5_files(([good, bad], output))
        self.assertFalse(output.exists())
        output.write_bytes(b"previous output")
        with self.assertRaisesRegex(RuntimeError, "broken.pod5"):
            merge_pod5_files(([good, bad], output))
        self.assertEqual(output.read_bytes(), b"previous output")


if __name__ == "__main__":
    unittest.main()
