import tempfile
import unittest
from pathlib import Path

from pod5_demux.mapping import load_barcode_map_parallel
from pod5_demux.pod5_core import merge_pod5_files


class RegressionTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)

    def load(self):
        return load_barcode_map_parallel(str(self.root), None, 2)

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
