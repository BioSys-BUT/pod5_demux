# src/pod5_demux/cli.py
import os
import glob
import time
import shutil
from collections import Counter
from functools import partial
from multiprocessing import Pool
from pathlib import Path
from typing import Annotated, Optional
from enum import Enum

import typer

from pod5_demux.utils import ensure_unique_dir, iter_input_files
from pod5_demux.stats import write_tables
from pod5_demux.mapping import load_barcode_map_parallel
from pod5_demux.pod5_core import split_one_pod5_by_barcode, merge_pod5_files, _init_worker

try:
    # Change color for [required] parameters in Typer help
    from typer import rich_utils as _ru
    _ru.STYLE_REQUIRED_SHORT = "bright_red"
    _ru.STYLE_REQUIRED_LONG = "bright_red"
except (ImportError, AttributeError):
    pass

app = typer.Typer(
    help="Optimized tool for demultiplexing POD5 files using a BAM/SAM/FASTQ map.",
    add_completion=False,
)


class MapFormat(str, Enum):
    bam = "bam"
    sam = "sam"
    fastq = "fastq"


class OutputMode(str, Enum):
    """Allowed values for output_mode to ensure valid user input."""
    single_file = "single_file"
    folder = "folder"


def run_demultiplexing(
    input_seq: str,
    input_pod5: str,
    output_dir: str,
    known_bc: Optional[str],
    output_mode: OutputMode,
    n_cores: int,
    overwrite: bool = False,
    split_reads: bool = True,
    map_format: Optional[str] = None,
):
    """
    Orchestrates the workflow: build the barcode lookup table, split the POD5
    files by barcode and (single_file mode only) merge the temporary parts.
    """
    start_time = time.perf_counter()
    output_dir = os.path.abspath(output_dir)
    if overwrite:
        output_path = Path(output_dir)
        resolved_output = output_path.resolve()
        for source in (input_seq, input_pod5):
            source_path = Path(os.path.abspath(source))
            if source_path.is_relative_to(output_path) or source_path.resolve().is_relative_to(resolved_output):
                print("!!! The output directory must not contain either input when using --overwrite.")
                raise typer.Exit(code=1)

    print("*" * 50)
    print(" POD5 DEMULTIPLEXER")
    print("*" * 50)
    print(f"Input map:      {input_seq}")
    print(f"Input POD5:     {input_pod5}")
    print(f"Output folder:  {output_dir}")
    print(f"Output mode:    {output_mode.value}")
    print(f"Thread count:   {n_cores}")
    print("=" * 50)

    # LOAD MAP
    try:
        bc_map, parent_map, duplicates = load_barcode_map_parallel(
            input_seq, known_bc, n_cores, split_reads=split_reads, map_format=map_format
        )
    except ValueError as e:
        print(f"Critical error: {e}")
        raise typer.Exit(code=1)
    except Exception as e:
        print(f"Critical error loading mapping files: {e}")
        raise typer.Exit(code=1)

    map_stats = Counter(bc_map.values())
    if split_reads:
        map_stats.update(child["barcode"] for children in parent_map.values() for child in children)
    if not map_stats:
        print("!!! Process terminated: No barcodes found in mapping files.")
        raise typer.Exit(code=1)

    # Validate --bc and keep only the target barcode
    if known_bc:
        if known_bc not in map_stats:
            print(f"!!! Process terminated: Barcode '{known_bc}' was not found in the mapping files.")
            print(f"    Available barcodes: {', '.join(sorted(map_stats))}")
            raise typer.Exit(code=1)
        bc_map = {rid: bc for rid, bc in bc_map.items() if bc == known_bc}

    mapped_reads = map_stats[known_bc] if known_bc else sum(map_stats.values())

    map_time = time.perf_counter()
    print(f"-> Map loaded: {mapped_reads} IDs (time: {map_time - start_time:.2f} s)")

    # FIND POD5 FILES
    if os.path.isdir(input_pod5):
        pod5_files = [
            path for path in iter_input_files(input_pod5, output_dir, include_hidden=False)
            if path.endswith(".pod5")
        ]
    else:
        pod5_files = [input_pod5]
    if not pod5_files:
        print("!!! Process terminated: No source POD5 files found.")
        raise typer.Exit(code=1)

    # Output names are derived from the POD5 file names, so they must be unique
    stems = [os.path.splitext(os.path.basename(f))[0] for f in pod5_files]
    if len(stems) != len(set(stems)):
        print("!!! Process terminated: POD5 files with duplicate names found in the input.")
        raise typer.Exit(code=1)

    # SPLIT PHASE
    try:
        output_dir = ensure_unique_dir(output_dir, overwrite=overwrite)
        os.makedirs(output_dir, exist_ok=True)
    except OSError as e:
        print(f"!!! Cannot prepare output: {e}")
        raise typer.Exit(code=1) from e

    temp_dir = os.path.join(output_dir, "temp_parts")
    if output_mode == OutputMode.single_file:
        os.makedirs(temp_dir, exist_ok=True)

    print(f"-> Splitting {len(pod5_files)} POD5 files...")
    worker_pod5 = partial(
        split_one_pod5_by_barcode,
        output_dir=output_dir,
        output_mode=output_mode,
        known_bc=known_bc,
        split_reads=split_reads,
    )

    workers = min(n_cores, len(pod5_files))
    if workers == 1:
        _init_worker(bc_map, parent_map, split_reads)
        try:
            results = list(map(worker_pod5, pod5_files))
        finally:
            _init_worker({})
    else:
        with Pool(workers, initializer=_init_worker, initargs=(bc_map, parent_map, split_reads)) as p:
            results = p.map(worker_pod5, pod5_files, chunksize=1)

    total_reads = sum(r["processed"] for r in results)
    process_time = time.perf_counter()
    print(f"-> Splitting complete: Processed {total_reads} reads (time: {process_time - map_time:.2f} s)")

    # MERGE PHASE (single_file mode only, folder mode writes final files directly)
    groups = {}
    if output_mode == OutputMode.single_file:
        print("-> Merging split files...")
        for f in glob.glob(os.path.join(temp_dir, "*.pod5")):
            bc = os.path.basename(f).split("__")[0]
            groups.setdefault(f"{bc}.pod5", []).append(f)

        merge_args = []
        single_parts = []
        for name, parts in groups.items():
            final_path = os.path.join(output_dir, name)
            if len(parts) > 1:
                merge_args.append((parts, final_path))
            else:
                single_parts.append((parts[0], final_path))

        try:
            if len(merge_args) == 1 or n_cores == 1:
                for args in merge_args:
                    merge_pod5_files(args)
            elif merge_args:
                with Pool(min(n_cores, len(merge_args))) as p:
                    p.map(merge_pod5_files, merge_args)
            for part, final_path in single_parts:
                shutil.move(part, final_path)
        except Exception as e:
            print(f"!!! Merge failed: {e}")
            raise typer.Exit(code=1) from e

        shutil.rmtree(temp_dir, ignore_errors=True)

    end_time = time.perf_counter()

    # REPORT
    print(f"Total time:         {end_time - start_time:.2f} seconds")
    print(f"Split time:         {process_time - map_time:.2f} seconds")
    print(f"Merge time:         {end_time - process_time:.2f} seconds")

    bc_counts = {}
    unclassified_total = 0
    for r in results:
        unclassified_total += r["unclassified"]
        for bc, count in r.get("bc_counts", {}).items():
            bc_counts[bc] = bc_counts.get(bc, 0) + count

    if output_mode == OutputMode.folder:
        files_created = sum(r["n_files"] for r in results)
    else:
        files_created = len(groups)

    summary = write_tables(
        Path(output_dir), results, parent_map, map_stats, bc_counts, known_bc,
        duplicates, files_created, split_reads,
    )
    split_summary = (
        f"Parent reads in map:     {summary['mapped_parents']}\n"
        f"Parent reads found:      {summary['parents_found']}\n"
        f"Parent reads missing:    {summary['parents_missing']}\n"
        f"Subreads in map:         {summary['mapped_subreads']}\n"
        f"Subreads written:        {summary['written_subreads']}\n"
        f"Subreads missing parent: {summary['subreads_missing_parent']}\n"
    )
    if not split_reads:
        matched = set().union(*(r["matched_ids"] for r in results))
        available = missing = 0
        for parent_id, children in parent_map.items():
            unmatched = sum(c["child_id"] not in matched for c in children
                            if not known_bc or c["barcode"] == known_bc)
            if parent_id in matched:
                available += unmatched
            else:
                missing += unmatched
        split_summary = (
            "Direct ID matching only (--no-split-reads)\n"
            f"Unmatched subreads with parent present: {available}\n"
            f"Unmatched subreads with parent missing: {missing}\n"
        )
    with open(os.path.join(output_dir, "demux_stats.txt"), "w") as stats_file:
        stats_file.write("*" * 50 + "\n")
        stats_file.write(" DEMULTIPLEXING SUMMARY\n")
        stats_file.write("*" * 50 + "\n")

        stats_file.write(f"Input map:               {input_seq}\n")
        if map_format:
            stats_file.write(f"Selected map format:     {map_format}\n")
        stats_file.write(f"Input POD5:              {input_pod5}\n")
        stats_file.write(f"Output directory:        {output_dir}\n")
        stats_file.write(f"Output mode:             {output_mode.value}\n")
        stats_file.write(f"CPU cores:               {n_cores}\n")
        if known_bc:
            stats_file.write(f"Target barcode:          {known_bc}\n")

        stats_file.write("-" * 50 + "\n")

        stats_file.write(f"Reads loaded from map:   {mapped_reads}\n")
        stats_file.write(f"Duplicate records ignored: {duplicates}\n")
        stats_file.write(f"Processed reads (POD5):  {total_reads}\n")

        if total_reads > 0:
            demux_pct = ((total_reads - unclassified_total) / total_reads) * 100
            unclass_pct = (unclassified_total / total_reads) * 100
        else:
            demux_pct = unclass_pct = 0.0

        if known_bc:
            written = sum(bc_counts.values())
            stats_file.write(f"Written reads:           {written}\n")
            stats_file.write(f"Skipped reads:           {unclassified_total}\n")
        else:
            stats_file.write(f"Demultiplexed:           {total_reads - unclassified_total} ({demux_pct:.1f} %)\n")
            stats_file.write(f"Unclassified:            {unclassified_total} ({unclass_pct:.1f} %)\n")
            stats_file.write(f"Unique barcodes in map:  {len(map_stats)}\n")

        stats_file.write(f"Files created:           {files_created}\n")
        if not split_reads or summary["mapped_subreads"]:
            stats_file.write(split_summary)
            stats_file.write(f"Unsplit assigned reads:  {summary['written_unsplit_assigned']}\n")
        stats_file.write(f"Total reads written:     {summary['total_written']}\n")
        stats_file.write(f"Mapping recovery:        {summary['mapping_recovery_pct']:.1f} %\n")
        stats_file.write(f"Input assignment:        {summary['input_assignment_pct']:.1f} %\n")

        stats_file.write("-" * 50 + "\n")

        stats_file.write(f"Map loading time:        {map_time - start_time:.2f} s\n")
        stats_file.write(f"Split time:              {process_time - map_time:.2f} s\n")
        stats_file.write(f"Merge time:              {end_time - process_time:.2f} s\n")
        stats_file.write(f"Total processing time:   {end_time - start_time:.2f} s\n")

        if not known_bc:
            stats_file.write("-" * 50 + "\n")
            stats_file.write("Reads per barcode:\n")
            for bc in sorted(map_stats):
                count = bc_counts.get(bc, 0)
                if bc == "unclassified":
                    stats_file.write(f" {bc}:       {count}\n")
                    continue

                map_count = map_stats.get(bc, 0)
                if map_count > 0:
                    recovery_pct = (count / map_count) * 100
                    stats_file.write(f" {bc}:       {count} (out of {map_count} from map -> {recovery_pct:>5.1f} %)\n")
                else:
                    stats_file.write(f" {bc}:       {count} (not found in map - anomaly)\n")

        stats_file.write("=" * 50 + "\n")

    if not split_reads or summary["mapped_subreads"]:
        print(split_summary, end="")
    print(f"Processing complete. Total reads written: {summary['total_written']}")


@app.command()
def main(
    seq: Annotated[Optional[str], typer.Option("-s", "--seq",
                                     exists=True,
                                     resolve_path=True,
                                     readable=True,
                                     help="Path to the mapping file or directory (BAM/SAM/FASTQ).")] = None,
    pod5_path: Annotated[Optional[str], typer.Option("-p", "--pod5",
                                           exists=True,
                                           resolve_path=True,
                                           readable=True,
                                           help="Path to the POD5 data.")] = None,
    output: Annotated[str, typer.Option("-o", "--output",
                                        help="Output directory.")] = "pod5_demux_output",
    known_bc: Annotated[Optional[str], typer.Option("-b", "--bc",
                                                    help="Filter output to this barcode only (e.g. barcode05). Also used as fallback assignment for unannotated files.")] = None,
    mode: Annotated[OutputMode, typer.Option("-m", "--mode",
                                             help="Mode: 'single_file' or 'folder'.")] = OutputMode.folder,
    threads: Annotated[int, typer.Option("-t", "--threads",
                                         help="Number of CPU threads used for processing.")] = 8,
    overwrite: Annotated[bool, typer.Option("--overwrite",
                                            help="Automatically delete and recreate the output directory if it already exists and is not empty.")] = False,
    split_reads: Annotated[bool, typer.Option("--split-reads/--no-split-reads",
                                            help="Automatically detect and split concatenated parent reads from BAM/SAM into sub-reads.")] = True,
    shared: Annotated[Optional[Path], typer.Option(
        "-sp", "--shared", exists=True, file_okay=False, readable=True,
        help="Search one directory recursively for both mapping and POD5 files.",
    )] = None,
    map_format: Annotated[Optional[MapFormat], typer.Option(
        "--map-format", case_sensitive=False, help="Select one format for a mixed mapping directory.",
    )] = None,
):
    """
    Provide both -s and -p, or use -sp for one shared directory.
    """
    if shared is not None:
        if seq is not None or pod5_path is not None:
            raise typer.BadParameter("Use -sp alone or supply -s and -p together.")
        seq = pod5_path = str(shared)
    if not seq or not pod5_path:
        raise typer.BadParameter("Provide both -s and -p, or one shared directory with -sp.")
    run_demultiplexing(seq, pod5_path, output, known_bc, mode, threads, overwrite, split_reads,
                       map_format=map_format.value if map_format else None)
