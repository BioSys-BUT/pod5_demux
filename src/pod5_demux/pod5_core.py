# src/pod5_demux/pod5_core.py
import os
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional, Tuple
import copy
import uuid

import pod5

# Barcode lookup table shared by workers (set once per worker process)
_BC_MAP: dict = {}
_PARENT_MAP: dict = {}

_TRACKED_IDS: set = set()


def _init_worker(bc_map, parent_map=None, split_reads=True):
    global _BC_MAP, _PARENT_MAP, _TRACKED_IDS
    _BC_MAP = bc_map
    _PARENT_MAP = parent_map or {}
    _TRACKED_IDS = set()
    if not split_reads:
        _TRACKED_IDS.update(_PARENT_MAP)
        _TRACKED_IDS.update(c["child_id"] for group in _PARENT_MAP.values() for c in group)


def split_one_pod5_by_barcode(
    pod5_file: str,
    output_dir: str,
    output_mode: str,
    known_bc: Optional[str],
    split_reads: bool = True
) -> dict:
    """
    Reads a single POD5 file and writes its reads, grouped by barcode.

    folder mode:      <output_dir>/<barcode>/<source>.pod5 (final files)
    single_file mode: <output_dir>/temp_parts/<barcode>__<source>.pod5 (merged later)

    The barcode lookup table is taken from the worker-global _BC_MAP.
    """
    mapping = _BC_MAP
    source_name = Path(pod5_file).stem
    temp_dir = os.path.join(output_dir, "temp_parts")

    writers = {}
    stats = {"processed": 0, "unclassified": 0, "bc_counts": {}, "n_files": 0}
    stats["parent_lengths"] = {}
    stats["subreads"] = Counter()
    stats["matched_ids"] = set()

    try:
        with pod5.Reader(pod5_file) as reader:
            for read_record in reader:
                stats["processed"] += 1
                read_id = str(read_record.read_id)
                if not split_reads and read_id in _TRACKED_IDS:
                    stats["matched_ids"].add(read_id)

                # 1. CASE: SPLIT PARENT READ INTO SUBREADS
                if split_reads and read_id in _PARENT_MAP:
                    subreads = _PARENT_MAP[read_id]
                    parent_signal = read_record.signal

                    for sub in subreads:
                        child_bc = sub["barcode"]
                        child_id = sub["child_id"]

                        # Filter by known barcode if provided
                        if known_bc and child_bc != known_bc:
                            continue

                        sp = sub["sp"]
                        ns = sub["ns"]

                        start_sample = sp
                        end_sample = (sp + ns) if ns is not None else len(parent_signal)
                        sliced_signal = parent_signal[start_sample:end_sample]

                        # Open writer for the given barcode (if not already open)
                        if child_bc not in writers:
                            if output_mode == "folder":
                                bc_dir = os.path.join(output_dir, child_bc)
                                os.makedirs(bc_dir, exist_ok=True)
                                out_path = os.path.join(bc_dir, f"{source_name}.pod5")
                            else:
                                out_path = os.path.join(temp_dir, f"{child_bc}__{source_name}.pod5")
                            writers[child_bc] = pod5.Writer(out_path)

                        # Create a new read record for the subread and write it with new uuid
                        child_read = copy.copy(read_record.to_read())
                        child_read.read_id = uuid.UUID(child_id)
                        child_read.start_sample += start_sample
                        child_read.signal = sliced_signal

                        writers[child_bc].add_read(child_read)
                        stats["bc_counts"][child_bc] = stats["bc_counts"].get(child_bc, 0) + 1
                        stats["subreads"][child_bc] += 1
                        stats["parent_lengths"][read_id] = len(parent_signal)

                    if read_id not in stats["parent_lengths"]:
                        stats["unclassified"] += 1

                # 2. CASE: READ IS IN MAPPING (NOT A PARENT READ)
                elif read_id in mapping:
                    bc_name = mapping[read_id]
                    if known_bc and bc_name != known_bc:
                        stats["unclassified"] += 1
                        continue

                    # Open a writer the first time a barcode is seen in this file
                    if bc_name not in writers:
                        if output_mode == "folder":
                            bc_dir = os.path.join(output_dir, bc_name)
                            os.makedirs(bc_dir, exist_ok=True)
                            out_path = os.path.join(bc_dir, f"{source_name}.pod5")
                        else:
                            out_path = os.path.join(temp_dir, f"{bc_name}__{source_name}.pod5")
                        writers[bc_name] = pod5.Writer(out_path)

                    writers[bc_name].add_read(read_record.to_read())
                    if bc_name == "unclassified":
                        stats["unclassified"] += 1
                    stats["bc_counts"][bc_name] = stats["bc_counts"].get(bc_name, 0) + 1

                # 3. CASE: READ IS NOT IN MAPPING AND NOT A PARENT READ
                else:
                    if not known_bc:
                        bc_name = "unclassified"
                        if bc_name not in writers:
                            if output_mode == "folder":
                                bc_dir = os.path.join(output_dir, bc_name)
                                os.makedirs(bc_dir, exist_ok=True)
                                out_path = os.path.join(bc_dir, f"{source_name}.pod5")
                            else:
                                out_path = os.path.join(temp_dir, f"{bc_name}__{source_name}.pod5")
                            writers[bc_name] = pod5.Writer(out_path)
                        writers[bc_name].add_read(read_record.to_read())
                    stats["unclassified"] += 1
    finally:
        stats["n_files"] = len(writers)
        # Close all writers to avoid corrupted files
        for w in writers.values():
            w.close()

    return stats


def merge_pod5_files(args: Tuple[list, str]):
    """
    Merges multiple temporary POD5 files into one final file using pod5 Python API.
    """
    input_files, output_file = args
    output_path = Path(output_file)
    with TemporaryDirectory(dir=output_path.parent) as staging_dir:
        staged_path = Path(staging_dir) / output_path.name
        with pod5.Writer(str(staged_path)) as writer:
            for file in input_files:
                try:
                    with pod5.Reader(file) as reader:
                        for read_rec in reader.reads():
                            writer.add_read(read_rec.to_read())
                except Exception as e:
                    raise RuntimeError(f"Failed to merge POD5 file {file}: {e}") from e
        os.replace(staged_path, output_path)
