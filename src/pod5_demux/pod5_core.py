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


class _ReadBatch:
    """Buffer consecutive reads for one writer, with a single buffer per worker."""

    def __init__(self):
        self.writer = None
        self.reads = []
        self.signal_bytes = 0

    def add(self, writer, read):
        if self.writer is not writer:
            self.flush()
            self.writer = writer
        self.reads.append(read)
        self.signal_bytes += read.signal.nbytes
        if len(self.reads) >= 32 or self.signal_bytes >= 512 * 1024:
            self.flush()

    def flush(self):
        if self.reads:
            self.writer.add_reads(self.reads)
            self.reads.clear()
            self.signal_bytes = 0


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

    def writer_for(barcode):
        if barcode not in writers:
            if output_mode == "folder":
                directory = Path(output_dir) / barcode
                directory.mkdir(parents=True, exist_ok=True)
                path = directory / f"{source_name}.pod5"
            else:
                path = Path(temp_dir) / f"{barcode}__{source_name}.pod5"
            writers[barcode] = pod5.Writer(str(path))
        return writers[barcode]

    try:
        with pod5.Reader(pod5_file) as reader:
            batch = _ReadBatch()
            for read_record in reader:
                stats["processed"] += 1
                read_id = str(read_record.read_id)
                if not split_reads and read_id in _TRACKED_IDS:
                    stats["matched_ids"].add(read_id)
                if split_reads and read_id in _PARENT_MAP:
                    batch.flush()
                    parent_read = None
                    for sub in _PARENT_MAP[read_id]:
                        child_bc = sub["barcode"]
                        if known_bc and child_bc != known_bc:
                            continue
                        if parent_read is None:
                            parent_read = read_record.to_read()
                            stats["parent_lengths"][read_id] = len(parent_read.signal)
                        start = sub["sp"]
                        end = sub["sp"] + sub["ns"] if sub["ns"] is not None else None
                        child_read = copy.copy(parent_read)
                        child_read.read_id = uuid.UUID(sub["child_id"])
                        child_read.start_sample += start
                        child_read.signal = parent_read.signal[start:end]
                        writer_for(child_bc).add_read(child_read)
                        stats["bc_counts"][child_bc] = stats["bc_counts"].get(child_bc, 0) + 1
                        stats["subreads"][child_bc] += 1
                    if parent_read is None:
                        stats["unclassified"] += 1
                    continue

                barcode = mapping.get(read_id)
                if known_bc and barcode != known_bc:
                    stats["unclassified"] += 1
                    continue
                batch.add(writer_for(barcode or "unclassified"), read_record.to_read())
                if not barcode or barcode == "unclassified":
                    stats["unclassified"] += 1
                if barcode:
                    stats["bc_counts"][barcode] = stats["bc_counts"].get(barcode, 0) + 1
            batch.flush()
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
            batch = _ReadBatch()
            for file in input_files:
                try:
                    with pod5.Reader(file) as reader:
                        for record in reader:
                            batch.add(writer, record.to_read())
                        batch.flush()
                except Exception as e:
                    raise RuntimeError(f"Failed to merge POD5 file {file}: {e}") from e
        os.replace(staged_path, output_path)
