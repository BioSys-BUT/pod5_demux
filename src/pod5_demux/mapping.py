# src/pod5_demux/mapping.py
import os
import re
import gzip
from pathlib import Path
from multiprocessing import Pool
from typing import Tuple, Dict, NamedTuple, Optional, Union
import pysam


from Bio import SeqIO
from pod5_demux.utils import FASTQ_SUFFIXES, detect_format

BARCODE_RE = re.compile(r"(barcode\d+)")


class Subread(NamedTuple):
    barcode: str
    parent_id: str
    sp: int
    ns: Optional[int]
    ts: int


Assignment = Union[str, Subread]


def _add_assignment(mapping: Dict[str, Assignment], read_id: str, assignment: Assignment) -> int:
    """Keep one assignment per ID and return the number of duplicates discarded."""
    previous = mapping.get(read_id)
    if previous is None:
        mapping[read_id] = assignment
        return 0
    if previous != assignment:
        raise ValueError(f"Conflicting assignments for read {read_id}: {previous} vs {assignment}")
    return 1


def parse_single_mapping_file(
    file_path: str,
    file_type: str,
    path_bc: Optional[str],
    known_bc: Optional[str],
    split_reads: bool = True,
) -> Tuple[Dict[str, Assignment], int]:
    """
    Parses a single sequence mapping file (BAM, SAM, or FASTQ) and extracts
    read-to-barcode mappings. 
    Barcode assignment priority (applied per read):
      1. Annotation inside the file (BC tag, or RG tag only if it matches
         barcodeXX; barcode in FASTQ header).
         If a BC/RG tag exists but does not match barcodeXX (e.g. "unclassified"),
         the read is treated as explicitly unclassified and known_bc is NOT applied.
      2. Barcode inferred from path (file or parent directory named barcodeXX)
      3. Explicit user fallback (--bc / known_bc) — only when no tag was present
    """
    mapping = {}
    duplicates = 0

    if file_type in ["sam", "bam"]:
        # Parse using pysam
        mode = "rb" if file_type == "bam" else "r"
        try:
            with pysam.AlignmentFile(file_path, mode, check_sq=False) as samfile:
                for read in samfile.fetch(until_eof=True):
                    read_id = read.query_name
                    found_bc = None
                    tag_present = False

                    try:
                        bc_val = read.get_tag("BC")
                        tag_present = True
                        match = BARCODE_RE.search(str(bc_val))
                        found_bc = match.group() if match else None
                    except KeyError:
                        try:
                            rg = read.get_tag("RG")
                            tag_present = True
                            match = BARCODE_RE.search(str(rg))
                            found_bc = match.group() if match else None
                        except KeyError:
                            pass

                    if not found_bc:
                        found_bc = path_bc
                    if not found_bc and not tag_present:
                        found_bc = known_bc

                    if found_bc:
                        pi_tag = None
                        if split_reads:
                            try:
                                pi_val = str(read.get_tag("pi"))
                                if pi_val and pi_val != read_id:
                                    pi_tag = pi_val
                            except KeyError:
                                pi_tag = None
                        if pi_tag:
                            sp = read.get_tag("sp") if read.has_tag("sp") else 0
                            ns = read.get_tag("ns") if read.has_tag("ns") else None
                            ts = read.get_tag("ts") if read.has_tag("ts") else 0
                            assignment = Subread(found_bc, pi_tag, int(sp), int(ns) if ns is not None else None, int(ts))
                        else:
                            assignment = found_bc
                        duplicates += _add_assignment(mapping, read_id, assignment)

        except Exception as e:
            print(f"[Error] Failed to read BAM/SAM with pysam {file_path}: {e}")
            raise

    elif file_type == "fastq":
        compressed = file_path.lower().endswith(".gz")
        open_func = gzip.open if compressed else open
        mode = "rt" if compressed else "r"
        try:
            with open_func(file_path, mode) as handle:
                for record in SeqIO.parse(handle, "fastq"):
                    found_bc = None
                    tag_present = False

                    # For FASTQ: check if header contains any barcode-like field.
                    # "barcode=unclassified" or similar counts as tag_present.
                    if "barcode" in record.description.lower():
                        tag_present = True
                        match = BARCODE_RE.search(record.description)
                        found_bc = match.group() if match else None

                    if not found_bc:
                        found_bc = path_bc
                    if not found_bc and not tag_present:
                        found_bc = known_bc

                    if found_bc:
                        m_parent = re.search(r"parent_read_id=([^\s]+)", record.description)
                        if m_parent:
                            parent_id = m_parent.group(1)
                            if parent_id != record.id:
                                print(
                                    f"[Warning] FASTQ record '{record.id}' contains parent_read_id '{parent_id}' "
                                    f"(split read). FASTQ format does not contain signal coordinates (sp/ns tags); "
                                    f"for physical POD5 splitting, please use BAM or SAM format."
                                )
                        duplicates += _add_assignment(mapping, record.id, found_bc)

        except Exception as e:
            print(f"[Error] Failed to read FASTQ {file_path}: {e}")
            raise

    return mapping, duplicates


def _detect_bc_from_path(input_path: str) -> Optional[str]:
    """
    Tries to detect a barcode name from the input path.
    
    Handles two cases:
      1. The path is a directory named barcodeXX   → e.g. /data/fastq/barcode05/
      2. The path is a file named barcodeXX.fastq  → e.g. /data/fastq/barcode05.fastq
    
    Returns the detected barcode string (e.g. 'barcode05') or None.
    """
    p = Path(input_path)
    name = p.name
    if not p.is_dir():
        for suffix in (*FASTQ_SUFFIXES, ".bam", ".sam"):
            if name.lower().endswith(suffix):
                name = name[:-len(suffix)]
                break
    match = BARCODE_RE.fullmatch(name)
    return match.group() if match else None


def load_barcode_map_parallel(
    input_path: str,
    known_bc: Optional[str],
    n_cores: int,
    split_reads: bool = True,
) -> Tuple[Dict, Dict, int]:
    """
    Locates mapping files in the input path and constructs a large
    lookup dictionary in parallel using multiple CPU cores.

    Barcode assignment priority (applied per read, inside each worker):
      1. Annotation inside the file (BC/RG tag in BAM/SAM; barcode in FASTQ header)
         Reads with a BC/RG tag that does not match barcodeXX (e.g. "unclassified")
         are treated as explicitly unclassified — known_bc is NOT applied to them.
      2. Barcode inferred from path (file or parent directory named barcodeXX)
      3. Explicit user fallback (--bc / known_bc) — only when no tag was present
    """
    input_format, path_type = detect_format(input_path)

    if not input_format:
        raise ValueError(f"Cannot detect input format for {input_path}")

    suffixes = FASTQ_SUFFIXES if input_format == "fastq" else (f".{input_format}",)
    if path_type == "dir":
        files = [
            os.path.join(directory, name)
            for directory, _, names in os.walk(input_path)
            for name in names
            if name.lower().endswith(suffixes)
        ]
    else:
        files = [input_path]

    print(f"-> Found {len(files)} mapping files ({input_format.upper()}). Loading in parallel...")

    def make_worker_args(file_path: str) -> tuple:
        path_bc = _detect_bc_from_path(file_path)
        if not path_bc:
            path_bc = _detect_bc_from_path(str(Path(file_path).parent))
        return (file_path, input_format, path_bc, known_bc, split_reads)

    worker_args = [make_worker_args(f) for f in files]

    assignments = {}
    duplicates = 0

    with Pool(processes=n_cores) as pool:
        results = pool.starmap(parse_single_mapping_file, worker_args)
        for records, file_duplicates in results:
            duplicates += file_duplicates
            for read_id, assignment in records.items():
                duplicates += _add_assignment(assignments, read_id, assignment)

    if duplicates > 0:
        print(f"[Warning] Ignored {duplicates} duplicate mapping records.")

    # Group children only after checking their IDs across all input files.
    parent_map = {}
    child_ids = []
    for read_id, assignment in assignments.items():
        if isinstance(assignment, Subread):
            child_ids.append(read_id)
            parent_map.setdefault(assignment.parent_id, []).append({
                "child_id": read_id,
                "barcode": assignment.barcode,
                "sp": assignment.sp,
                "ns": assignment.ns,
                "ts": assignment.ts,
            })
    for read_id in child_ids:
        del assignments[read_id]
    return assignments, parent_map, duplicates
