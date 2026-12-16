# src/pod5_demux/utils.py
import os
import shutil
from pathlib import Path
from typing import Iterator, Optional, Tuple

FASTQ_SUFFIXES = (".fastq", ".fastq.gz", ".fq", ".fq.gz")

def ensure_unique_dir(path: str, overwrite: bool = False) -> str:
    """
    Checks whether the output directory is safe to use.
    - If it doesn't exist, it's safe.
    - If it exists but is empty, it's safe.
    - If it's not empty and overwrite=True, it wipes it clean.
    - If it's not empty and overwrite=False, raises FileExistsError.
    """
    base = os.path.abspath(path)
    
    if not os.path.exists(base):
        return base

    # Check if it's a directory and empty   
    if os.path.isdir(base) and not os.listdir(base):
        return base

    # Exists and is not empty
    # If overwrite is True, remove the existing directory and create a new one
    if overwrite and os.path.isdir(base) and not os.path.islink(base):
        shutil.rmtree(base)
        return base
    # If overwrite is False, raise an error
    raise FileExistsError(
        f"Output directory already exists and is NOT empty: '{base}'\n"
        f"  Use --overwrite to clear it automatically, or choose a different --output path."
    )


def iter_input_files(input_path: str, output_dir: Optional[str] = None, *,
                     include_hidden: bool = True) -> Iterator[str]:
    """Prune prior results below the requested root, keeping explicit inputs usable."""
    excluded = Path(output_dir).resolve() if output_dir else None
    input_path = os.fspath(input_path)
    for root, dirs, names in os.walk(input_path):
        previous_output = "demux_stats.tsv" in names
        if root != input_path and (previous_output or (excluded and Path(root).resolve() == excluded)):
            dirs.clear()
            continue
        if not include_hidden:
            dirs[:] = [name for name in dirs if not name.startswith(".")]
        for name in names:
            if include_hidden or not name.startswith("."):
                yield os.path.join(root, name)


def find_mapping_files(input_path: str, map_format: Optional[str] = None) -> Tuple[str, list[str]]:
    """Collect all supported files in one pass and reject ambiguous input."""
    if os.path.isdir(input_path):
        paths = iter_input_files(input_path)
    else:
        paths = [input_path] if os.path.isfile(input_path) else []

    groups = {}
    for path in paths:
        name = path.lower()
        if name.endswith(FASTQ_SUFFIXES):
            fmt = "fastq"
        elif name.endswith((".bam", ".sam")):
            fmt = name[-3:]
        else:
            continue
        groups.setdefault(fmt, []).append(path)

    if not groups:
        raise ValueError(f"Cannot detect input format for {input_path}")
    available = ", ".join(sorted(groups))
    if map_format is None:
        if len(groups) > 1:
            raise ValueError(
                f"Multiple mapping formats found in {input_path} ({available}). "
                f"Choose one with --map-format {{{available}}} or pass a single file with -s and POD5 data with -p."
            )
        map_format = next(iter(groups))
    if map_format not in groups:
        raise ValueError(f"No {map_format} mapping files in {input_path}. Available formats: {available}.")
    return map_format, groups[map_format]
