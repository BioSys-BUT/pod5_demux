"""Write tab-separated run, barcode and subread reports."""
import csv
from collections import Counter
from contextlib import ExitStack


SPLIT_COLUMNS = {
    "mapped_parents", "parents_found", "parents_missing",
    "mapped_subreads", "written_subreads", "subreads_missing_parent",
}


def _write_rows(path, rows, split_reads):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        # Keep numeric counts for the CLI and only mark unavailable fields on export.
        unavailable = {} if split_reads else dict.fromkeys(SPLIT_COLUMNS.intersection(writer.fieldnames), "NA")
        for row in rows:
            writer.writerow({**row, **unavailable})


def _open_table(stack, path, columns):
    stream = stack.enter_context(path.open("w", encoding="utf-8", newline=""))
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    return writer


def _validate_slice(child, parent_length):
    sp = child["sp"]
    ts = child["ts"]
    ns = child["ns"]
    start = sp + ts
    end = sp + ns if ns is not None else parent_length
    if parent_length is None:
        return start, end, None, "missing_parent"
    # Match the clipping and negative-index semantics of the signal slice.
    actual_start, actual_end, _ = slice(start, end).indices(parent_length)
    length = max(0, actual_end - actual_start)
    valid = sp >= 0 and ts >= 0 and start < end <= parent_length
    return start, end, length, "valid" if valid else "invalid_coordinates"


def write_tables(output, results, parent_map, map_stats, bc_counts, known_bc, duplicates,
                 files_created, split_reads):
    parent_lengths = {}
    subreads = Counter()
    for result in results:
        parent_lengths.update(result["parent_lengths"])
        subreads.update(result["subreads"])

    parent_count = 0
    mapped_children = Counter()
    missing_children = Counter()
    validation = missing = None
    id_columns = ["parent_id", "child_id", "barcode"]
    with ExitStack() as stack:
        for parent_id, children in parent_map.items() if split_reads else ():
            selected = False
            for child in children:
                barcode = child["barcode"]
                if known_bc and barcode != known_bc:
                    continue
                selected = True
                mapped_children[barcode] += 1
                if validation is None:
                    validation = _open_table(stack, output / "subread_validation.tsv", id_columns + [
                        "parent_samples", "start_sample", "end_sample", "signal_samples", "status",
                    ])
                ids = [parent_id, child["child_id"], barcode]
                length = parent_lengths.get(parent_id)
                validation.writerow([*ids, length, *_validate_slice(child, length)])
                if length is None:
                    missing_children[barcode] += 1
                    if missing is None:
                        missing = _open_table(stack, output / "missing_parents.tsv", id_columns)
                    missing.writerow(ids)
            if selected:
                parent_count += 1

    barcodes = [known_bc] if known_bc else sorted(map_stats)
    rows = []
    for barcode in barcodes:
        count = bc_counts.get(barcode, 0)
        rows.append({
            "barcode": barcode,
            "mapped_reads": map_stats[barcode],
            "written_reads": count,
            "mapped_subreads": mapped_children[barcode],
            "written_subreads": subreads[barcode],
            "subreads_missing_parent": missing_children[barcode],
            "recovery_pct": round(100 * count / map_stats[barcode], 3),
        })
    _write_rows(output / "barcode_stats.tsv", rows, split_reads)

    processed = sum(r["processed"] for r in results)
    unmatched = sum(r["unclassified"] for r in results)
    mapped = sum(map_stats[bc] for bc in barcodes)
    classified = sum(bc_counts.values())
    written_children = sum(subreads.values())
    summary = {
        "target_barcode": known_bc or "",
        "split_reads": split_reads,
        "mapped_reads": mapped,
        "duplicates_ignored": duplicates,
        "processed_reads": processed,
        "assigned_inputs": processed - unmatched,
        "unclassified_written": 0 if known_bc else unmatched,
        "skipped_inputs": unmatched if known_bc else 0,
        "mapped_parents": parent_count,
        "parents_found": len(parent_lengths),
        "parents_missing": parent_count - len(parent_lengths),
        "mapped_subreads": sum(mapped_children.values()),
        "subreads_missing_parent": sum(missing_children.values()),
        "written_subreads": written_children,
        "written_unsplit_assigned": classified - written_children,
        "total_written": classified + (0 if known_bc else unmatched),
        "mapping_recovery_pct": round(100 * classified / mapped, 3),
        "input_assignment_pct": round(100 * (processed - unmatched) / processed, 3) if processed else 0,
        "pod5_files": files_created,
    }
    _write_rows(output / "demux_stats.tsv", [summary], split_reads)
    return summary
