# pod5-demux

A tool for demultiplexing raw nanopore signals from POD5 files based on classified sequencing data (BAM/SAM/FASTQ).

---

## Table of Contents

1. [Tool Description](#tool-description)
2. [Requirements](#requirements)
3. [Installation](#installation)
4. [Usage](#usage)
5. [Output Description](#output-description)
6. [Example Dataset](#example-dataset)
7. [Limitations](#limitations)

---

## Tool Description

`pod5-demux` splits POD5 files according to barcodes identified during basecalling. The inputs are:

- **classified sequencing data** in BAM, SAM, or FASTQ format
- **raw signal data** in POD5 format

The tool creates a set of output POD5 files, where each file (or folder) contains only the reads corresponding to a single sample (barcode).

Workers process input POD5 files in parallel. In `folder` mode they write the final files directly. In `single_file` mode the tool merges temporary parts for each barcode using the POD5 Python API.

---

## Requirements

- Python >= 3.9
- Linux or macOS. On Windows, run the tool inside WSL.

Dependencies are installed automatically during package installation:

| Package     | Purpose                                   |
|-------------|-------------------------------------------|
| `pod5`      | Reading and writing POD5 files (>= 0.3.15 required for `DEVICE_DATA_ERROR`) |
| `biopython` | Parsing FASTQ files                       |
| `pysam`     | Reading BAM/SAM files (Linux/macOS only)  |
| `typer`     | Command-line interface (CLI)              |

---

## Installation

### Installation from local source code

```bash
# 1. Clone or extract the source code into a directory
cd pod5_demux

# 2. Install the package (including dependencies)
pip install .
```

### Installation from GitHub

```bash
pip install git+https://github.com/BioSys-BUT/pod5_demux.git
```

After installation, the `pod5_demux` command will be available:

```bash
pod5_demux --help
```

---

## Usage

### Basic Syntax

```bash
pod5_demux -s <map> -p <pod5> -o <output_directory> [options]
pod5_demux -sp <shared_directory> -o <output_directory> [options]
```

### Choosing inputs

Use `-sp` (`--shared`) when one directory contains both the mapping files and the raw POD5 files. The two types can be in separate subdirectories. Use either `-sp` alone or the pair `-s` and `-p`. A shared path must be a directory.

```bash
# One mapping format anywhere under the run directory
pod5_demux -sp /data/run42 -o /results/run42

# The example directory contains BAM, SAM and FASTQ maps
pod5_demux -sp example_data --map-format bam -o /tmp/example_bam

# Choose all FASTQ files under a separate mapping directory
pod5_demux -s example_data/map -p example_data/pod5 --map-format fastq -o /tmp/example_fastq
```

The program searches directories recursively. With one mapping format it loads every file of that format. The extensions `.fastq`, `.fq`, `.fastq.gz` and `.fq.gz` all count as FASTQ. A mixed directory requires `--map-format bam`, `--map-format sam` or `--map-format fastq`. To select just one mapping file, give its full path to `-s` and supply `-p` separately. If the choice is ambiguous or the requested format is absent, the command lists the available formats and exits before preparing the output directory.

When searching recursively, `-sp` and `-p` skip any subdirectory containing `demux_stats.tsv`, including all of its descendants. This also applies to map discovery with `-s`. The current output directory is excluded from POD5 discovery even before its report exists. To use previous results intentionally, point `-p` directly at a barcode directory or a POD5 file. The explicitly selected input root is always searched.

### Parameters

| Parameter | Alias | Description | Default |
|---|---|---|---|
| `--seq` | `-s` | Path to the mapping file or directory (BAM/SAM/FASTQ) | Required unless using `-sp` |
| `--pod5` | `-p` | Path to the POD5 file or directory | Required unless using `-sp` |
| `--shared` | `-sp` | Common directory for mapping and POD5 files | Alternative to the `-s` and `-p` pair |
| `--map-format` | — | Select `bam`, `sam` or `fastq` for `-s` or `-sp` | Automatic for a single format |
| `--output` | `-o` | Output directory | `pod5_demux_output` |
| `--bc` | `-b` | Filter output to a specific barcode; also used as fallback for unannotated files (see below) | — (optional) |
| `--mode` | `-m` | Output mode: `folder` or `single_file` | `folder` |
| `--threads` | `-t` | Number of CPU threads | `8` |
| `--overwrite` | — | Overwrite the output directory if it already exists | `False` |
| `--split-reads` / `--no-split-reads` | — | Split parent signals using BAM/SAM annotations | Enabled |

### Output Modes

**`folder`** (default) writes one file per barcode and source POD5 combination that has output reads. The source filename is preserved. Input POD5 filenames must be unique across subdirectories.

```
output/
├── barcode01/
│   ├── run1.pod5
│   └── run2.pod5
├── barcode02/
│   └── run1.pod5
└── unclassified/
    ├── run1.pod5
    └── run2.pod5
```

**`single_file`** — all reads belonging to a single barcode are merged into one file:

```
output/
├── barcode01.pod5
├── barcode02.pod5
└── unclassified.pod5
```

### Barcode Detection and the `--bc` Parameter

The tool determines the barcode for each read using the following priority order:

1. **Annotation inside the file** — BC/RG tag in BAM/SAM, or `barcode=barcodeXX` in the FASTQ header.
2. **Folder or file name** — if the input path (or its parent folder) is named `barcodeXX`, that name is used automatically. This covers the common case where a basecaller outputs one FASTQ file per barcode into a folder named after the barcode.
3. **`--bc` fallback** — if neither of the above yields a barcode (e.g. a plain FASTQ without annotations and with a non-standard filename), the value supplied via `--bc` is used as the barcode name for all reads in that file.

The `--bc` parameter also acts as an **output filter**: when specified, only reads assigned to that barcode are written to the output - all others are skipped. This is useful for quickly extracting a single sample from a large dataset without demultiplexing everything.

### Duplicate assignments and split reads

The tool checks read IDs within each mapping file and across files before writing output. Identical assignments count once. The report lists the number of duplicate records ignored. Conflicting barcodes, parent IDs or signal coordinates stop the run with a nonzero exit code and a message showing the read ID and both assignments.

By default, the tool uses the BAM/SAM `pi` tag to find a parent signal. It writes each mapped child under its own ID, starting at sample `sp` and ending just before `sp + ns` relative to the parent. This preserves any leading adapter signal within the interval. The basecaller trim tag `ts` is ignored. Missing `sp` defaults to zero. Missing `ns` extends the slice to the end of the parent. Other metadata is inherited from the parent.

With `--no-split-reads`, the tool matches IDs directly. The console and `demux_stats.txt` count unique mapped children without a direct POD5 match, grouped by whether the parent is present or missing. Counts respect `--bc`. Only children with a parent present could potentially be recovered by splitting with a suitable BAM/SAM map. These counts describe child IDs, not the net change in output records.

FASTQ always uses direct ID matching. If mapped reads have a `parent_read_id` different from their own ID, one warning reports the number of unique children across the entire map. FASTQ lacks the signal coordinates needed for splitting.

The processed count refers to input POD5 records. Per-barcode counts include individual output children. A missing parent signal prevents recovery of its children.

### Usage Examples

**Standard demultiplexing from a BAM map, output to per-barcode folders:**

```bash
pod5_demux \
  -s /data/basecalled/calls.bam \
  -p /data/raw/ \
  -o /data/demuxed/
```

**Demultiplexing from FASTQ files organised into per-barcode folders (auto-detection):**

```bash
# The tool detects barcodes from the folder names automatically — no --bc needed
pod5_demux \
  -s /data/basecalled/fastq/ \
  -p /data/raw/ \
  -o /data/demuxed/
```

Assuming the following input structure:
```
fastq/
├── barcode01/
│   └── reads.fastq
├── barcode02/
│   └── reads.fastq
└── barcode03/
    └── reads.fastq
```

**Demultiplexing from FASTQ into single files per barcode:**

```bash
pod5_demux \
  -s /data/basecalled/fastq/ \
  -p /data/raw/ \
  -o /data/demuxed/ \
  -m single_file
```

**Extracting only one specific barcode from a fully annotated BAM:**

```bash
pod5_demux \
  -s /data/basecalled/calls.bam \
  -p /data/raw/ \
  -o /data/demuxed_bc05/ \
  -b barcode05
```

**Assigning a barcode to a plain FASTQ file with no annotations and a non-standard name:**

```bash
# The file sample_A.fastq has no barcode in its header and is not named barcodeXX,
# so --bc is required to tell the tool which barcode to assign.
pod5_demux \
  -s /data/basecalled/sample_A.fastq \
  -p /data/raw/ \
  -o /data/demuxed_bc05/ \
  -b barcode05
```

**Using more CPU cores:**

```bash
pod5_demux \
  -s /data/basecalled/calls.bam \
  -p /data/raw/ \
  -o /data/demuxed/ \
  -t 16
```

**Overwriting an existing output directory:**

```bash
pod5_demux \
  -s /data/basecalled/calls.bam \
  -p /data/raw/ \
  -o /data/demuxed/ \
  --overwrite
```

---

## Output Description

### What each file contains

All reports are written at the top level of the output directory. Counts of files in the reports cover final POD5 files only. Each TSV has a UTF-8 header row and tab-separated fields. Percentages use a decimal point and omit the percent sign.

| Output | When created | Contents |
|---|---|---|
| POD5 files | For groups with output reads | Raw signal and metadata grouped by barcode as described in [Output Modes](#output-modes). With `--bc`, only matching reads are written. |
| `demux_stats.txt` | Every successful run | Input and output paths, explicitly selected format, mode, worker count, optional barcode filter, counts, percentages and elapsed times in seconds. With splitting disabled, the summary reports unmatched children by parent availability. Filtered runs report written and skipped counts. |
| `demux_stats.tsv` | Every successful run | One row for the run, including input, mapping and output counts. |
| `barcode_stats.tsv` | Every successful run | One row per selected barcode, including barcodes with zero output. |
| `subread_validation.tsv` | Splitting enabled and at least one selected subread in the map | One row per selected child, including children whose parent signal is absent. |
| `missing_parents.tsv` | At least one selected parent is missing | One row per affected child. A shared parent can appear on multiple rows. |

### Run summary (`demux_stats.tsv`)

A mapped ID identifies a direct read or a child. A processed input is a record read from POD5. One parent can produce several output records. For example, five input records can yield six outputs if two parents produce three children in total and the other three records are copied.

| Column | Meaning |
|---|---|
| `target_barcode` | Value of `--bc`, blank when all barcodes are included. |
| `split_reads` | Whether the splitting option is enabled. FASTQ always uses direct ID matching. |
| `mapped_reads` | Distinct assigned IDs in the selected map after duplicate removal and barcode filtering. |
| `duplicates_ignored` | Extra identical mapping records removed across the entire input before barcode filtering. |
| `processed_reads` | All input POD5 records examined, including skipped and unclassified reads. |
| `assigned_inputs` | Input records assigned to a selected barcode. A parent contributing multiple selected children counts once. |
| `unclassified_written` | Unmatched input records written to the unclassified group. Zero with a barcode filter. |
| `skipped_inputs` | Input records skipped by the barcode filter, including unmatched reads. Zero without a filter. |
| `mapped_parents` | Distinct parent IDs referenced by selected children. |
| `parents_found` | Distinct mapped parents that supplied signal for a selected child. |
| `parents_missing` | `mapped_parents - parents_found`. |
| `mapped_subreads` | Selected child IDs in the mapping data. |
| `subreads_missing_parent` | Selected children whose parent signal is unavailable. |
| `written_subreads` | Child records written from parent signal slices. |
| `written_unsplit_assigned` | Assigned records copied without splitting. |
| `total_written` | Sum of written subreads, assigned unsplit reads and unclassified reads written. |
| `mapping_recovery_pct` | 100 × (`written_unsplit_assigned` + `written_subreads`) / `mapped_reads`. |
| `input_assignment_pct` | 100 × `assigned_inputs` / `processed_reads`, or zero for an empty POD5 input. |
| `pod5_files` | Number of final POD5 files across all output groups. |

Both summary tables keep the same columns across runs. With `--no-split-reads`, the literal value `NA` marks metrics that were not evaluated. With splitting enabled, a count of `0` means no matching records were found.

| Report | Columns set to `NA` when splitting is disabled |
|---|---|
| `demux_stats.tsv` | `mapped_parents`, `parents_found`, `parents_missing`, `mapped_subreads`, `written_subreads`, `subreads_missing_parent` |
| `barcode_stats.tsv` | `mapped_subreads`, `written_subreads`, `subreads_missing_parent` |

With splitting disabled, all assigned reads are counted in `written_unsplit_assigned`. Totals and percentages remain numeric. Mapping recovery is then 100 × `written_unsplit_assigned` / `mapped_reads`.

With `--bc`, only parents with at least one selected child count towards the parent totals. Input assignment can reach 100% while mapping recovery is lower if some mapped IDs have no corresponding signal.

### Per-barcode counts (`barcode_stats.tsv`)

`barcode` identifies the group. `mapped_reads` and `written_reads` count its assigned IDs and output records respectively, including children. `recovery_pct` is 100 × `written_reads` / `mapped_reads`. The columns `mapped_subreads`, `written_subreads` and `subreads_missing_parent` use the run definitions restricted to that barcode. The run summary reports unclassified output separately.

### Subread reports

Both optional tables use `parent_id` for the source POD5 UUID, `child_id` for the mapped child UUID and `barcode` for the child assignment. These three columns form the entire `missing_parents.tsv` table. Count distinct `parent_id` values to obtain the number of missing parents.

The validation table adds the following fields. All coordinates are zero-based offsets in samples relative to the parent. Blank fields indicate unavailable values.

| Column | Meaning |
|---|---|
| `parent_samples` | Length of the parent signal. |
| `start_sample` | Requested inclusive start, `sp`. Add the parent’s POD5 start sample to obtain the child’s absolute start. |
| `end_sample` | Requested exclusive end, `sp + ns`, or the parent length when `ns` is absent. |
| `signal_samples` | Calculated slice length using Python indexing rules, including clipping at the signal boundaries. |
| `status` | `valid` if `0 <= start_sample < end_sample <= parent_samples`. Otherwise `invalid_coordinates` for an available parent, or `missing_parent` for an absent one. |

Validation reports coordinate problems after slicing. It does not reject the slice or verify the stored signal independently.

### Example text report

The example BAM run produces this `demux_stats.txt`. Paths and timings vary by run.

```
**************************************************
 DEMULTIPLEXING SUMMARY
**************************************************
Input map:               example_data/map/reads.bam
Input POD5:              example_data/pod5/
Output directory:        example_data/test_output_bam
Output mode:             folder
CPU cores:               8
--------------------------------------------------
Reads loaded from map:   380
Duplicate records ignored: 0
Processed reads (POD5):  398
Demultiplexed:           379 (95.2 %)
Unclassified:            19 (4.8 %)
Unique barcodes in map:  3
Files created:           8
Total reads written:     398
Mapping recovery:        99.7 %
Input assignment:        95.2 %
--------------------------------------------------
Map loading time:        0.26 s
Split time:              0.76 s
Merge time:              0.00 s
Total processing time:   1.03 s
--------------------------------------------------
Reads per barcode:
 barcode01:       127 (out of 127 from map -> 100.0 %)
 barcode02:       126 (out of 127 from map ->  99.2 %)
 barcode03:       126 (out of 126 from map -> 100.0 %)
==================================================
```

---

## Example Dataset

> **Note:** If you installed the package directly via `pip install git+https...`, the test dataset is not downloaded to your system automatically. To access the example data and run these tests, please clone or download the repository manually from GitHub.

A small example dataset is included in the `example_data/` directory in the repository root. It contains reads from a real Promethion run, split across 3 barcodes and 2 POD5 files, and can be used to verify that the tool is working correctly after installation.

### Structure

```
example_data/
├── pod5/
│   ├── run1.pod5
│   └── run2.pod5
├── map/
│   ├── reads.bam
│   ├── reads.sam
│   └── fastq/
│       ├── barcode01/
│       ├── barcode02/
│       └── barcode03/
└── expected_output/
    ├── barcode01/
    │   ├── run1.pod5
    │   └── run2.pod5
    ├── barcode02/
    │   ├── run1.pod5
    │   └── run2.pod5
    ├── barcode03/
    │   ├── run1.pod5
    │   └── run2.pod5
    ├── unclassified/
    │   ├── run1.pod5
    │   └── run2.pod5
    ├── demux_stats.txt
    ├── demux_stats.tsv
    └── barcode_stats.tsv
```

### Running the example

```bash
# Using BAM map
pod5_demux \
  -s example_data/map/reads.bam \
  -p example_data/pod5/ \
  -o example_data/test_output_bam

# Using SAM map
pod5_demux \
  -s example_data/map/reads.sam \
  -p example_data/pod5/ \
  -o example_data/test_output_sam

# Using FASTQ map
pod5_demux \
  -s example_data/map/fastq/ \
  -p example_data/pod5/ \
  -o example_data/test_output_fastq
```

All three examples produce the same two TSV tables. Compare them with the reference reports from the BAM run. The text summary uses a relative output path here. Paths and timings vary between runs.

```bash
diff -u example_data/expected_output/demux_stats.tsv example_data/test_output_bam/demux_stats.tsv
diff -u example_data/expected_output/barcode_stats.tsv example_data/test_output_bam/barcode_stats.tsv
```

Expect eight POD5 files with 398 reads in total. Each of `barcode01`, `barcode02`, `barcode03` and `unclassified` contains `run1.pod5` and `run2.pod5`. The reference directory contains all eight POD5 files alongside the reports. Its `demux_stats.tsv` marker excludes this directory from recursive searches started at `example_data`. These maps contain no split reads, so the two optional subread tables are absent.

---

## Limitations

- **Dependencies:** All input formats require `pysam`.
- **Undemultiplexed reads:** Reads whose UUID is not found in the mapping file are placed into the `unclassified` group.
- **Output directory:** If the specified output directory already exists and is not empty, the tool will exit with an error. Use `--overwrite` to clear it automatically.
