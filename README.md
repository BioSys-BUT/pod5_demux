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
| `pod5`      | Reading and writing POD5 files            |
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
pod5_demux -s <path_to_map> -p <path_to_pod5> -o <output_directory> [options]
```

### Parameters

| Parameter | Alias | Description | Default |
|---|---|---|---|
| `--seq` | `-s` | Path to the mapping file or directory (BAM/SAM/FASTQ) | — (required) |
| `--pod5` | `-p` | Path to the POD5 file or directory | — (required) |
| `--output` | `-o` | Output directory | `pod5_demux_output` |
| `--bc` | `-b` | Filter output to a specific barcode; also used as fallback for unannotated files (see below) | — (optional) |
| `--mode` | `-m` | Output mode: `folder` or `single_file` | `folder` |
| `--threads` | `-t` | Number of CPU threads | `8` |
| `--overwrite` | — | Overwrite the output directory if it already exists | `False` |
| `--split-reads` / `--no-split-reads` | — | Split parent signals using BAM/SAM annotations | Enabled |

### Output Modes

**`folder`** (default) — preserves the original file structure, each barcode gets its own subfolder:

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

By default, the tool uses the BAM/SAM `pi` tag to find a parent signal. It writes each mapped child under its own ID, starting at sample `sp + ts` and ending just before `sp + ns` relative to the parent. Missing `sp` and `ts` default to zero. Missing `ns` extends the slice to the end of the parent. Other metadata is inherited from the parent. Use `--no-split-reads` to match read IDs directly. FASTQ supports direct matching only.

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

Upon completion, the tool creates the following in the output directory:

- **POD5 files** divided by barcode (structured according to the selected mode)
- **`demux_stats.txt`** — a summary report containing:
  - input paths and run parameters
  - total number of processed reads
  - number of demultiplexed and unclassified reads with percentages
  - per-barcode read counts with recovery rates
  - map loading, split, merge, and total processing times

### Tab-separated reports

Each successful run writes two summary tables with stable columns. All TSV files use UTF-8 and include headers. Percentages use a decimal point and omit the percent sign.

- `demux_stats.tsv` contains one row per run. Input assignment counts assigned input records divided by processed POD5 records. Mapping recovery counts written assigned records divided by mapped read IDs. An input parent can yield multiple output children. Total written includes unclassified output.
- `barcode_stats.tsv` contains one row per selected barcode, including barcodes with zero output. It lists mapped and written reads, child counts, missing children and recovery.

The text report includes a splitting section only when the selected map contains subreads and splitting is enabled. Two additional tables are created as needed.

- `subread_validation.tsv` contains one row per selected subread when splitting is enabled and at least one subread is mapped. Start and exclusive end are offsets in samples relative to the parent. The status is `valid`, `invalid_coordinates` or `missing_parent`. The table checks coordinate bounds and reports the calculated slice length. It does not change how signals are sliced. Unavailable values are blank.
- `missing_parents.tsv` is created only when at least one selected parent is absent. It lists each affected child with its parent ID and barcode. A shared parent counts once in the run summary.

With `--bc`, map and parent counts cover the selected barcode. Processed inputs and ignored mapping duplicates cover the full input. With `--no-split-reads`, the parent and child counters are zero. FASTQ also uses direct ID matching only.

Example content of `demux_stats.txt`:

```
**************************************************
 DEMULTIPLEXING SUMMARY
**************************************************
Input map:               example_data/map/reads.bam
Input POD5:              example_data/pod5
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
Map loading time:        0.09 s
Split time:              0.24 s
Merge time:              0.00 s
Total processing time:   0.34 s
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
    └── demux_stats.txt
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

After running, compare the read counts in the output `demux_stats.txt` with `example_data/expected_output/demux_stats.txt` to verify the result.

---

## Limitations

- **Dependencies:** All input formats require `pysam`. For POD5 files containing the `DEVICE_DATA_ERROR` end reason, use a compatible reader such as `pod5` 0.3.49.
- **Undemultiplexed reads:** Reads whose UUID is not found in the mapping file are placed into the `unclassified` group.
- **Input format:** The tool automatically detects the format of the input mapping file. The input folder must contain files of only one format (BAM and FASTQ cannot be combined in the same folder).
- **Output directory:** If the specified output directory already exists and is not empty, the tool will exit with an error. Use `--overwrite` to clear it automatically.
