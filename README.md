# metaSMASH

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://anaconda.org/bioconda/metasmash)
[![Bioconda version](https://anaconda.org/bioconda/metasmash/badges/version.svg)](https://anaconda.org/bioconda/metasmash)
[![Bioconda downloads](https://anaconda.org/bioconda/metasmash/badges/downloads.svg)](https://anaconda.org/bioconda/metasmash)
[![Bioconda platforms](https://anaconda.org/bioconda/metasmash/badges/platforms.svg)](https://anaconda.org/bioconda/metasmash)
[![License: AGPLv3+](https://img.shields.io/badge/license-AGPLv3+-blue.svg)](LICENSE.txt)

A scalable fork of [antiSMASH](https://github.com/antismash/antismash) for metagenome-scale biosynthetic gene cluster (BGC) mining.

## What's different

metaSMASH adds a streaming pipeline on top of antiSMASH that scales to millions of input records with bounded memory usage:

- **Streaming pipeline** (`--streaming auto|on|off`) — two-phase processing (detection, then analysis) that processes records one at a time instead of loading all into memory. Auto-enabled for inputs with >10 records.
- **Incremental output** — JSON and GenBank files are written per-record as they complete, so results are available even if a run is interrupted.
- **Lazy parallel execution** — worker results are yielded one at a time instead of collected, enabling constant-memory parallelism.
- **Cache preloading with fork CoW** — PFAM and analysis databases are loaded before forking so worker processes share read-only memory via copy-on-write.
- **Metagenome dashboard** — summary view across all records in the HTML output.
- **Genome bins** — `--html-bins` adds a Genome Bins page listing each MAG's BGCs, with optional quality and taxonomy (see [Genome bins file](#genome-bins-file)).
- **Record filtering** — `--output-skip-records-without-regions` (on by default) omits records without detected BGC regions from the output.

The classic (non-streaming) antiSMASH pipeline is fully preserved and can be used with `--streaming off`.

## Installation

Requires Python >= 3.11.

### From bioconda (recommended)

```bash
conda create -n metasmash -c bioconda -c conda-forge metasmash
conda activate metasmash

# Download databases
download-antismash-databases
```

### From source

```bash
# Create a conda environment with required external tools
conda create -n metasmash -c bioconda -c conda-forge \
    "python>=3.11" blast diamond hmmer hmmer2 prodigal

conda activate metasmash

# Clone and install metaSMASH
git clone https://github.com/canerbagci/metasmash.git
cd metasmash
pip install .

# Download databases (same as upstream antiSMASH)
download-antismash-databases
```

## Usage

```bash
# Basic usage (streaming auto-enabled for large inputs)
metasmash input.fasta

# Force streaming mode
metasmash --streaming on input.fasta

# Disable streaming (classic antiSMASH behaviour)
metasmash --streaming off input.fasta
```

### New options

| Option | Default | Description |
|--------|---------|-------------|
| `--streaming {auto,on,off}` | `auto` | `auto` enables streaming for >10 records, `on` forces it, `off` uses classic pipeline |
| `--streaming-phase1-batch-size N` | `0` (auto → 8192) | Override records-per-batch in streaming Phase 1 (detection). `0` uses the default 8192 records per parallel dispatch. |
| `--streaming-phase2-window-size N` | `0` (auto → 1024) | Override the Phase 2 analysis window size. `0` uses the default 1024 records-with-regions before analysis fires. |
| `--workers W` | `min(cpus, max(2, cpus // 4))` (≈ `cpus/4`, min 2) | Number of parallel worker processes for Phase 2. Each worker gets `cpus/workers` threads. Phase 1 always uses `cpus` workers regardless. Lower values reduce peak memory. |
| `--output-skip-records-without-regions` / `--no-output-skip-records-without-regions` | on | Omit records without detected BGC regions from JSON/GBK output |
| `--html-taxonomy PATH` | *(none)* | Two-column TSV mapping contig IDs to taxonomy lineages; rendered in the dashboard overview table. |
| `--html-bins PATH` | *(none)* | TSV assigning contigs to genome bins, optionally with per-bin quality and taxonomy; adds the Genome Bins page. See [Genome bins file](#genome-bins-file). |

All standard antiSMASH options (e.g. `--cpus`, `--genefinding-tool`, `--cb-knownclusters`, `--restrict-modules-to`) work as usual. Run `metasmash --help` for the full list, or see the [upstream documentation](https://docs.antismash.secondarymetabolites.org/).

### Genome bins file

`--html-bins` takes a tab-separated file with one line per contig. The simplest form is two columns, contig and bin, with no header (e.g. DAS_Tool's `contig2bin` output):

```
k141_1	bin.001
k141_7	bin.001
k141_9	bin.002
```

To add per-bin information, start the file with a header line beginning with `#`. Columns are then matched by name (case-insensitive, any order); `contig` and `bin` are required:

```
#contig	bin	completeness	contamination	taxonomy	genome_size
k141_1	bin.001	96.2	1.1	d__Bacteria;p__Actinomycetota;g__Streptomyces;s__	8412345
k141_7	bin.001	96.2	1.1	d__Bacteria;p__Actinomycetota;g__Streptomyces;s__	8412345
k141_9	bin.002	54.0	8.3	d__Bacteria;p__Pseudomonadota	3120554
```

- **`completeness`, `contamination`** — percentages, e.g. from CheckM2's `quality_report.tsv`. Together they give each bin a quality tier:

  | Tier | Rule |
  |------|------|
  | High-quality | completeness ≥ 90 and contamination < 5 |
  | Medium | completeness ≥ 50 and contamination < 10 |
  | Low | anything else |

  Bins missing either value get no tier. Tiers use these two values only, not the rRNA/tRNA criteria of MIMAG.
- **`taxonomy`** — a `;`-separated lineage, highest rank first, e.g. from GTDB-Tk's `classification` column. GTDB rank prefixes (`p__`, `g__`, …) and empty ranks are dropped for display; the lowest remaining rank is shown, with the full lineage on hover.
- **Any other column** is shown as-is on the Genome Bins page under its header name.

Per-bin values repeat on every contig of the bin; the first non-empty value is used, and conflicting values are reported in the log. Empty cells mean unknown. Lines starting with `#` after the first line are comments. Contig IDs are matched against the input's record IDs, as given in the input file.

With a header, the Genome Bins page gets quality, completeness, contamination and taxonomy columns, per-tier counts and tier/taxon filters; the dashboard gets a *Bin quality* filter; and each region page shows a line with its bin, tier and taxon, linking to the bin.

### Parallelism and memory tuning

`--cpus` and `--workers` together control the trade-off between throughput and memory usage:

- **`--cpus N`** (default: all cores) — total CPU budget for the run.
- **`--workers W`** (default: `~cpus/4`, capped at 2 minimum) — number of parallel worker processes for **Phase 2 (analysis)**. Each worker gets `cpus / workers` threads for internal tools (hmmsearch, diamond, blastp, etc.). **`--workers` does not affect Phase 1 (detection)** — Phase 1 always uses `cpus` workers x 1 thread each.

In streaming mode, the two phases use workers differently:

| Phase | Workers | Threads per worker | Purpose |
|-------|---------|-------------------|---------|
| Phase 1 (detection) | `cpus` | 1 | Many lightweight workers scanning records in parallel |
| Phase 2 (analysis) | `workers` | `cpus / workers` | Fewer workers with more threads for heavier analysis modules |

**Tuning guidance:**

- **Fewer workers = less memory.** Each worker loads one record into memory, so fewer workers means fewer records resident simultaneously. Each worker compensates with more threads for I/O-heavy tools.
- **More workers = higher throughput, higher peak memory.** More records processed in parallel, but each holds its own copy of per-record data structures.
- **Example:** `metasmash --cpus 32 --workers 8 input.fasta` runs 8 parallel records, each using 4 threads internally — a good balance for large metagenomes on a 32-core machine.
- **Default (`workers ≈ cpus / 4`, min 2):** balances throughput and memory by giving each Phase 2 worker ~4 threads for hmmsearch/diamond/blastp.

## Citing metaSMASH

If you use metaSMASH, please cite:

> Bagci C, Blin K, Ziemert N. metaSMASH: Scalable Biosynthetic Gene Cluster Detection for Large Metagenomic Assemblies. *bioRxiv* (2026). <https://doi.org/10.64898/2026.07.22.739405>

metaSMASH is built on antiSMASH, so please also cite:

> Blin K, Shaw S, Vader L, et al. antiSMASH 8.0: extended gene cluster detection capabilities and analyses of chemistry, enzymology, and regulation. *Nucleic Acids Research* 53(W1):W32–W38 (2025). <https://doi.org/10.1093/nar/gkaf334>

## Upstream antiSMASH

For general antiSMASH usage, module documentation, and the web server, see the upstream project:

- **Repository**: <https://github.com/antismash/antismash>
- **Documentation**: <https://docs.antismash.secondarymetabolites.org/>

## License

metaSMASH is available under the GNU Affero General Public License v3.0 or later, same as upstream antiSMASH. See [`LICENSE.txt`](LICENSE.txt) for details.
