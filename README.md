# Small Thermo DIA workflow test sets

Use **[Eclipse](eclipse/)** for a first test. It is the smallest conventional LC-DIA set at 156.85 MB. Point your workflow at the five original Thermo files in `eclipse/raw/` and choose a FASTA. Use [test.fasta](eclipse/test.fasta) for a fast precursor-identification test or [protein-groups.fasta](eclipse/protein-groups.fasta) if your workflow requires a populated protein-group matrix.

## Clone and initialize

With Git and Python 3.6 or newer, run the following on Linux, macOS or Windows. On Windows, use `py -3` if that is how you launch Python.

```sh
git clone https://github.com/mriffle/example-dia-datasets.git
cd example-dia-datasets
python3 tools/download.py
```

The download is **1.423 GB** for all four instruments. For just the smallest set, run `python3 tools/download.py eclipse` in place of the last command. You can also pass several dataset directory names in one invocation.

The script reads each selected [run manifest](eclipse/runs.tsv), creates `<dataset>/raw/`, and verifies the exact byte count and SHA-256 before moving each file into place. Rerun the same command after an interruption. It skips verified files and downloads missing or damaged ones. The FASTAs, manifests and reference results come with the clone. Initialization needs only Python's standard library and network access to the archives.

## Verify and search

From the repository root, check the five Eclipse RAWs and bundled DIA-NN reports with the Python checker. Install DuckDB in your Python environment for this step.

```bash
python3 -m pip install duckdb
python3 tools/check.py eclipse
```

After installing the [Linux search runtime](#runtime-and-nextflow-inputs), run DIA-NN 2.7.0 on the same five files using a fresh output path. The runner creates the `search` subdirectory.

```bash
work_dir=$(mktemp -d)
tools/search.sh eclipse "$work_dir/search"
python3 tools/check.py eclipse "$work_dir/search"
```

The checker exits with status 0 on success and prints `passed for all five runs` for each of the two reports. Substitute `exploris-480`, `fusion-lumos` or `astral` for `eclipse` in either example.

## Choose a dataset

The 20 RAW files occupy **1.423 GB** in total. Each row links to a manifest with the five original filenames and download URLs. All five injections in each set produced quantified precursors in both DIA-NN passes, and each search exported an empirical Skyline spectral library.

| Instrument and local inputs | Five RAWs | FASTA, positives + negatives | Quantified precursors per run after MBR | Five-file wall time |
|---|---:|---:|---:|---:|
| [Eclipse](eclipse/runs.tsv) | 156.85 MB | 11 + 2 | 52–128 | 14 s |
| [Exploris 480](exploris-480/runs.tsv) | 172.14 MB | 3 + 2 | 15–23 | 11 s |
| [Fusion Lumos](fusion-lumos/runs.tsv) | 412.60 MB | 4 + 2 | 34–46 | 28 s |
| [Astral](astral/runs.tsv) | 681.68 MB | 8 + 2 | 32–61 | 24 s |

Times include FASTA digestion, spectral prediction, native RAW reading, first-pass search, empirical library generation, match-between-runs (MBR) and export. The timed repeat used four threads on an Intel Xeon Gold 6226R, fresh DIA-NN outputs and previously read local files. The full Nextflow/Skyline runtime was not measured. MB and GB use decimal units.

Eclipse contains five mouse aortic single-cell injections. The Exploris set is the fastest and uses trap-assisted direct infusion of HeLa digest. For tests involving conventional chromatographic peak shape on the Exploris, see the [alternative five-run LC manifest](research/exploris-lc-alternative.tsv) and its [FASTA](research/exploris-lc-alternative.fasta). The Lumos set contains low-input human cell digest. The Astral set contains four 0.5-pg HeLa injections and one 1-pg injection.

## Runtime and Nextflow inputs

To run a fresh search, install the Linux distribution of DIA-NN 2.7.0 separately with its companion files. The [Bash runner](tools/search.sh) looks for `diann/diann-2.7.0/diann-linux` inside the clone, or you can set `DIANN_BIN` to the absolute path of your installed executable. [DIA-NN releases](https://github.com/vdemichev/DiaNN/releases)

Native Thermo RAW reading on Linux needs the .NET 8 runtime and ICU. The runner discovers the per-user runtime under `${XDG_DATA_HOME:-$HOME/.local/share}/thermo-dia-fixtures/`. On another machine, use a system installation or configure `DOTNET_ROOT` and make ICU available to the runtime.

For the linked Nextflow pipeline, these are the corresponding input arguments. Use an execution profile and DIA-NN container with native Thermo RAW support. The repository revision inspected was `17cdf50d8d20416896d1ce7e34808f40fa7b9857`. [Workflow source](https://github.com/mriffle/nf-skyline-dia-ms/tree/17cdf50d8d20416896d1ce7e34808f40fa7b9857)

```bash
--search_engine diann --use_vendor_raw \
--quant_spectra_dir "$PWD/eclipse/raw" --quant_spectra_glob '*.raw' \
--fasta "$PWD/eclipse/test.fasta"
```

## What to assert in automation

Each `proteins.tsv` designates two positive anchors. Both had at least two distinct quantified peptide sequences in every RAW, in both the first pass and the MBR pass, in two fresh searches. Both synthetic expected-absent controls had zero accepted identifications. The checker tests the anchor identities, both negative controls, all five run identities, RAW integrity and the Skyline library. Exact precursor counts in the table are reference observations.

The small-panel acceptance gate uses run and global precursor q-values ≤ 0.01 plus positive precursor quantity. The primary FASTAs produced zero protein groups at global protein-group q ≤ 0.01. For tests that consume protein-group quantities, use the accompanying **`protein-groups.fasta`**. Each contains 140 observed proteins and the same two controls. All four larger panels returned a populated DIA-NN protein matrix with measurements in all five runs and zero accepted negative controls.

| Instrument | Protein groups with measured quantity per run in the exported matrix | Five-file wall time with the larger FASTA |
|---|---:|---:|
| Eclipse | 25–122 | 57 s |
| Exploris 480 | 137–140 | 121 s |
| Fusion Lumos | 139 | 123 s |
| Astral | 130–136 | 101 s |

The larger-panel jobs used four threads each and overlapped on the same host. The per-run counts under `validation/protein-groups/run-results.tsv` also report the stricter joint run/global 1% protein-group gate. The Eclipse run with the fewest identifications has 25 populated matrix entries and zero groups under that stricter gate.

```bash
work_dir=$(mktemp -d)
tools/search.sh eclipse "$work_dir/search" eclipse/protein-groups.fasta
python3 tools/check.py --protein-groups eclipse "$work_dir/search"
```

## Provenance and evidence

- `runs.tsv` records the original filename, exact bytes, source URL, sample description, instrument model from the RAW, scan counts, duration, SHA-256 and the submitter's SHA-1 where available. The downloader uses up to three transfers at a time. It tries PRIDE’s Globus HTTPS mirror or MassIVE’s HTTPS service first, then falls back to the manifest URL with HTTPS for PRIDE or explicit FTPS for MassIVE.
- `test.fasta` contains full-length positive protein sequences and two synthetic controls. `proteins.tsv` lists sequence sources, broader search evidence and the positive controls used in automation.
- `validation/` holds the two DIA-NN Parquet reports, empirical library and Skyline export, logs, per-run counts, protein/peptide summaries, timing, FASTA hash and trials with smaller panels.
- [Search coverage, accession links and selection decisions](research/README.md) explain how PRIDE and MassIVE candidates were ranked and why several smaller deposits did not qualify.
