# BactSpadProk — Automated Batch Prokaryotic Genome Assembly & Annotation Toolkit

[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](LICENSE)
[![Python 3.8+](https://img.shields.io/badge/Python-3.8%2B-blue.svg)](https://www.python.org/)
[![Dependencies](https://img.shields.io/badge/Python%20Deps-Zero%20(stdlib)-brightgreen.svg)](pyproject.toml)
[![Tools](https://img.shields.io/badge/Pipeline-SPAdes%20%2B%20Prokka-indigo.svg)](#workflow)

**BactSpadProk** is a lightweight, zero-dependency Python CLI and object-oriented toolkit that automates high-throughput bacterial genome *de novo* assembly (**SPAdes**) and functional annotation (**Prokka**) across batches of paired-end NGS samples, automatically organizing assembled contigs and GFF/GBK annotations into clean, analysis-ready directories.

> **Free to Use:** BactSpadProk is completely free and open-source under the [MIT License](LICENSE). You are welcome to use, modify, integrate, and distribute it freely for academic, clinical, or commercial bioinformatics workflows.

---

## Workflow

```text
Fastq_Dirs/<sample>/ (*_R1.fastq.gz, *_R2.fastq.gz)
        │
        ▼   Spades_Assembler_Class  (spades.py --careful)
Fasta_Dirs/<prefix>/contigs.fasta
        │
        ▼   Make_Class.make_spade_files()
Fasta_Files/<prefix>.fasta
        │
        ▼   Prokka_Annotator_Class  (prokka --prefix --strain)
Prokka_Annotated_Dirs/<prefix>/<prefix>.gff
        │
        ▼   Make_Class.make_prokka_files()
Prokka_Annotated_Files/<prefix>.gff  (plus optional .gbk, .faa, .tsv)
```

## Key Features

- **End-to-End or Modular Execution:** Run assembly only (`bactspadprok assemble`), annotation only (`bactspadprok annotate`), or the complete pipeline in one command (`bactspadprok run`).
- **Interactive & Scriptable:** Pass CLI flags for HPC/cluster automation, or run with no arguments for guided interactive prompts.
- **Smart Paired-End Discovery:** Automatically matches `R1`/`R2` and `_1`/`_2` paired reads across `.fastq`, `.fq`, `.fastq.gz`, and `.fq.gz`.
- **Safe Resume & Dry-Run Preview:** Preview exact commands with `--dry-run` before launching heavy jobs, and resume interrupted batches cleanly with `--skip-existing`.
- **Zero Python Dependencies:** Built purely on the Python standard library using a clean class-per-stage OOP architecture (`Spades_Assembler_Class`, `Prokka_Annotator_Class`, `Make_Class`).

---

## Installation

A **Conda** environment is recommended for managing `spades` and `prokka`:

```bash
# 1. Create and activate the bioinformatics environment
conda env create -f environment.yml
conda activate bactspadprok

# 2. Install BactSpadProk as a global CLI tool inside your environment
pip install -e .

# 3. Verify SPAdes, Prokka, and Python are ready
bactspadprok check
```

*(Alternatively, you can run `python spades_pipeline.py` or `python prokka_pipeline.py` directly without installing.)*

---

## Expected Workspace Directory Layout

Place each paired-end sample inside its own subfolder under `Fastq_Dirs/`:

```text
my_genome_project/
└── Fastq_Dirs/
    ├── Isolate01_S1_L001/
    │   ├── Isolate01_R1.fastq.gz
    │   └── Isolate01_R2.fastq.gz
    └── Isolate02_S2_L001/
        ├── Isolate02_R1.fastq.gz
        └── Isolate02_R2.fastq.gz
```

BactSpadProk automatically creates `Fasta_Dirs/`, `Fasta_Files/`, `Prokka_Annotated_Dirs/`, and `Prokka_Annotated_Files/` as each stage completes.

---

## Usage

### 1. Run the Complete Pipeline (FASTQ → Contigs → Annotations)

```bash
bactspadprok run \
  --base-path /path/to/my_genome_project \
  --spades-splitter "_" \
  --threads 8 \
  --memory 32 \
  --skip-existing
```

### 2. Preview Commands First (Dry Run)

```bash
bactspadprok run --base-path /path/to/my_genome_project --spades-splitter "_" --dry-run
```

### 3. Run Individual Stages

**Batch SPAdes Assembly only:**
```bash
bactspadprok assemble \
  --base-path /path/to/my_genome_project \
  --splitter "_" \
  --threads 8 \
  --skip-existing
```

**Batch Prokka Annotation only (collecting `.gff`, `.gbk`, and `.faa`):**
```bash
bactspadprok annotate \
  --base-path /path/to/my_genome_project \
  --splitter ".fasta" \
  --cpus 8 \
  --extensions ".gff,.gbk,.faa" \
  --skip-existing
```

### 4. Interactive Mode (Direct Scripts)

Running either standalone script without flags prompts for the workspace path and prefix splitter interactively:

```bash
python spades_pipeline.py
python prokka_pipeline.py
```

---

## Python OOP API

You can also import and compose the pipeline classes directly inside your own Python scripts:

```python
from bactspadprok import Spades_Assembler_Class, Prokka_Annotator_Class, Make_Class

base_dir = "/path/to/my_genome_project"

# 1. Assemble paired-end reads
assembler = Spades_Assembler_Class(base_path=base_dir, splitter_string="_", threads=8)
assembler.assemble()

# 2. Collect contigs.fasta -> Fasta_Files/
maker = Make_Class(assembler.base_genome_data_directory_path_global)
maker.make_spade_files()

# 3. Annotate genomes with Prokka
annotator = Prokka_Annotator_Class(base_path=base_dir, splitter_string=".fasta", cpus=8)
annotator.prokka_annotate()

# 4. Collect annotated .gff files -> Prokka_Annotated_Files/
maker.make_prokka_files(extensions=(".gff", ".gbk"))
```

---

## Project Structure

```text
BactSpadProk/
├── bactspadprok/
│   ├── __init__.py                 # Package exports and version
│   ├── spades_assembler.py         # Spades_Assembler_Class
│   ├── prokka_annotator_class.py   # Prokka_Annotator_Class
│   ├── make_class.py               # Make_Class (FASTA & Prokka output organizer)
│   └── cli.py                      # Unified CLI (`bactspadprok`)
├── spades_pipeline.py              # Standalone SPAdes runner
├── prokka_pipeline.py              # Standalone Prokka runner
├── pyproject.toml                  # PEP 621 package & console entry points
├── environment.yml                 # Conda environment (SPAdes + Prokka)
├── LICENSE                         # MIT License (free to use)
└── README.md
```

---

## License & Citation

Released under the **MIT License** — free to use, modify, and redistribute. See [LICENSE](LICENSE) for full details.

If you use **BactSpadProk** in published research, please also cite the underlying core tools:
- **SPAdes:** Prjibelski et al., *Current Protocols in Bioinformatics* (2020)
- **Prokka:** Seemann, *Bioinformatics* (2014)
