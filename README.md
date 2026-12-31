<p align="center">
  <img src="https://raw.githubusercontent.com/bbeckley-hub/enteroscope/main/enteroscope.png" alt="EnteroScope Banner" width="100%">
</p>

<div align="center">

# 🧬 EnteroScope

### **A tailored computational workflow enabling rapid, user-friendly genotyping and epidemiological surveillance of the *Enterobacter cloacae* complex**

#### **Complete CREC (Carbapenem-Resistant *Enterobacter cloacae*) genomic analysis in minutes — not hours**

[![Contributor Covenant](https://img.shields.io/badge/Contributor%20Covenant-2.1-4baaaa.svg)](CODE_OF_CONDUCT.md)
![Bioconda version](https://anaconda.org/bioconda/enteroscope/badges/version.svg)
![Bioconda latest release](https://anaconda.org/bioconda/enteroscope/badges/latest_release_relative_date.svg)
![Bioconda platforms](https://anaconda.org/bioconda/enteroscope/badges/platforms.svg)
![Bioconda license](https://anaconda.org/bioconda/enteroscope/badges/license.svg)
![Conda downloads](https://img.shields.io/conda/dn/bioconda/enteroscope?label=Conda%20Downloads)

[![Docker Pulls](https://img.shields.io/docker/pulls/bbeckleyhub/enteroscope)](https://hub.docker.com/r/bbeckleyhub/enteroscope)
[![Docker Image Size](https://img.shields.io/docker/image-size/bbeckleyhub/enteroscope/latest)](https://hub.docker.com/r/bbeckleyhub/enteroscope)
[![Docker Version](https://img.shields.io/docker/v/bbeckleyhub/enteroscope?sort=semver)](https://hub.docker.com/r/bbeckleyhub/enteroscope)

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Conda](https://img.shields.io/badge/conda-✓-green.svg)](https://docs.conda.io/en/latest/)
[![Bioconda](https://img.shields.io/badge/bioconda-✓-brightgreen.svg)](https://bioconda.github.io/)
[![MIT License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![GitHub Stars](https://img.shields.io/github/stars/bbeckley-hub/enteroscope)](https://github.com/bbeckley-hub/enteroscope/stargazers)
[![GitHub Issues](https://img.shields.io/github/issues/bbeckley-hub/enteroscope)](https://github.com/bbeckley-hub/enteroscope/issues)
[![Last Commit](https://img.shields.io/github/last-commit/bbeckley-hub/enteroscope)](https://github.com/bbeckley-hub/enteroscope/commits)
[![Contributions Welcome](https://img.shields.io/badge/contributions-welcome-brightgreen.svg)](#)

[![HPC Ready](https://img.shields.io/badge/HPC-SLURM%20%7C%20PBS-7c3aed.svg)](#-docker-and-singularity)
[![Docker Ready](https://img.shields.io/badge/Docker-ready-2496ED?logo=docker&logoColor=white)](#-docker-and-singularity)
[![Singularity Ready](https://img.shields.io/badge/Singularity-ready-0f766e.svg)](#-docker-and-singularity)
[![AI Ready](https://img.shields.io/badge/AI-Ready%20Reports-00C853.svg)](#-ai-integration-guide)

[![Web](https://img.shields.io/badge/🌐-Try%20EnteroScope%20Web-4285F4?logo=googlechrome&logoColor=white)](https://eskape.bio)
[![ENTROPY](https://img.shields.io/badge/🧬-Explore%20ENTROPY-0f766e)](https://argus-db.org/entropy)
[![ARGUS](https://img.shields.io/badge/ARGUS-ESKAPE%20family-7c3aed)](https://argus-db.org/)
[![CREC](https://img.shields.io/badge/Classifies-CREC%20%7C%20ECC-00BCD4.svg)](#-validation-and-accuracy)
[![hsp60](https://img.shields.io/badge/Typing-MLST%20%7C%20hsp60-4338ca.svg)](#-key-features)
[![Tabs](https://img.shields.io/badge/Reports-17%20interactive%20tabs-dc2626.svg)](#-sample-integrated-reports)

[![Powered by 🧠](https://img.shields.io/badge/powered%20by-science%20🔬-purple)](#)
[![Coffee](https://img.shields.io/badge/built%20with-%E2%98%95%20coffee-orange)](#)
[![Made with ❤️](https://img.shields.io/badge/made%20with-%E2%9D%A4%EF%B8%8F-red)](#)
[![Open Source Love](https://badges.frapsoft.com/os/v1/open-source.svg?v=103)](https://github.com/ellerbrock/open-source-badges/)
[![Made for Research](https://img.shields.io/badge/made%20for-Research-0066cc.svg)](#)

**Three ways to use EnteroScope:**  
🖥️ **Command-line tool** for high-throughput, local analysis  
🌐 **EnteroScope Web** for non-bioinformaticians – [https://eskape.bio](https://eskape.bio)  
🧬 **ENTROPY** for browser-based genome retrieval – [https://argus-db.org/entropy](https://argus-db.org/entropy)

</div>

---

## 📖 Table of Contents

- [What's New in v1.2.0](#-whats-new-in-v120)
- [ENTROPY and the ARGUS Ecosystem](#-entropy-and-the-argus-ecosystem)
- [Overview](#-overview)
- [Key Features](#-key-features)
- [Sample Integrated Reports](#-sample-integrated-reports)
- [Feature Deep-Dives](#-feature-deep-dives)
- [Integrated External Tools and Dependencies](#-integrated-external-tools-and-dependencies)
- [Performance Benchmarks](#-performance-benchmarks)
- [Validation and Accuracy](#-validation-and-accuracy)
- [Quick Start (CLI)](#-quick-start-cli)
- [Installation (CLI)](#-installation-cli)
- [Docker and Singularity](#-docker-and-singularity)
- [EnteroScope Web Platform](#-enteroscope-web-platform)
- [AI Integration Guide](#-ai-integration-guide)
- [Future Development](#-future-development)
- [FAQ](#-faq)
- [Troubleshooting](#-troubleshooting)
- [Citation](#-citation)
- [Acknowledgements](#-acknowledgements)
- [Authors and Contact](#-authors-and-contact)
- [License](#-license)
- [Third-Party Tool Citations](#-third-party-tool-citations)
- [AI Disclosure](#-ai-disclosure)

---

## 🎉 What's New in v1.2.0 — ENTROPY Integration, hsp60 Typing, and a Full Pipeline Rewrite

**ENTROPY is live.** We are proud to introduce [ENTROPY](https://argus-db.org/entropy), the *Enterobacter* member of the [ARGUS](https://argus-db.org/) family — a free, interactive, browser-based resource that solves the biggest bottleneck in *Enterobacter* genomics: **retrieving the exact subset of genomes you need.**

### The Problem

You want all *Enterobacter cloacae* complex bloodstream isolates from Ghana carrying an ST93 call, a *bla*VIM carbapenemase, and a collection year between 2018 and 2024. In existing repositories, that means downloading typing tables from one source, BioSample metadata from another, writing a filter script, reconciling column names, and joining by accession — before you have downloaded a single genome. The data is free; the workflow is not.

### The Solution

ENTROPY puts the public *Enterobacter* genome collection in your browser. With **species-level ST typing, AmpC variant tracking, and carbapenemase tracking** integrated alongside country, isolation source, host, and collection year, you can ask the question directly and watch the matching count update live.

**Click. Filter. Export.** The result is a plain-text accession list, ready for:

```bash
datasets download genome accession --inputfile list.txt
```

No installation. No login. No API key. ENTROPY runs entirely over HTTPS as a static site — no server to crash, no API rate limit, no funding to expire.

### What ENTROPY Covers

| | |
|---|---|
| **Organism** | *Enterobacter* spp. — including the *Enterobacter cloacae* complex (ECC) |
| **Typing layer** | Species-level sequence typing (MLST), AmpC variant tracking, carbapenemase tracking |
| **Metadata layer** | Country, isolation source, host, collection year — joined from NCBI BioSample |
| **Interface** | Browser-based, serverless, no login, no API key |
| **Deliverable** | A plain-text accession list — one NCBI ID per line |
| **Data release** | Versioned through `argus-data` (`entropy-data-*`) |
| **Portal** | [https://argus-db.org/entropy](https://argus-db.org/entropy) |

Live genome counts, release version, and country/source coverage are displayed on the portal and in each data release note.

### ENTROPY + EnteroScope — The Discovery-to-Characterization Loop

> **The division of labour.** ENTROPY answers *"which genomes match these criteria?"* and hands you an accession list. EnteroScope answers *"what exactly is in these genomes?"* and hands you a characterized cohort with hsp60 clusters, AMR genes, virulence factors, plasmids, and mobile genetic elements.

The two sides speak the same typing vocabulary: the same PubMLST *ecloacae* MLST scheme, the same carbapenemase and AmpC gene names. An ST93 call in EnteroScope is the same ST93 you filter on in ENTROPY.

**[🚀 Explore ENTROPY Now →](https://argus-db.org/entropy)**

### v1.2.0 Improvements

- **New hsp60 typing module** — species-level ECC cluster assignment with two independent frameworks: Sutton et al. (2018) and Wu et al. (2020). Reports the cluster, both species assignments, `% identity`, reference assembly, and contigs tested. The reference database is baked into the module.
- **New sample-centric reporter** — 15-tab interactive report built around lazy-loaded isolate boxes. Per-sample drill-down, database filter, expand-all batching, CSV/JSON export. Built for 1,000+ sample cohorts.
- **Gene-centric reporter** — 17 interactive tabs. Every AMR, virulence, BACMET, plasmid, and mutation gene is shown with **all genomes that carry it**, with filter buttons, grouping by MLST/hsp60 cluster/species, and a Compare & Cluster tab.
- **Unified orchestrator** — QC + MLST + hsp60 run in parallel; AMR → ABRicate → MGE run sequentially. All module work happens in per-module temporary directories, with Ctrl+C cleanup, full per-module logging, and `--keep-temp` for debugging.
- **Docker image with every database baked in** — AMRFinderPlus, MLST *ecloacae* scheme + BLAST DB, mobileOG-db Beatrix 1.6, hsp60 reference DB, ABRicate databases, and the QC species reference genomes. **No downloads at build time or run time.** Runs offline, as a non-root user.
- **Strict report levels** — `--report-level final`, `summary` (default), or `full`. At `summary`, only canonical summary files are kept: no per-sample HTMLs, no AMRFinderPlus distribution artifacts. A full run produces ~40–50 files instead of hundreds; at 1,000 genomes the difference is thousands of files.
- **Database management commands** — `--pull-mlst-db`, `--update-mlst-db`, `--pull-mge-db`, `--update-amr-db`, `--force-update-amr-db`. Databases resolve through writable module directories or `~/.local/share/enteroscope/…`, with `ENTEROSCOPE_*` environment overrides.
- **Fixes** — MLST and hsp60 invocation with literal globs and directories; comprehensive reporter called with `--dir .`; MGE DB pull checks for an existing database before attempting a download; version aligned to 1.2.0.

---

## 🧬 ENTROPY and the ARGUS Ecosystem

**ARGUS** — *Antimicrobial Resistance Genomic Unified Surveillance* — is a family of independent, species-specific genomic surveillance resources: **one pathogen, one platform, one architecture.** ENTROPY is the *Enterobacter* member.

### The Four-Step ARGUS Workflow

Every ARGUS platform is built around the same workflow. The downstream deliverable — a clean accession list — sits at the centre of the interface.

| Step | What you do |
|---|---|
| **1 · Filter** | Stack filters across genotype, geography, and metadata: species, ST, AmpC variant, carbapenemase, country, source, host, year — all in one place. |
| **2 · Verify** | See live counts and distributions before you download anything. Confirm the query returns what you need. |
| **3 · Export** | One click downloads a plain-text accession list — one NCBI ID per line. No scripting, no API keys, no CSV wrangling. |
| **4 · Download** | Feed the list to NCBI Datasets and retrieve the underlying assemblies. |

### Worked Example 1 — EnteroScope → ENTROPY (global context)

You run EnteroScope on a clinical isolate. It comes back as:

- **MLST:** ST93
- **hsp60:** Cluster_VIII (100% identity; Sutton: *E. hormaechei* subsp. *steigerwaltii* Clade B)
- **AMRFinderPlus:** *bla*VIM-1 (carbapenemase), *bla*ACT-17 (AmpC), *qnrB6*
- **ABRicate:** 627 hits, carbapenemase-positive
- **MGE:** 669 mobileOG hits, 62 key MGE markers
- **Virulence:** 82 VFDB genes

Now open ENTROPY, filter **species = *Enterobacter cloacae***, **ST = 93**, **carbapenemase = positive**, **country = Ghana**, and see the global distribution and accessions for ST93 carbapenemase-positive isolates. The ST number and gene names match EnteroScope's vocabulary exactly.

### Worked Example 2 — ENTROPY → EnteroScope (cohort characterization)

1. In ENTROPY, filter **species = ECC**, **ST = 712**, **country = Ghana**, **year = 2018–2024**.
2. Export the accession list.
3. Retrieve the assemblies:

```bash
datasets download genome accession --inputfile list.txt
unzip ncbi_dataset.zip
```

4. Characterize the cohort with EnteroScope:

```bash
enteroscope -i "*.fna" -o Results --threads 16
```

You now have hsp60 clusters, species confirmations, AMR profiles, virulence profiles, plasmid replicons, MGE profiles, and two interactive reports for the cohort you just retrieved.

### The ARGUS Family

| Resource | Pathogen | Focus | Portal |
|---|---|---|---|
| **SAURUS** | *Staphylococcus aureus* | Typing, gene retrieval, metadata | [saurus-db.org](https://saurus-db.org/) |
| **ECLIPSE** | *Escherichia coli* | MLST, phylogroups, serotypes, CHTyper | [argus-db.org](https://argus-db.org/eclipse) |
| **ABYSS** | *Acinetobacter baumannii* | Pasteur MLST, IC1–IC12, KL/OCL capsules, OXA-51, carbapenemases | [argus-db.org](https://argus-db.org/abyss)  |
| **KLEOS** | *Klebsiella pneumoniae* | Pasteur ST, *wzi* capsules, carbapenemases, hypervirulence | [argus-db.org](https://argus-db.org/kleos) |
| **PSEUDA** | *Pseudomonas aeruginosa* | MLST, O-antigen, intrinsic resistance, T3SS effectors | [argus-db.org](https://argus-db.org/pseuda) |
| **EMPIRE** | *Enterococcus faecium* | MLST, *vanA*/*vanB*, surface-protein epidemiology | [argus-db.org](https://argus-db.org/empire) |
| **ENTROPY** | *Enterobacter* spp. | Species-level ST typing, AmpC variants, carbapenemases | [argus-db.org/entropy](https://argus-db.org/entropy) |

*Seven ESKAPE pathogens. One architecture.* Every platform is accession-first, serverless, and metadata-integrated.

### Scripted Access — ARGUS-CLI

The ARGUS family's command-line layer is `argus-db-cli`. It does not bundle data of its own; it dispatches to the species CLIs, which share one flag grammar.

```bash
pip install argus-db-cli

argus list                 # what is installed
argus install --all        # install the available species CLIs
argus init --all           # refresh their data bundles
```

Once a species CLI is installed, the query pattern is identical across pathogens. For example, with the S. aureus resource:

```bash
argus saurus --st 5 --count
```

The same grammar applies to the other species CLIs as they are released. ENTROPY's data bundle is published through `argus-data` under the `entropy-data-*` namespace, alongside the rest of the family.

---

## 🎯 Overview

**EnteroScope** is an automated, locally-executable computational pipeline designed specifically for *Enterobacter cloacae* complex genomic surveillance. It integrates **six analysis layers** — QC and species confirmation, MLST, hsp60 cluster typing, AMR profiling, ABRicate multi-database screening, and mobile genetic element profiling — into a single cohesive workflow, then turns the results into interactive HTML reports.

### The Problem

- **The species complex problem.** *Enterobacter cloacae* complex is not one species. *E. cloacae*, *E. hormaechei*, *E. kobei*, *E. ludwigii*, *E. roggenkampii*, *E. bugandensis*, and *E. asburiae* are routinely misidentified by conventional biochemistry. MLST alone does not resolve the species question.
- **The resistance problem.** ECC carries inducible AmpC β-lactamases (*bla*ACT, *bla*DHA, *bla*CMH and relatives) and can acquire carbapenemases (*bla*KPC, *bla*NDM, *bla*VIM, *bla*IMP, *bla*OXA-48-like). Carbapenem-resistant *Enterobacter cloacae* (CREC) is now a critical-priority pathogen in many settings.
- **Fragmented bioinformatics.** Traditional analysis requires separate tools for species confirmation, MLST, AMR, virulence, plasmids, and mobile elements — each with its own dependencies and output format.
- **Time and resource barriers.** Web services need constant internet and raise data-privacy concerns. Generalist pipelines take hours and are not optimized for ECC.
- **Interpretation challenges.** A list of genes without sample-level context is hard to act on.

### Our Solution

EnteroScope delivers:

- ✅ **Single-command installation** via Conda, or a fully-baked Docker/Singularity image.
- ✅ **Parallel typing group** — QC, MLST, and hsp60 complete in under a minute on a typical laptop.
- ✅ **Species confirmation** via fastANI against nine Enterobacter/outgroup reference genomes, with an explicit **ECC Confirmed** call.
- ✅ **Two hsp60 frameworks** (Sutton and Wu) for species/clade resolution inside the complex.
- ✅ **Eight AMR-related databases** through ABRicate, plus AMRFinderPlus for acquired genes and point mutations.
- ✅ **100% local execution** — no data leaves your machine.
- ✅ **Two interactive HTML reports** — one gene-centric, one sample-centric — plus a comprehensive master report.
- ✅ **ENTROPY** for browser-based genome retrieval, closing the loop from surveillance question to characterized cohort.
- ✅ **HPC-ready** — temporary-directory execution, SLURM/PBS examples, no leftover files.

**Perfect for:** clinical microbiology labs, outbreak investigations, research studies, public-health surveillance, and HPC-based batch analysis.

---

## ✨ Key Features

### 🔬 Core Analytical Modules

| Module | 🎯 Purpose | 📊 Key Outputs | ⚡ Measured speed (2 genomes, 4 threads) |
|---|---|---|---|
| **FASTA QC + fastANI** | Assembly QC and species confirmation | N50/N75/N90, GC%, contigs, ANI%, best species, **ECC Confirmed** | ~44 s |
| **MLST** | PubMLST *ecloacae* sequence typing | ST, status, allele profile, seven loci | ~10 s |
| **hsp60 typing** | Species/cluster assignment inside ECC | Cluster, Sutton assignment, Wu assignment, % identity, reference assembly | ~6 s |
| **AMR profiling** | AMRFinderPlus acquired genes + point mutations | Class/subclass, scope, critical/high-risk flags, mutation table | ~9.5 min |
| **ABRicate screening** | Eight resistance/virulence/plasmid databases | CARD, ResFinder, ARG-ANNOT, MEGARes, NCBI, VFDB, BacMet2, PlasmidFinder | ~7 min |
| **MGE profiling** | mobileOG-db Beatrix 1.6 | 11 functional categories, key MGE markers, ECC markers | ~2.5 min |
| **Gene-centric reporter** | Cross-genome gene view | 17 tabs, filter buttons, genome grouping, Compare & Cluster | seconds |
| **Sample-centric reporter** | Isolate-level drill-down | 15 tabs, lazy isolate boxes, DB filter, CSV/JSON export | seconds |
| **Comprehensive report** | Master cohort table | HTML + TSV + JSON | seconds |
| **ENTROPY** | Browser-based genome retrieval | Filterable accession list | instant (browser) |

### 🧬 Typing and Species Resolution

- **MLST** uses the PubMLST *Enterobacter cloacae* complex scheme: *dnaA, fusA, gyrB, leuS, pyrG, rplB, rpoB*.
- **hsp60** is a chaperonin gene widely used to resolve species and clades inside the *Enterobacter cloacae* complex. EnteroScope reports **two independent assignments** — Sutton et al. (2018) and Wu et al. (2020) — so you can see where the frameworks agree and where they do not.
- **fastANI** confirms the species call against nine reference genomes (seven *Enterobacter* species plus *E. coli* K-12 and *K. pneumoniae* as outgroups) and produces an explicit **ECC Confirmed: Yes / No** flag.
- **Species and cluster are not the same thing.** An isolate can be ST93 and Cluster_VIII, or ST712 and Cluster_XI. EnteroScope reports both, so you do not have to choose between clonality and species context.

### 🛡️ Resistance-Focused Features

- **Carbapenemase-first filtering** — one-click filter buttons for `blaVIM`, `blaIMP`, `blaNDM`, `blaKPC`, `blaOXA-48`, `blaOXA-181`, `blaGES`.
- **AmpC awareness** — `blaACT`, `blaDHA`, `blaCMH`, `blaEC`, `blaMIR`, `blaACC` are grouped as a family in the AMR tab.
- **ESBL, aminoglycoside, quinolone, tetracycline, sulfonamide, trimethoprim, macrolide, chloramphenicol, fosfomycin, rifampin, and quaternary-ammonium families** — all available as filter buttons.
- **Point mutations** — AMRFinderPlus reports resistance-associated mutations in *gyrA*, *parC*, *rpoB*, and 23S rRNA.
- **Risk flags** — the AMR module identifies critical (carbapenemase) and high-risk genes in its summary output.
- **Virulence families** — VFDB genes are grouped into T6SS, flagellar, chemotaxis, fimbrial, curli, iron uptake, stress/regulation, and AcrAB efflux.
- **MGE context** — mobileOG-db categories include integration, transfer, stability, phage, replication, IS-associated, ICE-associated, plasmid-associated, phage-associated, key MGE markers, and ECC markers.

### 📊 Reporting Features

- **Gene-centric tables** — every gene is shown with all genomes that carry it, plus count, percentage, and database.
- **Genome grouping** — group genomes by MLST, hsp60 cluster, species, status, or any combination.
- **Compare & Cluster** — pairwise similarity gauge, typing table, three-way gene-content split, and union-find clustering with a heatmap.
- **Lazy isolate boxes** — per-sample drill-down without rendering every gene table up front.
- **CSV export** — every table has an export button; the sample-centric report also writes per-category CSVs.
- **JSON export** — structured data for AI-assisted analysis.
- **Print-ready** — each report section has a print button, with print styles that hide controls.

### ⚙️ Engineering Features

- **Parallel typing group** — QC, MLST, and hsp60 run concurrently.
- **Temporary-directory execution** — module work happens in `/tmp` (or `--tmpdir`, `$ENTEROSCOPE_TMPDIR`, `$TMPDIR`) and is cleaned up on exit and on Ctrl+C.
- **Strict report levels** — `final`, `summary`, `full`.
- **Database management commands** — pull, update, and force-update without touching the pipeline.
- **Environment overrides** — `ENTEROSCOPE_*_MODULE_PATH`, `ENTEROSCOPE_MLST_DB`, `ENTEROSCOPE_MGE_DB`.
- **Docker and Singularity images** — all databases baked; offline operation.

---

## 📊 Sample Integrated Reports

Every run writes a single `EnteroScope_final_report/` folder. All reports are self-contained HTML files — no server, no internet connection required to open them (the icon font is loaded from a CDN; the data and interactivity are embedded).

| Report | What it shows | Where it lives |
|---|---|---|
| **Comprehensive Report** | Master cohort table — MLST, hsp60 cluster, Sutton/Wu species, fastANI species + ANI, ECC status, AMR counts, MGE hits | `EnteroScope_final_report/enteroscope_comprehensive_report.html` (+ `.tsv`, `.json`) |
| **Gene-Centric Report** | 17 tabs: Summary, Sample Overview, QC, MLST, hsp60, MGE, AMR, Virulence, BACMET, Plasmids, Patterns, Compare, AI Guide, Call to Action, Citation, Funding, Export | `ENTEROSCOPE_ULTIMATE_GENE_CENTRIC_REPORTS/enteroscope_gene_centric_report.html` |
| **Sample-Centric Report** | 15 tabs: Summary, Sample Overview, QC, MLST, hsp60, MGE, AMR, Virulence, BACMET, Plasmids, AI Guide, Call to Action, Citation, Funding, Export | `ENTEROSCOPE_ULTIMATE_SAMPLE_CENTRIC_REPORTS/enteroscope_sample_centric_report.html` (+ `.json`, CSVs) |
| **MLST Summary** | ST distribution, status distribution, per-sample allele profiles | `mlst_results/mlst_summary.html` |
| **hsp60 Summary** | Cluster, status, Sutton, and Wu distributions; per-sample results | `hsp60_results/hsp60_summary.html` |
| **FASTA QC Summary** | N50/GC/contig metrics and fastANI species calls | `fasta_qc_results/FASTA_QC_summary.html` |
| **AMR Summary** | AMRFinderPlus gene and mutation summaries | `amrfinder_results/amrfinder_summary_report.html` |
| **ABRicate Summaries** | One summary per database — CARD, ResFinder, ARG-ANNOT, MEGARes, NCBI, VFDB, PlasmidFinder, BacMet2 | `abricate_results/*_summary_report.html` |
| **MGE Summary** | mobileOG-db category counts and per-sample profiles | `mge_results/enteroscope_mge_summary.html` |

**Recommended reading order:** open `enteroscope_comprehensive_report.html` first, then the gene-centric report for cross-genome gene questions, then the sample-centric report for isolate-level drill-down.

> **Tip:** If you are running 100+ genomes, the sample-centric report is the faster one to open. It renders isolate summaries lazily, so the page does not have to build thousands of gene rows up front.

---

## 🔥 Feature Deep-Dives

<details>
<summary><b>⚖️ The Compare &amp; Cluster Tab — Because "I Think They're the Same Bug" Isn't Good Enough (Click to expand)</b></summary>
<br>

Let's be honest about how most outbreak investigations actually happen. Someone has two genomes. They run typing on both. Then they open two HTML files, scroll up and down, mentally diff the MLST, the hsp60 cluster, the AMR genes, the virulence genes, the plasmid replicons… and at some point they say *"yeah, I think they're the same."*

That is not a methodology. That's an eyeball.

**The Compare tab replaces the eyeball.** Pick any two isolates, click a button, and get:

1. **A verdict banner** — 🔴 near-identical (≥95% similarity), 🟠 high (≥85%), 🟡 moderate (≥60%), 🔵 distinct.
2. **A similarity gauge** — an animated colored ring showing overall match percentage.
3. **A typing table** — every field side by side, green pill for match, red pill for diff.
4. **Gene content split three ways** — 🟢 shared, 🔵 only in A, 🟣 only in B — per category (AMR, Virulence, BACMET, Plasmids).
5. **Full profile expanders** — click any category to see both samples' complete gene lists side by side.

**And when you have more than two samples?** Switch to **Cluster Mode**. EnteroScope computes a pairwise similarity matrix, colour-codes it as a heatmap, and runs union-find clustering on your own typing data at a chosen threshold (100%, 95%, 90%, 80%, 70%). The result is a per-cluster summary card showing the samples in each cluster and their mean intra-cluster similarity.

**Why this matters for research:**

- **Outbreak confirmation:** two isolates from the same ward with identical MLST + hsp60 cluster + AMR profile are a plausible transmission pair. Your infection-control team can act on that.
- **Discordance analysis:** an ancestor and a resistant descendant look identical in every field except one — and that one field tells you which mobile element moved.
- **QC checks:** two genomes from the same sequencing run that come back as "identical" — one is probably a duplicate.
- **Teaching:** showing a clinician the Compare tab takes 30 seconds and produces agreement.

**A caveat we are proud to state openly:** *"identical typing = transmission pair"* is a **hypothesis generator, not a confirmation**. Two isolates can share MLST + hsp60 cluster + AMR profile and still be unrelated — those markers evolve too slowly for hospital-level resolution. The gold standard remains core-genome SNP distance or cgMLST, which EnteroScope does not compute. We use the phrase *"possible transmission pair"* deliberately. If we ever lose that hedge, shout at us.

</details>

<details>
<summary><b>🧬 The hsp60 Tab — Because "Enterobacter cloacae" Is Not One Species (Click to expand)</b></summary>
<br>

The *Enterobacter cloacae* complex is a group of closely related species that routine biochemistry frequently conflates. 16S rRNA sequencing usually cannot separate them. MLST tells you the sequence type — but a sequence type is a clonality marker, not a species call. You can have two isolates in the same ST that belong to different species, or two isolates in different STs that sit in the same hsp60 cluster.

**hsp60 is a chaperonin gene that has become a standard marker for species and clade assignment inside the complex.** EnteroScope runs it against two published frameworks:

- **Sutton et al. (2018)** — assigns an hsp60 cluster (for example, `Cluster_VIII`, `Cluster_XI`) and a species/clade label.
- **Wu et al. (2020)** — assigns a species or taxon label.

For each sample, the hsp60 tab reports:

| Field | What it means |
|---|---|
| **Status** | `Pass`, `Review`, or `Failed` |
| **Cluster** | The hsp60 cluster call (e.g., `Cluster_VIII`) |
| **Sutton et al.** | The species/clade assignment from the Sutton framework |
| **Wu et al.** | The species/taxon assignment from the Wu framework |
| **% Identity** | Identity of the best hsp60 hit |
| **Reference assembly** | The reference accession used for the best hit |
| **Contigs tested** | How many contigs were scanned |

**Worked example from the v1.2.0 smoke test:**

| Assembly | MLST | hsp60 Cluster | Sutton et al. | Wu et al. | Identity | Reference |
|---|---|---|---|---|---|---|
| GCA_015910345.1 | ST93 | Cluster_VIII | *E. hormaechei* subsp. *steigerwaltii* Clade B | *E. xiangfangensis* | 100.00% | CP049021.1 |
| GCA_058354775.1 | ST712 | Cluster_XI | *E. cloacae* subsp. *cloacae* Clade G | *E. cloacae* | 100.00% | CM177998.1 |

Both isolates were **ECC Confirmed: Yes** by fastANI, but they sit in different hsp60 clusters and different species assignments. That is the point: MLST and hsp60 answer different questions, and EnteroScope reports both.

**How to read the two frameworks together:** when Sutton and Wu agree on a species, confidence is high. When they disagree, that is a genuine signal — either the isolate sits near a boundary, or the frameworks are using different reference sets. Report both; do not silently pick one.

**Caveats:**

- hsp60 cluster assignment is a typing layer, not a phylogenetic tree. It is not a substitute for cgMLST or core-genome SNPs.
- The reference database is fixed and baked into the module. If you need a newer reference set, update the module's `data/database.fasta` and rebuild.
- `% identity` reflects the best hit. A 100% hit on a short contig is weaker evidence than a 100% hit on a full-length gene.

</details>

<details>
<summary><b>📱 The MGE Tab — Where Resistance Gets a Postal Address (Click to expand)</b></summary>
<br>

You have AMR genes. You have virulence genes. You know *what* a genome carries. But *how did it get there?*

**Mobile genetic elements are the answer.** Plasmids, prophages, transposons, insertion sequences, and integrative conjugative elements are the physical vehicles that shuttle resistance and virulence genes between unrelated bacteria. If you do not understand the MGE landscape, you are looking at the mail without ever seeing the postal system.

**What the MGE tab gives you in the gene-centric report:**

- **Per-sample counts** across eleven functional categories: Integration, Transfer, Stability, Phage, Replication, IS-associated, ICE-associated, Plasmid-associated, Phage-associated, Key MGE markers, and ECC markers.
- **Biology cards** — one card per category explaining what the category means biologically. "What is an IS element and why do I care?" deserves a proper answer.
- **Category totals** across the cohort.
- **Per-sample table** with status/hits and every category count.

**What the sample-centric MGE tab gives you:**

- One isolate box per sample, with the total hit count and a `Show Details` button.
- A full mobileOG hit table: rank, mobileOG ID, gene, contig, start, stop, strand, major category, minor category, percent identity, align/query length, coverage percent.

**What it helps with:**

- **Resistance dissemination:** a plasmid-associated gene cluster in two unrelated STs is a smoking gun for horizontal transfer.
- **Virulence acquisition:** PVL and TSST-1 are often prophage-borne.
- **Persistent infections:** strong stability systems let plasmids survive without selection.
- **Outlier detection:** an isolate with twice the cohort's MGE load is either something new or something broken. Either way, look.

**A word of honesty:** mobileOG-db counts protein *signatures*, not reconstructed elements. Multiple proteins from the same element produce multiple hits, and some categories also fire on chromosomal genes. That is why the word *"signatures"* appears everywhere. If you want element-level claims, you need co-localization analysis — which is a bioinformatics project, not a column in a dashboard.

</details>

<details>
<summary><b>📋 The Sample-Centric Isolate Boxes — Built for 1,000+ Genomes (Click to expand)</b></summary>
<br>

A gene-centric table answers *"who carries this gene?"* It does not answer *"what does this isolate carry?"* For a single sample, you want everything in one place.

**The sample-centric reporter is built around lazy-loaded isolate boxes.** Each sample gets a header with its typing badges and a total count. The gene tables are **not rendered until you click `Show Details`** — at which point the box builds its database tables from embedded JSON.

**Why lazy rendering matters:**

- A 1,000-genome cohort with 100 genes per genome would be 100,000 rows if everything rendered up front. The browser would stall.
- With lazy boxes, the page stays responsive. You expand only the isolates you care about.
- The `Expand All (visible)` button batches expansion in chunks of 20 and asks for confirmation when more than 100 boxes are visible.

**Controls:**

| Control | What it does |
|---|---|
| **Search sample** | Filters boxes by sample ID as you type |
| **Database filter** | Shows only one database's table inside each expanded box (e.g., AMRFinderPlus, CARD, VFDB) |
| **Expand All (visible)** | Expands every visible box in batches |
| **Collapse All** | Closes every box |
| **Clear** | Resets search and database filter |
| **Results counter** | Shows how many boxes are currently visible |

**Isolate header badges:** ST, hsp60 cluster, species, and total gene count. For the AMR/Virulence/BACMET/Plasmid tabs, the total is the sum of hits across the relevant databases.

**Exports:** the sample-centric report writes a JSON dataset and per-category CSVs — `sample_overview.csv`, `amr_genes.csv`, `virulence_genes.csv`, `bacmet_genes.csv`, `plasmid_replicons.csv`, `mge_all_hits.csv`.

**When to use which report:**

| Question | Report |
|---|---|
| "Which genomes carry *bla*VIM?" | Gene-centric |
| "What does isolate GCA_015910345.1 carry?" | Sample-centric |
| "Group all genomes by ST and show me the gene distribution" | Gene-centric |
| "Show me one isolate's full AMRFinderPlus table" | Sample-centric |
| "Compare two isolates" | Gene-centric → Compare tab |
| "Screen 500 genomes without locking the browser" | Sample-centric |

</details>

<details>
<summary><b>🗂️ Report Levels and Output Hygiene — 40 Files Instead of 6,000 (Click to expand)</b></summary>
<br>

Raw bioinformatics output is messy. AMRFinderPlus writes a database tree and dozens of runtime files. Each module writes per-sample HTML reports. If you copy everything blindly, a 1,000-genome run produces **thousands of files** that nobody asked for.

EnteroScope v1.2.0 introduces **strict report levels**:

| Level | What is kept | When to use |
|---|---|---|
| **`final`** | Only `EnteroScope_final_report/` — the comprehensive report and the two ultimate reports. Module directories are deleted after consolidation. | Archival, large cohorts, minimum disk |
| **`summary`** *(default)* | The final report plus batch-level summaries in each module directory. No per-sample HTMLs, no raw per-sample TSVs, no database artifacts. | Most runs |
| **`full`** | Everything, recursively, including per-sample HTMLs and raw TSVs. | Debugging, small batches |

**What "summary" means in practice.** Each module has a whitelist of canonical files:

| Module directory | Files kept at `summary` |
|---|---|
| `fasta_qc_results/` | `FASTA_QC_summary.*`, `FASTA_QC_species_*.txt` |
| `mlst_results/` | `mlst_summary.*` |
| `hsp60_results/` | `hsp60_summary.*`, `hsp60_contigs.tsv` |
| `amrfinder_results/` | `amrfinder_summary.*`, `amrfinder_statistics_summary.tsv`, `amrfinder_master_summary.json`, `mutation_summary.*` |
| `abricate_results/` | `*_abricate_summary.tsv`, `*_summary_report.html`, `abricate_master_summary.json` |
| `mge_results/` | `enteroscope_mge_summary.*`, `enteroscope_mge_all_hits.tsv` |

Everything else is dropped: AMRFinderPlus distribution files (`AMRProt.fa.*`, `AMR.LIB.*`, `amrfinder_update`, test fixtures), per-sample `GCA_*_*.html` reports, and per-sample raw TSVs.

**The measured effect.** A full 2-genome run at `summary` produces ~40–50 files. Without the whitelist, the same run produces ~230 files. At 1,000 genomes, the difference is roughly **40 files vs. thousands**.

**Under the hood — why the reporters get a fixed dictionary.** The gene-centric reporter discovers input files by scanning a directory for `*.html`. Python's `sorted()` puts `GCA_015910345.1_amrfinder_report.html` before `amrfinder_summary_report.html`, so a naive scan picks the **per-sample** file and the parser finds zero samples. EnteroScope v1.2.0 therefore stages a **fixed dictionary of 15 canonical TSVs and 13 canonical HTMLs** into each reporter's temporary directory — no per-sample files, no database TSVs, no globbing. The reporters see exactly the files they were designed to read.

**Tips:**

- Use `--report-level final` on large cohorts when you only need the reports.
- Use `--report-level full` when a module misbehaves and you need its per-sample outputs.
- Use `--keep-temp` to inspect a module's temporary directory before cleanup.
- The report-level flag is applied during module collection and again during consolidation; `final` deletes module directories only after a non-empty `EnteroScope_final_report/` exists.

</details>

<details>
<summary><b>🔁 ENTROPY + EnteroScope — Closing the Surveillance Loop (Click to expand)</b></summary>
<br>

Most genomic surveillance workflows have a gap in the middle: you can find genomes in one place, and you can analyze genomes in another, but joining the two requires a script.

**ENTROPY closes the retrieval half of that gap; EnteroScope closes the characterization half.**

The workflow:

1. **Ask in ENTROPY.** Species = *Enterobacter cloacae*; ST = 93; carbapenemase = positive; country = Ghana; year = 2018–2024.
2. **Export** the accession list.
3. **Download** with `datasets download genome accession --inputfile list.txt`.
4. **Characterize** with EnteroScope: hsp60 cluster, species confirmation, AMR gene and mutation profile, virulence factors, plasmid replicons, MGE profile, and interactive reports.
5. **Return to ENTROPY** with your new ST and gene findings to see the global distribution and pick comparators for a phylogeny.

**Why the vocabulary matters.** Both sides use the same PubMLST *ecloacae* MLST scheme and the same carbapenemase/AmpC gene names. When EnteroScope says "ST93, *bla*VIM-1, *bla*ACT-17", those are the exact terms you filter on in ENTROPY.

**A caution about metadata.** ENTROPY filters reflect what was deposited in NCBI BioSample. Country, source, host, and year are only as good as the submitter's metadata. Treat ENTROPY's filters as a discovery aid, not a curated epidemiological database. For a formal study, verify the metadata at the BioSample record level.

</details>

---

## 🧰 Integrated External Tools and Dependencies

EnteroScope executes several external bioinformatics tools installed as Conda dependencies. Each tool is the property of its respective developers and is used under its own license. EnteroScope's MIT license does not cover them.

<details>
<summary><b>Click to expand the full list of integrated tools and their licenses</b></summary>
<br>

| Tool / Database | Purpose | Source | License |
|---|---|---|---|
| **MLST** | Multi-locus sequence typing | [tseemann/mlst](https://github.com/tseemann/mlst) | GPL v2 |
| **PubMLST / BIGSdb** | *Enterobacter cloacae* allele database | [pubmlst.org](https://pubmlst.org/) | Open for research |
| **ABRicate** | Mass screening against multiple databases | [tseemann/abricate](https://github.com/tseemann/abricate) | GPL v2 |
| **AMRFinderPlus** | AMR gene and point-mutation detection | [ncbi/amr](https://github.com/ncbi/amr) | Public domain |
| **fastANI** | Species-level ANI confirmation | [ParBLiSS/FastANI](https://github.com/ParBLiSS/FastANI) | Apache-2.0 |
| **hsp60 references** | ECC species/cluster assignment | Sutton et al. (2018); Wu et al. (2020) | Published data |
| **mobileOG-db** | Mobile genetic element profiling | [clb21565/mobileOG-db](https://github.com/clb21565/mobileOG-db) | MIT |
| **Prodigal** | Prokaryotic gene prediction | [hyattpd/Prodigal](https://github.com/hyattpd/Prodigal) | GPL v3 |
| **DIAMOND** | Fast protein alignment | [bbuchfink/diamond](https://github.com/bbuchfink/diamond) | BSD-3 |
| **Biopython** | Sequence parsing and QC statistics | [biopython.org](https://biopython.org/) | Biopython License |
| **CARD** | Comprehensive Antibiotic Resistance Database | [card.mcmaster.ca](https://card.mcmaster.ca/) | Academic use |
| **ResFinder** | Acquired resistance gene database | [cge.cbs.dtu.dk](https://cge.cbs.dtu.dk/services/ResFinder/) | Academic use |
| **ARG-ANNOT** | Resistance gene database | [ARG-ANNOT](https://en.mediterranee-infection.com/arg-annot-2/) | Academic use |
| **MEGARes** | Resistance, biocide, and metal gene database | [megares.meglab.org](https://megares.meglab.org/) | Academic use |
| **NCBI AMRFinder DB** | Reference gene catalog | [ncbi/amr](https://github.com/ncbi/amr) | Public domain |
| **VFDB** | Virulence factor database | [mgc.ac.cn/VFs](http://www.mgc.ac.cn/VFs/) | Academic use |
| **PlasmidFinder** | Plasmid replicon database | [cge.cbs.dtu.dk](https://cge.cbs.dtu.dk/services/PlasmidFinder/) | Academic use |
| **BacMet2** | Biocide and metal resistance database | [bacmet.biomedicine.gu.se](http://bacmet.biomedicine.gu.se/) | Academic use |
| **pandas** | Tabular data handling in reporters | [pandas.pydata.org](https://pandas.pydata.org/) | BSD-3 |
| **BeautifulSoup4** | HTML parsing in reporters | [crummy.com/software/BeautifulSoup](https://www.crummy.com/software/BeautifulSoup/) | MIT |
| **lxml** | HTML/XML parsing backend | [lxml.de](https://lxml.de/) | BSD-3 |
| **Font Awesome** | Report icons (loaded from CDN) | [fontawesome.com](https://fontawesome.com/) | CC BY 4.0 / MIT |

</details>

---

## 📈 Performance Benchmarks

**Measured on 2 *Enterobacter cloacae* complex genomes, 4 threads, 8 GB RAM (v1.2.0):**

| Stage | Wall-clock time |
|---|---|
| QC + fastANI | ~44 s |
| MLST | ~10 s |
| hsp60 | ~6 s |
| AMR (AMRFinderPlus) | ~9.5 min |
| ABRicate (8 databases) | ~7 min |
| MGE (mobileOG-db) | ~2.5 min |
| Reporters (comprehensive + gene-centric + sample-centric) | ~6 s |
| **Total** | **~19 min** |

**Reading the table:**

- QC, MLST, and hsp60 run **in parallel**. The typing group completes in ~44 seconds wall-clock, even though the sum of the three stages is ~60 seconds.
- AMRFinderPlus and ABRicate dominate the total. They scale roughly linearly with genome count.
- A single genome typically completes in **~10–15 minutes** on 4 threads.
- A 100-genome cohort on 16 cores is a **few hours**, dominated by AMRFinderPlus and ABRicate. This is consistent with the ~4-hour figure in the original EnteroScope documentation.
- Memory footprint is low: 4 GB minimum, 8 GB recommended. The pipeline runs on a laptop.

**What affects the runtime most:**

1. **AMRFinderPlus** — the database search is the single slowest stage.
2. **ABRicate** — eight databases per genome; BacMet2 is the largest and slowest of the eight.
3. **Genome count** — linear scaling for the sequential stages.
4. **Threads** — the orchestrator splits threads across the parallel typing group, then passes the full thread count to the sequential modules.

---

## 🔬 Validation and Accuracy

### Smoke-test validation (two public assemblies, v1.2.0)

Two public *Enterobacter* assemblies were run through the full pipeline with `--threads 4`. Both were independently typed by MLST and hsp60 and confirmed by fastANI.

| Assembly | MLST | hsp60 Cluster | Sutton et al. | Wu et al. | Best fastANI species (ANI) | ECC Confirmed | N50 |
|---|---|---|---|---|---|---|---|
| **GCA_015910345.1** | ST93 | Cluster_VIII | *E. hormaechei* subsp. *steigerwaltii* Clade B | *E. xiangfangensis* | *E. hormaechei* (95.02%) | Yes | 5,112,512 |
| **GCA_058354775.1** | ST712 | Cluster_XI | *E. cloacae* subsp. *cloacae* Clade G | *E. cloacae* | *E. cloacae* (98.43%) | Yes | 5,299,163 |

hsp60 identity was **100.00%** for both (reference assemblies CP049021.1 and CM177998.1; 7 and 2 contigs tested, respectively).

### Resistance and MGE results from the same run

| Assembly | AMRFinderPlus hits | Critical genes | High-risk genes | ABRicate hits | Carbapenemase |
|---|---|---|---|---|---|
| **GCA_015910345.1** | 30 | *bla*VIM-1 | *bla*ACT-17, *qnrB6* | 627 | **Positive** |
| **GCA_058354775.1** | 4 | — | — | 464 | Negative |

GCA_015910345.1 is a carbapenemase-positive CREC isolate in the v1.2.0 smoke test. It also carried 669 mobileOG hits (62 key MGE markers) and 82 VFDB virulence genes. GCA_058354775.1 carried 389 mobileOG hits (33 key MGE markers) and 106 VFDB genes.

**Reproduce the run:**

```bash
enteroscope -i "GCA_*.fna" -o Results --threads 4
```

> **What this is and is not.** This is a smoke-test validation on two public assemblies — enough to confirm that the typing layers, species confirmation, AMR calls, and reporters agree with the underlying data. It is not a formal benchmark study. For a clinical or publication workflow, validate against your own reference set and orthogonal methods.

---

## ⚡ Quick Start (CLI)

### Install in 60 seconds

```bash
# Conda / Bioconda
conda create -n enteroscope -c conda-forge -c bioconda enteroscope -y
conda activate enteroscope
```

> **Version note:** Bioconda currently carries v1.0.0; the v1.2.0 recipe update is in progress. For v1.2.0 today, use the Docker image (`bbeckleyhub/enteroscope:1.2.0`) or install from source.

### One-time database setup (Conda / source users only)

```bash
abricate --setupdb
enteroscope --pull-mlst-db      # prebuilt E. cloacae complex MLST scheme
enteroscope --pull-mge-db       # mobileOG-db Beatrix
enteroscope --update-amr-db     # AMRFinderPlus reference database
```

> **Docker and Singularity users skip this entirely.** Every database is baked into the image.

### Run your first analysis

```bash
# Single genome
enteroscope -i genome.fna -o Results

# Batch with glob
enteroscope -i "*.fna" -o Results --threads 4

# Large cohort
enteroscope -i "*.fna.gz" -o Results --threads 16 --report-level final
```

### Advanced examples

```bash
# AMR with custom thresholds and no mutation reporting
enteroscope -i "*.fna" -o Results \
    --amr-min-identity 0.95 --amr-min-coverage 0.9 --skip-amr-mutations

# ABRicate with custom thresholds
enteroscope -i "*.fna" -o Results --abricate-minid 85 --abricate-mincov 85

# Force AMR database update before analysis
enteroscope -i "*.fna" -o Results --amr-force-update

# Fast smoke test: typing group only
enteroscope -i "*.fna" -o Results \
    --skip-amr --skip-abricate --skip-mge --threads 4

# Keep temporary directories for debugging
enteroscope -i "*.fna" -o Results --keep-temp
```

---

## 🛠 Installation (CLI)

### System requirements

| Resource | Minimum | Recommended | Production |
|---|---|---|---|
| CPU cores | 2 | 8+ | 16+ |
| RAM | 4 GB | 8 GB | 16 GB |
| Storage | 2 GB | 10 GB | 50 GB+ |
| OS | Linux, macOS, WSL2 | Linux | Linux cluster |

### Step-by-step (Conda)

```bash
# 1. Install Miniconda (if needed)
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
source ~/.bashrc

# 2. Add channels
conda config --add channels conda-forge
conda config --add channels bioconda

# 3. Create the environment
conda create -n enteroscope -c conda-forge -c bioconda enteroscope -y
conda activate enteroscope

# 4. One-time database setup
abricate --setupdb
enteroscope --pull-mlst-db
enteroscope --pull-mge-db
enteroscope --update-amr-db
```

### From source (for the latest version)

```bash
git clone https://github.com/bbeckley-hub/enteroscope.git
cd enteroscope

conda env create -f environment.yml
conda activate enteroscope
pip install -e .

abricate --setupdb
enteroscope --pull-mlst-db
enteroscope --pull-mge-db
enteroscope --update-amr-db
```

### MLST database: quick install vs. latest data

| Command | What it does | Needs API key? |
|---|---|---|
| `enteroscope --pull-mlst-db` | Downloads a prebuilt *E. cloacae* complex MLST scheme from GitHub | No |
| `enteroscope --update-mlst-db` | Fetches the latest scheme directly from PubMLST | Yes — one-time `mlstdb` setup |

For `--update-mlst-db`, the help screen includes the step-by-step PubMLST API key setup. For most users, `--pull-mlst-db` is the right first command.

### Database resolution

EnteroScope looks for databases in this order:

1. `ENTEROSCOPE_MLST_DB` / `ENTEROSCOPE_MGE_DB` environment overrides.
2. A writable module directory (for `--pull-*` / `--update-*`).
3. `~/.local/share/enteroscope/<module>/` as the user-local fallback.
4. The packaged module directory.

This means the same commands work on a laptop, a shared cluster, and a read-only container.

---

## 🐳 Docker and Singularity

Docker and Singularity users get **everything pre-installed** — no first-run database setup, no `--pull-mlst-db`, no `--update-amr-db`, no `abricate --setupdb`. Every database (MLST scheme and BLAST DB, AMRFinderPlus, ABRicate databases, mobileOG-db Beatrix 1.6, hsp60 reference database, QC species reference genomes) and every tool (BLAST, DIAMOND, Prodigal, fastANI, Perl) is baked into the image. **Pull and run.**

> **Conda users:** you must run `enteroscope --pull-mlst-db`, `enteroscope --pull-mge-db`, and `enteroscope --update-amr-db` once after install. Docker and Singularity users skip that entirely.

### 🐳 Docker (laptops, workstations, cloud VMs)

Docker runs containers as `root` by default, so files written to bind-mounted directories come out owned by `root:root`. **Fix: add `-u $(id -u):$(id -g)`.**

```bash
# Pull the image
docker pull bbeckleyhub/enteroscope:1.2.0

# Run (no padlock, no sudo chown)
docker run --rm \
  -u $(id -u):$(id -g) \
  -v $(pwd):/data \
  bbeckleyhub/enteroscope:1.2.0 \
  -i "/data/*.fna" -o /data/output -t 4
```

- `-u $(id -u):$(id -g)` → files owned by **you**
- `-v $(pwd):/data` → mounts your current directory as `/data` inside the container
- `-i "/data/*.fna"` → uses the **container path**, not your host path
- `-o /data/output` → lands at `./output/` on your host

**Verify the image:**

```bash
docker run --rm bbeckleyhub/enteroscope:1.2.0 --version
docker run --rm bbeckleyhub/enteroscope:1.2.0 --help
```

**Debugging shell:**

```bash
docker run --rm -it bbeckleyhub/enteroscope:1.2.0 bash
```

**Image size:** ~2.7 GB compressed content / ~11 GB disk usage including build cache. The size is the tradeoff for baking every database into the image. `docker builder prune` reclaims the build cache without removing the image.

**Offline proof:** the image is built to run with no network access. To verify:

```bash
docker run --rm --network none \
  -u $(id -u):$(id -g) \
  -v $(pwd):/data \
  bbeckleyhub/enteroscope:1.2.0 \
  -i "/data/*.fna" -o /data/output -t 4 \
  --skip-amr --skip-abricate --skip-mge
```

If anything in the pipeline tries to download at runtime, that command will fail — which is exactly what you want to know.

### 🔬 Singularity / Apptainer (HPC clusters) — recommended for HPC

**HPC users should use Singularity, not Docker.** HPC login and compute nodes do not run the Docker daemon; Singularity (or its successor Apptainer) is the standard. Same SIF format, rootless by default, and no UID juggling — it runs as your real user automatically.

<details>
<summary><b>1. Load the runtime (Click to expand)</b></summary>
<br>

Module names vary by cluster — check with `module avail`:

```bash
# Newer clusters — Apptainer
module load apptainer

# Older clusters — Singularity
module load containers/singularity/3.6.4

# Pulling the image also needs mksquashfs from squashfs-tools
module load squashfs-tools/4.4

singularity --version   # or: apptainer --version
```

</details>

<details>
<summary><b>2. Pull the image (one-time, needs internet on login node) (Click to expand)</b></summary>
<br>

```bash
singularity pull enteroscope_1.2.0.sif docker://bbeckleyhub/enteroscope:1.2.0
```

Creates `enteroscope_1.2.0.sif` (~2.7 GB) in the current directory. **`squashfs-tools` is only needed for the pull, not for running.**

</details>

<details>
<summary><b>3. Run the pipeline (Click to expand)</b></summary>
<br>

```bash
singularity run --bind $(pwd):/data \
  enteroscope_1.2.0.sif \
  -i "/data/*.fna" -o /data/output -t 16
```

- `--bind $(pwd):/data` — HPC equivalent of Docker's `-v`
- **No `-u` needed** — Singularity runs as your real UID
- **No `-e HOME=` needed** — Singularity uses your real `$HOME`

> ⚠️ **Use `singularity run`, not `singularity exec`.** The image's entrypoint sets up `PATH` and `LD_LIBRARY_PATH` for the conda environment — `run` invokes it, `exec` skips it, which will break AMRFinderPlus.

> **If your site mounts the SIF read-only and you see write errors**, add `--writable-tmpfs`. EnteroScope v1.2.0 writes temporary files to `$ENTEROSCOPE_TMPDIR` (default `/tmp`), so this is usually unnecessary — but it is a safe fallback for unusual site configurations.

</details>

<details>
<summary><b>4. SLURM job script (Click to expand)</b></summary>
<br>

```bash
#!/bin/bash
#SBATCH --job-name=enteroscope
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=enteroscope_%j.log

module load containers/singularity/3.6.4

cd $SLURM_SUBMIT_DIR

singularity run --bind $(pwd):/data \
  /path/to/enteroscope_1.2.0.sif \
  -i "/data/*.fna" \
  -o /data/output \
  -t ${SLURM_CPUS_PER_TASK}
```

</details>

<details>
<summary><b>5. PBS / Torque job script (Click to expand)</b></summary>
<br>

```bash
#!/bin/bash
#PBS -N enteroscope
#PBS -l nodes=1:ppn=16
#PBS -l walltime=04:00:00
#PBS -j oe

module load containers/singularity/3.6.4

cd $PBS_O_WORKDIR

singularity run --bind $(pwd):/data \
  /path/to/enteroscope_1.2.0.sif \
  -i "/data/*.fna" \
  -o /data/output \
  -t 16
```

</details>

<details>
<summary><b>6. HPC notes (Click to expand)</b></summary>
<br>

- **No `module load` needed at runtime** — only the login-node pull requires `squashfs-tools`. Compute nodes just need Singularity.
- **Pull once, run everywhere** — the SIF is a single self-contained file. Share it on your scratch filesystem and every compute node can use it.
- **Small home quota?** Redirect the Singularity build cache to scratch:

  ```bash
  export SINGULARITY_CACHEDIR=/scratch/$USER/singularity_cache
  ```

- **Temporary files:** EnteroScope uses `$ENTEROSCOPE_TMPDIR` or `$TMPDIR` (default `/tmp`). On a cluster with a small `/tmp`, point it at scratch:

  ```bash
  export ENTEROSCOPE_TMPDIR=/scratch/$USER/tmp
  # or pass: --tmpdir /scratch/$USER/tmp
  ```

- **No database downloads needed** — every database is baked into the SIF. There is no home-quota database cache to populate.

</details>

<details>
<summary><b>7. Troubleshooting (Click to expand)</b></summary>
<br>

| Error | Fix |
|---|---|
| `mksquashfs: executable file not found` | `module load squashfs-tools/4.4` before `singularity pull` |
| `manifest unknown` | The Docker tag has not been pushed, or the name is wrong — check https://hub.docker.com/r/bbeckleyhub/enteroscope/tags |
| `singularity: command not found` | `module avail 2>&1 \| grep -i singularity` to find the module name |
| Pull hangs (blocked registry) | Download the SIF from the GitHub release page instead |
| `AMRfinderPlus not properly installed` | You used `singularity exec` — use `singularity run` instead |
| Write error on a read-only image | Add `--writable-tmpfs`, or set `ENTEROSCOPE_TMPDIR` to a writable path |

</details>

### 🤔 Which should you use?

| Platform | Recommendation | Command pattern | Output ownership |
|---|---|---|---|
| **Laptop / workstation** | Docker | `docker run --rm -u $(id -u):$(id -g) -v "$PWD:/data" …` | You |
| **HPC login + compute nodes** | **Singularity (or Apptainer)** | `singularity run --bind "$PWD:/data" enteroscope.sif …` | You (automatic) |
| **Cloud VM** | Either — Docker is simpler | see above | You |
| **Shared cluster without Docker** | Singularity | see above | You (automatic) |

**The rule:** Docker on machines where you control the daemon; Singularity on shared HPC systems where you do not.

---

## 🌐 EnteroScope Web Platform

EnteroScope is a core component of the **ESKAPE AMR Platform** — a unified web suite for species-optimized genomic surveillance.

- ✅ **Drag-and-drop file upload** (single, multiple, or ZIP archives)
- ✅ **Module selection** — choose which analyses to run
- ✅ **Real-time progress monitoring** with live logs
- ✅ **Download all results as a single ZIP**
- ✅ **No installation required** — works in any modern browser

> 🌐 **Try EnteroScope Web:** [https://eskape.bio](https://eskape.bio)

*Check the site for current upload limits. For large datasets or sensitive data, use the CLI or the Docker/Singularity image.*

---

## 🤖 AI Integration Guide

EnteroScope reports are structured with clear tables and organized data that AI assistants can read. Both the gene-centric and sample-centric reports include an **AI Guide** tab with copy-ready prompts.

### How to use it

1. **Export the structured data.**
   - Comprehensive report: `enteroscope_comprehensive_report.json`
   - Sample-centric report: `enteroscope_sample_centric_report.json`
   - Gene-centric report: use the **Export** tab to download the embedded dataset.
2. **Upload the JSON** to ChatGPT, Claude, Gemini, or any assistant that accepts file attachments.
3. **Use the prompts from the AI Guide tab**, or ask your own questions.
4. **Treat every answer as a hypothesis.** AI is a pattern-finding tool, not a causal-inference engine.

### Example questions for ECC data

- *"Which genomes carry a carbapenemase and an ESBL? List ST, hsp60 cluster, species, and country."*
- *"Compare the MGE burden of ST93 and ST712 isolates. Which categories differ most?"*
- *"Which hsp60 clusters carry `bla`ACT variants, and what are their virulence profiles?"*
- *"List all isolates with T6SS genes and their plasmid replicons."*
- *"Summarise the AMR gene families present in Cluster_VIII versus Cluster_XI."*
- *"Which isolates have both `qnr` genes and carbapenemases?"*

### A scientific note

AI is excellent at *"find the pattern in this table"*. It is not reliable at *"tell me what this pattern means clinically"*. Cross-check critical calls against primary literature, the AMRFinderPlus/ABRicate outputs, and — where it matters — orthogonal laboratory methods. Do not upload patient-identifiable data.

---

## 🔮 Future Development

- **ENTROPY-CLI and tighter ARGUS-CLI integration** — bring the browser filters into scripted query workflows.
- **cgMLST for ECC** — core-genome MLST is the natural next resolution layer above hsp60 clusters and MLST; integrate it as an optional module.
- **Raw-read support** — direct FASTQ analysis with integrated assembly.
- **Long-read support** — for closed genomes and plasmid resolution.
- **Live database updates** — synchronized MLST, AMR, and MGE databases with version reporting.
- **Plugin system** — community-contributed analysis modules.
- **Expanded reference sets** — more curated hsp60 references and ECC species references.
- **Report hub** — a browsable gallery of sample reports.
- **Machine-learning module** — outbreak-risk scoring and phenotype inference, with clear caveats.
- **Expanded ESKAPE coverage** — through the ARGUS family, every ESKAPE pathogen gets the same retrieval-and-characterization architecture.

---

## ❓ FAQ

**Q: Is EnteroScope free to use?**  
A: Yes. Open-source under the MIT License. Free for academic, clinical, and commercial use.

**Q: What makes EnteroScope different from a generalist bacterial pipeline?**  
A: It is built for *Enterobacter cloacae* complex: hsp60 species/cluster typing, fastANI ECC confirmation, an MLST scheme specific to *ecloacae*, AmpC-aware AMR grouping, and two report layouts — gene-centric for cross-genome questions and sample-centric for isolate-level questions.

**Q: Why hsp60 if I already have MLST?**  
A: MLST answers *"which sequence type / clone?"*. hsp60 answers *"which species or clade inside the complex?"*. An isolate can be ST93 and Cluster_VIII, or ST712 and Cluster_XI. Report both; do not choose.

**Q: What is the difference between the gene-centric and sample-centric reports?**  
A: The gene-centric report answers *"who carries this gene?"* and includes a Compare & Cluster tab. The sample-centric report answers *"what does this isolate carry?"* and uses lazy isolate boxes that stay fast on large cohorts.

**Q: Which report should I open first?**  
A: Open the comprehensive report for the master table. Then open the gene-centric report for cross-genome questions, or the sample-centric report for isolate-level drill-down.

**Q: Do I need internet access?**  
A: The pipeline itself is local. Conda/source users run the one-time database setup once; after that, analysis is offline. The Docker/Singularity image is fully baked and can run with `--network none`. The HTML reports are single files — the data and interactivity are embedded; only the icon font comes from a CDN, so the report remains usable offline.

**Q: Can I use EnteroScope for clinical diagnosis?**  
A: EnteroScope is a research and surveillance tool. While highly accurate, results should be validated with orthogonal methods for clinical decision-making.

**Q: Which should I use — the CLI, the web app, or ENTROPY?**  
A: Use **ENTROPY** to find genomes and export an accession list. Use the **CLI** for batch analysis, sensitive data, and pipeline integration. Use the **web app** for convenience and small uploads.

**Q: What is `--report-level`?**  
A: It controls how much intermediate data is kept. `summary` (default) keeps only canonical summary files; `final` keeps only `EnteroScope_final_report/`; `full` keeps everything, including per-sample HTMLs.

**Q: Can EnteroScope handle 1,000 genomes?**  
A: Yes. The sample-centric report renders isolate boxes lazily, `summary` keeps output small, and the orchestrator runs modules in temporary directories. For 1,000+ genomes, use `--report-level final` and an HPC/Singularity setup.

**Q: Why is the Docker image ~2.7 GB?**  
A: Because every database is baked in: AMRFinderPlus, the MLST scheme and BLAST database, mobileOG-db, the hsp60 reference database, ABRicate databases, and QC species references. That is the tradeoff for zero-download, offline operation.

---

## 🐛 Troubleshooting

### Common issues and fixes

```bash
# enteroscope: command not found
conda activate enteroscope

# No populated MLST database
enteroscope --pull-mlst-db        # prebuilt scheme (no API key)
# or, for the latest PubMLST data:
enteroscope --update-mlst-db      # requires one-time mlstdb + API key setup

# AMR database missing
enteroscope --update-amr-db

# MGE database missing
enteroscope --pull-mge-db

# Output files owned by root in Docker
docker run --rm -u $(id -u):$(id -g) -v ... bbeckleyhub/enteroscope:1.2.0 ...

# hsp60 "Reference database not found"
# Ensure this file exists in the module:
ls enteroscope/modules/hsp60_module/data/database.fasta

# Empty tabs in a report
# A module was skipped — check --skip-* flags and enteroscope_run.log
```

### Error table

| Error | Cause | Fix |
|---|---|---|
| `MLST: unrecognized arguments: GCA_...fna` | A shell expanded `*.fna` into multiple positional arguments | Pass a literal glob (`"*.fna"`) or a directory; the orchestrator passes a single pattern argument |
| `hsp60: No sequence files found for input: *.fna` | hsp60 expects a directory or a single file, not a shell glob | Run it with `-i .` in the module directory, or use the orchestrator (it passes the module directory) |
| `comprehensive reporter: unrecognized arguments: -i . -o .` | The comprehensive reporter's CLI is `--dir .`, not `-i/-o` | The orchestrator calls `--dir .`; if running standalone, use `--dir .` |
| `Cannot import build backend 'setuptools.build_meta'` during Docker build | `environment.yml` lacks setuptools/wheel | Add `setuptools` and `wheel` to `environment.yml` |
| `MGE DB pull failed: Temporary failure in name resolution` | No network — or the database is already present | Check `enteroscope/modules/mge_module/mobileOG-db/`; the pull command now exits early if the DB exists |
| `--report-level final` with both reporters skipped | The final report would be empty | Keep at least one reporter enabled |
| `AMRfinderPlus not properly installed` in Singularity | Used `singularity exec` instead of `run` | Use `singularity run` so the entrypoint sets the environment |
| Reports are empty although modules succeeded | The wrong input file was picked (per-sample HTML instead of summary) | Use v1.2.0, where reporters receive a fixed dictionary of canonical summary files |
| Docker build context is huge | `Results/`, test FASTAs, or local databases are being copied in | Use the `.dockerignore` and keep the database directories in the build context |

### Getting help

1. **Check existing issues:** [GitHub Issues](https://github.com/bbeckley-hub/enteroscope/issues)
2. **Create a new issue** with: the full error, `conda list` output, the failing command, and `enteroscope_run.log`.
3. **Email support:** brownbeckley94@gmail.com

---

## 📚 Citation

If you use EnteroScope in your research, please cite:

> Beckley, B. (2026). *EnteroScope: a species-optimized computational pipeline for rapid and accessible Enterobacter cloacae genotyping and surveillance.*

```bibtex
@software{beckley2026enteroscope,
  author = {Beckley, Brown},
  title = {EnteroScope: a species-optimized computational pipeline for rapid and accessible Enterobacter cloacae genotyping and surveillance},
  year = {2026},
  url = {https://github.com/bbeckley-hub/enteroscope}
}
```

**If you use ENTROPY**, cite the ENTROPY platform release shown on the [ENTROPY portal](https://argus-db.org/entropy) and its versioned data bundle (`entropy-data-*`, published through [argus-data](https://github.com/bbeckley-hub/argus-data)).

**If you use ARGUS-CLI**, cite the [ARGUS family](https://argus-db.org/) and the relevant species platform.

---

## 🙏 Acknowledgements

EnteroScope stands on the shoulders of giants. We are grateful to:

- **Sutton et al. (2018)** and **Wu et al. (2020)** for the hsp60 frameworks that make ECC species/cluster assignment possible.
- **The fastANI team (Jain et al.)** for species-level ANI confirmation.
- **The NCBI AMRFinderPlus team** for the reference gene catalog and mutation detection.
- **Torsten Seemann** for MLST, ABRicate, and decades of foundational tools.
- **The PubMLST / BIGSdb team** for the *Enterobacter cloacae* MLST scheme.
- **The CARD, ResFinder, ARG-ANNOT, MEGARes, VFDB, PlasmidFinder, and BacMet teams** for open resistance and virulence databases.
- **The mobileOG-db team** for the MGE database.
- **The Prodigal and DIAMOND teams** for gene prediction and fast alignment.
- **The Biopython team** for sequence parsing and QC statistics.
- **The ARGUS family contributors** for the shared accession-first architecture.
- **Every user who reports a bug, suggests a feature, or sends a genome.** You make the tool better.

> *"If we ever meet in person, the drinks are on me!" — Brown Beckley*

---

## 👥 Authors and Contact

**Brown Beckley** (Primary Developer)
- University of Ghana Medical School — Department of Medical Biochemistry
- 📧 brownbeckley94@gmail.com
- 🐙 GitHub: [bbeckley-hub](https://github.com/bbeckley-hub)
- LinkedIn: [@brownbeckley](https://www.linkedin.com/in/brown-beckley-190315319/)

**ESCAPE AMR / ARGUS Team**
- University of Ghana Medical School
- Surveillance resources at [argus-db.org](https://argus-db.org/)
- Developer guide: [ARGUS-GUIDE](https://github.com/bbeckley-hub/ARGUS-GUIDE)

**Contributions are welcome.** Open an issue, send a pull request, or share a report.

---

## 📄 License

### Core EnteroScope Code

The EnteroScope pipeline code (workflow engine, report generation, HTML templates, and Python modules) is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.

### Third-Party Tools

EnteroScope executes several external bioinformatics tools installed as Conda dependencies. Each tool is the property of its respective developers and is used under its own license.

---

<details>
<summary><b>🧾 Third-Party Tool Citations (Click to expand)</b></summary>
<br>

#### **MLST**
```bibtex
@software{seemann_mlst_2018,
  author = {Seemann, T.},
  title = {MLST: Scan contig files against traditional PubMLST typing schemes},
  year = {2018},
  publisher = {GitHub},
  url = {https://github.com/tseemann/mlst}
}
```

#### **PubMLST**
```bibtex
@article{jolley_pubmlst_2018,
  author = {Jolley, K. A. and Bray, J. E. and Maiden, M. C. J.},
  title = {Open-access bacterial population genomics: {BIGSdb} software, the {PubMLST.org} website and their applications},
  journal = {Wellcome Open Research},
  volume = {3},
  pages = {124},
  year = {2018},
  doi = {10.12688/wellcomeopenres.14826.1}
}
```

#### **ABRicate**
```bibtex
@software{seemann_abricate_2018,
  author = {Seemann, T.},
  title = {ABRicate: Mass screening of contigs for antimicrobial resistance and virulence genes},
  year = {2018},
  publisher = {GitHub},
  url = {https://github.com/tseemann/abricate}
}
```

#### **AMRFinderPlus**
```bibtex
@article{feldgarden_amrfinderplus_2021,
  author = {Feldgarden, M. et al.},
  title = {AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence},
  journal = {Scientific Reports},
  volume = {11},
  pages = {12728},
  year = {2021},
  doi = {10.1038/s41598-021-91456-0}
}
```

#### **fastANI**
```bibtex
@article{jain_fastani_2018,
  author = {Jain, C. and Rodriguez-R, L. M. and Phillippy, A. M. and Konstantinidis, K. T. and Aluru, S.},
  title = {High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries},
  journal = {Nature Communications},
  volume = {9},
  number = {1},
  pages = {5114},
  year = {2018},
  doi = {10.1038/s41467-018-07641-9}
}
```

#### **hsp60 typing — Sutton et al. (2018)**
```bibtex
@article{sutton_hsp60_2018,
  author = {Sutton, G. and Brinkac, L. and Clarke, T. H. and Fouts, D. E.},
  title = {Enterobacter hormaechei subsp. steigerwaltii and E. hormaechei subsp. hoffmannii: two new subspecies and reclassification of Enterobacter cloacae complex species},
  journal = {International Journal of Systematic and Evolutionary Microbiology},
  volume = {68},
  pages = {1102--1110},
  year = {2018},
  doi = {10.1099/ijsem.0.002636}
}
```

#### **hsp60 typing — Wu et al. (2020)**
```bibtex
@article{wu_hsp60_2020,
  author = {Wu, W. and Feng, Y. and Zong, Z.},
  title = {Precise species identification for Enterobacter cloacae complex: a genome-based study},
  journal = {mSystems},
  volume = {5},
  pages = {e00583-20},
  year = {2020},
  doi = {10.1128/mSystems.00583-20}
}
```

#### **mobileOG-db**
```bibtex
@article{brown_mobileogdb_2022,
  author = {Brown, C. L. and Mullet, J. and Hindi, F. and Stoll, J. E. and Gupta, S. and Choi, M. and Keenum, I. and Vikesland, P. and Pruden, A. and Zhang, L.},
  title = {mobileOG-db: a Manually Curated Database of Protein Families Mediating the Life Cycle of Bacterial Mobile Genetic Elements},
  journal = {Applied and Environmental Microbiology},
  volume = {88},
  number = {18},
  pages = {e00991-22},
  year = {2022},
  doi = {10.1128/aem.00991-22}
}
```

#### **Prodigal**
```bibtex
@article{hyatt_prodigal_2010,
  author = {Hyatt, D. et al.},
  title = {Prodigal: prokaryotic gene recognition and translation initiation site identification},
  journal = {BMC Bioinformatics},
  volume = {11},
  pages = {119},
  year = {2010},
  doi = {10.1186/1471-2105-11-119}
}
```

#### **DIAMOND**
```bibtex
@article{buchfink_diamond_2015,
  author = {Buchfink, B. and Xie, C. and Huson, D. H.},
  title = {Fast and sensitive protein alignment using DIAMOND},
  journal = {Nature Methods},
  volume = {12},
  pages = {59--60},
  year = {2015},
  doi = {10.1038/nmeth.3176}
}
```

#### **Biopython**
```bibtex
@article{cock_biopython_2009,
  author = {Cock, P. J. A. et al.},
  title = {Biopython: freely available Python tools for computational molecular biology and bioinformatics},
  journal = {Bioinformatics},
  volume = {25},
  number = {11},
  pages = {1422--1423},
  year = {2009},
  doi = {10.1093/bioinformatics/btp163}
}
```

#### **BacMet**
```bibtex
@article{pal_bacmet_2014,
  author = {Pal, C. and Bengtsson-Palme, J. and Rensing, C. and Kristiansson, E. and Larsson, D. G. J.},
  title = {BacMet: antibacterial biocide and metal resistance genes database},
  journal = {Nucleic Acids Research},
  volume = {42},
  pages = {D737--D743},
  year = {2014},
  doi = {10.1093/nar/gkt1252}
}
```

#### **PlasmidFinder**
```bibtex
@article{carattoli_plasmidfinder_2014,
  author = {Carattoli, A. et al.},
  title = {In silico detection and typing of plasmids using PlasmidFinder and plasmid multilocus sequence typing},
  journal = {Antimicrobial Agents and Chemotherapy},
  volume = {58},
  number = {7},
  pages = {3895--3903},
  year = {2014},
  doi = {10.1128/AAC.02412-14}
}
```

#### **VFDB**
```bibtex
@article{chen_vfdb_2012,
  author = {Chen, L. et al.},
  title = {VFDB 2012 update: toward the genetic diversity and molecular evolution of bacterial virulence factors},
  journal = {Nucleic Acids Research},
  volume = {40},
  pages = {D641--D645},
  year = {2012},
  doi = {10.1093/nar/gkr989}
}
```

#### **CARD**
```bibtex
@article{mcarthur_card_2013,
  author = {McArthur, A. G. et al.},
  title = {The comprehensive antibiotic resistance database},
  journal = {Antimicrobial Agents and Chemotherapy},
  volume = {57},
  number = {7},
  pages = {3348--3357},
  year = {2013},
  doi = {10.1128/AAC.00419-13}
}
```

#### **ResFinder**
```bibtex
@article{florensa_resfinder_2022,
  author = {Florensa, A. F. et al.},
  title = {ResFinder -- an open online resource for identification of antimicrobial resistance genes in next-generation sequencing data and prediction of phenotypes from genotypes},
  journal = {Microbial Genomics},
  volume = {8},
  number = {1},
  pages = {000748},
  year = {2022},
  doi = {10.1099/mgen.0.000748}
}
```

</details>

---

<details>
<summary><b>🤖 AI Disclosure (Click to expand)</b></summary>
<br>

EnteroScope is developed with the assistance of AI tools, and we believe in being transparent about it.

**How we use AI:**

- **Code drafting and refactoring.** AI assistants help generate initial implementations, suggest refactors, and catch patterns we might miss.
- **Documentation.** Some prose in this README, module docstrings, and the HTML report text has been drafted with AI assistance and subsequently edited by human authors.
- **Testing scaffolds.** AI helps write boilerplate tests and mock fixtures.

**What we do NOT do:**

- **We do not ship code we do not understand.** Every line that lands in the repository has been reviewed by at least one human author.
- **We do not ship code we cannot debug.** If a bug appears in code you cannot reason about, that is a bug in the process, not a feature.
- **We do not use AI for scientific claims.** Biological interpretations, thresholds, and validation calls are made by the human authors based on peer-reviewed literature and reference strains.
- **We do not train models on your data.** EnteroScope is a local tool. Nothing runs through a third-party service. Your genomes stay on your machine.

**Responsibility:**

The authors of EnteroScope take **full responsibility** for the correctness, behaviour, and safety of the released code. AI is a productivity tool in our hands, not an author on our paper. If something in EnteroScope is wrong, the fault is ours — not the tools we used to write it.

</details>

---

<div align="center">

## 🚀 Ready to accelerate your ECC surveillance?

| **Choose Your Platform** | |
|---|---|
| 🖥️ **Command Line** | For high-throughput, local analysis |
| 🌐 **EnteroScope Web** | For non-bioinformaticians – [https://eskape.bio](https://eskape.bio) |
| 🧬 **ENTROPY** | For browser-based genome retrieval – [https://argus-db.org/entropy](https://argus-db.org/entropy) |

[![Get Started CLI](https://img.shields.io/badge/GET_STARTED_CLI-Now-green?style=for-the-badge&logo=github)](https://github.com/bbeckley-hub/enteroscope#-quick-start-cli)
[![Try Web Version](https://img.shields.io/badge/TRY_WEB_VERSION-Here-blue?style=for-the-badge&logo=html5)](https://eskape.bio)
[![Explore ENTROPY](https://img.shields.io/badge/EXPLORE_ENTROPY-Here-0f766e?style=for-the-badge&logo=databricks)](https://argus-db.org/entropy)
[![Report Issue](https://img.shields.io/badge/REPORT_ISSUE-Here-red?style=for-the-badge&logo=github)](https://github.com/bbeckley-hub/enteroscope/issues)

**From days to minutes. From fragmented to integrated. From data to insights.**

*EnteroScope: precision surveillance for the *Enterobacter cloacae* complex.*

⭐ **If you find this tool useful, please star the repository!** ⭐

*Join the fight against antimicrobial resistance.*

Antimicrobial resistance is one of the most significant global health threats of our time. We invite researchers, clinicians, and public-health professionals to collaborate with us — share regional epidemiological data, validate the pipeline on your own genomes, and help expand the ARGUS family.

**Together, we can improve global AMR surveillance and build better treatment strategies.**

</div>
