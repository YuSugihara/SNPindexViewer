# SNPindexViewer

[![GitHub Pages](https://img.shields.io/badge/Viewer-Live%20Web%20App-0f766e.svg)](https://yusugihara.github.io/SNPindexViewer/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

An interactive, unified workbench for exploring **[MutMap](https://github.com/YuSugihara/MutMap)**, **MutMap+**, and **[QTL-seq](https://github.com/YuSugihara/QTL-seq)** results — both **100% client-side in your browser (GitHub Pages)** and as a **zero-dependency local Python CLI** (`snpindex-viewer`).

[![SNPindexViewer interactive demo (QTL-seq)](assets/demo_qtlseq.gif)](https://yusugihara.github.io/SNPindexViewer/)

---

## Key Features

- **Unified Auto-Detection (MutMap, MutMap+, QTL-seq v3 & v2)**: Drop an entire `OUT_DIR/`, a `.zip` archive, or individual output files; `SNPindexViewer` automatically identifies the pipeline and schema from `summary.json` or column structure.
- **Okabe-Ito Publication Plots**: Genome-wide Manhattan overview (`Other (N)` contig summary) and interactive single-chromosome explorer with wheel zoom, drag-to-brush zoom, pan controls, `>p95` peak highlight, and `HIGH` (`×`) / `MODERATE` (`+`) impact markers.
- **Pixel-Aligned GFF3 / GTF Gene Structure Track**: Displays gene density genome-wide and packed exon/CDS models with strand orientation and causal variant guide pins when zoomed below `8 Mb`. Supports browser `.gff3` / `.gff3.gz` / `.gtf` loading and fast lazy region streaming in local CLI mode.
- **Live Sliding-Window Reanalysis ($O(N + W)$)**: Interactively tune window size (`kb`), step size (`kb`), depth bounds, INDEL inclusion, and variant impacts with instant candidate region detection.
- **Candidate Regions & Annotated Variant Tables**: Click any candidate interval or variant row to zoom directly to the locus; filter by impact, significance (`p99` / `p95`), type (`snp` / `indel`), or free-text search (`gene`, `effect`, `HGVS`).
- **QC & Auto-Parameter Dashboard**: Inspect v3 diagnostics, `parameters_requested` vs `parameters_resolved` rationales, copy-pasteable `reproducible_command`, VCF filter breakdown, FASTQ trimming stats, and BAM alignment/coverage metrics.
- **Publication & Offline Exports**: Download 2× PNG, vector SVG, filtered CSV/TSV, sliding-window TSV, IGV `.igv` tracks, or a **single self-contained offline HTML report**.

---

## Usage

### 1. Web App (GitHub Pages — Zero Server Uploads)

Open **[https://yusugihara.github.io/SNPindexViewer/](https://yusugihara.github.io/SNPindexViewer/)** in your browser:

1. Drag and drop your `MutMap` or `QTL-seq` output directory (`OUT_DIR/`), `.zip` archive, or files (`tables/snp_index.tsv`, optional `tables/sliding_window.tsv`, `summary.json`, `qc/qc_metrics.json`, `candidates/`, `.gff3.gz`).
2. Or click either bundled **real rice v3 benchmark demo**:
   - **MutMap `Hit1917-pl1`** (Chr 10 pale-green *CAO* causal mutation + 854 Chr 10 GFF3 genes)
   - **QTL-seq `Nortai × Hitomebore RIL`** (Chr 6 rice blast resistance QTL + 683 Chr 6 GFF3 genes)

### 2. Local CLI (`snpindex-viewer`)

Run directly from a local checkout or editable install (requires only Python >= 3.9, zero third-party packages):

```bash
git clone https://github.com/YuSugihara/SNPindexViewer.git
cd SNPindexViewer
pip install -e .

# Launch directly on any MutMap or QTL-seq output directory
snpindex-viewer /path/to/results_mutmap

# Optionally pass a GFF3/GTF explicitly (otherwise auto-detected from summary.json)
snpindex-viewer /path/to/results_qtlseq --gff /path/to/genes.gff3.gz

# Or generate a standalone offline HTML report without starting a server
snpindex-viewer /path/to/results_qtlseq --gff /path/to/genes.gff3.gz --export-html report.html
```

---

## Deploying to GitHub Pages

1. Push `SNPindexViewer` to GitHub (`main` branch).
2. Under **Settings → Pages**, set **Source** to **Deploy from a branch** → `main` / `(root)`.
3. `.nojekyll` is included so all static assets deploy directly without a build step.

---

## Citation

If you use **MutMap**, **QTL-seq**, or **SNPindexViewer**, please cite:

- Yu Sugihara, Lester Young, Hiroki Yaegashi, Satoshi Natsume, Daniel J. Shea, Hiroki Takagi, Helen Booker, Hideki Innan, Ryohei Terauchi, Akira Abe (2022). [High performance pipeline for MutMap and QTL-seq](https://doi.org/10.7717/peerj.13170). *PeerJ*, 10:e13170.
- Akira Abe et al. (2012). [Genome sequencing reveals agronomically important loci in rice using MutMap](https://www.nature.com/articles/nbt.2095). *Nature Biotechnology*, 30:174–179.
- Hiroki Takagi et al. (2013). [QTL-seq: rapid mapping of quantitative trait loci in rice by whole genome resequencing of DNA from two bulked populations](https://doi.org/10.1111/tpj.12105). *The Plant Journal*, 74:174–183.

---

## Development Note
SNPindexViewer was developed with AI-assisted coding tools. All visualization logic, interactive reanalysis calculations, unit tests, and benchmark validations on published rice WGS datasets were reviewed and verified by the author.
