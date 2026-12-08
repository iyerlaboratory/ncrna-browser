# Zebrafish ncRNA Browser

A static, UCSC-style browser for non-coding RNA genes in three zebrafish assemblies:
GRCz11 (`z11`), GRCz12tu (`tu`) and the AB-strain assembly (`ab`). Pick a genome and a gene to see
its location, genomic context, sequence, Cas9 guides, morpholino tiles, secondary structure,
single-cell expression and human sequence matches.

## Contents

| Path | What it is |
|---|---|
| `index.html` | Front page: forwards to `site/` (keeps gene links such as `#ab-n123`), so a GitHub Pages site opens straight into the browser. |
| `site/index.html` | The whole web page (inline JS/CSS). It reads JSON from `site/data/`. |
| `site/MANIFEST.sha256` | Checksums of the data files the page expects. |
| `prep_browser_data.py` | Gene table + sequence shards (`genes.json`, `seq_N.json`) from an NCBI Datasets download. |
| `prep_guides.py`, `gcount.c` | SpCas9 NGG guides per gene with genome-wide site counts (`gd_N.json`). |
| `prep_mo.py`, `mocount.c` | Morpholino 25-mer tiles with transcriptome hit counts (`mo_N.json`). |
| `prep_orth.py` | Smith-Waterman match to human ncRNAs (`orth.json`). |

The data folder `site/data/` (~210 MB, 461 JSON files) is included. It was built with the scripts
above from the NCBI RefSeq downloads (GCF_000002035.6, GCF_049306965.1, GCF_052040795.2).

## Website

With GitHub Pages enabled (branch `main`, folder `/ (root)`), the browser is at
https://iyerlaboratory.github.io/ncrna-browser/

## Run locally

```bash
python3 -m http.server 8000 --directory site
```

then open http://localhost:8000.

Compile the C helpers with `cc -O2 -o gcount gcount.c` and `cc -O2 -o mocount mocount.c`.
