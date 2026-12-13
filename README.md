# ATOP-SCREEN

ATOP-SCREEN analyzes CRISPR screen count matrices on your Mac. It ranks genes for enrichment and depletion using Adaptive Top-N scoring and directional permutation tests. From a gene-level result, you can inspect individual sgRNA counts, compare MAGeCK RRA results, or explore pathways with GSEA.

**[Download ATOP-SCREEN 0.1.6 for Mac (Apple silicon, DMG)](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.6/ATOP-SCREEN-0.1.6-macos-arm64.dmg)** · [SHA-256](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.6/ATOP-SCREEN-0.1.6-macos-arm64.dmg.sha256) · [Release](https://github.com/tairan-zhang/ATOP-SCREEN/releases/tag/v0.1.6) · [Installation and first analysis](docs/INSTALL.md) · [中文安装指南](docs/INSTALL.zh-CN.md)

## Install and open on Mac

1. Use an **Apple silicon Mac with macOS 14 or later**. Download the DMG above, open it, and drag **ATOP SCREEN** to **Applications**. Eject the disk image.
2. Open **Finder → Applications → ATOP SCREEN**. R, the required packages, Python and MAGeCK are included. No terminal setup or separate runtime installation is needed.
3. If macOS cannot verify the developer, dismiss the alert. This build is ad hoc signed and has not been notarized by Apple. Only if you trust the download and have [verified the DMG](docs/INSTALL.md#first-launch), go to **System Settings → Privacy & Security → Security**, find **ATOP SCREEN** and choose **Open Anyway**. Confirm when prompted.

If macOS reports damage or malware, stop. See [First launch](docs/INSTALL.md#first-launch) or [中文首次打开说明](docs/INSTALL.zh-CN.md#首次打开).

## Analyze a screen

1. Open a project and choose **Analyze counts**. Import a table with one row per sgRNA, a guide ID, a target gene and one raw-count column per sample.
2. Select the endpoint and baseline columns. Use **Matched pairs** for known pairs, **Shared baseline** for several endpoints measured against a single starting sample, or **Ratio of group means** for independent groups, including unequal group sizes.
3. Choose **Start analysis**. ATOP ranks the guide effects within each gene and averages the upper and lower two-thirds separately, rounding the retained count up. A guide-label permutation test and Benjamini–Hochberg adjustment are applied separately to each direction. An optional concordance filter (NCS) acts before ranking when replicate contrasts are available.
4. Inspect the guide and gene tables or render a count, ranking or volcano plot. For pathway analysis, choose **Enrich pathways**, select a GMT file with identifiers matching the count table, and run GSEA. Figures export as SVG, PNG and PDF.

Try the [small example count matrix](packaging/container/example-counts.tsv) with `E1`, `E2` and `E3` as endpoints and `T0` as the shared baseline.

## Reproducing an analysis

ATOP-SCREEN **0.1.6** includes R **4.6.1**, Bioconductor **3.23** and MAGeCK **0.5.9.5**. Saved analysis settings record the ATOP-SCREEN version, sample mapping, guide filters, Top-N rule, permutation count, seed, permutation engine and input checksum. Keep these settings with the count matrix to reproduce a run. See the [R lockfile](renv.lock), [runtime manifest](packaging/runtime-manifest.json) and [developer build instructions](docs/DEVELOPMENT.md).

## Source

[R/C++ analysis engine](packages/analysis-engine) · [Electron desktop process](electron) · [React interface](web/src)

## License

[GPL-3.0](LICENSE). The bundled [Glisse 1.0.2 components](web/vendor/glisse/LICENSE) retain their upstream license.
