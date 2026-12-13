# ATOP-SCREEN

Analyze and visualize CRISPR screens locally on **Windows 11 x64** or **macOS 14+ (Apple silicon)**. Both installers include R, Python and all required packages.

[Installation guide](docs/INSTALL.md) · [中文安装指南](docs/INSTALL.zh-CN.md) · [Latest release](https://github.com/tairan-zhang/ATOP-SCREEN/releases/latest)

## Download 0.1.6

| Platform | Installer | Install |
|---|---|---|
| Windows 11 x64 | [Windows EXE](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.6/ATOP-SCREEN-0.1.6-windows-x64-setup.exe) · [SHA-256](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.6/ATOP-SCREEN-0.1.6-windows-x64-setup.exe.sha256) | Choose **Only for me** → **Next** → **Install**. |
| macOS 14+ (Apple silicon) | [Mac DMG](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.6/ATOP-SCREEN-0.1.6-macos-arm64.dmg) · [SHA-256](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.6/ATOP-SCREEN-0.1.6-macos-arm64.dmg.sha256) | Drag **ATOP SCREEN** to **Applications**. |

The Windows installer is unsigned. The Mac app is ad hoc signed and not notarized. See [first launch](docs/INSTALL.md#first-launch) for help.

## Workspace

Choose the project in the sidebar to switch projects. Drag panel or column dividers to set their width, or double-click a divider to return to automatic sizing. On narrow windows the sidebar collapses and the inspector can float above the table. Press **Esc** to close it. Use **Rows per page** below the table to choose a page size.

## Analyze a screen

1. Open a project and choose **Analyze counts**. Import a table with one row per sgRNA, a guide ID, a target gene and one raw-count column per sample.
2. Select the endpoint and baseline columns. Use **Matched pairs** for known pairs, **Shared baseline** for several endpoints measured against a single starting sample, or **Ratio of group means** for independent groups, including unequal group sizes.
3. Choose **Start analysis**. ATOP ranks the guide effects within each gene and averages the upper and lower two-thirds separately, rounding the retained count up. A guide-label permutation test and Benjamini–Hochberg adjustment are applied separately to each direction. An optional concordance filter (NCS) acts before ranking when replicate contrasts are available.
4. Inspect the guide and gene tables or render a count, ranking or volcano plot. For pathway analysis, choose **Enrich pathways**, select a GMT file with identifiers matching the count table, and run GSEA. Figures export as SVG, PNG and PDF.

Try the [small example count matrix](packaging/container/example-counts.tsv) with `E1`, `E2` and `E3` as endpoints and `T0` as the shared baseline.

## Reproducing an analysis

Version **0.1.6** defaults to 100,000 permutations for gene tests and fixed-count pathway enrichment. The minimum guide count defaults to zero. Genes need at least one retained guide.

ATOP-SCREEN includes R **4.6.1**, Bioconductor **3.23** and MAGeCK **0.5.9.5**. Saved analysis settings record the ATOP-SCREEN version, sample mapping, guide filters, Top-N rule, permutation count, seed, permutation engine and input checksum. Keep these settings with the count matrix to reproduce a run. See the [R lockfile](renv.lock), [macOS runtime manifest](packaging/runtime-manifest.json) and [developer build instructions](docs/DEVELOPMENT.md).

[Software citations](docs/CITATIONS.md) · [分析设置与复现](docs/REPRODUCIBILITY.zh-CN.md)

## Source

[macOS 0.1.6](https://github.com/tairan-zhang/ATOP-SCREEN/tree/v0.1.6) · [Windows 0.1.6](https://github.com/tairan-zhang/ATOP-SCREEN/tree/60e6e5ab0329f52fc5bfdad0b5fa0a3bb7e14070) · [Windows build guide](docs/WINDOWS-BUILD.md)

[R/C++ analysis engine](packages/analysis-engine) · [Electron desktop process](electron) · [React interface](web/src)

## License

[GPL-3.0](LICENSE). The bundled [Glisse 1.0.2 components](web/vendor/glisse/LICENSE) retain their upstream license.
