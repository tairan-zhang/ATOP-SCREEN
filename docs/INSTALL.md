# Install ATOP-SCREEN on macOS or Windows

[macOS](#macos) · [Windows 11 x64](#windows-11-x64) · [中文安装指南](INSTALL.zh-CN.md)

The repository contains the 0.1.6 source. Check the version of the installer before comparing results or reopening an older analysis.

## macOS

1. In **Apple menu → About This Mac**, check the chip and macOS version. The installer requires Apple silicon (M-series) and macOS 14 or later.
2. [Download the macOS disk image](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.5/ATOP-SCREEN-0.1.5-macos-arm64.dmg).
3. Double-click the DMG and drag **ATOP SCREEN** onto **Applications** in the same window.
4. Eject the disk image. In Finder, open **Applications → ATOP SCREEN**.

The app includes the R runtime, C++ permutation engine, pathway-analysis packages and MAGeCK RRA with Python. You can run the analysis offline after downloading the app and your input files.

### First launch

The public **v0.1.5** DMG is ad hoc signed and has not been notarized by Apple. Only open it if you trust the source. Download the DMG and [matching SHA-256 file](https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.5/ATOP-SCREEN-0.1.5-macos-arm64.dmg.sha256) from the [same release](https://github.com/tairan-zhang/ATOP-SCREEN/releases/tag/v0.1.5). To check the DMG saved in Downloads, run this optional command in Terminal.

```sh
shasum -a 256 "$HOME/Downloads/ATOP-SCREEN-0.1.5-macos-arm64.dmg"
```

Compare the first 64 characters with the checksum file. For this release the expected SHA-256 is `39f35eedb183e0c24c4914850413192abf92543688331b50cc7d92ee04d70553`. A match confirms file integrity. It does not establish that the app is safe.

1. Try opening the copy in Applications once. If macOS cannot verify the developer, dismiss that alert.
2. If you trust the verified copy, open **Apple menu → System Settings → Privacy & Security**. Scroll to **Security**, find the notice for **ATOP SCREEN**, then click **Open Anyway**.
3. Authenticate if asked and confirm **Open**. Next time, use Applications as usual.

If the option is missing, try opening the installed copy again, then return to Privacy & Security. On a managed Mac, contact your administrator. Leave system-wide protections enabled. If the checksum differs, the app appears damaged, or macOS reports a threat, stop and check the download source. [Apple’s guidance](https://support.apple.com/en-us/102445)

## Windows 11 x64

The Windows x64 build is an unsigned candidate. The [Releases page](https://github.com/tairan-zhang/ATOP-SCREEN/releases) has no Windows installer for this build. If you need to build it yourself, follow the [Windows build guide](WINDOWS-BUILD.md).

1. If you received the candidate, check its source and compare its SHA-256 with the matching checksum. In PowerShell, use `Get-FileHash .\ATOP-SCREEN-0.1.6-windows-x64-setup.exe -Algorithm SHA256` from the download folder. Stop if the checksum differs, you cannot confirm the source, or Windows blocks the file or reports a threat. Keep system protections enabled.
2. Close any running copy of ATOP SCREEN. In the English setup wizard choose **Only for me**, then review **Choose Install Location** and select **Install**. Keep the application folder separate from your projects.
3. Open **ATOP SCREEN** from Start and choose a project folder. The full installation includes R, the compiled engine, Python and MAGeCK RRA.
4. Use **Ctrl+B** for the sidebar and **Ctrl+Alt+I** for the inspector. On a small screen press **Esc** to dismiss the floating inspector. Page controls are below the table.

To uninstall, close the app and choose **Settings → Apps → Installed apps → ATOP SCREEN → Uninstall**. Back up projects before upgrading or removing the application.

## Working with 0.1.6

For new analyses, the minimum guide count defaults to zero. A gene still needs at least one eligible observation. The default permutation budget is 100,000 for gene tests and for fixed-count pathway enrichment. Use the saved settings and original version when reproducing an earlier run.

## Run the example

1. [Save the example count table](https://raw.githubusercontent.com/tairan-zhang/ATOP-SCREEN/v0.1.5/packaging/container/example-counts.tsv) as `example-counts.tsv`.
2. Choose a project folder and select **Create Project**. In **Screen analysis → Analyze Counts**, click **Choose data file** and select the saved table. Map the sgRNA identifier to `guide` and the gene identifier to `gene`.
3. Choose **Shared baseline** under **LFC comparison**. Select `E1`, `E2`, `E3` under **Endpoint / treatment counts** and `T0` under **Baseline / control counts**.
4. Select **Run MAGeCK RRA** if you want its results alongside ATOP, then choose **Start analysis**.
5. Open **Screen analysis → Screen Results** to see the guide and gene tables. Under **Visualization**, select a gene plot and render the figure. You can save it as SVG, PNG or PDF.

For your own screen, import a CSV, TSV, TXT or XLSX count table. Use unique sgRNA identifiers and nonnegative integer read counts. To analyze pathways, supply a GMT file whose gene identifiers match the target-gene column.
