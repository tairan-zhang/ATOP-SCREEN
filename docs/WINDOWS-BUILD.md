# Build ATOP-SCREEN on Windows 11 x64

These steps are for contributors building from `main`. For an existing installer, see the [English](INSTALL.md#windows-11-x64) or [Chinese](INSTALL.zh-CN.md#windows-11-x64) installation guide.

## Build host

Use a native x64 PowerShell session, Git, Node.js 22.17.0 with npm 10.9.2, Python 3.12, Rtools45 with GCC 14.2, and Windows tar. Keep the checkout in a short writable path. Allow several GB for dependencies, intermediate files and the installer. The build downloads dependencies. The finished application bundles the tools it uses.

Run the following from the repository root. Set the Rtools paths for this shell only if they are not already available. Adjust the two paths if Rtools is installed elsewhere.

~~~powershell
$env:Path = "C:\rtools45\x86_64-w64-mingw32.static.posix\bin;C:\rtools45\usr\bin;$env:Path"
Get-Command g++.exe, make.exe, tar.exe, python.exe
npm.cmd ci --no-audit --no-fund
npm.cmd run check:version
npm.cmd run typecheck
npm.cmd test
~~~

## Prepare the pinned runtime

The [R source archive](DEVELOPMENT.md#locked-r-sources) supplies files excluded from Git. The restore step checks all 203 source hashes in [SHA256SUMS](../packaging/sources/SHA256SUMS). The build also checks the [Windows downloads](../packaging/locks/windows-inputs.json). Verified files may be placed in `.cache/downloads` under the original file names before the build.

~~~powershell
New-Item -ItemType Directory -Force .cache | Out-Null
$archive = ".cache\ATOP-SCREEN-0.1.3-r-sources.tar"
curl.exe -fL "https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.3/ATOP-SCREEN-0.1.3-r-sources.tar" -o $archive
if ($LASTEXITCODE) { throw "Source download failed" }
tar.exe -xf $archive
if ($LASTEXITCODE) { throw "Source extraction failed" }
npm.cmd run runtime:win
if ($LASTEXITCODE) { throw "Runtime preparation failed" }
node scripts/package-windows.cjs check
~~~

Start with a clean `packaging/runtime/windows-x64` directory. The runtime step stages R, restores locked packages, builds the x64 engine and MAGeCK RRA, and writes the Windows manifest and file hashes. Logs for individual R packages are in `.cache/install`. Set `ATOP_BUILD_JOBS` to limit concurrent package builds. Development mode uses the staged runtime via `npm.cmd run dev`.

## Verify and package

~~~powershell
npm.cmd run package:win
if ($LASTEXITCODE) { throw "Unpacked build failed" }
$version = (Get-Content VERSION -Raw).Trim()
$release = Join-Path $PWD "release\$version"
$unpacked = Join-Path $release "win-unpacked"
$atop = Join-Path $unpacked "resources\atop"
$runtime = Join-Path $atop "runtime\R\bin\Rscript.exe"
& $runtime --vanilla tests/runtime-check.R $atop
if ($LASTEXITCODE) { throw "Runtime verification failed" }
~~~

Launch `ATOP SCREEN.exe` in `win-unpacked`. Exercise project creation, import, save, reopen and figure export with disposable data. Close the application before packaging.

~~~powershell
npm.cmd run package:win:nsis
if ($LASTEXITCODE) { throw "Installer build failed" }
$installer = Join-Path $release "ATOP-SCREEN-$version-windows-x64-setup.exe"
Get-FileHash $installer -Algorithm SHA256
Get-Content "$installer.sha256"
Get-AuthenticodeSignature $installer
~~~

The English wizard installs the complete application per user. Use the wizard for custom paths containing spaces. The build commands do not publish assets. Keep the generated runtime and release directory outside version control.

## Desktop checks

The Windows integration tests use Playwright 1.62.1 and Python openpyxl on the test host. Install them in a separate test environment and make Playwright available to Node through `NODE_PATH`. Use a new disposable folder for every run. Only file picker selections are supplied by the test harness.

~~~powershell
$exe = Join-Path $unpacked "ATOP SCREEN.exe"
$qa = Join-Path $env:TEMP ("atop-qa-" + [guid]::NewGuid())
python -X utf8 tests/windows-inputs.py "$qa\inputs"
node tests/windows-ui.cjs $exe "$qa\project" "$qa\inputs" full 1
node tests/windows-ui.cjs $exe "$qa\project" "$qa\inputs" reopen 2
foreach ($scale in 1, 1.25, 1.5) {
    node tests/windows-ui.cjs $exe "$qa\layout-$scale" "$qa\inputs" responsive $scale
    if ($LASTEXITCODE) { throw "Layout test failed at $scale" }
}
~~~

Repeat the checks against the installed executable with a fresh test directory. Before distribution, verify installation, offline cold start after reboot, project retention across upgrades and uninstall, and window movement between displays with different Windows scale settings on a clean standard-user machine. The process-scale tests above cannot exercise physical monitor changes.
