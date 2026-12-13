# Build ATOP-SCREEN from source

[Windows 11 x64](WINDOWS-BUILD.md) · [macOS 14+ (Apple silicon)](#macos) · [Prebuilt installers](INSTALL.md)

Use Node.js 22.17 and npm 10.9.2. On either platform, run `npm run check:version`, `npm run typecheck` and `npm test` after `npm ci`.

## macOS

Install the Xcode Command Line Tools before building the Mac app.

```sh
git clone --branch main https://github.com/tairan-zhang/ATOP-SCREEN.git
cd ATOP-SCREEN
npm ci
bash scripts/provision-macos-runtime.sh
scripts/packaged-rscript-macos-arm64.sh scripts/build-macos-cpp-engine.R
```

Launch the desktop during development:

```sh
export ATOP_RSCRIPT="$PWD/packaging/runtime/macos-arm64/runtime/R.framework/Resources/bin/Rscript"
npm run dev
```

Build the Mac installer in `release/0.1.6/`:

```sh
CSC_IDENTITY_AUTO_DISCOVERY=false npm run package:mac -- --publish never
codesign --verify --deep --strict "release/0.1.6/mac-arm64/ATOP SCREEN.app"
```

The runtime provisioning script uses a versioned dependency image with a pinned SHA-256. It also accepts the local image path. Builds verify the R and MAGeCK dependencies against their locks, check the macOS target, and apply an ad hoc signature.

## Locked R sources

To restore the R library or build the [analysis container](REPRODUCIBILITY.zh-CN.md), download the pinned R source archive. It is stored with the v0.1.3 release and is checked against the hashes in this checkout.

```sh
curl --fail --location --remote-name \
  https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/v0.1.3/ATOP-SCREEN-0.1.3-r-sources.tar
tar -xf ATOP-SCREEN-0.1.3-r-sources.tar
(cd packaging/sources && shasum -a 256 -c SHA256SUMS)
```

With R 4.6.1, restore the locked dependencies to a dedicated library with `Rscript --vanilla scripts/restore-r-runtime.R --library=/absolute/path/to/library`.

The [R lockfile](../renv.lock), [runtime manifest](../packaging/runtime-manifest.json) and [MAGeCK lock](../packaging/locks/mageck-osx-arm64.txt) record the bundled versions and sources.
