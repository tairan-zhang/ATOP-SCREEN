"""Verify the Apple Silicon MAGeCK environment against its explicit Conda lock."""
import argparse
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urldefrag, urlsplit


def explicit_archives(lockfile):
    lines = [line.strip() for line in lockfile.read_text().splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if not lines or lines[0] != "@EXPLICIT":
        raise ValueError(f"Expected an explicit Conda lock in {lockfile}")
    archives = {}
    for line in lines[1:]:
        url, digest = urldefrag(line)
        source = urlsplit(url)
        if (source.scheme != "https" or not source.netloc
                or not re.fullmatch(r"(?:[a-f0-9]{32}|[a-f0-9]{64})", digest)):
            raise ValueError(f"Invalid archive entry in {lockfile}: {line}")
        if url in archives:
            raise ValueError(f"Duplicate archive in {lockfile}: {url}")
        archives[url] = digest
    if not archives:
        raise ValueError(f"No package archives in {lockfile}")
    return archives


def verify_conda_metadata(runtime, archives):
    installed = {}
    for file in sorted((runtime / "conda-meta").glob("*.json")):
        record = json.loads(file.read_text())
        url = record["url"]
        if url in installed:
            raise ValueError(f"Duplicate installed Conda archive: {url}")
        installed[url] = record

    for url, digest in archives.items():
        archive = Path(urlsplit(url).path)
        record = installed.get(url)
        if record is None:
            raise ValueError(f"Locked Conda package is missing: {archive.name}")
        expected_stem = f'{record["name"]}-{record["version"]}-{record["build"]}'
        digest_field = "md5" if len(digest) == 32 else "sha256"
        if (record["fn"] != archive.name or record["subdir"] != archive.parent.name
                or archive.name not in (f"{expected_stem}.conda", f"{expected_stem}.tar.bz2")
                or record.get(digest_field) != digest):
            raise ValueError(f"Installed Conda metadata differs from the lock: {archive.name}")
    unexpected = sorted(set(installed) - archives.keys())
    if unexpected:
        names = [Path(urlsplit(url).path).name for url in unexpected]
        raise ValueError(f"Conda packages outside the lock: {', '.join(names)}")
    return installed.values()


def verify_mageck_runtime(runtime, lockfile, manifest):
    archives = explicit_archives(lockfile)
    records = verify_conda_metadata(runtime, archives)
    mageck = [record for record in records if record["name"] == "mageck"]
    if len(mageck) != 1:
        raise ValueError("The Conda environment must contain one MAGeCK package.")
    record = mageck[0]
    expected = manifest["version"]
    if (record["version"], record["build"], record["subdir"]) != (expected, manifest["build"], "osx-arm64"):
        raise ValueError("MAGeCK Conda metadata differs from the pinned Apple Silicon build.")
    binaries = runtime / "bin"
    actual = subprocess.check_output([binaries / "python", "-IB", binaries / "mageck", "--version"], text=True).strip()
    if actual != expected:
        raise ValueError(f"MAGeCK reports {actual}, expected {expected}.")
    print(f"Verified MAGeCK {actual} and {len(archives)} locked Conda packages.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runtime", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    try:
        manifest = json.loads((root / "packaging/runtime-manifest.json").read_text())["mageck"]
        verify_mageck_runtime(args.runtime, root / manifest["condaLock"], manifest)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")
