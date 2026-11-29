"""Prepare the pinned Apple Silicon runtime in a checkout."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import plistlib
import shutil
import stat
import subprocess
import tempfile


RELEASE = "0.1.3"
IMAGE_SHA256 = "1a5eb118130934920db96d001aa5ee4c3c043a7603dce4b7605bc922b284e0ab"
IMAGE_URL = (
    "https://github.com/tairan-zhang/ATOP-SCREEN/releases/download/"
    f"v{RELEASE}/ATOP-SCREEN-{RELEASE}-macos-arm64.dmg"
)
COMPONENTS = ("runtime", "mageck")
STATE = ".atop-provision"


def run(*args):
    subprocess.run(args, check=True)


def verify_image(image):
    checksum = hashlib.sha256()
    with image.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            checksum.update(chunk)
    if checksum.hexdigest() != IMAGE_SHA256:
        raise ValueError(f"SHA-256 mismatch for {image}")


def stage_components(image, staging):
    scratch = Path(tempfile.mkdtemp(prefix="atop-macos-runtime."))
    mountpoint = None
    try:
        if image is None:
            image = scratch / "runtime.dmg"
            run(
                "curl", "--fail", "--location", "--silent", "--show-error", "--retry", "3",
                "--connect-timeout", "30", "--speed-time", "60", "--speed-limit", "1024",
                "--output", image, IMAGE_URL,
            )
        verify_image(image)
        volume = plistlib.loads(subprocess.check_output(
            ["hdiutil", "attach", image, "-readonly", "-nobrowse", "-plist"]
        ))
        mountpoint = next(Path(entity["mount-point"]) for entity in volume["system-entities"]
                          if "mount-point" in entity)
        resources = mountpoint / "ATOP SCREEN.app/Contents/Resources/atop"
        for name in COMPONENTS:
            run("ditto", resources / name, staging / name)
    finally:
        if mountpoint is not None:
            run("hdiutil", "detach", mountpoint)
        shutil.rmtree(scratch)


def directory_identity(path, device):
    info = path.lstat()
    if not stat.S_ISDIR(info.st_mode) or info.st_dev != device:
        raise ValueError(f"Expected a runtime directory at {path}")
    return info.st_ino


def publish_components(destination, state, device):
    receipt = json.loads((state / "receipt.json").read_text())
    if receipt["imageSHA256"] != IMAGE_SHA256:
        raise ValueError("The saved provisioning receipt belongs to a different release image.")
    remaining = []
    for name in COMPONENTS:
        staged = state / name
        installed = destination / name
        if os.path.lexists(installed):
            if os.path.lexists(staged) or directory_identity(installed, device) != receipt["components"][name]:
                raise ValueError(f"Existing {name} directory does not belong to this provisioning run.")
            continue
        if directory_identity(staged, device) != receipt["components"][name]:
            raise ValueError(f"The staged {name} directory no longer matches its provisioning receipt.")
        remaining.append((staged, installed))
    for staged, installed in remaining:
        os.rename(staged, installed)
    with tempfile.TemporaryDirectory(prefix=f"{STATE}-done.", dir=destination) as temporary:
        os.rename(state, Path(temporary) / "completed")


def provision(destination, image):
    with (destination / f"{STATE}.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError("Another process is preparing the macOS runtime in this checkout.") from error

        device = destination.stat().st_dev
        state = destination / STATE
        if os.path.lexists(state):
            directory_identity(state, device)
            publish_components(destination, state, device)
            return
        if any(os.path.lexists(destination / name) for name in COMPONENTS):
            raise ValueError("Use a fresh checkout to provision the pinned macOS runtime.")

        with tempfile.TemporaryDirectory(prefix=f"{STATE}-stage.", dir=destination) as temporary:
            staging = Path(temporary)
            stage_components(image, staging)
            receipt = {
                "imageSHA256": IMAGE_SHA256,
                "components": {name: directory_identity(staging / name, device) for name in COMPONENTS},
            }
            (staging / "receipt.json").write_text(json.dumps(receipt) + "\n")
            os.rename(staging, state)
        publish_components(destination, state, device)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image", nargs="?", type=Path, help="local path to the pinned release image")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    try:
        provision(root / "packaging/runtime/macos-arm64", args.image.resolve() if args.image else None)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")
    print("Pinned macOS runtime is ready.")


if __name__ == "__main__":
    main()
