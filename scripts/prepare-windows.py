"""Build-only. Run from the checkout with a local download cache argument."""
import hashlib, json, os, shutil, subprocess, sys, tempfile, urllib.request, zipfile
from pathlib import Path

cache = Path(sys.argv[1]).resolve()
cache.mkdir(parents=True, exist_ok=True)
stage = Path("packaging/runtime/windows-x64").resolve()
stage.mkdir(exist_ok=True, parents=True)
inputs = json.loads(Path("packaging/locks/windows-inputs.json").read_text())
def verified(key):
    entry = inputs[key]
    if "file" in entry:
        file = Path(entry["file"]).resolve()
    else:
        file = cache / entry["url"].split("/")[-1]
        if not file.exists():
            urllib.request.urlretrieve(entry["url"], file)
    if hashlib.sha256(file.read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError("Unexpected digest for " + str(file))
    return file

def execute(*args, cwd=None):
    subprocess.run(args, cwd=cwd, check=True)

if not (stage / "runtime/R").exists():
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        with zipfile.ZipFile(verified("innoextract")) as archive:
            archive.extract("innoextract.exe", tmp)
        execute(Path(tmp)/"innoextract.exe", "-q", "-d", tmp, verified("R"))
        shutil.copytree(Path(tmp)/"app", stage/"runtime/R")

with tempfile.TemporaryDirectory(dir=cache) as tmp:
    tmp = Path(tmp)
    execute("tar.exe", "-xf", verified("MAGeCK"), "-C", tmp)
    src = tmp / "liulab-mageck-c491c3874dca"
    tools = tmp / "runtime/bin"
    tools.mkdir(parents=True)
    for key in ("Python", "numpy", "scipy"):
        with zipfile.ZipFile(verified(key)) as archive:
            archive.extractall(tools)
    shutil.copytree(src / "mageck", tools / "Lib/mageck")
    shutil.copy(src / "bin/mageck", tools / "mageck")
    shutil.copy(src / "COPYING", tools.parent / "MAGeCK-LICENSE")
    (tools / "python312._pth").write_text("python312.zip\n.\nLib\n", encoding="ascii")
    # ATOP sends only fixed, relative ASCII filenames and generated sample aliases.
    # Never resolve a program from the project's directory or invoke cmd.exe.
    ops = tools / "Lib/mageck/fileOps.py"
    original = ops.read_text(encoding="utf8")
    line = '  t=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,shell=True).communicate()[0].decode("utf-8")'
    if original.count(line) != 1:
        raise RuntimeError("Unhandled upstream command adapter")
    ops.write_text(original.replace(line, '''  from pathlib import Path
  import shutil
  op, *args = command.split()
  if op == "rm" and len(args) == 1:
    Path(args[0]).unlink(missing_ok=True)
    return ""
  if op == "cp" and len(args) == 2:
    shutil.copyfile(*args)
    return ""
  if op != "RRA":
    raise ValueError("Unexpected MAGeCK test command: " + op)
  result = subprocess.run([str(Path(sys.executable).with_name("RRA.exe")), *args],
      stdout=subprocess.PIPE, stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW)
  t = result.stdout.decode("utf-8", errors="replace")
  if result.returncode:
    raise RuntimeError("RRA returned %d: %s" % (result.returncode, t))'''), encoding="utf8")
    execute("g++.exe", "-O2", "-static", "-Iinclude", "-include", "cstring",
            *sorted((src/"rra/src").glob("*.cpp")), "-o", tools/"RRA.exe", cwd=src/"rra")
    execute(tools/"python.exe", "-IB", "-c", "import scipy.stats, numpy, mageck.version; print(numpy.__version__,scipy.__version__,mageck.version.__version__)")
    execute(tools/"python.exe", "-IB", tools/"mageck", "--version")
    shutil.copytree(tools.parent, stage/"mageck", dirs_exist_ok=True)
