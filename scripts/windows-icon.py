from PIL import Image
from pathlib import Path
icons = Path("packaging/icons")
sizes = {(n, n) for n in (16, 24, 32, 48, 64, 128, 256)}
with Image.open(icons / "ATOP_black.icns") as source:
    source.convert("RGBA").save(icons / "ATOP.ico", sizes=sorted(sizes))
with Image.open(icons / "ATOP.ico") as ico:
    assert ico.ico.sizes() == sizes
    for size in sizes:
        ico.ico.getimage(size).load()
    print("Windows icon", sorted(sizes))
