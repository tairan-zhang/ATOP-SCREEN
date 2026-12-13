import csv, random, sys, hashlib
from pathlib import Path
from openpyxl import Workbook
root = Path(sys.argv[1])
root.mkdir(exist_ok=True, parents=True)
rows = [["编号", "标签", "第一列", "第二列"], ["a", "甲", 1, 2], ["b", "乙", 3, 4]]
for ext in ["csv", "txt", "tsv"]:
    with (root / ("预览 表." + ext)).open("w", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="," if ext == "csv" else "\t").writerows(rows)
wb = Workbook()
for row in rows:
    wb.active.append(row)
wb.save(root / "预览 表.xlsx")
(root / "坏 表.xlsx").write_text("invalid", encoding="ascii")
rng = random.Random(162)
with (root / "合成 数据.tsv").open("w", encoding="utf8", newline="") as f:
    writer = csv.writer(f,delimiter="\t")
    writer.writerow(["gRNA", "Gene", "A1", "A2", "B1", "B2"])
    for n in range(100):
        for i in range(4):
            writer.writerow([f"K{n:03d}_{i}", f"X{n:03d}", *[rng.randrange(50,110)+n for _ in range(2)],
                             *[rng.randrange(80,121) for _ in range(2)]])
with (root / "分组 集.gmt").open("w", encoding="utf8") as f:
    for i in range(5):
        print(f"Set{i}", "synthetic", *[f"X{n:03d}" for n in range(20*i,20*i+20)], sep="\t", file=f)
for item in sorted(root.iterdir()):
    print(hashlib.sha256(item.read_bytes()).hexdigest(),item.name)
