from pathlib import Path
import sys
import csv
import hashlib
import shutil

root = Path(__file__).resolve().parents[1]
mode = sys.argv[1:] 
index = root / "Data" / "checksums.csv"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def entries():
    with index.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def run():
    if len(mode) != 1:
        raise SystemExit("Use python Code/assemble.py --check or python Code/assemble.py PATH_TO_NEW_FOLDER")
    dst = None if mode[0] == "--check" else Path(mode[0]).resolve()
    if dst is not None:
        if dst == root or root in dst.parents or dst.exists():
            raise ValueError("Choose a new folder outside this package.")
        dst.mkdir(parents=True)
    rows = entries()
    outputs = set()
    for r in rows:
        key = Path(r["path"])
        if key.parts[0] not in {"Code", "Data"} or ".." in key.parts:
            raise ValueError(str(key))
        p = root / key
        rel = Path(*key.parts[1:])
        if rel in outputs or not p.is_file() or p.stat().st_size != int(r["bytes"]):
            raise ValueError("Missing, repeated or incomplete file: " + str(key))
        outputs.add(rel)
        if dst is not None:
            q = dst / rel
            q.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, q)
            p = q
        if digest(p) != r["sha256"]:
            raise ValueError("Checksum mismatch: " + str(key))
    print(f"Verified {len(rows)} files" + (f" in {dst}" if dst is not None else ""))

if __name__ == "__main__":
    run()
