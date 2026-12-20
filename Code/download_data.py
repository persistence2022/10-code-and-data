from pathlib import Path
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
import shutil
import sys
import time
import zipfile

root = Path(__file__).resolve().parents[1]
source = "https://github.com/persistence2022/10-code-and-data/releases/download/research-data/"
parts = json.loads((root / "Code" / "download_parts.json").read_text(encoding="utf-8"))
cache = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else root.parent / "tower_download"
cache.mkdir(exist_ok=True, parents=True)

def digest(f):
    with f.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def download(name):
    target = cache / name
    expected, sha = parts[name]
    if target.is_file() and target.stat().st_size == expected and digest(target) == sha:
        return target
    temp = cache / (name + ".part")
    for attempt in range(6):
        try:
            with urlopen(source + name, timeout=240) as response, temp.open("wb") as handle:
                shutil.copyfileobj(response, handle, 1024 * 1024)
            if temp.stat().st_size != expected or digest(temp) != sha:
                raise ValueError(name)
            os.replace(temp, target)
            return target
        except (OSError, ValueError):
            if attempt == 5:
                raise
            time.sleep(3 * (attempt + 1))

def extract(rows):
    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(download, sorted(parts)))
    archive = cache / "Data.zip"
    with archive.open("wb") as out:
        for path in paths:
            with path.open("rb") as handle:
                shutil.copyfileobj(handle, out, 1024 * 1024)
    with zipfile.ZipFile(archive) as z:
        for info in z.infolist():
            key = info.filename
            if key not in rows or not key.startswith("Data/"):
                raise ValueError(key)
            target = (root / key).resolve()
            if root not in target.parents:
                raise ValueError(key)
            if target.exists():
                if digest(target) != rows[key]:
                    raise ValueError("Different file already present: " + key)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            temp = target.with_name(target.name + ".partial")
            with z.open(info) as handle, temp.open("wb") as out:
                shutil.copyfileobj(handle, out, 1024 * 1024)
            if digest(temp) != rows[key]:
                raise ValueError(key)
            os.replace(temp, target)

def main():
    with (root / "Data" / "checksums.csv").open(encoding="utf-8-sig", newline="") as handle:
        rows = {r["path"]: r["sha256"] for r in csv.DictReader(handle)}
    if any(not (root / key).is_file() for key in rows if key.startswith("Data/")):
        extract(rows)
    for k, sha in rows.items():
        if digest(root / k) != sha:
            raise ValueError(k)
    print("Complete package:", len(rows), "indexed files")

if __name__ == "__main__":
    main()
