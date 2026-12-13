#!/usr/bin/env python3
"""Fetch public Venus PH3 archival datasets listed in data/MANIFEST.json and verify SHA-256."""
import hashlib
import json
import pathlib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "MANIFEST.json"
RAW_DIR = ROOT / "data" / "raw"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    meta = json.loads(MANIFEST.read_text())
    for item in meta["datasets"]:
        dest = RAW_DIR / item["name"]
        if dest.exists() and sha256_file(dest) == item["sha256"]:
            print(f"[OK] {item['name']} already present and SHA-256 verified.")
            continue
        print(f"[FETCH] {item['name']} <- {item['url']}")
        urllib.request.urlretrieve(item["url"], dest)
        got = sha256_file(dest)
        if got != item["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {item['name']}: got {got}, expected {item['sha256']}")
        print(f"[VERIFIED] {item['name']} ({dest.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
