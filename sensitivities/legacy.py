"""Materialize selected, verified inputs from the existing local release bundles."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path, PurePosixPath
from tempfile import TemporaryFile
from zipfile import ZipFile

REPLAY = Path(__file__).resolve().parents[1] / "replay"

def valid(name):
    p = PurePosixPath(name)
    if not name or p.is_absolute() or ".." in p.parts or "\\" in name or str(p) != name:
        raise ValueError(f"Unsafe bundle member {name!r}")

def digest(data):
    return hashlib.sha256(data).hexdigest()

def materialize(target, prefixes):
    """Extract exact filenames or directory prefixes ending in /, fail on drift."""
    root = Path(target).resolve()
    root.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((REPLAY / "manifest.json").read_text(encoding="utf-8"))
    members = manifest["files"]
    names = set()
    for prefix in prefixes:
        valid(prefix.rstrip("/"))
        matched = {n for n in members if n == prefix or (prefix.endswith("/") and n.startswith(prefix))}
        if not matched:
            raise KeyError(f"Missing input {prefix}")
        names.update(matched)
    grouped = defaultdict(set)
    for name in sorted(names):
        valid(name)
        grouped[members[name]["archive"]].add(name)
    for label, needed in grouped.items():
        archive = manifest["archives"][label]
        with TemporaryFile() as stream:
            h = hashlib.sha256()
            for part in archive["parts"]:
                valid(part["name"])
                data = (REPLAY/"bundles"/part["name"]).read_bytes()
                if len(data) != part["bytes"] or digest(data) != part["sha256"]:
                    raise ValueError("Incorrect part " + part["name"])
                h.update(data)
                stream.write(data)
            if h.hexdigest() != archive["sha256"]:
                raise ValueError("Incorrect archive " + label)
            stream.seek(0)
            with ZipFile(stream) as z:
                if len(z.namelist()) != len(set(z.namelist())):
                    raise ValueError("Duplicate member in " + label)
                for name in sorted(needed):
                    entry = members[name]
                    data = z.read(name)
                    if len(data) != entry["bytes"] or digest(data) != entry["sha256"]:
                        raise ValueError("Incorrect file " + name)
                    dst = root/name
                    if not dst.resolve().is_relative_to(root):
                        raise ValueError("Invalid destination " + name)
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    with dst.open("xb") as out:
                        out.write(data)
    return len(names)
