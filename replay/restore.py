"""Verify and reconstruct the paper-specific replay workspace."""
from pathlib import Path, PurePosixPath
import argparse, hashlib, json, tempfile, zipfile, shutil

HERE = Path(__file__).resolve().parent
def digest(data):
    return hashlib.sha256(data).hexdigest()

def restore(destination):
    manifest = json.loads((HERE / "manifest.json").read_text(encoding="utf-8"))
    destination = destination.resolve()
    if destination.exists():
        raise FileExistsError("Choose an unused destination; existing output is preserved.")
    destination.mkdir(parents=True)
    seen = set()
    for key, archive in manifest["archives"].items():
        with tempfile.TemporaryFile() as stream:
            h = hashlib.sha256()
            for part in archive["parts"]:
                b = (HERE / "bundles" / part["name"]).read_bytes()
                if len(b) != part["bytes"] or digest(b) != part["sha256"]:
                    raise ValueError("Invalid archive part: " + part["name"])
                stream.write(b)
                h.update(b)
            if h.hexdigest() != archive["sha256"]:
                raise ValueError("Archive identity mismatch: " + key)
            stream.seek(0)
            with zipfile.ZipFile(stream) as z:
                for member in z.infolist():
                    name = member.filename
                    rel = PurePosixPath(name)
                    if rel.is_absolute() or ".." in rel.parts or "\\" in name or name in seen:
                        raise ValueError("Unsafe or duplicate member: " + name)
                    rec = manifest["files"][name]
                    if rec["archive"] != key:
                        raise ValueError("Incorrect archive member: " + name)
                    target = destination / rel
                    if not target.resolve().is_relative_to(destination):
                        raise ValueError("Unsafe member: " + name)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    b = z.read(member)
                    if len(b) != rec["bytes"] or digest(b) != rec["sha256"]:
                        raise ValueError("Member identity mismatch: " + name)
                    target.write_bytes(b)
                    seen.add(name)
        print("Verified and restored", key, flush=True)
    if seen != set(manifest["files"]):
        raise ValueError("Incomplete restoration")
    print("Verified all", len(seen), "files against their release hashes.")
    print("Historical identifiers in some metadata/source paths have been anonymized; see README.")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("destination", type=Path)
    restore(ap.parse_args().destination)

