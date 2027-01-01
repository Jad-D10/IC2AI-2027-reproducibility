from pathlib import Path
import hashlib
p=Path(__file__).resolve().parent
n=0
for line in (p/'SHA256SUMS').read_text(encoding='utf8').splitlines():
    digest,rel=line.split('  ',1)
    source=p/rel
    assert source.is_file(),rel
    assert hashlib.sha256(source.read_bytes()).hexdigest()==digest,rel
    n+=1
print(f'PASS: {n} artifact files match the SHA256 manifest')
