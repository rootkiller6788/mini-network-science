
import os

BASE = r"F:
ano-everything\mini-complex-control-theory. mini-network-science\mini-spreading-epidemics-info"

def writef(relpath, content):
    path = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(content)
    # count lines
    lines = content.count(chr(10))
    print(f"  Wrote {relpath}: {lines} lines")

print("Starting file creation...")
