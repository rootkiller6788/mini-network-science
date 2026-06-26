import os
BASE = os.path.normpath(r"F:
ano-everything\mini-complex-control-theory. mini-network-science\mini-spreading-epidemics-info")

def w(rel, lines):
    p = os.path.join(BASE, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        f.write("
".join(lines))
    print(f"OK: {rel} ({len(lines)} lines)")
