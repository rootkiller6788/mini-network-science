# Auto-generated build script for mini-percolation-robustness-fragility
import os

BASE = r"F:\nano-everything\mini-complex-control-theory\27. mini-network-science\mini-percolation-robustness-fragility"

def w(subdir, fname, content):
    """Write content to subdir/fname, return char count"""
    path = os.path.join(BASE, subdir, fname)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(content)
    return len(content)

total = 0
