#!/usr/bin/env python3
"""Erdos-Renyi Random Graph Visualization Demo

Displays the phase transition of G(n,p) as p varies across
the critical threshold p = 1/n. Shows component size distribution
and largest component fraction vs p.

This is a text-based visualization that works without GUI dependencies.
"""

import sys
import os
import math

def erdos_renyi_demo(n=100, n_steps=30):
    """Text-based demo of the ER phase transition."""
    print(f"=== Erdos-Renyi G({n}, p) Phase Transition ===")
    print(f"Critical threshold: p_c = 1/{n} ? {1.0/n:.6f}")
    print(f"Connectivity threshold: log({n})/{n} ? {math.log(n)/n:.6f}")
    print()

    print("   c=n*p       p         y(c) theory  Phase")
    print("  -------  ----------  ------------  ----------")

    c_values = [0.2, 0.5, 0.8, 0.95, 1.0, 1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0]
    for c in c_values:
        p = c / n

        # Compute y(c) via Newton's method
        if c <= 1.0:
            y = 0.0
        else:
            y = 1.0 - 1.0/c
            for _ in range(50):
                e = math.exp(-c * y)
                f = 1.0 - y - e
                fp = -1.0 + c * e
                if abs(fp) < 1e-15:
                    break
                dy = f / fp
                y -= dy
                if abs(dy) < 1e-14:
                    break
            if y < 0: y = 0
            if y >= 1: y = 1 - 1e-10

        # Phase identification
        lam = c
        if lam < 0.5:
            phase = "SUBCRITICAL"
        elif lam <= 1.5:
            phase = "CRITICAL"
        elif lam < math.log(n) + 1:
            phase = "SUPERCRITICAL"
        elif lam < math.log(n) * math.log(n):
            phase = "CONNECTED"
        else:
            phase = "DENSE"

        # Bar visualization of giant component
        bar_len = int(y * 40)
        bar = "#" * bar_len

        print(f"  {c:5.1f}     {p:.8f}  {y:10.6f}   {phase:12s} {bar}")

    print()
    print("SUBCRITICAL (c<1): All components are O(log n)")
    print("CRITICAL (c?1):    Largest component ~ n^{2/3}")
    print("SUPERCRITICAL (c>1): Unique giant component of size y(c)?n")
    print("CONNECTED (c>log n): Graph becomes connected")
    print("DENSE (c>(log n)^2): Nearly complete graph")

    # Theoretical analysis
    print()
    print("=== Connectivity Probability ===")
    print("   c      P(connected)")
    print("  ----    ------------")
    for c_int in range(-3, 6):
        c_val = float(c_int)
        p_val = (math.log(n) + c_val) / n
        if not (0 < p_val < 1):
            continue
        try:
            prob = math.exp(-n * (1 - p_val)**(n-1))
            print(f"  {c_val:4.1f}    {prob:.6f}")
        except OverflowError:
            print(f"  {c_val:4.1f}    {'~0.000000' if c_val < 0 else '~1.000000'}")

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    erdos_renyi_demo(n)
