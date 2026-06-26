#!/usr/bin/env python3
import os
BASE = r"F:
ano-everything\mini-complex-control-theory	. mini-realization-minimality\mini-structure-preserving-reduction"
SRC = os.path.join(BASE, "src")
INC = os.path.join(BASE, "include")
os.makedirs(SRC, exist_ok=True)
os.makedirs(INC, exist_ok=True)

def wsrc(fname, text):
    path = os.path.join(SRC, fname)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    lc = text.count("
") + 1
    print(f"  {fname}: {lc} lines")
    return lc

total = 0
