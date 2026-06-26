#!/usr/bin/env python3
import os, sys
base = os.path.dirname(os.path.abspath(__file__))
src_dir = os.path.join(base, "src")
os.makedirs(src_dir, exist_ok=True)
print("Build script ready")
