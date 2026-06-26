import os
BASE = r"F:\nano-everything\mini-complex-control-theory\11. mini-realization-minimality\mini-model-order-reduction"
src = os.path.join(BASE, "src")

# Write mor_balanced.c by appending to existing empty file
content = open(os.path.join(BASE, "include/mor_balanced.h"), "r", encoding="utf-8").read()
# Just count header lines for now
print(f"balanced.h header: {content.count(chr(10))} lines")
print("ready to write balanced.c")
