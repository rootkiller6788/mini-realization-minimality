import sys
content = open("spr_core_template.c", "r").read()
open("src/spr_core.c", "w").write(content)
print("Done")
