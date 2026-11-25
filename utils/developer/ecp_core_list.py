#!/usr/bin/env python3
"""Every (element, number of core electrons) pair among the ECPs of the
Basis Set Exchange, with the basis sets that use it (developer tool).

The pairs written to ecp_cores_bse.txt are the core densities that
ecp_core_density.py generates and APOST-3D compiles in. Rerun when the
Basis Set Exchange gains new ECPs.

Usage: ecp_core_list.py OUT.txt   (needs the basis_set_exchange package)
"""
import sys
from collections import defaultdict

import basis_set_exchange as bse

pairs = defaultdict(set)
allmeta = bse.get_metadata()
names = list(allmeta)
for name in names:
    meta = allmeta[name]
    if "scalar_ecp" not in meta.get("function_types", []):
        continue
    name = meta["display_name"]
    bs = bse.get_basis(name, header=False)
    for z, el in bs["elements"].items():
        n = el.get("ecp_electrons", 0)
        if n:
            pairs[(int(z), n)].add(name)

with open(sys.argv[1], "w") as f:
    f.write("# Z  symbol  core_electrons  n_basis_sets  examples\n")
    for (z, n) in sorted(pairs):
        sets = sorted(pairs[(z, n)])
        f.write("%3d %-3s %3d %4d  %s\n" % (z, bse.lut.element_sym_from_Z(z).capitalize(),
                                          n, len(sets), ", ".join(sets[:4])))
els = sorted({z for z, _ in pairs})
print("basis sets scanned: %d" % len(names))
print("(Z, core) pairs: %d, elements: %d (Z %d to %d)" % (len(pairs), len(els), els[0], els[-1]))
per_el = defaultdict(list)
for z, n in pairs:
    per_el[z].append(n)
print("core sizes per element, most: %d" % max(len(v) for v in per_el.values()))
print("distinct core sizes: %s" % sorted({n for _, n in pairs}))
