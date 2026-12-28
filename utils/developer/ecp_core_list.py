#!/usr/bin/env python3
"""Every (element, number of core electrons) pair among the ECPs of the
Basis Set Exchange, with the basis sets that use it (developer tool).

The pairs written to ecp_cores_bse.txt are the core densities that
ecp_core_density.py generates and APOST-3D compiles in. Rerun when the
Basis Set Exchange gains new ECPs.

A lanthanide ECP of 54 electrons replaces either [Kr]4d10 5s2 5p6 (54) or
[Kr]4d10 4f8 (54f, only Gd, Tb and Dy). The f functions tell them apart, as
in APOST-3D (core_has_4f): a 4f shell in the valence needs exponents of 79
or more in the sets of the Basis Set Exchange, the polarization functions
of the others stop at 1.7.

Usage: ecp_core_list.py OUT.txt   (needs the basis_set_exchange package)
"""
import sys
from collections import defaultdict

import basis_set_exchange as bse

F_TIGHT = 10.0      # largest f exponent below it: no 4f shell in the valence


def core_label(z, n, el):
    """'54f' for a core of 54 electrons with 4f8, the core size otherwise.
    An entry with an ECP but no basis functions counts as the usual core."""
    if not (64 <= z <= 66 and n == 54 and el.get("electron_shells")):
        return str(n)
    fexp = [float(x) for s in el["electron_shells"] if 3 in s["angular_momentum"]
            for x in s["exponents"]]
    return str(n) if fexp and max(fexp) >= F_TIGHT else "%df" % n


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
            pairs[(int(z), n, core_label(int(z), n, el))].add(name)

with open(sys.argv[1], "w") as f:
    f.write("# Z  symbol  core_electrons  n_basis_sets  examples\n")
    for (z, n, label) in sorted(pairs):
        sets = sorted(pairs[(z, n, label)])
        f.write("%3d %-3s %3s %4d  %s\n" % (z, bse.lut.element_sym_from_Z(z).capitalize(),
                                          label, len(sets), ", ".join(sets[:4])))
els = sorted({z for z, _, _ in pairs})
print("basis sets scanned: %d" % len(names))
print("(Z, core) pairs: %d, elements: %d (Z %d to %d)" % (len(pairs), len(els), els[0], els[-1]))
per_el = defaultdict(list)
for z, n, _ in pairs:
    per_el[z].append(n)
print("core sizes per element, most: %d" % max(len(v) for v in per_el.values()))
print("distinct core sizes: %s" % sorted({n for _, n, _ in pairs}))
