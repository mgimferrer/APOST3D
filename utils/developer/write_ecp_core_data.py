#!/usr/bin/env python3
"""Write sources/ecp_core_data.f from the core-density tables of
ecp_core_density.py (developer tool, not for users).

Usage: write_ecp_core_data.py OUT.f DIR [DIR ...]
  DIR  folders with the <El>-<ncore>.json tables (searched recursively)

Every pair of ecp_cores_bse.txt (next to this script) must have a table,
all tables must have the same number of points, and each table must
reproduce its reference within 1e-2 (rho and rho') and be monotonic, or
nothing is written.
"""
import glob
import json
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 1e-2


def fmt_block(values, fmt, per_line):
    """Fixed-form continuation lines (statement text from column 7)."""
    out = []
    for i in range(0, len(values), per_line):
        chunk = values[i:i + per_line]
        last = i + per_line >= len(values)
        text = ",".join(fmt % v for v in chunk)
        if "e" in fmt:
            text = text.replace("e", "d")  # double precision constants
        out.append("     +  " + text + ("/" if last else ","))
    return out


def main():
    out, dirs = sys.argv[1], sys.argv[2:]
    tables = {}
    for d in dirs:
        for f in glob.glob(os.path.join(d, "**", "*.json"), recursive=True):
            t = json.load(open(f))
            if "lnrho" in t:
                tables[(t["Z"], t["ncore"], int(t.get("core_4f8", False)))] = t
    want = []
    for line in open(os.path.join(HERE, "ecp_cores_bse.txt")):
        if line.startswith("#") or not line.strip():
            continue
        z, sym, n = line.split()[:3]
        want.append((int(z), int(n.rstrip("f")), int(n.endswith("f"))))
    missing = [p for p in want if p not in tables]
    if missing:
        sys.exit("missing tables: %s" % missing)
    pairs = sorted(want)
    npt = {tables[p]["table_points"] for p in pairs}
    if len(npt) != 1:
        sys.exit("tables with different numbers of points: %s" % npt)
    npt = npt.pop()
    bad = [p for p in pairs if tables[p]["max_relative_error_rho"] > TOL
           or tables[p]["max_relative_error_drho"] > TOL or tables[p]["spline_rising_points"]]
    if bad:
        sys.exit("tables failing the checks: %s" % bad)
    method = tables[pairs[0]]["method"]

    L = []
    L += ["!! *********************************************************************** !!",
          "!! CORE DENSITIES OF ECP ATOMS -- written by                               !!",
          "!! utils/developer/write_ecp_core_data.py from the tables of               !!",
          "!! utils/developer/ecp_core_density.py: do not edit by hand.               !!",
          "!!   ecp_core_table -- the radial core density of one element and one      !!",
          "!!                     core size (number of electrons its ECP replaces)    !!",
          "!!   ecp_core_sizes -- the core sizes available for one element            !!",
          "!! *********************************************************************** !!",
          "",
          "!! ----------------------------------------------------------------------",
          "!! subroutine: ecp_core_table",
          "!! Spherical core density of an atom whose ECP replaces ncore electrons,",
          "!! for every (element, core size) of the ECPs of the Basis Set Exchange",
          "!! (%d pairs): ln(rho_core) at %d points uniform in ln(r) from" % (len(pairs), npt),
          "!! r = exp(x0), step dx, and the decay rate kappa of the exponential tail",
          "!! beyond the table. Lanthanide cores of 54 electrons are the 5s5p core",
          "!! [Kr]4d10 5s2 5p6 or, with f8, [Kr]4d10 4f8 (Gd, Tb and Dy, the ECPs",
          "!! with the 4f shell in the core). Reference densities:"]
    L += ["!! " + s for s in textwrap.wrap(method + ".", 68)]
    L += ["!! arguments:",
          "!!   iz    (in)   atomic number",
          "!!   ncore (in)   electrons the ECP replaces",
          "!!   f8    (in)   .true. for the 54-electron core with 4f8",
          "!!   found (out)  .false. when no table exists for (iz, ncore)",
          "!!   x0    (out)  ln(r) of the first point (r in bohr)",
          "!!   dx    (out)  step in ln(r)",
          "!!   kappa (out)  decay rate of the tail (1/bohr)",
          "!!   y     (out)  (%d) ln(rho_core) at the points" % npt,
          "!! author: MGimf",
          "!! ----------------------------------------------------------------------",
          "      subroutine ecp_core_table(iz,ncore,f8,found,x0,dx,kappa,y)",
          "      implicit none",
          "      integer, intent(in) :: iz,ncore",
          "      logical, intent(in) :: f8",
          "      logical, intent(out) :: found",
          "      double precision, intent(out) :: x0,dx,kappa,y(%d)" % npt,
          "      integer, parameter :: npair=%d,npt=%d" % (len(pairs), npt),
          "      integer :: tz(npair),tn(npair),tf(npair),k,i",
          "      double precision :: tx0(npair),tdx(npair),tk(npair),ty(npt,npair)",
          ""]
    L.append("      data tz /")
    L += fmt_block([p[0] for p in pairs], "%3d", 25)
    L.append("      data tn /")
    L += fmt_block([p[1] for p in pairs], "%3d", 25)
    L.append("      data tf /")
    L += fmt_block([p[2] for p in pairs], "%d", 50)
    L.append("      data tx0 /")
    L += fmt_block([tables[p]["lnr_first"] for p in pairs], "%21.14e", 5)
    L.append("      data tdx /")
    L += fmt_block([tables[p]["dlnr"] for p in pairs], "%21.14e", 5)
    L.append("      data tk /")
    L += fmt_block([tables[p]["tail_kappa"] for p in pairs], "%21.14e", 5)
    for k, p in enumerate(pairs, start=1):
        t = tables[p]
        L.append("!! %s, %d core electrons%s !!" % (t["symbol"], t["ncore"], ", 4f8" if p[2] else ""))
        L.append("      data (ty(i,%d),i=1,npt) /" % k)
        L += fmt_block(t["lnrho"], "%21.14e", 5)
    L += ["",
          "      found=.false.",
          "      do k=1,npair",
          "        if(tz(k).eq.iz.and.tn(k).eq.ncore.and.",
          "     +     ((tf(k).eq.1).eqv.f8)) then",
          "          found=.true.",
          "          x0=tx0(k)",
          "          dx=tdx(k)",
          "          kappa=tk(k)",
          "          y(1:npt)=ty(1:npt,k)",
          "          return",
          "        end if",
          "      end do",
          "",
          "      end",
          "",
          "!! ***** !!",
          "",
          "!! ----------------------------------------------------------------------",
          "!! subroutine: ecp_core_sizes",
          "!! The core sizes (electrons replaced by an ECP) that ecp_core_table has",
          "!! for one element, for the message when an atom's core size is missing",
          "!! (54 once for Gd, Tb and Dy, which have two such cores).",
          "!! arguments:",
          "!!   iz    (in)   atomic number",
          "!!   n     (out)  number of core sizes available (0 to 6)",
          "!!   sizes (out)  (6) the core sizes, ascending",
          "!! author: MGimf",
          "!! ----------------------------------------------------------------------",
          "      subroutine ecp_core_sizes(iz,n,sizes)",
          "      implicit none",
          "      integer, intent(in) :: iz",
          "      integer, intent(out) :: n,sizes(6)",
          "      integer, parameter :: npair=%d" % len(pairs),
          "      integer :: tz(npair),tn(npair),k",
          "",
          "      data tz /"]
    L += fmt_block([p[0] for p in pairs], "%3d", 25)
    L.append("      data tn /")
    L += fmt_block([p[1] for p in pairs], "%3d", 25)
    L += ["",
          "      n=0",
          "      sizes=0",
          "      do k=1,npair",
          "        if(tz(k).ne.iz.or.n.eq.6) cycle",
          "        if(n.gt.0) then",
          "          if(sizes(n).eq.tn(k)) cycle",
          "        end if",
          "        n=n+1",
          "        sizes(n)=tn(k)",
          "      end do",
          "",
          "      end"]
    for l in L:
        if len(l) > 132:
            sys.exit("line longer than 132 columns: %s" % l[:60])
    with open(out, "w") as f:
        f.write("\n".join(L) + "\n")
    print("%s: %d pairs, %d points each, %d lines" % (out, len(pairs), npt, len(L)))


if __name__ == "__main__":
    main()
