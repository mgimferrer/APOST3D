#!/usr/bin/env python3
"""Write sources/iao_data.f, the free-atom basis functions of the IAO atoms
(developer tool, not for users).

Usage: write_minao_data.py OUT.f MINAO.LIBMOL

The minimal basis sets of G. Knizia (MINAO: the occupied functions of cc-pVTZ,
MINAO-PP: those of cc-pVTZ-PP without the core of the ECP) from two sources:
  pySCF (needs `import pyscf`)  every element it has
  MINAO.LIBMOL                  bases/minao.libmol of IboView 2021-10-19, for K,
                                Rb, Sr, Cs and Ba, which pySCF does not have

Nothing is written when a set does not hold the electrons it should, or when
the functions of an all-electron set do not have 0, 1, 2, ... radial nodes (a
missing shell, as the 2p of Zn in minao.libmol).
"""
import re
import sys
from math import gamma

import numpy as np
from pyscf.data.elements import ELEMENTS
from pyscf.gto import basis

FROM_LIBMOL = {"K": 0, "Rb": 28, "Sr": 28, "Cs": 46, "Ba": 46}
ZS = [z for z in range(1, 87) if z <= 38 or 39 <= z <= 56 or z >= 72]


def ncore_of(z):
    """Electrons of the ECP that a set is made for."""
    if z <= 36:
        return 0
    if z <= 54:
        return 28
    return 46 if z <= 56 else 60


def read_libmol(name):
    """{(element, set name): {l: (exponents, coefficients)}}"""
    lines = [l.rstrip() for l in open(name) if not l.startswith("!")]
    out, i = {}, 0
    head = re.compile(r"\s*([A-Z][a-z]?) ([spdf]) (.*?) : (\d+) (\d+) (.*)$")
    while i < len(lines):
        m = head.match(lines[i])
        i += 1
        if not m:
            continue
        i += 1  # the comment line of the set
        elem, l, names, nex, ncon, ranges = m.groups()
        nex = int(nex)
        ranges = [tuple(map(int, r.split("."))) for r in ranges.split()[:int(ncon)]]
        need = nex + sum(b - a + 1 for a, b in ranges)
        vals = []
        while len(vals) < need:
            vals += [float(x) for x in lines[i].split()]
            i += 1
        pos, cols = nex, []
        for a, b in ranges:
            c = np.zeros(nex)
            c[a - 1:b] = vals[pos:pos + b - a + 1]
            pos += b - a + 1
            cols.append(c)
        for n in names.split():
            out.setdefault((elem, n), {})["spdf".index(l)] = (np.array(vals[:nex]), np.array(cols))
    return out


def read_pyscf(elem):
    out = {}
    for shell in basis.load("minao", elem):
        table = np.array(shell[1:])
        if shell[0] in out:
            sys.exit("%s: two shells of the same angular momentum" % elem)
        out[shell[0]] = (table[:, 0], table[:, 1:].T)
    return out


def nodes(l, ex, con):
    """Radial nodes of a contraction of normalized primitives."""
    r = np.logspace(-3.5, 1.3, 3000)
    norm = np.sqrt(2 * (2 * ex) ** (l + 1.5) / gamma(l + 1.5))
    f = (con * norm) @ np.exp(-np.outer(ex, r**2)) * r ** (l + 1)
    f = f[np.abs(f) > 0.01 * np.abs(f).max()]
    return int((np.diff(np.sign(f)) != 0).sum())


def check(z, ncore, shells):
    """The functions hold the electrons of the atom, with no shell missing."""
    # subshells of the neutral atoms in filling order, minus the core of the ECP
    order = [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (4, 0), (3, 2), (4, 1), (5, 0), (4, 2),
             (5, 1), (6, 0), (4, 3), (5, 2), (6, 1)]
    core = {0: [], 28: [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)]}
    core[46] = core[28] + [(4, 0), (4, 1), (4, 2)]
    core[60] = core[46] + [(4, 3)]
    left, want = z, {}
    for n, l in order:
        if left <= 0:
            break
        left -= 2 * (2 * l + 1)
        if (n, l) not in core[ncore]:
            want[l] = want.get(l, 0) + 1
    have = {l: len(s[1]) for l, s in shells.items()}
    # Li and Be: no 2p. Every other element: the shells of its electrons
    if have != want:
        return "shells %s, expected %s" % (have, want)
    if ncore == 0:
        for l, (ex, cons) in shells.items():
            n = [nodes(l, ex, c) for c in cons]
            if n != list(range(len(cons))):
                return "nodes %s for l = %d" % (n, l)
    return ""


def lines_of(values, fmt, per_line):
    """Fixed-form continuation lines that close a data statement."""
    out = []
    for i in range(0, len(values), per_line):
        text = ", ".join(fmt(v) for v in values[i:i + per_line])
        out.append("     +  " + text + ("/" if i + per_line >= len(values) else ","))
    return out


def real(x):
    return ("%.10g" % x if abs(x) >= 1e-3 or x == 0 else "%.10e" % x).replace("e", "d") + (
        "" if "e" in ("%.10g" % x if abs(x) >= 1e-3 or x == 0 else "%.10e" % x) else "d0")


def main():
    out, libmol = sys.argv[1], read_libmol(sys.argv[2])
    index, values, bad = [], [], []
    for z in ZS:
        elem, ncore = ELEMENTS[z], ncore_of(z)
        if elem in FROM_LIBMOL:
            assert ncore == FROM_LIBMOL[elem]
            shells = libmol[elem, "MINAO" if ncore == 0 else "MINAO-PP"]
        else:
            shells = read_pyscf(elem)
        msg = check(z, ncore, shells)
        if msg:
            bad.append("%s: %s" % (elem, msg))
        for l in sorted(shells):
            ex, cons = shells[l]
            index.append((z, ncore, l, len(ex), len(cons), len(values)))
            values += list(ex) + [c for con in cons for c in con]
    if bad:
        sys.exit("sets failing the checks:\n  " + "\n  ".join(bad))

    nsh, nval = len(index), len(values)
    L = """\
!! *********************************************************************** !!
!! FREE-ATOM BASIS FUNCTIONS OF THE IAO ATOMS -- written by                !!
!! utils/developer/write_minao_data.py: do not edit by hand.               !!
!!   minao_shell -- one shell (element, ECP core, angular momentum)        !!
!!   minao_cores -- the ECP core that the set of an element is made for    !!
!! *********************************************************************** !!

!! ----------------------------------------------------------------------
!! subroutine: minao_shell
!! Exponents and contraction coefficients (of normalized primitives) of the
!! occupied functions of a free atom, for one angular momentum. The minimal
!! basis sets of G. Knizia (J. Chem. Theory Comput. 2013, 9, 4834), %d
!! elements. MINAO: the first functions of cc-pVTZ, H to Kr. MINAO-PP: those
!! of cc-pVTZ-PP, for ECPs of 28 (Y to Xe) and 60 electrons (Hf to Rn). Rb,
!! Sr (28 electrons), Cs and Ba (46): dhf-TZVPP, approximate. Taken from
!! pySCF (Apache 2.0 licence), and K, Rb, Sr, Cs and Ba from the file
!! minao.libmol of IboView (GPL version 3).
!! arguments:
!!   iz    (in)   atomic number
!!   ncore (in)   electrons the ECP replaces, 0 without an ECP
!!   l     (in)   angular momentum, 0 to 2
!!   nex   (out)  number of exponents
!!   ncon  (out)  number of functions, 0 when there is no such shell
!!   ex    (out)  (mxe) exponents
!!   co    (out)  (mxe,mxc) coefficients of each function
!! author: MGimf
!! ----------------------------------------------------------------------
      subroutine minao_shell(iz,ncore,l,nex,ncon,ex,co)
      use iao_mod, only: mxe,mxc
      implicit none
      integer, intent(in) :: iz,ncore,l
      integer, intent(out) :: nex,ncon
      double precision, intent(out) :: ex(mxe),co(mxe,mxc)
      integer, parameter :: nsh=%d,nval=%d
      integer :: tz(nsh),tn(nsh),tl(nsh),te(nsh),tc(nsh),t0(nsh),k,i,j
      double precision :: v(nval)
""" .rstrip() % (len(ZS), nsh, nval)
    L = L.split("\n") + [""]
    names = [("tz", 0), ("tn", 1), ("tl", 2), ("te", 3), ("tc", 4), ("t0", 5)]
    for name, col in names:
        L.append("      data %s /" % name)
        L += lines_of([s[col] for s in index], lambda x: "%5d" % x, 15)
    for z, ncore, l, nex, ncon, off in index:
        last = off + nex * (1 + ncon)
        L.append("!! %s, %s !!" % (ELEMENTS[z], "spd"[l]))
        L.append("      data (v(i),i=%d,%d) /" % (off + 1, last))
        L += lines_of(values[off:last], real, 5)
    L += """
      nex=0
      ncon=0
      ex=0.0d0
      co=0.0d0
      do k=1,nsh
        if(tz(k).eq.iz.and.tn(k).eq.ncore.and.tl(k).eq.l) then
          nex=te(k)
          ncon=tc(k)
          ex(1:nex)=v(t0(k)+1:t0(k)+nex)
          do j=1,ncon
            do i=1,nex
              co(i,j)=v(t0(k)+j*nex+i)
            end do
          end do
        end if
      end do

      end

!! ----------------------------------------------------------------------
!! function: minao_core
!! Electrons of the ECP that the free-atom functions of an element are made
!! for (0: no ECP), -1 when the element has none.
!! arguments:
!!   iz (in)  atomic number
!! author: MGimf
!! ----------------------------------------------------------------------
      integer function minao_core(iz)
      implicit none
      integer, intent(in) :: iz

      minao_core=-1
      if(iz.ge.1.and.iz.le.36) then
        minao_core=0
      else if(iz.ge.37.and.iz.le.54) then
        minao_core=28
      else if(iz.eq.55.or.iz.eq.56) then
        minao_core=46
      else if(iz.ge.72.and.iz.le.86) then
        minao_core=60
      end if

      end""".split("\n")
    text = "\n".join(L) + "\n"
    text = text.replace("minao_cores -- the ECP core that the set of an element is made for    !!",
                        "minao_core  -- the ECP core that the set of an element is made for    !!")
    long = [l for l in text.split("\n") if len(l) > 132]
    if long:
        sys.exit("lines above 132 columns")
    open(out, "w").write(text)
    print("%s: %d elements, %d shells, %d numbers, at most %d exponents and %d functions" % (
        out, len(ZS), nsh, nval, max(s[3] for s in index), max(s[4] for s in index)))


main()
