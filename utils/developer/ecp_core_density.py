#!/usr/bin/env python3
"""Core electron densities for ECP atoms (developer tool, not for users).

APOST-3D adds a spherical core density to the valence density of every
atom carrying an ECP, wherever the density defines the shape of the
atoms (QTAIM basins and critical points), never to electron counts or
energies. The core densities are compiled into the program
(sources/ecp_core_data.f, written by write_ecp_core_data.py from the JSON
tables of this script), so users never run this. The pairs (element,
core size) to generate are those of ecp_cores_bse.txt (ecp_core_list.py).

For one element and one core size (the number of electrons the ECP
replaces) the script works in two steps:

atom  (needs pySCF and the basis_set_exchange package)
  A spherically averaged, scalar-relativistic (spin-free X2C) all-electron
  Hartree-Fock atom: dyall-ae4z basis from the Basis Set Exchange, fully
  uncontracted, Gaussian finite nucleus, the fractional occupations pySCF
  uses for its atomic guesses. The core shells are those of pySCF's
  gto.ecp.core_configuration (28 electrons = 1s-3s, 2p-3p, 3d), except
  for the lanthanides: 46 + n (n = 1 to 13) is [Kr]4d10 plus n electrons
  in 4f, computed from the ion [Xe]4f^n (in neutral La and Ce the 4f shell
  is empty or diffuse), and 54 is the 5s5p core [Kr]4d10 5s2 5p6
  (CRENBL/CRENBS). Gd, Tb and Dy also have ECPs of 54 electrons with 4f8 in
  the core (lcecp): that core is asked for as 54f, [Kr]4d10 4f8. The
  spherical core density on a logarithmic radial grid is saved as
  <El>-<ncore>-radial.npz.

table (numpy/scipy only: rerun with --retable from the .npz files)
  ln(rho) at 300 points uniform in ln(r), from 1e-6 bohr to where the
  density drops below 1e-8 (or, earlier, stops decreasing: the far tail
  of a Gaussian basis can ripple, Hg-60 at 1e-8), interpolated by a
  natural cubic spline in APOST-3D (inside 1e-6 bohr the density is the
  parabola with the value and slope of the spline there, beyond the
  table it decays exponentially with the slope of the last interval). A
  table reproduces the reference exactly at its points, is positive by
  construction and stays monotonic: a fit of Gaussians cannot follow the
  shell structure of the large cores. The table is checked against the
  reference on its 6000 points (the same natural spline as the Fortran
  code) where the core can matter next to a valence density (rho > 1e-6;
  rho' from 1e-4 bohr on) and written to <El>-<ncore>.json.

The same idea as the core densities of Gaussian/AIMAll ("EDFs") and of
the open library of Zou et al. (J. Comput. Chem. 2018): augment the
valence density of an ECP calculation with a relativistic atomic core
density.

Usage:
  ecp_core_density.py SYMBOL NCORE [NCORE ...] [--out DIR]
  ecp_core_density.py --retable FILE-radial.npz [...] [--out DIR]
"""
import argparse
import json
import math
import os
import time

import numpy as np

BASIS = "dyall-ae4z"
L_LETTERS = "spdf"


def parse_core(text):
    """Core size and whether a 54-electron lanthanide core is the one with
    4f8 instead of 5s5p: '54' gives (54, False) and '54f' (54, True)."""
    f8 = text.endswith("f")
    ncore = int(text.rstrip("f"))
    if f8 and ncore != 54:
        raise ValueError("only the core of 54 electrons has a second form (54f)")
    return ncore, f8


def core_shells(symbol, ncore, f8=False):
    """Core shells of a core size: number of full shells per l (s, p, d,
    f) and the electrons of a partly filled last shell (l, n), from
    pySCF's ECP core configurations. f8: the 54-electron core with 4f8."""
    from pyscf import gto
    # lanthanide ECPs with 4f in the core: [Kr]4d10 + n 4f electrons,
    # n = 1 to 13 (pySCF's table stops at n = 12). 54 is the 5s5p core
    # ([Kr]4d10 5s2 5p6, CRENBL/CRENBS) and 60 the full 4f14, both from
    # pySCF's table. Gd, Tb and Dy also have a 4f8-in-core ECP of 54
    # electrons (lcecp): the same core size with another core, 54f here.
    # APOST-3D tells them apart by the f functions of the atom (core_is_4f)
    if 57 <= gto.charge(symbol) <= 71 and 46 < ncore < 60:
        if ncore == 54 and not f8:
            return [5, 4, 2, 0], None
        return [4, 3, 2, 0], (3, ncore - 46)
    nshell = list(gto.ecp.core_configuration(ncore, atom_symbol=symbol))
    full = sum(n * 2 * (2 * l + 1) for l, n in enumerate(nshell))
    partial = None
    if full != ncore:
        # f-in-core ECPs: the last f shell holds what is left
        lf = 3
        nshell[lf] -= 1
        nfull = sum(n * 2 * (2 * l + 1) for l, n in enumerate(nshell))
        npart = ncore - nfull
        if not 0 < npart <= 2 * (2 * lf + 1):
            raise ValueError("core of %d electrons on %s: not a full or "
                             "partly filled shell structure" % (ncore, symbol))
        partial = (lf, npart)
    return nshell, partial


def atom_config(symbol, partial):
    """Atom (s, p, d, f electrons and charge) whose orbitals give the core:
    pySCF's neutral configuration, except for a core with a partly filled
    4f (the lanthanide ECPs with 4f in the core), which comes from the ion
    [Xe]4f^n: there the 4f shell is compact, as inside a core, while in a
    neutral atom with few 4f electrons (La) it is diffuse or empty."""
    from pyscf import gto
    from pyscf.data import elements
    z = gto.charge(symbol)
    if partial is not None and partial[0] == 3:
        n = partial[1]
        return (10, 24, 20, n), z - (54 + n)
    return tuple(elements.NRSRHF_CONFIGURATION[z]), 0


def atom_scf(symbol, conf=None, charge=0):
    """Spherically averaged spin-free X2C Hartree-Fock atom or ion, all
    electrons, in pySCF's configuration or in conf (s, p, d, f electrons)."""
    import basis_set_exchange as bse
    from pyscf import gto
    from pyscf.scf import atom_hf
    bas = bse.get_basis(BASIS, elements=[symbol], fmt="nwchem", header=False,
                        uncontract_general=True, uncontract_segmented=True)
    mol = gto.Mole()
    mol.atom = "%s 0 0 0" % symbol
    mol.basis = {symbol: gto.basis.parse(bas, symb=symbol)}
    mol.nucmod = "G"
    mol.charge = charge
    mol.spin = (gto.charge(symbol) - charge) % 2
    mol.verbose = 4
    mol.build()
    mf = atom_hf.AtomSphAverageRHF(mol)
    if conf is not None:
        table = list(mf.atomic_configuration)
        table[gto.charge(symbol)] = list(conf)
        mf.atomic_configuration = table
    mf = mf.x2c()
    mf.max_cycle = 200
    mf.conv_tol = 1e-10
    mf.kernel()
    if not mf.converged:
        raise RuntimeError("atomic HF of %s did not converge" % symbol)
    return mol, mf


def core_density(mol, mf, nshell, partial, r):
    """Spherical core density at the radii r: the lowest nshell[l] radial
    orbitals of each l, every m, doubly occupied, plus the partly filled
    shell spread evenly over its m components."""
    from pyscf.scf import atom_hf
    ao_ang = atom_hf._angular_momentum_for_each_ao(mol)
    # AtomSphAverageRHF.eig orders the orbitals by l, then by energy
    # within each l, the 2l+1 components of a radial orbital together
    mo_l = []
    for l in range(int(ao_ang.max()) + 1):
        mo_l += [l] * int((ao_ang == l).sum())
    mo_l = np.array(mo_l)
    occ = np.zeros(mf.mo_coeff.shape[1])
    for l in range(4):
        idx = np.where(mo_l == l)[0]
        degen = 2 * l + 1
        nfull = nshell[l]
        occ[idx[:nfull * degen]] = 2.0
        if partial is not None and partial[0] == l:
            occ[idx[nfull * degen:(nfull + 1) * degen]] = partial[1] / degen
    # a closed or evenly filled shell is spherical (Unsold), so one
    # direction is enough; a generic one avoids the nodes of single m
    d = np.array([0.3713906763541037, 0.5570860145311556, 0.7427813527082074])
    ao = mol.eval_gto("GTOval_sph", r[:, None] * d[None, :])
    phi = ao @ mf.mo_coeff
    return (phi ** 2) @ occ, occ


def radial_grid(n, rmin=1e-7, rmax=25.0):
    x = np.linspace(math.log(rmin), math.log(rmax), n)
    r = np.exp(x)
    return r, r * (x[1] - x[0])          # dr = r dx


NTAB = 300
RTAB_MIN = 1e-6
RHO_END = 1e-8


def make_table(r, rho):
    """ln(rho) at NTAB points uniform in ln(r), from RTAB_MIN to the end
    of the useful core density, and the slope of the exponential tail."""
    from scipy.interpolate import CubicSpline
    lr, lrho = np.log(r), np.log(np.maximum(rho, 1e-300))
    # end: rho below RHO_END, or the first point where rho stops
    # decreasing (ripples of the basis-set tail), whichever comes first
    iend = int(np.argmax(rho < RHO_END)) if (rho < RHO_END).any() else len(r) - 1
    rises = np.where(np.diff(rho[:iend + 1]) >= 0.0)[0]
    if len(rises):
        iend = int(rises[0])
    x0, x1 = math.log(RTAB_MIN), lr[iend]
    xk = np.linspace(x0, x1, NTAB)
    yk = np.interp(xk, lr, lrho)
    # tail: rho(r) = rho(r_end) exp(-kappa (r - r_end)), kappa from the
    # last table interval
    rk = np.exp(xk)
    kappa = -(yk[-1] - yk[-2]) / (rk[-1] - rk[-2])
    if kappa <= 0.0:
        raise ValueError("table does not decrease at its end")
    return x0, (x1 - x0) / (NTAB - 1), yk, kappa, CubicSpline(xk, yk, bc_type="natural")


def table_rho(x0, dx, yk, kappa, spl, r):
    """Density and its radial derivative from the table, as APOST-3D
    evaluates them."""
    x = np.log(r)
    xend = x0 + dx * (len(yk) - 1)
    rho = np.empty_like(r)
    drho = np.empty_like(r)
    inner = x < x0
    tail = x > xend
    mid = ~inner & ~tail
    rho[inner] = math.exp(yk[0])
    drho[inner] = 0.0
    s, s1 = spl(x[mid]), spl(x[mid], 1)
    rho[mid] = np.exp(s)
    drho[mid] = rho[mid] * s1 / r[mid]
    rend = math.exp(xend)
    rho[tail] = math.exp(yk[-1]) * np.exp(-kappa * (r[tail] - rend))
    drho[tail] = -kappa * rho[tail]
    return rho, drho


def table_and_write(meta, r, rho, out):
    x0, dx, yk, kappa, spl = make_table(r, rho)
    t, dt = table_rho(x0, dx, yk, kappa, spl, r)
    rend = math.exp(x0 + dx * (NTAB - 1))
    dref = np.gradient(rho, r)
    # the table over its own range; the nucleus (constant inside 1e-6
    # bohr) and the exponential tail are reported on their own
    # checked where the core can matter next to a valence density
    # (rho > 1e-6), the derivative from 1e-4 bohr on (inside it the density
    # is flat, the finite nucleus); the far tail is only reported
    inside = (r >= RTAB_MIN) & (r <= rend)
    strict = inside & (rho > 1e-6)
    big = strict & (r >= 1e-4)
    far = inside & (rho <= 1e-6)
    # monotonic on a fine grid inside the table
    xf = np.linspace(x0, x0 + dx * (NTAB - 1), 50 * NTAB)
    rises = int((spl(xf, 1) > 0.0).sum())
    res = dict(meta)
    res.update({
        "table_points": NTAB, "lnr_first": x0, "dlnr": dx,
        "r_end": float(rend), "tail_kappa": float(kappa),
        "lnrho": yk.tolist(),
        "max_relative_error_rho": float(np.max(np.abs(t[strict] - rho[strict]) / rho[strict])),
        "max_relative_error_drho": float(np.max(np.abs(dt[big] - dref[big]) / np.abs(dref[big]))),
        "rho0_relative_error": float((t[0] - rho[0]) / rho[0]),
        "max_relative_error_far_tail_rho": float(np.max(np.abs(t[far] - rho[far]) / rho[far])) if far.any() else 0.0,
        "spline_rising_points": rises,
    })
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    print("%s core %d: table to %.2f bohr, rho error %.1e, rho' error %.1e, "
          "rho(0) error %.1e, far-tail error %.1e, rising points %d -> %s" % (
              meta["symbol"], meta["ncore"], res["r_end"],
              res["max_relative_error_rho"], res["max_relative_error_drho"],
              res["rho0_relative_error"], res["max_relative_error_far_tail_rho"],
              rises, out))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("symbol", nargs="?")
    ap.add_argument("ncore", nargs="*", help="core sizes, 54f for 54 electrons with 4f8")
    ap.add_argument("--out", default=".")
    ap.add_argument("--retable", nargs="+", metavar="NPZ")
    a = ap.parse_args()

    if a.retable:
        for f in a.retable:
            d = np.load(f, allow_pickle=True)
            meta = json.loads(str(d["meta"]))
            out = os.path.join(a.out, "%s-%d%s.json" % (
                meta["symbol"], meta["ncore"], "f" if meta.get("core_4f8") else ""))
            table_and_write(meta, d["r"], d["rho"], out)
        return

    from pyscf import gto, __version__ as pyscf_version
    symbol = gto.mole._std_symbol(a.symbol)
    t0 = time.time()
    r, w_r = radial_grid(6000)
    atoms = {}
    for label in a.ncore:
        ncore, f8 = parse_core(label)
        nshell, partial = core_shells(symbol, ncore, f8)
        conf, charge = atom_config(symbol, partial)
        if (conf, charge) not in atoms:
            atoms[(conf, charge)] = atom_scf(symbol, conf, charge)
        mol, mf = atoms[(conf, charge)]
        rho, _ = core_density(mol, mf, nshell, partial, r)
        meta = {
            "Z": gto.charge(symbol), "symbol": symbol, "ncore": ncore,
            "core_4f8": f8,
            "core_shells": {L_LETTERS[l]: nshell[l] for l in range(4)},
            "partial_shell": None if partial is None else
            {"l": L_LETTERS[partial[0]], "electrons": partial[1]},
            "method": "spherically averaged HF, spin-free X2C-1e, Gaussian "
                      "nucleus, %s uncontracted (Basis Set Exchange), pySCF %s"
                      % (BASIS, pyscf_version),
            "atom_configuration_spdf": list(conf),
            "atom_charge": charge,
            "atom_energy": float(mf.e_tot),
        }
        npz = os.path.join(a.out, "%s-%s-radial.npz" % (symbol, label))
        np.savez(npz, r=r, w_r=w_r, rho=rho, meta=json.dumps(meta))
        out = os.path.join(a.out, "%s-%s.json" % (symbol, label))
        table_and_write(meta, r, rho, out)
    print("time %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
