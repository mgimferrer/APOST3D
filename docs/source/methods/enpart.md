# ENPART - Energy partitioning into one- and two-center terms (IQA)

`ENPART` decomposes the molecular energy into **one-center** (atomic
self-energy) and **two-center** (interatomic interaction) terms, in the
spirit of the Interacting Quantum Atoms (IQA) approach, using fuzzy
real-space atoms (e.g. `TFVC`):

*E* = Σ<sub>A</sub> *E*<sub>self</sub>(A) + Σ<sub>A&lt;B</sub> *E*<sub>int</sub>(A,B)

Each interaction energy collects the nuclear repulsion, the two
electron-nuclear attractions, the classical (Coulomb) electron repulsion
and the exchange-correlation (xc) energy between the two atoms. It works for
Hartree-Fock, Kohn-Sham DFT (LDA, GGA, meta-GGA and global-hybrid functionals)
and correlated (CASSCF/CISD) wavefunctions.

```{admonition} Cite
:class: note

Hartree-Fock: P. Salvador, M. Duran and I. Mayer, *J. Chem. Phys.*,
**2001**, 115, 1153-1157; P. Salvador and I. Mayer, *J. Chem. Phys.*,
**2004**, 120, 5046-5052. KS-DFT (bond order density approach and
zero-error strategy): P. Salvador and I. Mayer, *J. Chem. Phys.*,
**2007**, 126, 234113; M. Gimferrer and P. Salvador, *J. Chem. Phys.*,
**2023**, 158, 234105. See [How to cite](../citations.md).
```

## How it works

1. **One-electron terms.** Kinetic energy (one-center only) and
   electron-nuclear attraction are integrated on the main (one-electron)
   grid. The nuclear repulsion is exact.
2. **Coulomb term.** The classical electron-electron repulsion is a 6-D
   integral, computed numerically. For the one-center terms the second
   electron's coordinates use a copy of the grid rotated by a small
   angle, so that the two electrons never sit on the same points.
3. **Exchange-correlation term**, depending on the wavefunction:
   - **Hartree-Fock**: the exact exchange, integrated like the Coulomb
     term.
   - **KS-DFT**: the one-center terms come from the functional's energy
     density integrated within each atom ("exact" one-center terms). The
     interatomic terms come from evaluating the functional on the **bond
     order density** (BODEN) of each atom pair. For a meta-GGA, the
     kinetic energy density of the pair is built from the same
     orbital products as the BODEN and its gradient. The one-center terms are
     then rearranged so that all terms add up exactly to the KS-DFT
     exchange-correlation energy. For a global hybrid, the exact-exchange
     fraction is computed as in Hartree-Fock and added in the
     two-electron part.
   - **CASSCF/CISD**: the xc density built from the 1- and 2-RDMs (read
     from the `# DM` block) is diagonalized, and the resulting terms are
     integrated numerically. With `CORRELATION` the exchange and
     correlation parts are given separately.
4. **Pairs with a small bond order (`THREBOD`).** For pairs of atoms
   whose bond order is below the `THREBOD` threshold, the integration
   (6-D for the exchange, BODEN for KS-DFT) is skipped, and the pair's
   **whole** exchange-correlation term is estimated by a multipolar
   expansion of the xc density, from charge-charge up to
   quadrupole-quadrupole terms (E. Francisco *et al.*, *J. Comput.
   Chem.*, **2017**, 38, 816-829). For Hartree-Fock and KS-DFT the xc
   density is that of the (Kohn-Sham) determinant, and for CASSCF/CISD
   the one built from the RDMs. For a hybrid functional, the (1 − *a*) share
   appears in the DFT part and the *a* share, *a* being the
   exact-exchange fraction, with the HF-type exchange. For the DFT part,
   the self terms are then built as usual (the functional within the atom
   minus half of each pair term), so its total does not change. For the
   exchange (Hartree-Fock, the exact-exchange share of hybrids) and for
   correlated wavefunctions, the multipolar estimate replaces the pair
   term and the one-center terms are not changed.

   The default threshold, a bond order of 0.005, was chosen for a good
   accuracy/cost ratio. `THREBOD -1` computes every pair.
5. **Zero-error strategy.** The 6-D integrations carry a numerical error
   of the order of 1 kcal/mol even with good grids. When the `.fchk` file
   contains the reference electron-electron energy (see below), the
   two-electron energy is compared with it. If the error exceeds
   `TWOELTOLER` (0.25 kcal/mol by default), the one-center two-electron
   terms are recomputed with a second rotation of the grid, and the two
   results are interpolated so that the error vanishes. Interatomic terms
   are not modified.

## Requirements and input

- A **real-space** atomic definition (`TFVC` recommended,
  [`TFVCALL` with an ECP](../guide/aim.md#atoms-with-an-ecp)). ENPART stops
  with an error for Hilbert-space schemes (`MULLIKEN`, `LOWDIN`, ...) and
  for [QTAIM atoms](../guide/qtaim.md), which have no weight functions.
- A `.fchk` file of the wavefunction. For correlated wavefunctions, the
  1- and 2-RDMs in a [`# DM` block](../input/dm.md).
- **Reference energies**, recommended: the kinetic, electron-nuclear and
  electron-electron energies of the calculation, appended to the `.fchk`
  file, enable the integration-error checks and the zero-error strategy.
  For Gaussian they are added with `utils/get_energy_g16`, and `.fchk`
  files written from pySCF with `utils/apost3d.py` or from ORCA with
  `utils/orca2fchk.py` already contain them. See
  [Preparing the wavefunction](../guide/wavefunctions.md#gaussian).
- A calculation **without density fitting** (ORCA: `NoRI`), see
  [Density fitting and ENPART](../guide/wavefunctions.md#density-fitting-and-enpart).
- **Pseudopotentials** (ECPs) are supported. The reference
  electron-nuclear energy then includes the ECP energy, and the ECP
  matrix written to the `.fchk` file (by the same utilities) is split
  among the atoms, Mulliken-like, and added to the one-atom
  electron-nuclear terms. With Gaussian the matrix carries a small
  rounding error, see
  [get_energy_g16](../tools/utilities.md#get_energy_g16).
- Only the **electronic energy** is decomposed: Gaussian wavefunctions
  from calculations with an empirical dispersion correction (e.g.
  Grimme's GD3) cannot be decomposed directly. For pySCF, `apost3d.py`
  removes the dispersion energy from the reference electron-electron
  energy, and the energies `orca2fchk.py` writes for ORCA never include
  it (see [Preparing the wavefunction](../guide/wavefunctions.md)).

```text
# METHOD
TFVC
ENPART
#
# ENPART
LIBRARY
EX_FUNCTIONAL 106
EC_FUNCTIONAL 131
#
```

The full keyword list is in [Block section # ENPART](../input/enpart.md).

### Choosing the functional

The functional must be the one used to compute the wavefunction. It is
given with a predefined keyword (`B3LYP`, `PBE0`, ...) or with `LIBRARY`
and its [libxc](https://libxc.gitlab.io/functionals/) identifiers. The
keywords, their libxc ids and how to give a functional by its ids are in
[Block section # ENPART](../input/enpart.md).

| Functional family | Supported |
|---|---|
| LDA, GGA | yes |
| Global hybrid GGA (B3LYP, PBE0, ...) | yes |
| Meta-GGA and hybrid meta-GGA (TPSS, M06-2X, ...) | yes |
| Range-separated hybrids (CAM-B3LYP, ωB97X, LC-ωPBE, HSE, ...) | no |
| Functionals with VV10 nonlocal correlation | no |
| Double hybrids (B2PLYP, ...) | no |

Range-separated and VV10 functionals, and ids that are not exchange or
correlation functionals, stop the run with a message before any energy
is computed. Double hybrids can't be decomposed with ENPART.

```{admonition} Same name, different functional
:class: warning

Programs do not agree on what some names mean (ORCA's B3LYP, for
example, is not Gaussian's): see the list in
[Block section # ENPART](../input/enpart.md). A mismatched functional is
not always obvious in the output, because the zero-error strategy can
absorb it into the one-center terms (see *Checking the result* below).
```

## Reading the output

The excerpts below come from water, RKS SVWN/cc-pVDZ from Gaussian 16,
with the `SVWN` keyword, `THREBOD -1` and a 40 × 146 two-electron grid
(test `H2O-SVWN`), unless said otherwise.

**Section header.** The wavefunction, the atomic definition and how to
read the matrices:

% source: tests/reference/H2O-SVWN.apost
```text
  Wavefunction                            : KS-DFT, restricted
  Atomic definition                       : TFVC (real space)

  Each matrix below holds the one-center (self) terms on the diagonal and
  the whole A-B pair term off it; its total adds the diagonal and one
  triangle. Energies in au.
```

Every matrix follows this convention: the diagonal element of atom A is
its one-center term, and each off-diagonal element is the **whole** A–B
term (not half of it), so the total is the sum of the upper triangle
including the diagonal.

**Functional** (KS-DFT). `DENSITY FUNCTIONAL` lists each libxc component
with its id, kind, family, exact-exchange fraction (hybrids) and
references.

**One-electron terms.** `ELECTRON-NUCLEAR ATTRACTION` and
`NUCLEAR-NUCLEAR REPULSION` are matrices, and `KINETIC ENERGY` is a column
per atom, since the kinetic energy has no pair terms. It is the integral of
$-\tfrac12\sum_i \phi_i\nabla^2\phi_i$ over each atom. Programs that use
$\tfrac12\sum_i |\nabla\phi_i|^2$ give the same total but other atomic values (the
difference can be 0.3 au), because fuzzy atoms have no zero-flux surfaces. With reference
energies in the `.fchk`, the electron-nuclear and kinetic totals are
followed by their integration errors:

% source: tests/reference/H2O-SVWN.apost
```text
    ELECTRON-NUCLEAR ATTRACTION
                 1  O        2  H        3  H
    1  O  -184.541900   -6.401580   -6.401580
    2  H    -6.401580   -0.662117   -0.257146
    3  H    -6.401580   -0.257146   -0.662117
  Electron-nuclear attraction (au)        :    -198.9264416
  Integration error (kcal/mol)            :           0.01
```

**DFT exchange-correlation** (KS-DFT). `DFT EXCHANGE-CORRELATION (BODEN)`
counts the atom pairs computed from the bond order density and those
below `THREBOD`, taken from the multipolar expansion (with a note on how
they are treated). `DFT EXCHANGE-CORRELATION BY ATOM` gives, for each
atom, the functional integrated within the atom and its self term (the
same minus half of each of its pair terms), and `DFT
EXCHANGE-CORRELATION ENERGY` is the final matrix:

% source: tests/reference/H2O-SVWN.apost
```text
    DFT EXCHANGE-CORRELATION ENERGY
  The whole exchange-correlation energy (pure functional).
                 1  O        2  H        3  H
    1  O    -8.499027   -0.181470   -0.181470
    2  H    -0.181470   -0.059764   -0.000592
    3  H    -0.181470   -0.000592   -0.059764
  DFT exchange-correlation (au)           :      -8.9820876
```

For a pure functional this is the whole exchange-correlation energy. For
a hybrid one it is only the DFT part, as the line under the title says.

**Two-electron integration error.** With reference energies, the
electron-electron energy integrated on the first grid is compared with the
reference, and the zero-error strategy is applied when the error exceeds
`TWOELTOLER`:

% source: tests/reference/H2O-SVWN.apost
```text
    TWO-ELECTRON INTEGRATION ERROR
  Electron-electron energy (au)           :      37.8660400
  Integration error (kcal/mol)            :          -3.15
  Tolerance (kcal/mol)                    :           0.25
  Zero-error correction                   : applied to the one-center terms
  Error on the rotated grid (kcal/mol)    :         -10.47
  Same-sign error on both grids: extrapolating, not interpolating
  Damping parameter                       :       1.4303674
  Corrected electron-electron energy (au) :      37.8710578
  Corrected integration error (kcal/mol)  :           0.00
```

Below the tolerance the section says the correction is not needed, and
without reference energies it says that the error is neither estimated
nor corrected. Either way, **the matrices printed after this section hold
the final values**: when the correction is applied, their one-center
Coulomb and exchange terms are the corrected ones (pair terms do not
change).

**Two-electron terms.** `COULOMB ENERGY`, then:

- Hartree-Fock: `EXCHANGE ENERGY (HARTREE-FOCK)`, the exchange matrix.
- Hybrid functional: `EXACT-EXCHANGE SHARE` and `EXCHANGE-CORRELATION
  ENERGY`, the complete exchange-correlation terms (DFT part +
  exact-exchange share).
- Pure functional: nothing more, its exchange-correlation is the DFT part
  printed before.

```{admonition} Hybrid functionals: the exact exchange is printed already scaled
:class: important

`EXACT-EXCHANGE SHARE` is the HF-type exchange **multiplied by the
exact-exchange fraction** *a* of the functional (0.20 for B3LYP), i.e. the
part of the exchange that enters the energy. The matrices add up directly:

DFT EXCHANGE-CORRELATION ENERGY + EXACT-EXCHANGE SHARE =
EXCHANGE-CORRELATION ENERGY

The full, unscaled HF-type exchange of the Kohn-Sham orbitals is printed
only with `VERBOSE 1`, as `HF-TYPE EXCHANGE, UNSCALED` (see below).
```

For water, triplet UKS B3LYP (test `H2O-T-B3LYP`):

% source: tests/reference/H2O-T-B3LYP.apost
```text
    EXACT-EXCHANGE SHARE
  0.200 x the HF-type exchange: the exact-exchange part of the
  functional, already scaled, as it enters the energy.
                 1  O        2  H        3  H
    1  O    -1.632043   -0.035634   -0.035634
    2  H    -0.035634   -0.022492   -0.002560
    3  H    -0.035634   -0.002560   -0.022492
  Exact-exchange share (au)               :      -1.7508558
```

**IQA energy terms.** The final decomposition, titled with the atomic
definition:

% source: tests/reference/H2O-SVWN.apost
```text
    IQA ENERGY TERMS (TFVC)
  Self-energies on the diagonal, interaction energies off it.
                 1  O        2  H        3  H
    1  O   -74.525171   -0.529874   -0.529874
    2  H    -0.529874   -0.302328    0.139016
    3  H    -0.529874    0.139016   -0.302328
  Total energy (au)                       :     -76.0505598
  Energy in the .fchk file (au)           :     -76.0505886
  Integration error (au)                  :       0.0000288
  Integration error (kcal/mol)            :           0.02
```

The diagonal elements are the atomic self-energies *E*<sub>self</sub>(A)
and the off-diagonal ones the interaction energies *E*<sub>int</sub>(A,B).

**Atomic energies and classical interactions.** Built from the final
matrices:

- `ATOMIC ENERGIES`: each atom's self-energy and its additive energy,
  *E*<sub>A</sub> = *E*<sub>self</sub>(A) + ½ Σ<sub>B</sub>
  *E*<sub>int</sub>(A,B). The additive energies add up to the total
  energy.
- `CLASSICAL INTERACTION ENERGIES`: the electron-nuclear, nuclear-nuclear
  and Coulomb part of each interaction energy. The rest of it,
  *E*<sub>int</sub>(A,B) − *V*<sub>cl</sub>(A,B), is the
  exchange-correlation part: the off-diagonal element of `EXCHANGE
  ENERGY (HARTREE-FOCK)`, `EXCHANGE-CORRELATION ENERGY` (hybrids) or `DFT
  EXCHANGE-CORRELATION ENERGY` (pure functionals).

% source: tests/reference/H2O-SVWN.apost
```text
    ATOMIC ENERGIES
  Additive energy = self-energy + half of each interaction energy of the atom;
  the additive energies add up to the total energy.
  Atom    Self-energy    Additive
    1  O   -74.525171  -75.055045
    2  H    -0.302328   -0.497757
    3  H    -0.302328   -0.497757
  Total    -75.129828  -76.050560
```

**Fragments.** With `DOFRAGS`, every matrix and per-atom table is followed
by its fragment version (`FRAGMENT ...`): the diagonal of a fragment
matrix is the fragment's one-center term (those of its atoms plus the
pair terms between them), the off-diagonal elements the terms between
fragments.

### External electric field

When the `.fchk` file comes from a calculation in a static electric field
(Gaussian's `Field` keyword, with the field read from the `External
E-field` block), the wavefunction summary shows the field, and ENPART
adds an `EXTERNAL ELECTRIC FIELD` section after the one-electron terms.
This works for Hartree-Fock and KS-DFT wavefunctions. For a correlated
(CASSCF/CISD) wavefunction in a field, ENPART stops with a message.
For water, RHF/cc-pVDZ in a field of 0.005 au along *z* (test
`H2O-RHF-FIELD`, which also uses `POLAR` and therefore prints 13
decimals):

% source: tests/reference/H2O-RHF-FIELD.apost
```text
    EXTERNAL ELECTRIC FIELD
  Field x, y, z (au)                      : 0.000000  0.000000  0.005000
  Electronic dipole term (au)             :      -0.0041737867811
  Nuclear dipole term (au)                :      -0.0000000000200
  Field interaction energy (au)           :      -0.0041737868011
```

- The field interaction energy follows Gaussian's convention,
  *E* = +**μ**·**F**, with **F** the field vector of the `.fchk` file
  (printed above): the energy goes down when the dipole points against
  that vector. It equals the molecular dipole times the field.
- It is **not** part of the IQA terms: the IQA matrices decompose the
  energy without it, and the energy check of `IQA ENERGY TERMS` adds it
  to their total before comparing with the energy of the `.fchk` (which
  includes it). The integration errors are therefore those of a
  field-free calculation.
- `FIELD INTERACTION PER ATOM` splits it into an intrinsic dipole term
  per atom (origin independent) and a charge-transfer term (origin
  dependent). The two columns add up to the field interaction energy.

### More detail: VERBOSE 1

`VERBOSE 1` in `# METHOD` also prints the intermediate matrices, for
checks and development (the results do not change):

- KS-DFT: the BODEN integral of each atom pair (`multipolar` for the pairs
  below `THREBOD`), `DFT EXCHANGE-CORRELATION, PAIR TERMS` and `DFT
  EXCHANGE-CORRELATION, ONE-CENTER TERMS` (the functional integrated
  within each atom, before half of each pair term is moved out of it).
  For a meta-GGA, the share of each pair's BODEN where libxc limits the
  density gradient by the kinetic energy density, and the mean
  τ<sub>W</sub>/τ of the pair.
- hybrid functionals: `HF-TYPE EXCHANGE, UNSCALED`, the full HF-type
  exchange before the exact-exchange fraction is applied.
- when the zero-error correction is applied, the two-electron matrices
  integrated on the first grid, titled `..., BEFORE THE ZERO-ERROR
  CORRECTION` (for a correlated wavefunction with `CORRELATION`, also the
  separate exchange and correlation).

Each comes with its fragment version under `DOFRAGS`.

### Correlated wavefunctions

CASSCF and CISD wavefunctions (also FCI) print the same sections, with
`EXCHANGE-CORRELATION ENERGY` built from the 1- and 2-RDMs (the 2-RDM
minus its Coulomb part: exchange plus cumulant) in place of the exchange
or the DFT terms, and the same
`TWO-ELECTRON INTEGRATION ERROR` section. With `CORRELATION` in
`# ENPART`, the exchange-correlation is also split into `EXCHANGE ENERGY`
and `CORRELATION ENERGY`. The zero-error correction applies to the
exchange-correlation as a whole, never to exchange or correlation
separately, so:

- without the correction (error within `TWOELTOLER`, or no reference
  energies), the separate exchange and correlation matrices are printed,
  and they add up to the exchange-correlation.
- with the correction, only the corrected `EXCHANGE-CORRELATION ENERGY`
  is printed, with a note. `VERBOSE 1` also prints the exchange and
  correlation before the correction.

## Checking the result

- **The final integration error is not a quality check by itself** when
  the zero-error strategy has been applied: it is close to zero by
  construction, even if the functional does not match the wavefunction.
- The informative numbers are the one-electron integration errors, the
  two-electron error **before** the zero-error strategy (the first
  `Integration error` of `TWO-ELECTRON INTEGRATION ERROR`: about −5 to
  +6 kcal/mol in the tests of light-atom molecules with the 40 × 146
  two-electron grid), and the damping parameter (0.1 to 1.8 in the
  tests). H₂ is an exception: 10.7 kcal/mol with that grid and the right
  functional. For small molecules of light atoms (water, the water dimer,
  ...), an error of tens of kcal/mol points to a functional that does
  not match the wavefunction (ORCA's and Gaussian's B3LYP differ by
  about 23 kcal/mol for water). Heavier atoms give larger errors even
  with the right functional (−13.7 kcal/mol for HI with def2-SVP and its
  pseudopotential on the 40 × 146 grid). For transition-metal complexes
  the grids are still being tuned, so this check is less telling there.
- **Grid or functional?** Repeat with a larger two-electron grid: an error of
  the grid gets smaller, the one of a wrong functional stays. For H₂ (B3LYP)
  with 70 × 434 points the first error is −0.03 kcal/mol with `B3LYP`, and 28.0
  with `HF`. For water (ORCA's B3LYP, 40 × 146) it is −3.3 with the right
  functional, −12.7 with `BLYP` and 224.5 with `HF`. The final error is zero in
  all of them.
- Without reference energies, the final integration error is the raw
  numerical error and depends strongly on the two-electron grid,
  especially for heavier atoms.

## Grids and cost

- **One-electron grid** (also used for the DFT exchange-correlation):
  150 radial × 590 angular points per atom by default for ENPART, always
  with the `LEGACY` radial points (see
  [ENPART and the LEGACY grid](../input/grid.md#enpart-and-the-legacy-grid)).
- **Two-electron grid**: 150 × 590 by default, set with `RADIAL_2E` and
  `ANGULAR_2E` in the optional `# GRID` block (see
  [Block section # GRID](../input/grid.md)). The rotation angles of the
  grid are chosen by the program for 146 and 590 angular points, and
  other sizes use the 590 angles, with a warning.
- The 6-D two-electron integrations dominate the cost, which grows with
  the square of the number of points per atom: 40 × 146 is much cheaper
  than 150 × 590 and, with the zero-error strategy, useful for tests and
  larger systems. For publication-quality ENPART numbers keep the
  default.
  `THREBOD` saves time by skipping weakly bonded pairs.
- The DFT part stores the orbital gradients on the one-electron grid:
  about 2 MB per occupied orbital and atom (twice that for unrestricted
  wavefunctions).
