# EOS - Effective oxidation states

The **effective oxidation states** (EOS) analysis assigns formal oxidation
states to atoms or fragments (metal centers, ligands) directly from the
wavefunction. It makes the fragments "compete" for the electrons through
their [effective fragment orbitals](effao.md) (EFOs), and gives a
**reliability index** R(%) that says how clear-cut the assignment is. It
works for any wavefunction and any atomic definition, and needs no Lewis
structure or bond assignment.

```{admonition} Cite
:class: note

E. Ramos-Cordoba, V. Postils and P. Salvador, *J. Chem. Theory Comput.*,
**2015**, 11, 1501-1508. Review: M. Gimferrer, *Theor. Chem. Acc.*,
**2026**, 145, 74. See [How to cite](../citations.md).
```

## How it works

1. **Spin-resolved EFOs.** For each fragment, the EFOs of the alpha and of
   the beta density are obtained ([EFFAO](effao.md)), with occupations
   between 0 and 1. The gross occupations are used, so that all fragments
   are compared on the same footing (with Mulliken atoms too, since version 5.1).
2. **Electron assignment.** For each spin, the EFOs of all fragments are
   pooled and sorted by decreasing occupation, and the $N_\alpha$ (or
   $N_\beta$) electrons are assigned one by one to the most occupied ones.
   Occupations are not rounded: a fragment can win an electron with an
   EFO occupied less than 0.5 if no other fragment has a more occupied one.
3. **Oxidation states.** A fragment that received $n_F$ electrons (alpha
   plus beta) has the oxidation state $\mathrm{OS}(F) = Z_F - n_F$, where
   $Z_F$ is the sum of the nuclear charges of its atoms (the effective
   ones if pseudopotentials are used).
4. **Reliability index.** The last EFO that received an electron (LO,
   last occupied) and the most occupied EFO of any other fragment that did
   not (FU, first unoccupied) are the frontier EFOs. For each spin σ,

   $$
   R_\sigma(\%) = 100\,\min\!\left(1,\ \lambda^\sigma_{\mathrm{LO}} - \lambda^\sigma_{\mathrm{FU}} + \tfrac12\right),
   $$

   and the overall index is $R = \min(R_\alpha, R_\beta)$. A gap of half an
   electron or more gives 100. Two frontier EFOs with the same occupation
   on different fragments give 50, i.e. two equally plausible assignments
   (see point 5).

   As a rule of thumb, $R > 80$ is a clear-cut ionic assignment. 60 to 80
   means significant covalency, but the assignment still holds. Below 60
   the bond is highly covalent and the result may depend on the
   wavefunction and the atomic definition, so look at the frontier EFOs
   and compare with other descriptors.
5. **Near-degenerate frontier EFOs.** If EFOs are within 0.0025 of the
   last occupied one, the electron(s) are shared evenly among them: the
   program prints `Electron assignment : fractional` and a `WARNING` line
   saying how many electrons are shared by how many EFOs. When these EFOs
   belong to different fragments, the oxidation states become fractional
   (e.g. two equivalent ligands sharing one electron get −1.5 each), and
   R of that spin is 50, because the electrons could be on any of them.
   A second value, `R (%) after the split, next EFO`, takes the sharing as
   the assignment and compares the shared EFOs with the next EFO after
   them. It says how clear-cut the shared assignment is. In H₂ each atom
   gets half an electron of each spin: R is 50, and 100 after the split.

For a closed-shell wavefunction the beta assignment is the same as the
alpha one, so only the alpha EFOs are computed.

## Requirements and input

- Any atomic definition but `LOWDIN-W`. Recommended: `TFVC`,
  or [`TFVCALL` with an ECP](../guide/aim.md#atoms-with-an-ecp), and `QTAIM` in
  real space, `IAO` or `IAO-REVISED` in Hilbert space (HF and KS-DFT
  only). Mulliken, Löwdin, Löwdin-Davidson and NAO atoms are available too, but
  Mulliken and Löwdin atoms are not recommended, and the ranges of R above are
  not for them (see [Which one to use](../guide/aim.md#which-one-to-use)). Every
  scheme but `AIMALL-INT` writes the EFOs to a `.fchk` file.
- Any wavefunction: restricted or unrestricted single determinants, and
  correlated wavefunctions. For a closed-shell correlated wavefunction the
  `.fchk` file is enough. For an open-shell one the alpha and beta
  densities come from the 1-RDM: give its file with `DM 1` and a
  [`# DM` block](../input/dm.md). Without it the run stops.
- Fragments are required (`DOFRAGS` and a
  [`# FRAGMENTS` block](../input/fragments.md)), with every atom in exactly
  one of them. The run stops otherwise. For one oxidation state per atom,
  make every atom a fragment of its own. A good choice for a complex is one fragment per
  metal center and one per ligand.

```text
# METHOD
TFVC
EOS
DOFRAGS
#
# FRAGMENTS
3
1
1
2
2 4
-1
#
```

```{admonition} Open-shell singlets and diradicals
:class: tip

For a correlated **restricted** wavefunction (e.g. CASSCF) of a singlet
diradical, the alpha and beta densities are identical, so EOS assigns the
two electrons of the stretched bond together, to one fragment, instead of
one to each. [GEOS](geos.md), which works with the paired and unpaired
densities instead, is designed for these cases.
```

## Reading the output

The excerpts come from the FeCO₂²⁺ complex, closed-shell RKS PBE, TFVC,
with Fe as fragment 1 and the two CO ligands as fragments 2 and 3 (test
`FeCO2-PBEPBE`, input above). For each spin, the run prints the EFOs of
each fragment ([EFFAO](effao.md)), then the assignment:

% source: tests/reference/FeCO2-PBEPBE.apost
```text
  ------------------------
    EOS, ALPHA ELECTRONS
  ------------------------

  EFOs in the assignment                  : 41
  Electron assignment                     : integer

  Frag.  Electrons  Last occ.  First unocc.
  -----------------------------------------
      1      12.00      0.837         0.321
      2       7.00      0.787         0.084
      3       7.00      0.787         0.084
  -----------------------------------------
  Reliability index R (%)                 :         96.612
```

- `Electrons`: alpha electrons assigned to the fragment.
- `Last occ.` / `First unocc.`: gross occupations of the fragment's last
  EFO that received an electron and of its first one that did not.
- R(%) is computed from the smallest `Last occ.` (0.787, a CO EFO) and the
  largest `First unocc.` of the other fragments (0.321, on Fe):
  100 × (0.787 − 0.321 + 0.5) = 96.6.
- When several fragments share electrons (point 5 of [How it works](#how-it-works)),
  R(%) is 50, the line `R (%) after the split, next EFO` follows it, and
  `Overall R (%) after the split` follows the overall R(%) at the end.
  `Last occ.` is then the last shared EFO of the fragment, and
  `First unocc.` its next one.

Since the wavefunction is closed-shell, the beta electrons are assigned as
the alpha ones (`The beta density equals the alpha one`) and the final
table follows:

% source: tests/reference/FeCO2-PBEPBE.apost
```text
  -----------------------------
    FRAGMENT OXIDATION STATES
  -----------------------------

  Frag.  Oxidation state
  ----------------------
      1             2.00
      2             0.00
      3             0.00
  ----------------------
  Total             2.00
  Overall reliability index R (%)         :         96.612
```

Iron receives 12 alpha and 12 beta electrons, 24 of its 26: Fe(II) with
two neutral CO ligands, an unambiguous assignment. The total oxidation
state is the charge of the molecule.

An open-shell case, with two atomic definitions: the doublet
[Fe(CN)₅NO]³⁻ (UKS BLYP, the wavefunction of the test `FeCN5NO3--UBLYP`). The
alpha electrons decide the overall R(%):

| | Last occupied EFO (Fe) | First unoccupied EFO (NO) | R(%) | Fe | each CN | NO |
|---|---|---|---|---|---|---|
| `TFVC` | 0.638 | 0.292 | 84.6 | +2 | −1 | 0 |
| `IAO` | 0.711 | 0.269 | 94.2 | +2 | −1 | 0 |

Both give Fe(II), five CN⁻ and a neutral NO. The values of R are different, so
compare R only between calculations with the same atoms.

## Files written

- `<jobname>-EOS-EFOs.fchk`: the EFOs of all fragments as orbitals, for
  any viewer that reads `.fchk` files. With a real-space scheme they are
  basis-set approximations, not to be used to judge an EFO's shape (see
  [Visualizing orbitals](../guide/visualization.md#orbital-fchk-files)).
- `<jobname>-EOS-EFOs-unweighted.fchk` with `BECKE`, `BECKE-RHO`, `TFVC`
  or `TFVCALL` atoms: the same EFOs before the multiplication by the
  fragment's weight, for viewers that apply it themselves (see [The
  unweighted files](../guide/visualization.md#the-unweighted-files)).
- Cube files of selected EFOs with `CUBE`.

## Checking the result

- **Look at R(%)**, and for values below about 80, at the frontier EFOs
  themselves: their shape shows which bond is being split, and how
  polarized it is.
- **Compare atomic definitions** in borderline cases (e.g. `TFVC` against
  `IAO` or `QTAIM`): a robust assignment doesn't change.
- **Fractional oxidation states** mean near-degenerate frontier EFOs on
  different fragments (symmetry-equivalent ligands, mixed valence), not an
  error.
- The total oxidation state must equal the charge of the molecule.
