# Atoms in molecules

An atom in a molecule is not uniquely defined: every analysis in APOST-3D
first needs a rule that says which part of the wavefunction belongs to
each atom, an **atoms-in-molecules (AIM) scheme**. It is chosen with one
keyword in `# METHOD`, and every analysis of the run uses it.

There are two families:

- **Real-space** schemes split the three-dimensional space. Each atom A
  has a weight function $w_A(\mathbf r)$ between 0 and 1, close to 1 near
  its nucleus, with $\sum_A w_A(\mathbf r) = 1$ everywhere. The atoms
  overlap ("fuzzy" atoms), and quantities are obtained by numerical
  integration on an atomic grid. Results depend very little on the basis
  set.
- **Hilbert-space** schemes split the basis set instead: an atom is its
  nucleus plus the basis functions centered on it. No integration grid is
  needed, so they are fast, but the results depend on the basis set, and
  become meaningless for large basis sets with diffuse functions. The
  exceptions are the schemes that first build a small set of atomic
  orbitals, `IAO` and `NAO-BASIS`: they depend much less on the basis set.

**QTAIM** atoms are real-space atoms with sharp borders: Bader's basins
of the electron density, where every point belongs to one atom. They
have their own page, [QTAIM atoms](qtaim.md).

All analyses are written in terms of atomic overlap matrices, so the same
code serves both families. The table at the end shows which combinations
are possible.

## Real-space schemes

| Keyword | Scheme |
|---|---|
| `TFVC` | **Topological fuzzy Voronoi cells.** Becke's fuzzy cells, with the size of each pair of neighboring atoms set by the minimum of the electron density along the line between them, and a correction that follows the topology of the density. Results are very close to those of Bader's QTAIM, at a fraction of the cost. **Recommended.** |
| `TFVCALL` | **TFVC with the core densities of the ECPs.** The same as `TFVC` when no atom has an effective core potential. **Recommended for every calculation with an ECP**, see [Atoms with an ECP](#atoms-with-an-ecp). |
| `HIRSH` | **Hirshfeld.** Each atom gets the share of the density that its free, spherical atom would have in the promolecule. Needs the free-atom densities in a `densoutput` file. |
| `HIRSH-IT` | **Iterative Hirshfeld (Hirshfeld-I).** Like Hirshfeld, but the free-atom densities are iterated to the charges of the atoms in the molecule. Needs `densoutput`, with several charge states per element. |
| `BECKE-RHO` | Becke atoms with radii from the density minima, without the TFVC correction. Superseded by `TFVC`. |
| `BECKE` | Becke-type fuzzy atoms with fixed empirical atomic radii, the original scheme of the program. |

The `densoutput` file for the Hirshfeld schemes is built with
[`gen_hirsh`](../tools/utilities.md), which runs Gaussian on the free
atoms.

For `TFVC`, `TFVCALL` and `BECKE-RHO`, the output lists the size ratio
found for each bonded pair of atoms:

% source: tests/reference/FeCO2-PBEPBE.apost
```text
  -----------------------------
    SETTING ATOMIC DEFINITION
  -----------------------------

  Cell stiffness k                        : 4
  Using density along atom pairs to set atomic radii

  Atom pair   1 -   2 : subdivision 11, ratio  0.96049
  Atom pair   1 -   3 : subdivision 11, ratio  0.96049
  ...
  Sum of atomic overlaps, largest error   : 1.98E-05 (from the analytic overlap S)
```

The last line checks the grid for every real-space definition: the
atomic overlap matrices must add up to the overlap matrix of the basis
set, and the largest difference shows how accurately the grid
integrates (the smaller, the better: above 0.1 the output adds a
warning and a larger [`# GRID`](../input/grid.md) is advisable).

The integration grid is described in
[Running a calculation](running.md#integration-grid).

For `HIRSH` and `HIRSH-IT`, the output names the free-atom densities it
read and the elements of the molecule found in them. `HIRSH-IT` then
prints its iterations:

% source: tests/reference/CH3F-HIRSH-IT.apost
```text
  Free-atom densities read from           : densoutput
  densoutput title                        : B3LYP/6-31G(d) atomic densities (H, C, O, F)
  Elements used                           : H C F

  Iterative Hirshfeld populations
  Iter.  Largest change  Total population
  ---------------------------------------
      1        1.42E-01         18.000391
      2        2.69E-02         18.000387
  ...
     31        1.17E-06         18.000384
     32        8.49E-07         18.000384
  ---------------------------------------
  Iterations to convergence               : 32
```

Each iteration integrates the atomic populations with the current
weights, then builds new weights from free-atom densities interpolated
between the two charge states of `densoutput` around each population
(the first iteration gives the plain Hirshfeld populations). `Largest
change` is the largest change of an atomic population from the previous
iteration, and `Total population` their sum, which differs from the
number of electrons only by the integration error. The populations are
converged when no change is above 10⁻⁶. Hirshfeld-I converges slowly
(each iteration removes about a quarter of the change), so this can take
a few tens of iterations, and after 100 the output warns and uses the last
populations. `densoutput` holds the charges −2 to +2: an atom that goes
beyond them keeps the free-atom density of the last state, with a
warning.

## Atoms with an ECP

An effective core potential (ECP) removes the core electrons from the
wavefunction. `TFVC` looks for the border between two atoms in the density
of the orbitals, which then has no core. This works while the electrons
left on the atom still give a density maximum around its nucleus. With a
large core they may not. In HI with an ECP of 46 electrons only the 5s and
5p electrons of iodine are left, the only density minimum lies next to its
nucleus, and iodine would get a charge of +6:

```{figure} ../_static/hi-tfvcall.png
:alt: Atoms of HI with TFVC and TFVCALL, with all electrons and with ECPs of 28 and 46 electrons
:width: 100%

Atoms of HI with `TFVC` (top) and `TFVCALL` (bottom), PBE0. Thin lines: the
density each method uses. Orange: the border between the atoms. The numbers
are the charges.
```

`TFVCALL` adds a spherical core density to every atom with an ECP and then
looks for the borders as `TFVC` does:

```text
# METHOD
TFVCALL
#
```

- **Without ECPs** the two methods are the same and give the same numbers.
- **With the def2 ECPs** the difference is small. In our tests the charges
  changed by less than 0.002 electrons with 28-electron cores, and by 0.02 to
  0.06 on average for Ba and for the metals from Hf to Ir. Calculations with
  all the electrons agree better with `TFVCALL`. Bond orders and oxidation
  states hardly changed.
- **With large cores** (LANL2DZ or SDD on main-group elements, for
  example) use `TFVCALL`. `TFVC` checks its borders and stops when one of
  them lies inside a core
  ([Troubleshooting](../troubleshooting.md#atomic-definitions)). It cannot
  check an ECP whose core density is not in the program.

The core densities are part of the program, for every ECP of the Basis Set
Exchange ([ECP atoms](qtaim.md#ecp-atoms) says where they come from). They
place the borders, and the charges count the core electrons in the atom
where they lie. The populations, bond orders, effective orbitals and
energies are those of the orbitals. The output says how many core
electrons are outside their own atom:

% source: tests/reference/HI-LANL2DZ-TFVCALL.apost
```text
  ECP core density added on I2            : 46 electrons
  Using density along atom pairs to set atomic radii

  Atom pair   1 -   2 : subdivision 13, ratio  0.54368

  ECP core electrons outside I2           :         0.0101
  The charges count the ECP core electrons in the atoms where they lie
```

`TFVCALL` works with every analysis that works with `TFVC`. The energies of
ENPART and the dipoles of POLAR have no contribution of the core densities.

## Hilbert-space schemes

| Keyword | Scheme |
|---|---|
| `MULLIKEN` | **Mulliken.** The original basis functions. Use only with small basis sets without diffuse functions. Not recommended for production results. |
| `LOWDIN` | **Löwdin.** Basis functions orthogonalized symmetrically. Less basis-dependent than Mulliken, but still not reliable for extended basis sets. Not recommended. |
| `LOWDIN-DAVIDSON` | **Löwdin-Davidson.** Orthogonalization that first preserves the atomic character within each atom. Strongly basis-dependent (the charge of O in water goes from −0.27 with STO-3G to +0.84 with cc-pVTZ): meaningful only with small basis sets without diffuse functions. Not recommended. |
| `NAO-BASIS` | **Natural atomic orbitals** from the NBO program, much less basis-dependent than the three above. Needs the transformation in a `jobname.nao` file (see [Preparing the wavefunction](wavefunctions.md#gaussian)). |
| `IAO` | **Intrinsic atomic orbitals.** A minimal set of atomic orbitals adapted to the molecule, which depends little on the basis set and needs no extra file. HF and KS-DFT only. **Recommended among the Hilbert-space schemes**, see [IAO atoms](#iao-atoms). |
| `IAO-REVISED` | The same with the [revised construction](#revised-iaos) of the IAOs. The results are nearly identical. |

`NAO-BASIS` gives the natural populations of NBO (the `Summary of Natural
Population Analysis` of the Gaussian output), with Cartesian and
spherical basis functions. The output checks the `.nao` file against the
wavefunction:

% source: tests/reference/CH3F-NAO.apost
```text
  Hilbert-space atoms                     : NAO basis
  NAO transformation read from            : CH3F-NAO.nao
  NAO orthonormality, largest error       : 6.62E-09 (from the analytic overlap S)
```

The NAOs must be orthonormal in the basis set of the `.fchk` file: an
error above 10⁻⁵ means the `.nao` file comes from another calculation,
and the run stops. It also stops when the file is too short for the basis
set or is not an NAO file (another NBO matrix).

## IAO atoms

```text
# METHOD
IAO
#
```

The intrinsic atomic orbitals (IAOs) of Knizia are a minimal set of
orthonormal orbitals: 1s for H, 1s, 2s and 2p for C, and so on. Each one
belongs to one atom, and the atom gets the electrons in its IAOs. They are
built in two steps:

1. The program has the orbitals of every free atom (the MINAO set). They
   are a first minimal set, but the occupied orbitals of the molecule are not
   exactly combinations of them.
2. The free-atom orbitals are changed as little as needed to hold the
   occupied orbitals of the molecule exactly, and made orthonormal. No
   electron is left out.

```{admonition} Cite
:class: note

G. Knizia, *J. Chem. Theory Comput.*, **2013**, 9, 4834-4843.
With `IAO-REVISED` also B. Senjean, S. Sen, M. Repisky, G. Knizia and
L. Visscher, *J. Chem. Theory Comput.*, **2021**, 17, 1337-1354.
See [How to cite](../citations.md).
```

**Basis set.** The number of IAOs does not depend on the basis set, so the
atoms change little with it. Charge of O in water and of Ti in TiCl₄, PBE0 at
one geometry:

| Basis set | O, `IAO` | O, `TFVC` | O, `LOWDIN` | Ti, `IAO` | Ti, `TFVC` | Ti, `LOWDIN` |
|---|---|---|---|---|---|---|
| def2-SVP | −0.68 | −1.18 | −0.14 | 1.08 | 1.43 | −0.41 |
| def2-TZVP | −0.73 | −1.16 | −0.31 | 1.20 | 1.61 | −0.79 |
| def2-QZVP | −0.74 | −1.15 | 0.73 | 1.21 | 1.62 | −1.84 |
| cc-pVTZ | −0.73 | −1.14 | 0.38 | 1.21 | 1.58 | −1.45 |
| aug-cc-pVTZ | −0.74 | −1.16 | 1.04 | 1.21 | 1.58 | −2.14 |

The Löwdin charge of O changes sign, and Ti comes out negative. The `IAO` charges are smaller than those
of `TFVC` here, because the two schemes define the atom in different ways: compare
`IAO` charges only with other `IAO` charges.

**Open shells.** The alpha and the beta orbitals have their own IAOs, as in
Q-Chem. The electrons, the unpaired electrons and ⟨S²⟩ of the atoms add up to
the exact values in the population analysis and in `SPIN`. In GEOS and
`EFFAO-U` the number of unpaired electrons is slightly low with UHF and UKS, see
[GEOS](../methods/geos.md#hilbert-space-atoms).

### Revised IAOs

`IAO-REVISED` is a second way to build the IAOs. The second step above needs
the occupied orbitals written with the free-atom orbitals only. `IAO`, the
construction of the first paper, writes the result again with the
basis set of the calculation. `IAO-REVISED` leaves that out, which
makes the equations simpler. Knizia recommends it in the Supporting Information
of the paper of 2021 (section S1).

The two are identical when the basis set can describe the free-atom orbitals
exactly, and nearly identical otherwise. In 83 HF and KS-DFT
calculations with both, a charge changed by 0.0014 or less (typically by
0.0001) and R of EOS by 0.05 or less, with the same oxidation states in all of
them. The largest changes:

| Molecule | Atom | Charge, `IAO` | Charge, `IAO-REVISED` |
|---|---|---|---|
| TiCl₄, def2-SVP | Ti | 1.0817 | 1.0803 |
| FeCl₄⁻ | Fe | 1.4093 | 1.4105 |
| PdCl₄²⁻ | Pd | 0.6603 | 0.6613 |
| PtCl₂(NH₃)₂ | Pt | 0.7672 | 0.7663 |

Use `IAO` to compare with Q-Chem and with published values. IboView has the
equations of `IAO-REVISED`, but we have not compared the numbers, and two cases
must differ: Zn, whose free-atom set has no 2p shell there, and ROHF
wavefunctions, where IboView has one set of IAOs and not two. Do not mix `IAO` and `IAO-REVISED` in one study. Everything else on this
page holds for both.

### Reading the output

% source: tests/reference/CH2-T-IAO.apost
```text
  Hilbert-space atoms                     : intrinsic atomic orbitals
  Free atoms, MINAO                       : C, H
  IAOs                                    : 7 (alpha and beta separately)
  Smallest overlap with the free atoms    :       0.975062
  Electrons outside the IAOs              :       0.000000
```

- `Free atoms` names the set used for each element (`MINAO`, or `MINAO-PP`
  for an atom with an ECP).
- `Smallest overlap with the free atoms` says how well the free atoms
  describe the occupied orbitals: 1 when they hold all of them. In our tests
  it was above 0.9 in most molecules, and 0.77 to 0.87 in a diffuse anion
  (NaBH₃⁻), in triplets of H₂ and H₂O and in PtF₄²⁻. The lower it is, the less the
  minimal set suits the molecule: below 0.9 compare the charges with those of another scheme. Below 0.5 the output has a warning, because one occupied
  orbital is mostly outside the free atoms (a very diffuse one, for example)
  and the charges can be meaningless. Below 0.01 the run stops.
- `Electrons outside the IAOs` must be zero.
- With `IAO-REVISED` in `# METHOD` the first line ends with `revised`.

### Elements and ECPs

The free-atom orbitals are part of the program. They must have the same core
as the calculation, so they depend on the ECP:

| Elements | Core of the ECP | Basis sets that have it |
|---|---|---|
| H to Kr | none | all-electron ones, such as def2 and cc-pV*n*Z |
| Cu to Kr | 10 electrons | cc-pV*n*Z-PP |
| Rb to Xe | 28 electrons | def2, cc-pV*n*Z-PP |
| Cs, Ba | 46 electrons | def2 |
| Hf to Rn | 60 electrons | def2, cc-pV*n*Z-PP |

Other ECPs work too when the core has the same size. LANL2DZ and SDD have it for
most 4d and 5d metals (Y to Ag, Hf to Au): in complexes of Mo, Pd, Pt and Au they gave
the same oxidation states as def2.

- **Rb, Sr, Cs and Ba** have approximate free-atom orbitals, and the output
  warns.
- **Anything else stops the run**, which names the atom and its core: the
  lanthanides and actinides, elements after Kr with all their electrons,
  and ECPs of another size (LANL2DZ on Fe, Br or I, for example). Use `TFVC`,
  or `TFVCALL` with an ECP.
- Fe, Co, Ni and Cu have one d shell, as in Q-Chem. Molpro has two,
  so its charges are slightly different (Cu in CuH: 0.375 here, 0.361 in
  Molpro).

### What it can do

- Population analysis, `SPIN`, all the effective-orbital analyses (`EFFAO`,
  `UEFFAO`, `EFFAO-U`, `EOS`, `GEOS`), `CUBE` and `OSLO`. `ENPART` and `POLAR`
  need a real-space scheme.
- The orbitals in the EFO `.fchk` files are exact, as with every
  Hilbert-space scheme. One exception: with UHF and UKS wavefunctions
  `EFFAO`, `EFFAO-U` and `GEOS` need alpha and beta together. Their
  occupations use the IAOs of both spins, but the orbitals are drawn with the
  alpha IAOs. This changes the picture very little: the overlap of an alpha
  IAO with its beta one was 0.974 or more in our tests.
- **Single determinants only** (HF and KS-DFT, restricted, unrestricted or
  ROHF). The run stops for CASSCF, CISD and FCI wavefunctions, and with
  `DENS` above 1. `DOINT` works for closed shells only.

The charges of `IAO` agree with those of other programs to all the digits these
print: Q-Chem 6.3 (`min_basis minao`) in closed and open shells, and Molpro
in closed shells (but for the d shells above). Q-Chem, up to 6.4, has no 2p
shell in its set for Zn, so its charges of Zn compounds are wrong.

## Which analyses work with which scheme

| Analysis | Real space | Hilbert space | `QTAIM` | `AIMALL-INT` |
|---|---|---|---|---|
| [Population analysis](../methods/population.md) | yes | yes | yes | yes |
| [EFFAO, UEFFAO](../methods/effao.md) | yes | yes | yes | yes |
| [EFFAO-U](../methods/effao.md) | yes | yes | yes | yes |
| [EOS](../methods/eos.md) | yes | yes | yes | yes |
| [GEOS](../methods/geos.md) | yes | yes | yes | yes |
| [OSLO](../methods/oslo.md) | yes | yes | yes | yes |
| [SPIN](../methods/spin.md) | yes | yes | yes | yes |
| [ENPART](../methods/enpart.md) | yes | no | no | no |
| [POLAR](../methods/polar.md) | yes | no | not yet | no |

`AIMALL-INT`, `IAO` and `IAO-REVISED` work with single determinants only.

## Which one to use

**Recommended, for every analysis that takes them:**

- **Real space**: `TFVC` (`TFVCALL` when an atom has an ECP) and `QTAIM`.
- **Hilbert space**: `IAO` or `IAO-REVISED`.

Mulliken and Löwdin atoms (`MULLIKEN`, `LOWDIN`, `LOWDIN-DAVIDSON`, `LOWDIN-W`)
are there for comparison with other programs and with older work. We do not
recommend them for any analysis. The advice of these pages on how to read a
result, such as the ranges of R in [EOS](../methods/eos.md), is for the recommended atoms.

Use `TFVC` unless you have a reason not to: it works with every analysis,
hardly depends on the basis set, needs no extra files, and is the scheme
the methods were developed and tested with. When an atom has an ECP, use
`TFVCALL`, the same scheme [with the core densities](#atoms-with-an-ecp).
When a result is a close call
(a low reliability index in EOS, a small Δ-FOLI in OSLO), repeating the
analysis with a second, different scheme (`IAO` or `QTAIM`)
tells whether the conclusion depends on the definition of the atom.
`IAO` is the easiest one: it needs no grid and no extra file, and takes
seconds. It is for HF and KS-DFT only, and lanthanides, actinides and some ECPs
are not covered ([Elements and ECPs](#elements-and-ecps)).
`QTAIM` is that second scheme when the question is about Bader's atoms
themselves (charges, bond critical points, comparisons with AIMAll
results), at a much higher cost.
