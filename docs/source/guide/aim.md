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
  become meaningless for large basis sets with diffuse functions.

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
| `LOWDIN` | **Löwdin.** Basis functions orthogonalized symmetrically. Less basis-dependent than Mulliken, but still not reliable for extended basis sets. |
| `LOWDIN-DAVIDSON` | **Löwdin-Davidson.** Orthogonalization that first preserves the atomic character within each atom. Strongly basis-dependent (the charge of O in water goes from −0.27 with STO-3G to +0.84 with cc-pVTZ): meaningful only with small basis sets without diffuse functions. Prefer a real-space definition. |
| `NAO-BASIS` | **Natural atomic orbitals** from the NBO program, the most robust of the Hilbert-space options. Needs the transformation in a `jobname.nao` file (see [Preparing the wavefunction](wavefunctions.md#gaussian)). |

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

## Which analyses work with which scheme

| Analysis | Real space | Hilbert space | `QTAIM` | `AIMALL-INT` |
|---|---|---|---|---|
| [Population analysis](../methods/population.md) | yes | yes | yes | yes |
| [EFFAO, UEFFAO](../methods/effao.md) | yes | yes | yes | yes |
| [EFFAO-U](../methods/effao.md) | yes | yes | yes | yes |
| [EOS](../methods/eos.md) | yes | yes | yes | yes |
| [GEOS](../methods/geos.md) | yes | yes | yes | yes |
| [OSLO](../methods/oslo.md) | yes | only for the fragment populations, in `# OSLO` | yes | no |
| [SPIN](../methods/spin.md) | yes | yes | yes | yes |
| [ENPART](../methods/enpart.md) | yes | no | no | no |
| [POLAR](../methods/polar.md) | yes | no | not yet | no |

`AIMALL-INT` reads single determinants only.

## Which one to use

Use `TFVC` unless you have a reason not to: it works with every analysis,
does not depend on the basis set, needs no extra files, and is the scheme
the methods were developed and tested with. When an atom has an ECP, use
`TFVCALL`, the same scheme [with the core densities](#atoms-with-an-ecp).
When a result is a close call
(a low reliability index in EOS, a small Δ-FOLI in OSLO), repeating the
analysis with a second, different scheme (e.g. `NAO-BASIS`, or `HIRSH-IT`)
tells whether the conclusion depends on the definition of the atom.
`QTAIM` is that second scheme when the question is about Bader's atoms
themselves (charges, bond critical points, comparisons with AIMAll
results), at a much higher cost.
