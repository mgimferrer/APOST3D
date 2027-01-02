# QTAIM atoms

In the quantum theory of atoms in molecules (QTAIM) of Bader, an atom is
the basin of a maximum of the electron density: every point of space
belongs to the nucleus that its path of steepest ascent of the density
reaches. Two basins meet at a surface that no gradient path crosses (a
zero-flux surface). Unlike the fuzzy atoms of `TFVC` or Hirshfeld, each
point belongs to exactly one atom, with weight 1, and the atoms follow
the density itself, without radii or reference atoms.

Two keywords of `# METHOD` give QTAIM atoms:

| Keyword | Basins |
|---|---|
| `QTAIM` | Found and integrated by APOST-3D. |
| `AIMALL-INT` | Read from the `.int` files that [AIMAll](https://aim.tkgristmill.com) writes, for the analyses of APOST-3D on AIMAll's own basins. See [AIMAll's basins](#aimalls-basins-aimall-int). |

Every analysis of the run then uses these atoms, as with any other
[atomic definition](aim.md#which-analyses-work-with-which-scheme). A
QTAIM run costs much more than a TFVC run. With the default grid, def2-TZVP
and 24 cores, about 50 atoms take half an hour, 60 to 80 atoms one to two
hours, and about 100 atoms two to nine hours. TFVC gives
charges and bond orders close to the QTAIM ones at a fraction of the
cost, so QTAIM is the choice when the analysis must be on Bader's atoms
themselves.

## How it works

The run first finds the critical points of the density (the points where
its gradient vanishes): a maximum at every nucleus, the bond critical
points between bonded atoms, and the ring and cage points. It then builds
a grid for each atom that follows its basin, the way AIMAll's Promega
method does:

- Rays leave the nucleus in the directions of an angular (Lebedev-Laikov)
  grid.
- Around the nucleus lies a sphere, the β-sphere, that belongs to the
  atom as a whole: the gradient paths from its surface all end at the
  nucleus.
- Beyond it, each ray is followed outwards. Where it leaves the basin,
  its crossing of the surface is located by bisection, to 10⁻³ bohr, by
  tracing the gradient path from each trial point and seeing where it
  ends. A ray may leave the basin and come back (up to five crossings).
- The points of each ray are spread over the inner sphere and over the
  stretches of the ray inside the basin.

Every analysis then integrates over these points as over any atomic
grid, with weight 1 for the atom whose basin holds them.

The quality of each basin is checked with its integrated Laplacian,

$$L(\Omega) = -\frac{1}{4}\int_\Omega \nabla^2\rho(\mathbf r)\,d\mathbf r ,$$

which is zero for an exact basin (Gauss's theorem with the zero-flux
condition at its surface). A basin whose $|L(\Omega)|$ is above a limit
(10⁻³ with the default grid, see [the presets](#requirements-and-input))
is integrated again beyond the inner sphere, on more grids with the rays
turned, and the grids are combined with the smallest weights that make
$L(\Omega)$ zero. Three grids are the least. When their $L(\Omega)$ are
close together and on one side of zero, the weights $w$ are large and
amplify the error of each grid, so grids are added, up to eight, until
$\sum w^2 \le 0.5$. The charge of such a basin improves by about a factor
of ten.

With the default grid, every charge agrees with that of AIMAll within
10⁻² e on 484 molecules of up to 120 atoms (main-group molecules,
noncovalent complexes, transition-metal and lanthanide complexes, ECP
atoms included), but for one atom that AIMAll integrates poorly. Half of
the atoms are within 10⁻⁴ and 99 % within 1.3 × 10⁻³. The delocalization
indices of bonded atoms are within 2 × 10⁻³ in 99 % of the pairs, and
within 7 × 10⁻³ in all. Spin populations are within about 2 × 10⁻³. For
some elements with an ECP, AIMAll with a `.wfx` file of Gaussian 16 is not
a valid reference, see [ECP atoms](#ecp-atoms).

## Requirements and input

```text
# METHOD
QTAIM
EOS
DOFRAGS
#
# FRAGMENTS
2
1
1
-1
#
```

The grid is set in [`# GRID`](../input/grid.md), where `ANGULAR` is the
number of rays per atom and `RADIAL` the number of points per ray (half
in the inner sphere, half in the rest of the basin, so it must be even).
A preset names a whole grid. These are the presets of `QTAIM`: the same
names give other grids with [the other atoms](../input/grid.md#presets).

| `PRESET` | Rays | Points per ray | Grids combined when $\lvert L(\Omega)\rvert$ is above |
|---|---|---|---|
| `DEFAULT` | 590 | 40 + 40 | 10⁻³ |
| `LARGE` | 2030 | 40 + 40 | 2 × 10⁻⁴ |
| `VERYLARGE` | 5810 | 80 + 80 | 2 × 10⁻⁴ |

`ANGULAR` and `RADIAL` override the rays and points of the preset, and
the limit in the last column stays that of the preset. More rays alone
hardly improve the charges: below the limit, the error of a charge
follows the $L(\Omega)$ that is left. For more accuracy, use a larger
preset rather than `ANGULAR`.

`DEFAULT` is meant for charges within 10⁻² e, and most are much closer.
Fewer rays are not recommended: with 302, some charges are off by more
than 10⁻² e.

`LARGE` is meant for charges within 10⁻³ e. On 24 molecules of up to 40
atoms (405 atoms), 99 % of its charges were within 7 × 10⁻⁴ of AIMAll's
(1.1 × 10⁻³ with `DEFAULT`), and the sum of the charges was off by at
most about 10⁻³ (5 × 10⁻³ with `DEFAULT`). Three atoms were off by more
than 10⁻³, the worst by 4 × 10⁻³ in a molecule where AIMAll's own charges
add up to 6 × 10⁻³ too much. `LARGE` follows about four times as many paths
as `DEFAULT`. The molecules of 22 to 40 atoms took between 20 minutes and
about three hours on 24 cores. One basin runs on one core, so in a small
molecule a single difficult basin can set the time.

`VERYLARGE` is for checks on small molecules. On 7 molecules of up to 10
atoms its charges were as close to AIMAll's as those of `LARGE`, for up
to about four times the time.

Analyses:

- Population analysis, EFFAO, EOS, GEOS, OSLO, SPIN and DOINT work as
  with TFVC, with the same requirements (a correlated wavefunction needs
  its [`# DM`](../input/dm.md) block, OSLO a single determinant).
- ENPART and CUBE stop the run. ENPART needs atomic weights at every
  point of its atom-centered grids, and a cube file holds each orbital
  times its fragment's weight at the cube points. A basin is known only
  through its surfaces, so neither has its weights.
- POLAR stops too: its atomic dipoles on the basins have not been
  checked against those of AIMAll yet.
- The unweighted EFO file of EOS and GEOS is not written: see
  [Visualizing orbitals](visualization.md#the-unweighted-files).

Atoms with an ECP need a core density, see [ECP atoms](#ecp-atoms).

## Reading the output

The basin block follows the grid summary:

% source: tests/reference/H2O-QTAIM-EOS.apost
```text
  -----------------------
    QTAIM ATOMIC BASINS
  -----------------------

  Nuclear attractors                      : 3
  Bond critical points                    : 2
  Ring critical points                    : 0
  Cage critical points                    : 0
  Rays per atom                           : 590
  Points per ray, inner sphere            : 40
  Points per ray, basin                   : 40

   Atom    r inner   r surf min   r surf max       L(A)
  O1           1.330       1.484       7.854   1.46E-05
  H2           0.125       0.347       5.904  -2.55E-05
  H3           0.125       0.346       6.406  -6.97E-05

  Grid points                             : 141600

  Electrons, sum over the basins          :       9.999994
  Electrons in the wavefunction           : 10
  Largest |L(A)|                          : 6.97E-05 (H3)
  Sum of L(A)                             : -8.05E-05
```

For each atom, `r inner` is the radius of the inner sphere, `r surf min`
and `r surf max` the nearest and farthest points of its surface (bohr),
and `L(A)` its integrated Laplacian on the first grid. The sum of the
electrons of all basins should match the wavefunction.

A basin integrated on combined grids is listed with the number of grids,
the lowest and highest $L(\Omega)$ among them, the sum of the squared
weights and the estimated error of its electrons:

% source: tests/reference/CH3F-QTAIM-GEOS-OSLO.apost
```text
  Basins with |L(A)| above 1.0E-03: 3 to 8 grids of turned rays
  beyond the inner sphere, combined with the smallest weights w that make L(A) zero

   Atom   grids   lowest L(A)  highest L(A)   sum w**2   error (e)
  C1          3     -1.22E-03      1.46E-03      0.344    1.74E-05
```

The output warns when $|L(\Omega)|$ or the estimated error of a basin is
above 10⁻², when the summed electrons differ from the wavefunction's by
more than 10⁻² (10⁻³ per atom in large systems), and when gradient paths
failed. A larger preset usually helps, but not for failed paths: diffuse
basis functions can leave a false density maximum far from the molecule
(ρ below 10⁻⁶), where some paths end. Its electrons are negligible, so
the charges are not affected when the summed electrons are right.
With such basis functions the output can also warn that the grid
integrates the atomic overlaps poorly. It is harmless when the summed
electrons are right.

The bond critical points come next, one line per pair of bonded atoms:

% source: tests/reference/H2O-QTAIM-EOS.apost
```text
  ------------------------
    BOND CRITICAL POINTS
  ------------------------

  Density and Laplacian in au, distances in Angstrom

  Atoms                rho    lap(rho)    ellip.    path (A)    dist (A)
  O1    - H2      0.343116   -2.073517    0.0245    0.913399    0.913326
  O1    - H3      0.343116   -2.073517    0.0245    0.913399    0.913326
```

`rho` and `lap(rho)` are the density and its Laplacian at the bond
critical point, `ellip.` its ellipticity ($\lambda_1/\lambda_2 - 1$, from
the two negative curvatures), `path` the length of the bond path, and
`dist` the distance between the two density maxima (for H, the maximum
can lie up to about 0.05 Å from the nucleus). The ring and cage points
are listed with the atoms around them:

% source: tests/reference/B2H6-QTAIM.apost
```text
  ---------------------------------
    RING AND CAGE CRITICAL POINTS
  ---------------------------------

  Density and Laplacian in au, the atoms around each point

  Point             rho    lap(rho)   Atoms
  Ring   1     0.116353   -0.053495   B1 H3 B2 H4
```

The atoms of a ring are found by following the paths of steepest ascent
from the ring point in its plane. When they don't close the ring (very
flat density, as in weak rings around metals), the line says `not
determined`, and a cage is listed only when all its rings are. The
results file holds the same points, see
[Results file](../developer/json-output.md#qtaim).

## ECP atoms

An effective core potential removes the core electrons from the
wavefunction, and with them the density maximum at the nucleus that QTAIM
needs. APOST-3D adds a spherical core density to every atom with an ECP
(also with [`TFVCALL`](aim.md#atoms-with-an-ecp)), as AIMAll does with the
core densities that Gaussian writes into a `.wfx` file. The core densities
are part of the program: one for every element and core size of the ECPs
of the [Basis Set Exchange](https://www.basissetexchange.org) (Li to Og),
from scalar-relativistic all-electron atoms. An ECP outside that list
stops the run, naming the core sizes available for the element.

Gd, Tb and Dy have two kinds of ECPs of 54 electrons: with the 5s and 5p
shells in the core (CRENBL) and with the 4f shell in the core (lcecp and
the Stuttgart MWB ones). The core densities are different, and the program
takes the right one from the f functions of the atom: a 4f shell in the
valence needs exponents above 10. The output says which one it took:

% source: tests/reference/TbF3-LCECP-QTAIM.apost
```text
  ECP core of 54 electrons on Tb1         : 4f shell in the core
```

The core density shapes the basins and the critical points. The charges
count the core electrons in the basin where they lie: a tail of a heavy
core in a neighbouring basin counts for that neighbour, as in AIMAll:

% source: tests/reference/HI-ECP-G16-QTAIM.apost
```text
  ECP core electrons outside I2           :         0.0000
  The charges count the ECP core electrons in the basins where they lie
```

QTAIM works for every ECP of the benchmark. The charges of some heavy
atoms differ from those that AIMAll gives for a `.wfx` file of Gaussian
16, because the core density in that file is not that of the all-electron
atom. For W, Gaussian's holds 11.4 of the 60 core electrons beyond 1 bohr,
against 1.5 in the all-electron atom and in the table of APOST-3D, and the
charge of W differs by about 0.5 e, up to 0.9 e. The difference reaches
5 × 10⁻² e for Re and 4 × 10⁻² for La, is about 10⁻² for Ba, Hf, Ta, Os,
Tc and Cs, and below 5 × 10⁻³ for the other elements tested (Pt up to
5 × 10⁻³).

The populations, localization and delocalization indices, and the
EFO-based analyses use the orbitals, so they hold the valence electrons
only.

## Non-nuclear attractors

A density maximum away from the nuclei, as between the atoms of Li₂ and
some metal clusters, is a basin without a nucleus. APOST-3D does not
support it yet: the run names it and stops:

% source: tests/reference/Li2-QTAIM-NNA.apost
```text
  Non-nuclear attractor at (   0.00000   0.00000   0.00000) bohr, density  1.380E-02
    nearest atom: Li1 at   2.5256 bohr
    nearest atom: Li2 at   2.5256 bohr
  QTAIM needs one density maximum at every nucleus and none elsewhere (non-nuclear attractors are not supported yet).
STOP Density maxima do not match the nuclei
```

A nucleus without its own maximum stops the run in the same way.

## AIMAll's basins (AIMALL-INT)

`AIMALL-INT` reads the atomic overlap matrices that AIMAll integrated on
its own basins, and runs the analyses of APOST-3D on them. This compares,
for example, the oxidation states of two atomic definitions without
integration differences, or uses AIMAll's grids for a system where they
are the reference.

1. Run the calculation once, writing both the `.fchk` file and a `.wfx`
   file (Gaussian: `output=wfx`, which also writes the core densities of
   ECP atoms that AIMAll needs, without them AIMAll finds spurious
   non-nuclear attractors).
2. Run AIMAll on `<jobname>.wfx`, keeping its atomic files. AIMAll
   writes them to the folder `<jobname>_atomicfiles/`, one `.int` file
   per atom (`o1.int`, `h2.int`, ...).
3. Run APOST-3D on `<jobname>.fchk` and `<jobname>.inp` in the same
   folder, with `AIMALL-INT` in `# METHOD`.

The `.wfx` and `.fchk` files must come from the same calculation. A
restricted wavefunction is checked only through the overlap matrices
themselves, so the output can't tell when they come from another
calculation with the same number of orbitals.

There is no integration grid, so the run takes seconds. The
output gives the same checks as a QTAIM run, from AIMAll's matrices: the
summed electrons, $L(\Omega)$ as AIMAll computed it, and the sum of the
atomic overlap matrices. The charges are AIMAll's, the core densities
included.

`AIMALL-INT` reads single determinants only (restricted closed-shell or
unrestricted), with `DENS 1`: the `.int` files hold the
occupied orbitals of the SCF. POLAR and CUBE need integrals over
the basins that the `.int` files don't hold, so they stop the run. No
EFO file is written either: its orbitals would need the basins, which a
viewer can't rebuild, and the output says so.

## Checking the result

- `Electrons, sum over the basins` within 10⁻³ of the wavefunction's for
  small molecules (larger systems accumulate more).
- `Largest |L(A)|` below the limit of the preset, or a combined basin
  with a small `error`.
- `Sum of atomic overlaps, largest error` small, as for any real-space
  definition (see [Atoms in molecules](aim.md#real-space-schemes)).
- A doubtful charge or bond order: repeat with a larger `PRESET` and
  compare.
