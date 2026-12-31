# Block section # GRID

Optional block for the numerical integration grids. Without it the
defaults below are used: give it only to change them, and only the
keywords you want to change.

| Keyword | Value | Default | Description |
| ------- | ----- | ------- | ----------- |
| `RADIAL` | integer | 75 (150 with ENPART or POLAR) | Radial points per atom of the **one-electron grid**, used by every real-space analysis (populations, EFFAO, EOS, GEOS, OSLO, SPIN, POLAR) and by the one-electron and DFT exchange-correlation terms of ENPART. 1 to 500. |
| `ANGULAR` | integer | 590 | Angular (Lebedev-Laikov) points per radial shell of the one-electron grid. Must be one of 6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770, 974, 1202, 1454, 1730, 2030, 2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810. Any other value stops the run with a message. |
| `PRESET` | name | `DEFAULT` | A whole grid by name: `DEFAULT`, `LARGE` or `VERYLARGE`, with the sizes that suit the atomic definition (see [Presets](#presets)). The other keywords of this table change parts of it. |
| `RADIAL_2E` | integer | 150 | Radial points per atom of the **two-electron grid** of [ENPART](../methods/enpart.md). |
| `ANGULAR_2E` | integer | 590 | Angular points of the two-electron grid, from the same list as `ANGULAR`. |

With `QTAIM` the one-electron grid follows the basins: `ANGULAR` is the
number of rays per atom (default 590) and `RADIAL` the number of points
per ray (default 80), half inside the inner sphere and half beyond it, so
it must be even and at least 12. See [QTAIM atoms](../guide/qtaim.md).

Without `# GRID` the one-electron grid is the `DEFAULT`
[preset](#presets), accurate enough for production results. `PRESET
LARGE` shows whether a result still changes with the grid. Up to version
5.0 the default was a smaller grid: see
[The grid of version 5.0](#the-grid-of-version-50) to repeat older results.
The two-electron grid sets both the accuracy and the cost of ENPART (see
[ENPART](../methods/enpart.md#grids-and-cost)).

Time grows with the number of grid points. Memory grows much more slowly,
except with ENPART, which keeps the value of every basis function at every
point. The angular grids above 974 points are for special cases:
`ANGULAR 5810` has 6 times the points of 974 and 10 times those of 590, and
with ENPART it is rarely affordable.

Example, a one-electron grid of your own for a population analysis. The
values given change parts of `DEFAULT`, and the rest stays (here the
quadrature and the pruning):

```text
# GRID
RADIAL 70
ANGULAR 434
#
```

Example, a cheaper two-electron grid for ENPART:

```text
# GRID
RADIAL_2E 40
ANGULAR_2E 146
#
```

The INPUT SUMMARY at the top of the output shows the grids taken from
`# GRID`, and for ENPART the two-electron grid and its rotation angles
with where they come from.

## Presets

One word sets the whole one-electron grid:

```text
# METHOD
TFVC
#
# GRID
PRESET LARGE
#
```

The three names are the same for every atomic definition, but not the
grid behind them, because the atoms are integrated in different ways.

**`TFVC`, `TFVCALL`, `BECKE`, `BECKE-RHO`, `HIRSH` and `HIRSH-IT`** use shells of
points around each atom. The presets place them with the `M4` quadrature
and pruning (see [below](#advanced-radial-quadrature-and-pruning)), for
all the elements:

| `PRESET` | `RADIAL` | `ANGULAR` | Points per atom, about |
|---|---|---|---|
| `DEFAULT` (also without a preset) | 75 | 590 | 24 000 |
| `LARGE` | 100 | 974 | 48 000 |
| `VERYLARGE` | 150 | 1454 | 107 000 |

Errors with `TFVC` in 525 molecules of up to 132 atoms, from main-group
molecules to transition-metal and lanthanide complexes. The charges and
bond orders are compared with `VERYLARGE`, and the sum of the charges with
the exact number of electrons (bond orders above 0.1):

| Grid | Charges, 99 % within | Charges, largest | Bond orders, 99 % within | Bond orders, largest | Sum of the charges, largest |
|---|---|---|---|---|---|
| `DEFAULT` | 7 × 10⁻⁵ | 3 × 10⁻⁴ | 4 × 10⁻⁵ | 2 × 10⁻⁴ | 8 × 10⁻⁴ |
| `LARGE` | 2 × 10⁻⁵ | 6 × 10⁻⁵ | 8 × 10⁻⁶ | 4 × 10⁻⁵ | 1 × 10⁻⁴ |
| `VERYLARGE` | | | | | 3 × 10⁻⁵ |
| `LEGACY`, 40 × 146 (5.0) | 4 × 10⁻³ | 2 × 10⁻² | 2 × 10⁻³ | 9 × 10⁻³ | 8 × 10⁻² |

In 95 of these molecules a much finer grid was also computed. There every
charge of `VERYLARGE` is within 2 × 10⁻⁵, and the largest error of the
charges is 2 × 10⁻⁴ with `DEFAULT` and 3 × 10⁻⁵ with `LARGE`.

Largest errors with the other atoms on shells, in 40 molecules for the
Becke atoms and 24 for the Hirshfeld ones (charges against 150 × 1454
points without pruning, sums against the exact number of electrons):

| Atoms | Charges, `DEFAULT` | Charges, `LARGE` | Sum, `DEFAULT` | Sum, `LARGE` | Sum, `VERYLARGE` |
|---|---|---|---|---|---|
| `BECKE` | 8 × 10⁻⁴ | 2 × 10⁻⁴ | 8 × 10⁻⁴ | 2 × 10⁻⁴ | 7 × 10⁻⁵ |
| `BECKE-RHO` | 3 × 10⁻⁴ | 2 × 10⁻⁴ | 4 × 10⁻⁴ | 2 × 10⁻⁴ | 7 × 10⁻⁵ |
| `HIRSH` | 8 × 10⁻⁵ | 2 × 10⁻⁵ | 2 × 10⁻³ | 4 × 10⁻⁴ | 2 × 10⁻⁵ |
| `HIRSH-IT` | 2 × 10⁻⁴ | 4 × 10⁻⁵ | 2 × 10⁻³ | 4 × 10⁻⁴ | 2 × 10⁻⁵ |

In half of the molecules every charge is within about 6 × 10⁻⁵ with
`DEFAULT`, for the four definitions. The largest sums of the Hirshfeld
atoms come from one complex of 112 atoms, about 2 × 10⁻⁵ per atom with
`DEFAULT`. In the other molecules they stay below 2 × 10⁻⁴.

`DEFAULT` is as accurate as `RADIAL 150` with `ANGULAR 590` on the
`LEGACY` grid, with about a quarter of the points. Use `LARGE` to
check a result, or for sums over many atoms, and `VERYLARGE` for reference
values. The time grows with the number of points.

**`QTAIM`** follows rays inside each basin, and its presets set the number
of rays, the points per ray and the quality at which a basin is improved:

```text
# METHOD
QTAIM
#
# GRID
PRESET LARGE
#
```

| `PRESET` | Rays per atom | Points per ray |
|---|---|---|
| `DEFAULT` (also without a preset) | 590 | 80 |
| `LARGE` | 2030 | 80 |
| `VERYLARGE` | 5810 | 160 |

See [QTAIM atoms](../guide/qtaim.md#requirements-and-input) for their
accuracy and cost, very different from those of the other atoms.

**No preset** is available with the Hilbert-space atoms (`MULLIKEN`,
`LOWDIN`, ...) and `AIMALL-INT`, which need no grid, nor with ENPART and
POLAR, which use [a grid of their own](#enpart-and-the-legacy-grid): the
run stops and says why. With Hilbert-space atoms `RADIAL`, `ANGULAR` and
`QUADRATURE` have no effect.

The other keywords change parts of a preset, and parts of `DEFAULT` when
`PRESET` is not given. This is the `LARGE` grid with fewer angular points
and without pruning:

```text
# METHOD
TFVC
#
# GRID
PRESET LARGE
ANGULAR 590
PRUNING OFF
#
```

The output shows the preset, whether parts of it were changed, and the grid
that results:

% source: tests/reference/H2O-PRESET-CHANGED.apost
```text
  ----------------------------------------
    SETTING ATOMIC GRIDS FOR INTEGRATION
  ----------------------------------------

  Grid preset                             : LARGE, with changes
  Radial points                           : 100
  Angular points                          : 590
  Radial quadrature                       : M4 (Treutler-Ahlrichs)
  Radial scale                            : per atom, from its basis functions
  Pruning                                 : no
  Grid points                             : 177000
```

The [results file](../developer/json-output.md#integration_grid) has the
same information.

## Advanced: radial quadrature and pruning

| Keyword | Value | Default | Description |
| ------- | ----- | ------- | ----------- |
| `QUADRATURE` | name | `M4` (`LEGACY` with ENPART or POLAR) | Radial points of the one-electron grid: `LEGACY`, `M4`, `LEGENDRE` or `DE`. |
| `PRUNING` | `ON` or `OFF` | `ON` with `M4`, `LEGENDRE` and `DE` | Fewer angular points in the shells that need fewer. Never with `LEGACY`. |

`LEGACY` places the same radial points around every atom: half of them
within 0.5 bohr of the nucleus. The other three adapt the points to each
atom, from the smallest exponent of the basis functions centered on it (and
the largest one for `DE`), with the same recipe for all the elements:

- `M4`: the M4 map of [Treutler and Ahlrichs](https://doi.org/10.1063/1.469408).
  It needs the fewest points for the same accuracy.
- `LEGENDRE`: Gauss-Legendre points, as `LEGACY`, with a scale for each atom.
- `DE`: the double exponential formula of
  [Mitani](https://doi.org/10.1007/s00214-011-0985-x).

`RADIAL` and `ANGULAR` set the number of points as usual.

Close to the nucleus the density is almost spherical, and far from it
there is little density left, so these shells need fewer angular points.
With `PRUNING ON` the number of angular points depends on the distance to
the nucleus *r*, measured in units of ξ = 0.30 *r*ₐ, where *r*ₐ is the
extent of the most diffuse basis function of the atom (one over the square
root of its exponent):

| *r* / ξ | Angular points |
|---|---|
| below 0.2 | 26 |
| 0.2 to 0.5 | 86 |
| 0.5 to 1 | 302 |
| 1 to 8 | `ANGULAR` |
| above 8 | the largest Lebedev-Laikov grid with at most 60 % of `ANGULAR` (350 for 590, 434 for 974) |

In the first three rows ξ is never larger than half the distance to the
nearest atom, so that very diffuse basis functions don't take these rows
into the bonds. No shell has more points than `ANGULAR`. The rule is the
same for all the elements, and it removes about half of the points of the grid with almost
no change in the results. `PRUNING OFF` gives every shell `ANGULAR` points,
to check it on your system.

Example, the same number of points as `DEFAULT` with another quadrature:

```text
# METHOD
TFVC
#
# GRID
QUADRATURE LEGENDRE
#
```

The output names the quadrature and counts the points left after pruning:

% source: tests/reference/H2O-TFVC-M4.apost
```text
  ----------------------------------------
    SETTING ATOMIC GRIDS FOR INTEGRATION
  ----------------------------------------

  Grid preset                             : DEFAULT, with changes
  Radial points                           : 75
  Angular points                          : 146
  Radial quadrature                       : M4 (Treutler-Ahlrichs)
  Radial scale                            : per atom, from its basis functions
  Pruning                                 : 26 to 146 angular points per shell
  Grid points                             : 22230
```

## Advanced: borders between atoms

| Keyword | Value | Default | Description |
| ------- | ----- | ------- | ----------- |
| `BORDER` | `LEGACY` | the exact position | Borders of `TFVC` and `TFVCALL` on the points of the density scan, as up to version 5.0. |

`TFVC` and `TFVCALL` put the border between two atoms where the density
along the line between them has its minimum. The program looks for it on
points separated by 1/1000 of the distance, and a parabola through the
three densities around the lowest one gives the exact position. Up to
version 5.0 the border was the point itself, up to half a step away. This
changes the charges by 0.003 electrons in a typical molecule and by 0.009
at most in our tests, and it made the charges of a series of geometries
jump a little from one to the next.

`BORDER LEGACY` gives the old borders back, for any analysis, ENPART
included. `BECKE-RHO` always uses the points of the scan, so there it changes
nothing. With the other atomic definitions, which have no such borders, it
stops the run.

## The grid of version 5.0

Up to version 5.0 the default one-electron grid had 40 radial and 146
angular points per atom, with the `LEGACY` radial points and without
pruning. `QUADRATURE LEGACY` gives it back. With `TFVC` (5.0 had no
`TFVCALL`) add `BORDER LEGACY`, for the
[borders](#advanced-borders-between-atoms) of 5.0, and the numbers are the
same:

```text
# METHOD
TFVC
#
# GRID
QUADRATURE LEGACY
BORDER LEGACY
#
```

An older input that gives `RADIAL` or `ANGULAR` now changes parts of
`DEFAULT`, so its numbers change a little. With the two lines added
they are those of 5.0 again, here for a 70 × 434 grid:

```text
# METHOD
TFVC
#
# GRID
QUADRATURE LEGACY
BORDER LEGACY
RADIAL 70
ANGULAR 434
#
```

The grids of ENPART, POLAR and `QTAIM` did not change. For the numbers of 5.0
ENPART and POLAR with `TFVC` need only `BORDER LEGACY`.

The only exception is a pair of atoms whose border was wrong in 5.0, next to an
atom with a pseudopotential: it is corrected with `BORDER LEGACY` too, or the
run stops.

## ENPART and the LEGACY grid

ENPART and POLAR always use the `LEGACY` radial points, without pruning,
because the zero-error strategy of ENPART and its rotation angles are
calibrated for that grid. Nothing has to be added to the input. Its
one-electron grid is 150 × 590 and its two-electron grid 150 × 590 unless
`# GRID` says otherwise:

```text
# METHOD
TFVC
ENPART
#
# ENPART
B3LYP
#
# GRID
RADIAL 150
ANGULAR 590
RADIAL_2E 150
ANGULAR_2E 590
#
```

These are the default values, so this `# GRID` block can be left out.
`QUADRATURE LEGACY` is accepted with ENPART and changes nothing. `M4`,
`LEGENDRE` and `DE` stop the run with ENPART, POLAR and QTAIM atoms, which
have radial points of their own. An ENPART run also prints the populations
and bond orders, on the grid of ENPART. To get them on one of the other
grids, run a second input without ENPART.

To repeat a population analysis exactly on the one-electron grid of
ENPART, without running ENPART:

```text
# METHOD
TFVC
#
# GRID
QUADRATURE LEGACY
RADIAL 150
ANGULAR 590
#
```

## Advanced: rotation angles and radial scaling

ENPART integrates the one-center two-electron terms with a copy of the
two-electron grid rotated by a small angle (so that the two electrons
never sit on the same points), and the [zero-error
strategy](../methods/enpart.md#how-it-works) uses a second rotation. The
angles have to suit the angular grid, and the program chooses them:

| `ANGULAR_2E` | Angles (radians) |
|---|---|
| 146 | 0.162, 0.182 |
| 590 | 0.169, 0.170 |

No calibrated angles exist yet for the other angular grids: the 590 pair
is then used, with a warning in the output. Expert users can set them:

| Keyword | Value | Default | Description |
| ------- | ----- | ------- | ----------- |
| `ROTATION_2E` | two reals | from the table | The two rotation angles in radians: the first for the one-center terms, the second for the zero-error strategy (e.g. `ROTATION_2E 0.162 0.182`). The zero-error interpolation depends on them, so change them only with tests on your system. |
| `R0_2E` | real | 0.5 | Radial scaling of the two-electron grid: the distance (in bohr) that contains half of the radial points (*r*ₘ in Eq. 25 of [Becke's scheme](https://doi.org/10.1063/1.454033)). |
