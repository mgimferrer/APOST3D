# ECP core densities

`QTAIM` needs a density maximum at every nucleus, which an ECP removes
together with the core electrons. APOST-3D adds a spherical core density
to the valence density of each atom with an ECP, wherever the density
defines the shape of the atoms: the critical points and the basins. `TFVCALL`
uses the same core densities to place the borders between the atoms. The
core densities are compiled into the program, so users never generate
them. This page is for developers who regenerate them, for example when
the Basis Set Exchange gains new ECPs. What users see is on
[QTAIM atoms](../guide/qtaim.md#ecp-atoms) and
[Atoms with an ECP](../guide/aim.md#atoms-with-an-ecp).

## In the program

`sources/ecp_core_data.f` holds one table per element and core size (the
number of electrons the ECP replaces): ln ρ at 300 points uniform in
ln r, from 10⁻⁶ bohr to where the density drops below 10⁻⁸, and the decay
rate of the tail. The file is generated, never edited by hand.
`ecp_core_table` returns the table of one pair, `ecp_core_sizes` the core
sizes of an element (for the stop message when a pair is missing).

Gd, Tb and Dy have two cores of 54 electrons, [Kr]4d¹⁰5s²5p⁶ and
[Kr]4d¹⁰4f⁸. `core_has_4f` (`ecp_core.f`) tells them apart by the largest f
exponent of the atom: 79 or more with the 4f shell in the valence, 1.7 at
most with the 4f shell in the core, in every basis set of the Basis Set
Exchange. The limit is 10.

`rho_core_setup` (`ecp_core.f`) reads the core size of every atom from the
`.fchk` file (atomic number minus nuclear charge) and splines its table.
`core_at_point` then gives the density, gradient and Hessian of the
cores, which `rho_at_point` adds to the valence part: a natural cubic
spline in ln r, a parabola with the value and slope of the spline inside
10⁻⁶ bohr, exponential beyond the table with the slope of its last interval.
Ghost atoms (nuclear charge 0) are not ECP atoms: `ghost_atoms_print` names
them, and the run stops. `check_nuclear_charges` (`input2.f`) warns when the
nuclear charges do not match the number of electrons, as in a file that has
an ECP and the full nuclear charge.

The core densities shape the basins but are counted apart: the charges
count the core electrons in the basin where they lie (`core_moved`, used
by the charge printers of `pop.f`), and the populations, localization
and delocalization indices and EFOs stay those of the orbitals.

With `TFVCALL`, `tfvcall_setup` loads the tables and lists them in the
output. `khi` (`wat.f`) calls `core_density_list`, which adds the cores to
the density along each pair of atoms, and then looks for the extrema as if
no atom had an ECP. `core_electrons_moved` integrates each core over the
cells of the other atoms for the charges. `TFVC` and `BECKE-RHO` use the
tables only in `core_border_check`, which compares the core with the
valence density at the borders and stops when a border lies inside a core.

## Generating the tables

Three scripts in `utils/developer/`, run in this order:

1. `ecp_core_list.py OUT.txt` lists every (element, core size) pair of the
   ECPs of the Basis Set Exchange, with the basis sets that use it, into
   `ecp_cores_bse.txt` (270 pairs, Li to Og, `54f` for the 4f⁸ cores). Needs the
   `basis_set_exchange` package.
2. `ecp_core_density.py SYMBOL NCORE [NCORE ...] [--out DIR]` computes the
   core density of each pair and writes its table, `<El>-<ncore>.json`
   (`NCORE` is `54f` for the 4f⁸ cores).
   Needs pySCF and `basis_set_exchange`.
3. `write_ecp_core_data.py OUT.f DIR [DIR ...]` writes
   `sources/ecp_core_data.f` from the tables found in the folders. It
   refuses to write anything unless every pair of `ecp_cores_bse.txt` has
   a table, all tables have the same number of points, and each
   reproduces its reference within 10⁻² (ρ and ρ′) and is monotonic.

### The atoms

Each core density comes from a spherically averaged, scalar-relativistic
(spin-free X2C) all-electron Hartree-Fock atom, in the fully uncontracted
dyall-ae4z basis with a Gaussian finite nucleus and the fractional
occupations pySCF uses for its atomic guesses. The core shells are those
of pySCF's `gto.ecp.core_configuration` (28 electrons: 1s–3s, 2p–3p, 3d),
except for the lanthanides:

- 46 + *n* electrons (*n* = 1 to 13) is [Kr]4d¹⁰ plus *n* electrons in
  4f, the 4f-in-core ECPs, computed from the ion [Xe]4f*ⁿ* (in neutral La
  and Ce the 4f shell is empty or diffuse).
- 54 electrons is the 5s5p core [Kr]4d¹⁰5s²5p⁶ of CRENBL and CRENBS.
- `54f`, for Gd, Tb and Dy, is [Kr]4d¹⁰4f⁸, computed like the other
  4f-in-core ones from the ion [Xe]4f⁸ (Gd²⁺, Tb³⁺, Dy⁴⁺).

The spherical core density on a logarithmic radial grid is saved as
`<El>-<ncore>-radial.npz`. `--retable` rebuilds the tables from these
files with numpy and scipy only.

### The tables

The table stops where the density falls below 10⁻⁸ or, earlier, where it
stops decreasing (the far tail of a Gaussian basis can ripple: Hg with 60
core electrons at 10⁻⁸). It reproduces the reference exactly at its
points, is positive by construction and stays monotonic, which a fit of
Gaussians can't do for the shell structure of large cores (a fit with
positive coefficients can't follow the lanthanide and Hg shells, one
with free signs is not robust). Each table is checked against its
reference on 6000 points, with the same natural spline as the Fortran
code, where a core can matter next to a valence density (ρ > 10⁻⁶, ρ′
from 10⁻⁴ bohr on).

The approach is that of the core densities Gaussian writes for AIMAll
(the EDFs of a `.wfx` file) and of the open library of Zou et al. (*J.
Comput. Chem.*, 2018): the valence density of an ECP calculation plus a
relativistic atomic core density. The X2C cores are closer to the exact
ones than Gaussian's EDFs (ρ at the Pd nucleus: Gaussian's 14 % higher),
so charges near heavy atoms can differ from AIMAll's by a few 10⁻³ e
(Gd: 6 × 10⁻³ e).
