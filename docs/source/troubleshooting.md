# Troubleshooting

Messages are quoted as the program prints them. A message starting with
`STOP` ends the run: it is the last line of the output, and the program
exits with code 1. Most errors print a line or two of explanation just
before it. A few print only that explanation, without a `STOP` line.

## Building

**`ERROR: make not found on PATH.`**
Install `make` (see [Installation](installation.md)), then rerun the
script.

**`gfortran >= 10 is required`**
Install a newer compiler and make it the `gfortran` of the `PATH`: `brew
install gcc`, `module load` a newer GCC on a cluster, or on Ubuntu
`sudo apt install gfortran-12` followed by `sudo update-alternatives
--install /usr/bin/gfortran gfortran /usr/bin/gfortran-12 100` (the
package alone installs only `gfortran-12`, and the scripts call
`gfortran`). Then run `bash make_compile.sh` again: it rebuilds everything
automatically.

**`could not link against OpenBLAS`** (or `cannot find -lopenblas`)
OpenBLAS is not installed, or is somewhere the script doesn't look.
Install it (see [Installation](installation.md)), or point at it:
`export OPENBLAS_DIR=/path/to/openblas` (the folder with `lib/` and
`include/`), then rerun the script.

**`ERROR: cmake not found (>= 3.21 required).`**, or **`ERROR: cmake <version> found, but libxc 7.1.2 needs >= 3.21.`**
The automatic libxc build needs CMake 3.21 or newer. `pip install --user
cmake` installs one without administrator rights.

**`ERROR: curl not found, needed to download libxc`**
Install `curl`. On a machine without internet access, download the file
named in the message on another machine and copy it to the place the
message gives. The script then uses it.

**`ERROR: the libxc in LIBXC_DIR (...) cannot be used: <reason>`**
The libxc that `LIBXC_DIR` points to has no Fortran interface, its Fortran
modules were written by another gfortran version, it is older than 7.0, or
a test program does not link against it or does not run (a shared libxc
not on `LD_LIBRARY_PATH`). Point `LIBXC_DIR` at a libxc 7 (or newer) built with the same
gfortran, or unset it (`unset LIBXC_DIR`) to let the script build its own.

**`libxc: the one found by pkg-config (<version>) cannot be used: ... Using the bundled copy instead.`**
Information only: a libxc installed on the system is not suitable (same
reasons as above), so the script builds and uses its own copy.

**`cannot find -lxcf03` or `-lxc`**
libxc was not built. Run `bash make_compile.sh`, which builds it. When
building with `make` directly, run `bash compile_libxc.sh` first.

**macOS: a program doesn't start (`dyld`, "Library not loaded", killed on
start)**
`make_compile.sh` signs the programs for macOS. If one is still blocked,
or was rebuilt with `make`:

```bash
xattr -cr $APOST3D_PATH
codesign --force --sign - $APOST3D_PATH/apost3d
```

**`Illegal instruction`**
The program was built with `ARCH=native` (or another `-march`) on a newer
CPU than the one running it. Rebuild with the default:
`bash make_compile.sh clean`.

## Running

**`STOP The required input filename is missing`**
The job name is missing: `apost3d jobname`.

**`STOP Input file not found`**, **`STOP Wavefunction file not found`**
`jobname.inp` or `jobname.fchk` (named in the line above) is not in the
folder: a misspelled job name or a different folder.

**`STOP Job name given with its extension`**
Give the job name alone: `apost3d water`, not `apost3d water.inp`.

**`STOP # METHOD block not found`**, **`STOP # ENPART block not found`**,
**`STOP # OSLO block not found`**
The input has no `# METHOD` block, or `ENPART`/`OSLO` is requested
without its block (`# OSLO` may be empty).

**`STOP # DM file not found`**
A file listed in the [`# DM` block](input/dm.md) (named in the line
above) is not in the folder.

**`STOP Orbitals of the .fchk not orthonormal`**
The orbitals in the `.fchk` file are damaged, and every result made from
them would be wrong. The line above names the spin and the size of the
error. The usual cause is an OSLO calculation in Q-Chem: see
[Q-Chem](guide/wavefunctions.md#q-chem).

**`STOP Occupied orbitals not first in the .fchk file`**
APOST-3D takes the first orbitals of the file as the occupied ones, and here
they don't give the density of the file. The program that wrote the file has an
empty orbital before an occupied one, for example in a calculation of an excited
state. Write the occupied orbitals first. For a file of an older `apost3d.py`
(pySCF), write it again with the one of this version.

**`WARNING: the density of the .fchk file is not the one of its occupied orbitals`**
The file has another density in the place of the SCF one. The line below says
which density is used. The usual cause is an MP2 gradient in Q-Chem: see
[Q-Chem](guide/wavefunctions.md#q-chem).

**`STOP ENPART, OSLO, IAO and DOINT need the density of the orbitals`**
The file has the warning above. These analyses use the orbitals, so they need the
file of an SCF calculation.

**`STOP Job name too long`**
The job name can have 240 characters, with its folder.

**`STOP Incomplete .fchk file`**, **`STOP Empty .fchk file`**
The lines above name the entry that is missing or cut. Usually the calculation,
or the conversion to `.fchk`, did not end.

**`STOP Basis functions not grouped by atoms`**
The `Shell to atom map` of the `.fchk` file goes back to an earlier atom. All the
shells of an atom must be together.

**`error while loading shared libraries: libopenblas.so.0: cannot open shared object file`**,
or **`` version `GFORTRAN_10' not found ``** (or another library)
The program can't find a library it was built with. In a job script, load
the modules you loaded for the build, and add the `lib/` folder of your own
OpenBLAS to `LD_LIBRARY_PATH` (see [Special setups](installation.md#special-setups)).
If the job runs on a compute node and the library was found on the login
node only, the nodes don't have it: install OpenBLAS in your home folder
and build against it with `OPENBLAS_DIR`. `ldd $APOST3D_PATH/apost3d`
lists the libraries the program uses, with `not found` for each missing
one.

**Segmentation fault**
Run `ulimit -s unlimited` before the program (in job scripts too).

**The program is much slower than expected**
Check the threads first: `OpenMP threads` in the output must be the number
of CPUs of the job (`OMP_NUM_THREADS`). Then check OpenBLAS:

- Run the program once with `OPENBLAS_VERBOSE=2` in front of the command.
  The line `Core:` names the processor code that OpenBLAS uses. `Prescott`
  or `Nehalem` on a recent computer means that this OpenBLAS is older than
  the processor (the 0.3.12 of RHEL 8 on Intel Ice Lake, for example) and
  runs three to four times slower. Install a newer OpenBLAS, or choose the code
  by hand: `export OPENBLAS_CORETYPE=SkylakeX` for processors with
  AVX-512, `Haswell` for Intel ones with AVX2 only and `Zen` for AMD.
- Large molecules run faster with the OpenMP build of OpenBLAS, see
  [Which OpenBLAS](installation.md#which-openblas).
- Do not set `OPENBLAS_NUM_THREADS`. With the OpenBLAS of
  `libopenblas-dev` a value above 1 makes small molecules ten times slower.

**The output ends without `...Normal Termination of APOST-3D...`**
The run stopped early. The reason is in the last lines of the output
(redirect the errors too: `> jobname.apost 2>&1`).

## The input file

**A keyword has no effect**
Check the `INPUT SUMMARY` of the output: an analysis or option that is
not listed there was not read, or has no use in this run (`SPIN` in a closed
shell, `DENS` 1). `TWOELTOLER` is shown in the ENPART part of the output, and the
options of `# GRID` with the grid. Words that are not keywords are ignored, so
usually it is misspelled, typed in lower case (keywords are case-sensitive),
placed after the closing `#` of its block, or its block has no keyword in
`# METHOD`. Any line with a `#` ends the block: comments start with `!`.
See the [input rules](input/index.md#rules).

**`STOP Wrong keyword value in the input`**
The line above names the keyword, its block and the line: the value
can't be read, e.g. a real number for an integer keyword.

**`Required section not found in input file`**
`DOFRAGS` is set but there is no `# FRAGMENTS` block.

**`Required section # CUBE not found in input file`**
`CUBE` is set but there is no `# CUBE` block (it may be empty).

**`MIN_OCC cannot be larger than MAX_OCC`**, or **`MAX_OCC/MIN_OCC must be
>= 0 (occupation x 1000).`**
See [# CUBE](input/cube.md).

**`STOP EOS, GEOS and OSLO need fragments (DOFRAGS)`**
These analyses need `DOFRAGS` and a [`# FRAGMENTS` block](input/fragments.md).
For one oxidation state per atom, make every atom a fragment of its own.

**`STOP Atoms missing in # FRAGMENTS`**, **`STOP Atom in two fragments in # FRAGMENTS`**,
**`STOP Atom out of range in # FRAGMENTS`**, **`STOP Too many numbers in # FRAGMENTS`**, and the other `# FRAGMENTS` stops
The line above the stop names the atom or fragment. Check the counts and
atom numbers in `# FRAGMENTS`, or end with `-1` for the remaining atoms
(see [# FRAGMENTS](input/fragments.md)).

**`STOP Invalid angular grid`**, **`STOP Invalid radial grid`**
The line above names the value: the angular points must be a Lebedev grid
(the list is printed), the radial points between 1 and 500. With `QTAIM`,
`RADIAL` is the number of points per ray and must be even and at least
12. See [# GRID](input/grid.md).

**`STOP Invalid grid preset`**
The line above says why: `PRESET` in `# GRID` names a grid that doesn't
exist (use `DEFAULT`, `LARGE` or `VERYLARGE`), or it is given with atoms
that need no grid (`MULLIKEN`, `LOWDIN`, `AIMALL-INT`, ...) or with ENPART
or POLAR, which use a grid of their own. In the last two cases, remove it
from the input (see [# GRID](input/grid.md#presets)).

**`STOP Invalid radial quadrature`**
`QUADRATURE` in `# GRID` is not one of `LEGACY`, `M4`, `LEGENDRE` and `DE`,
or one of the last three is given with ENPART, POLAR or QTAIM,
which have radial points of their own: remove `QUADRATURE` from the input
(see [# GRID](input/grid.md#enpart-and-the-legacy-grid)).

**`STOP Invalid PRUNING`**
`PRUNING` in `# GRID` takes `ON` or `OFF`, and `ON` is not possible with
`QUADRATURE LEGACY`, ENPART or POLAR: the `LEGACY` grid is never pruned.

**`STOP Invalid BORDER`**
`BORDER` in `# GRID` takes only `LEGACY`, and only with atoms whose borders
come from the density: `TFVC`, `TFVCALL` and `BECKE-RHO`
([# GRID](input/grid.md#advanced-borders-between-atoms)).

**`STOP Grid on the command line`**
The grid is no longer given after the job name: set `RADIAL` and
`ANGULAR` in the [`# GRID` block](input/grid.md).

**`STOP Wrong VERBOSE value in # METHOD`**
`VERBOSE` needs its value, 0 or 1 (e.g. `VERBOSE 1`).

**`STOP Wrong DM value in # METHOD`**
`DM` takes 1 (the 1-RDM) or 2 (the 1- and 2-RDMs), e.g. `DM 2`.

**`STOP Wrong FOLI_TOLERANCE value in # OSLO`**
`FOLI_TOLERANCE n` sets the tolerance 10⁻ⁿ, with *n* from 1 to 10 (e.g.
`FOLI_TOLERANCE 3`, the default).

**`STOP Atomic definition in # OSLO`**
The line above names it. OSLO uses the atoms of `# METHOD`, so remove it from
`# OSLO`.

**`STOP Wrong branching iteration in # OSLO`**
The iterations of `BRANCH_ITERATION`, `BRANCH_ALPHA` and `BRANCH_BETA` are
numbered from 1, as in the output.

**`STOP Too many atoms`**, **`STOP Too many basis functions`**
The program is compiled with a largest size, 500 atoms and 8000 basis
functions. The line above says which one to raise, see
[Preparing the wavefunction](guide/wavefunctions.md).

**`WARNING: no calibrated rotation angles for ANGULAR_2E ...`**
ENPART's two-electron grid uses an angular grid without calibrated
rotation angles (only 146 and 590 have them). Use one of those, or set
`ROTATION_2E` (see [# GRID](input/grid.md#advanced-rotation-angles-and-radial-scaling)).

**`STOP Wrong file in # DM`**
The lines above say what is wrong. The usual reason is that `pySCF` or `ORCA` is
missing after the file names, or not written exactly so: the files are then read as
binary files of the DMn program. Otherwise, the file belongs to another wavefunction
(see [# DM](input/dm.md)).

**`WARNING: the 1-RDM does not give the density of the .fchk file`**
Check that the files of `# DM` and the `.fchk` file come from the same
calculation: geometry, state and active space.

**`STOP DM needs one set of orbitals`**
The `.fchk` file is of an unrestricted CI or coupled cluster, with other orbitals
for beta. Use a CASSCF or FCI on RHF or ROHF orbitals.

**`# DM section not found in input file`**
`DM 1` or `DM 2` is set but there is no `# DM` block.

**`STOP DENS: density not found`**
`DENS` asks for a density that the `.fchk` file doesn't contain (the
output lists the ones it has). See
[Preparing the wavefunction](guide/wavefunctions.md#gaussian). Q-Chem
files have a single density, see
[Q-Chem](guide/wavefunctions.md#q-chem).

**`STOP DENS: unrestricted wavefunction`**
`DENS` above 1 works only with restricted wavefunctions.

**`STOP DENS above 1 with ENPART or OSLO`**
ENPART and OSLO use the orbitals of the `.fchk` file, which are the SCF
ones, so they cannot analyse a correlated density selected with `DENS`
(see [`DENS`](input/method.md#options)).

**`STOP DENS above 1 with DOINT`**
The `.int` files hold the overlaps of the SCF orbitals, which do not belong
to the density selected with `DENS`.

## Atomic definitions

**`STOP densoutput not found`**, **`STOP densoutput cannot be read`**,
**`ERROR: atom <El> is missing in densoutput`**
The Hirshfeld schemes need a complete `densoutput` file with every element
of the molecule in the working directory. Build it with
[`gen_hirsh`](tools/utilities.md). A `gen_hirsh` run that stopped leaves
an incomplete one.

**`STOP NAO-BASIS needs the NBO file jobname.nao (AONAO=W), not found`**, **`STOP jobname.nao is not an NAO file`**, **`STOP jobname.nao does not match the basis`**
`NAO-BASIS` needs the NAO transformation of the same calculation (see
[Preparing the wavefunction](guide/wavefunctions.md#gaussian)), and the
line above the stop says what is wrong. See also
[Atoms in molecules](guide/aim.md#hilbert-space-schemes).

**`STOP No free-atom functions for an element`**
`IAO` starts from the orbitals of the free atoms, and the program has none
for this element with this ECP (the lines above name both). Use an ECP of
one of the [sizes available](guide/aim.md#elements-and-ecps), or `TFVCALL`.

**`STOP IAO is not implemented for multireference wavefunctions`**,
**`STOP DENS above 1 with IAO`**
`IAO` and `IAO-REVISED` work with the occupied orbitals of one determinant (HF, KS-DFT). Use
`TFVC` for a correlated wavefunction or density.

**`STOP Occupied orbital outside the free atoms`**, or the warning
`one occupied orbital is mostly outside the free-atom functions`
An occupied orbital has little to do with the orbitals of the free atoms (a
Rydberg orbital or an electron bound outside the molecule, for
example), so it belongs to no atom in this scheme. Use a real-space scheme.

**`STOP Basis set too small for the IAOs`**
The basis set of the calculation has too few functions, or no functions of one
of the shells of a free atom. Use a larger basis set for the calculation, or
another atomic definition.

**`STOP More occupied orbitals than IAOs`**
The minimal set has no room for all the occupied orbitals. Use a real-space
scheme.

**`STOP The IAOs do not hold all the electrons`**
The density of the `.fchk` file is not that of its occupied orbitals, as in
a file that holds a correlated density. Use the file of the SCF calculation.

**`STOP Cant do DOINT with IAO in an open shell`**
An `.int` file holds one set of atomic overlaps, and `IAO` has one per spin.

**`STOP More than one atomic definition`**
`# METHOD` names two atomic definitions (e.g. `TFVC` and `MULLIKEN`),
and the line above lists them. Keep one: each run uses a single
[atomic definition](guide/aim.md).

**`STOP Density maxima do not match the nuclei`**
`QTAIM` found a density maximum away from the nuclei (a non-nuclear
attractor), or a nucleus without one. The lines above give its position.
Non-nuclear attractors are not supported yet: use `TFVC`. See
[QTAIM atoms](guide/qtaim.md#non-nuclear-attractors).

**`STOP Ghost atoms have no atomic domain`**
The wavefunction has ghost atoms: basis functions without a nucleus, as in a
counterpoise calculation. `TFVC`, `TFVCALL`, `BECKE-RHO` and `QTAIM` find the
atoms in the density, which has no maximum there. Use a wavefunction without
ghost atoms.

**`WARNING: the nuclear charges and the total charge of the .fchk file give ... electrons`**
The numbers of the `.fchk` file do not fit together, so the atomic charges
are wrong. The usual reason is an ECP: the program that wrote the file gave the
full nuclear charge, and not the one without the core electrons. `TFVCALL`
and `QTAIM` then do not see the ECP. Write the file again with one of the
[supported programs](guide/wavefunctions.md).

**`STOP TFVC border inside the core of an ECP atom. Use TFVCALL`**,
**`STOP No extremum of density found. Use TFVCALL`**
With `TFVC` or `BECKE-RHO` and an ECP, the density of the orbitals alone
does not separate two atoms, and their charges would be meaningless. The
lines above name the pairs. Write `TFVCALL` in place of `TFVC`: it adds the
core densities of the ECPs. See
[Atoms with an ECP](guide/aim.md#atoms-with-an-ecp).

**`STOP No core density for an ECP atom`**
An atom carries an ECP whose core size has no core density in APOST-3D
(the line above lists the sizes available for the element). `QTAIM`
needs it to find the basins, and `TFVCALL` to place the borders. See
[ECP atoms](guide/qtaim.md#ecp-atoms).

**`STOP AIMALL-INT: .int file missing`**, and the other `AIMALL-INT:`
stops about its files
`AIMALL-INT` reads `<jobname>_atomicfiles/` as AIMAll writes it, one
`.int` file per atom. The line above names the file. The other stops
mean that the files and the `.fchk` file come from different
calculations (other atoms, other orbitals, restricted against
unrestricted), or that a file is incomplete. See
[AIMAll's basins](guide/qtaim.md#aimalls-basins-aimall-int).

**`STOP AIMALL-INT reads single-determinant wavefunctions only`**,
**`STOP AIMALL-INT needs DENS 1: the .int files hold the SCF orbitals`**,
**`STOP AIMALL-INT: non-nuclear attractor`**
The `.int` files hold the occupied orbitals of a single determinant, on
one basin per nucleus. Use `QTAIM` for a correlated wavefunction.

## Analyses

**`STOP Fewer EFOs than electrons in GEOS`**
More electrons must be assigned than there are EFOs, because those below
`EFF_THRESH` are not used. Lower `EFF_THRESH`, or use larger fragments.

**`STOP DFTDM1 needs a real-space AIM`**
`DFTDM1` integrates over atoms in real space. Use `TFVC`.

**`STOP Cant do ENPART with QTAIM`**, **`STOP Cant do CUBE with QTAIM`**,
**`STOP Cant do CUBE with AIMALL-INT`**, **`STOP Cant do POLAR with AIMALL-INT`**
These analyses need the weight of each atom at the points of their own
grids, or integrals over the basins that the `.int` files of AIMAll
don't hold. See [QTAIM atoms](guide/qtaim.md#requirements-and-input).

**`STOP Cant do POLAR with QTAIM`**
The atomic dipoles of POLAR on QTAIM basins have not been checked
against those of AIMAll yet. Use `TFVC` for POLAR.

**`STOP ENPART needs a real-space AIM (e.g. TFVC)`**,
**`STOP POLAR needs a real-space AIM (e.g. TFVC)`**,
**`STOP SCATT-FACT needs a real-space AIM (e.g. TFVC)`**
These analyses don't work with Hilbert-space atoms (Mulliken, Löwdin, NAO,
IAO) in `# METHOD`.

**`STOP POLAR: ichi.inp is needed for a molecule with rings`**
The neighbor atoms form a ring (benzene, or diborane with its two B-H-B bridges),
and the bond charges need one more equation for each ring. The neighbors are
printed above. Write the file `ichi.inp`, see [POLAR](methods/polar.md#requirements-and-input).

**`STOP POLAR: more ring equations in ichi.inp than rings`**,
**`STOP POLAR: the bond charges and their equations do not match (check ichi.inp)`**,
**`STOP POLAR: no unique solution for the bond charges (check ichi.inp)`**
The pairs removed in `ichi.inp` and its rings together must be as many as the
equations that the output asks for, and each ring must be a different one,
with its atoms in order.

**`STOP POLAR is not available for correlated wavefunctions`**
POLAR works with HF and KS-DFT only.

**`STOP OSLO not available with LOWDIN-W`**,
**`STOP EFFAO/EOS not available with LOWDIN-W`**
`LOWDIN-W` is for the population analysis and `SPIN` only. Use another atomic
definition, e.g. `TFVC` or `IAO`.

**`STOP Local Spin needs dm1 and dm2 for correlated WFs`**,
**`STOP Enpart needs dm1 and dm2 for correlated WFs`**
For a correlated wavefunction, `SPIN` and `ENPART` need the 1- and 2-RDMs:
`DM 2` and a [`# DM` block](input/dm.md).

**`STOP EOS: fewer EFOs than electrons (EFF_THRESH)`**, **`STOP EOS: too many EFOs (EFF_THRESH)`**
The cutoff on the occupation of the orbitals kept for EOS was changed
with `EFF_THRESH` (in thousandths, default 1) and leaves too few orbitals
to place every electron, or more than the program can pool. Remove the
keyword or bring it back towards the default.

**`WARNING: no atomic definition in # METHOD, TFVC used`**
`# METHOD` names no atomic definition. The run goes on with `TFVC`, but
write it (or the scheme you want) in the input (see
[Atoms in molecules](guide/aim.md)).

**`STOP DM needs a correlated-wavefunction .fchk`**
`DM 1`/`DM 2` are set with an HF or KS-DFT `.fchk`. The RDM files go with
the `.fchk` of the correlated calculation (CASSCF, FCI, CI) they come from.

**`STOP EOS and UEFFAO need the 1-RDM (DM 1) for open-shell correlated wavefunctions`**
The alpha and beta densities of an open-shell CASSCF, FCI or CI wavefunction
come from its 1-RDM. Add `DM 1` to `# METHOD` and a
[`# DM` block](input/dm.md) with the file. `EFFAO` and [GEOS](methods/geos.md)
use the total density and work without it.

**`STOP OSLO cannot be performed for multireference wavefunctions`**
OSLO needs a single determinant (HF or KS-DFT). For correlated
wavefunctions, use [EOS](methods/eos.md) or [GEOS](methods/geos.md).

**`STOP BRANCH_ALPHA/BRANCH_BETA need an unrestricted wavefunction`**
A restricted wavefunction has a single set of orbitals: use
`BRANCH_ITERATION` (see [# OSLO](input/oslo.md)).

**`Note: SPIN skipped: a closed-shell single determinant has no local spins`**
Not an error: the local spins of a closed-shell restricted determinant are
all zero, so `SPIN` is skipped.

**`WARNING: 1 electron shared by 2 EFOs with occupations within ...`**
(with `Electron assignment : fractional`)
Not an error: frontier orbitals of different fragments have almost the
same occupation, and the electrons are shared among them (fractional
oxidation states). R(%) of that spin is 50, and `R (%) after the split, next EFO`
says how clear-cut the shared assignment is. See [EOS](methods/eos.md#how-it-works).

### ENPART

**`STOP RANGE-SEPARATED HYBRID NOT SUPPORTED. REVISE inp`** / **`STOP VV10
FUNCTIONAL NOT SUPPORTED. REVISE inp`**
Range-separated hybrids (CAM-B3LYP, ωB97X, LC-ωPBE, HSE, ...) and
functionals with VV10 nonlocal correlation are not supported. Only
global hybrids are.

**`STOP ENPART of a correlated wavefunction needs CASSCF or CISD`**
`HF` or a functional is given in [`# ENPART`](input/enpart.md), and the `.fchk`
file is of a CASSCF, FCI, CI or coupled-cluster calculation. The line above says
which word to use.

**`STOP NO DFT/HF/CASSCF/CISD SELECTED FOR ENPART. REVISE inp`**,
**`STOP FUNCTIONAL ID NOT FOUND IN INPUT FILE`**
`# ENPART` must name the wavefunction: `HF`, a functional keyword,
`LIBRARY` with its libxc ids, `CASSCF` or `CISD`
(see [# ENPART](input/enpart.md)).

**`STOP UNSUPPORTED FUNCTIONAL FAMILY. REVISE inp`**, **`STOP KINETIC-ENERGY FUNCTIONAL GIVEN. REVISE inp`**
The libxc id is not an exchange-correlation functional of a supported
family (LDA, GGA, meta-GGA and their global hybrids).

**`STOP INVALID LIBXC FUNCTIONAL ID. REVISE inp`**
The id given with `EXC_FUNCTIONAL`/`EX_FUNCTIONAL`/`EC_FUNCTIONAL` is not
a libxc functional. The list of ids is at
[libxc.gitlab.io/functionals](https://libxc.gitlab.io/functionals/).

**`STOP EXC_FUNCTIONAL COMBINED WITH EX/EC_FUNCTIONAL. REVISE inp`**
Give either `EXC_FUNCTIONAL` alone, or `EX_FUNCTIONAL` and/or
`EC_FUNCTIONAL`.

**`STOP MORE THAN ONE FUNCTIONAL KEYWORD IN # ENPART. REVISE inp`** /
**`STOP MORE THAN ONE METHOD IN # ENPART. REVISE inp`**
Give one way of decomposing only: `HF`, one predefined functional
keyword, `LIBRARY` with its ids, `CASSCF` or `CISD`.

**Large integration error, and a note about the missing reference
electron-electron energy**
Without the reference energies in the `.fchk`, the two-electron
integration error is neither estimated nor corrected, and it can reach
tens of kcal/mol on coarse grids for heavier atoms. Append the reference
energies (see [Preparing the wavefunction](guide/wavefunctions.md#gaussian)),
or use a finer two-electron grid.
