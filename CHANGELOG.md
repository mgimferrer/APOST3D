# Changelog

What changed for users in each release of APOST-3D. Each entry links to
the documentation page with the details. The full history is in
`git log`.

## [5.1] — Unreleased

### New

- **QTAIM atoms**: `QTAIM` in `# METHOD` finds and integrates Bader's
  basins, with the bond, ring and cage critical points, for every
  analysis but ENPART, POLAR and CUBE, ECP atoms included. See
  [QTAIM atoms](docs/source/guide/qtaim.md).
- **AIMAll's basins**: `AIMALL-INT` runs the analyses on the `.int` files
  of AIMAll. See [QTAIM atoms](docs/source/guide/qtaim.md#aimalls-basins-aimall-int).
- **TFVC atoms for calculations with ECPs**: `TFVCALL` in `# METHOD` is
  `TFVC` with the core densities of the effective core potentials added
  when it places the borders between atoms. It is recommended for every
  calculation with an ECP, and it is needed with large cores, where `TFVC`
  fails. Without ECPs both give the same numbers. See [Atoms with an
  ECP](docs/source/guide/aim.md#atoms-with-an-ecp).
- **IAO atoms**: `IAO` in `# METHOD` takes the intrinsic atomic orbitals of
  Knizia as atoms. They need no grid and no extra file, and their results
  depend little on the basis set. They work for HF and KS-DFT, closed and open
  shells, with every analysis but ENPART and POLAR (`DOINT` for closed shells only). See
  [IAO atoms](docs/source/guide/aim.md#iao-atoms). `IAO-REVISED` takes the
  revised construction that Knizia recommends, with nearly identical results.
- **Grid presets**: `PRESET` in `# GRID` names a whole grid, `DEFAULT`,
  `LARGE` or `VERYLARGE`, with the sizes that suit the atomic definition. See
  [# GRID](docs/source/input/grid.md#presets).
- **Grids adapted to each atom**: `QUADRATURE` in `# GRID` selects radial
  points placed from the basis functions of each atom, and `PRUNING` leaves
  out the angular points that some shells don't need. See
  [# GRID](docs/source/input/grid.md#advanced-radial-quadrature-and-pruning).
- **GEOS and EFFAO-U with Hilbert-space atoms**: they work now with
  `MULLIKEN`, `LOWDIN`, `LOWDIN-DAVIDSON` and `NAO-BASIS` atoms, for single
  determinants and correlated wavefunctions. See
  [GEOS](docs/source/methods/geos.md#hilbert-space-atoms).
- **Results file 1.3**: a `qtaim` block with the critical points and the
  integration quality of each basin, and an `integration_grid` block. See
  [Results file](docs/source/developer/json-output.md#qtaim).
- **Larger angular grids**: `ANGULAR` and `ANGULAR_2E` in `# GRID` take
  every Lebedev-Laikov grid up to 5810 points (974 before). See
  [# GRID](docs/source/input/grid.md).

### Changed

- **New default grid**: without `# GRID`, the analyses with `TFVC`, Becke
  and Hirshfeld atoms use the `DEFAULT` preset, 50 to 100 times more
  accurate than the 40 x 146 points of 5.0. `RADIAL` and `ANGULAR` change
  parts of it. Charges and bond orders usually change in the third or
  fourth decimal.
  `QUADRATURE LEGACY` in `# GRID` gives the grid of 5.0 again. The grids of
  ENPART and POLAR do not change. See
  [# GRID](docs/source/input/grid.md#the-grid-of-version-50).
- **Exact borders with `TFVC`**: the border between two atoms is now at the
  exact minimum of the density, and no longer at the nearest multiple of
  1/1000 of the distance. Charges change by about 0.003 electrons (0.009 at most in our
  tests), and the ENPART terms of small molecules by up to 1 kcal/mol. `BORDER LEGACY` in
  `# GRID` gives the old borders, and together with `QUADRATURE LEGACY` the
  numbers of 5.0. See
  [# GRID](docs/source/input/grid.md#advanced-borders-between-atoms).
- **`TFVC` stops when an ECP makes it fail**: with some large cores the border
  between two atoms fell inside the core, and the charges were meaningless
  (+6 for iodine in HI with LANL2DZ). The run now stops, names the pairs and
  recommends `TFVCALL`. See
  [Troubleshooting](docs/source/troubleshooting.md#atomic-definitions).
- **Clearer messages**: a run with ghost atoms stops and names them (`TFVC`,
  `TFVCALL`, `BECKE-RHO` and `QTAIM` cannot give them a domain), and a warning
  appears when the nuclear charges of the `.fchk` file do not match its number
  of electrons. See
  [Troubleshooting](docs/source/troubleshooting.md#atomic-definitions).
- **Damaged orbitals stop the run**: the orbitals of the `.fchk` file are
  checked with every atomic definition, and the run stops when they are not
  orthonormal. Q-Chem can write such files after an OSLO calculation, and the
  results were wrong without any sign. See
  [Q-Chem](docs/source/guide/wavefunctions.md#q-chem).
- **Q-Chem files are recognized automatically**: EOS and GEOS write their
  `.fchk` file of orbitals from a Q-Chem file without the keyword `QCHEM`.
  Until now the run ended with a Fortran error when it was missing. See
  [Q-Chem](docs/source/guide/wavefunctions.md#q-chem).
- **Gross occupations with Mulliken atoms**: `EOS`, `EFFAO` and `UEFFAO` with
  `MULLIKEN` atoms used the net occupations of the EFOs, which leave out the
  overlap between fragments and do not add up to the number of electrons. The
  gross ones are now computed, printed and used by EOS, as in real space. R
  usually changes by a few percent, and the oxidation states can change when R
  is close to 50. See [EFFAO](docs/source/methods/effao.md).
- **`DOINT` with `NAO-BASIS`** names its files `nao_` and says NAO inside
  (before: `low_` and Lowdin). With `IAO` they are named `iao_`. See
  [Output files](docs/source/guide/output.md).
- **OSLO with every atomic definition**: `MULLIKEN`, `LOWDIN`,
  `LOWDIN-DAVIDSON`, `NAO-BASIS`, `IAO` and `AIMALL-INT` work now
  with `OSLO`. With Mulliken, Löwdin and IAO atoms the OSLOs agree with those of
  Q-Chem. See
  [OSLO](docs/source/methods/oslo.md#comparing-with-q-chem).
- **Analytic spreads in OSLO**: the orbital spreads are now exact integrals,
  and no longer a sum over the grid. They are the same for every atomic
  definition, and OSLO is several times faster. FOLI values change in the last
  digits with the default grid, and up to about 0.001 with `QTAIM` atoms. See
  [OSLO](docs/source/methods/oslo.md#how-it-works).
- **`ROTATE_EQUAL_SPREADS` in `# OSLO`** (off by default, not in the OSLO
  paper): candidates of a fragment with equal spreads are rotated to the most
  localized choice (Pipek-Mezey, inside the group). In symmetric molecules
  their FOLI values, and the last Delta-FOLI, depend on the rounding and on the
  orientation of the molecule without it. The oxidation states were the same
  with and without it in every molecule tested. See
  [Orbitals with equal spreads](docs/source/methods/oslo.md#orbitals-with-equal-spreads).
- **R of EOS when fragments share electrons**: when the last electrons are
  shared by EFOs of several fragments, R is now 50, because the electrons
  could be on any of them. R compared the shared EFOs with the next one, and
  was 100 for H₂. That value is still printed, as `R (%) after the split,
  next EFO`. The oxidation states do not change. See
  [EOS](docs/source/methods/eos.md#how-it-works).
- **`EOS` and `UEFFAO` stop without the 1-RDM of an open-shell CASSCF, FCI or
  CI wavefunction**: they used half of the total density for each spin (4 and
  4 electrons in the triplet of CH₂, not 5 and 3), without any warning.
  Give the 1-RDM with `DM 1`. See [# DM](docs/source/input/dm.md).
- **Comments in the input**: the rest of a line after a `!` is not read, in
  every block. Put a `!` in front of a keyword to switch it off. See
  [Rules](docs/source/input/index.md#rules).
- **Atoms only in `# METHOD`**: an atomic definition in `# OSLO` stops the run.
  The same scheme in `# METHOD` gives the same OSLOs. See
  [# OSLO](docs/source/input/oslo.md).
- **Only the keywords of this version count**: words that are not keywords are
  ignored, also the names of earlier versions that stopped the run in 5.0
  (`MOD-GRIDTWOEL`, `phb1`, `FOLI TOLERANCE`, ...). `QCHEM`, `LAPLACIAN` and
  `EXACT`, `HOMO`, `DEKIN` and `IONIC` of `# ENPART` did nothing and are gone.
- **Checks of the files of `# DM`**: a file that can't be read, or whose electrons
  or orbitals are not those of the `.fchk` file, stops the run. Before, the run
  crashed or gave wrong results, for example atoms without electrons when `pySCF`
  was missing. The 1-RDM of another geometry or state gives a warning. See
  [# DM](docs/source/input/dm.md).
- **CI wavefunctions with files of DMn** work again: they always stopped. The atoms
  are now defined from the density of the 1-RDM, not from the SCF one. With other
  orbitals for beta (unrestricted CI) the run stops.
- **Checks of the `.fchk` file**: an incomplete file stops the run with the name of
  the missing entry. A file with an empty orbital before an occupied one stops too:
  the results were those of another state. A file whose density is not the one of its orbitals, such as an
  MP2 gradient of Q-Chem, gives a warning, and ENPART, OSLO, IAO and DOINT stop for it. See
  [Troubleshooting](docs/source/troubleshooting.md#running).
- **ROHF files without the `IROHF` entry** are read as ROHF. EOS counted the
  unpaired electrons wrong.
- **Atoms without basis functions** (point charges) in the `.fchk` file: EOS and GEOS
  with a Hilbert-space scheme gave them the functions of a neighbour.
- **ENPART without an energy in the `.fchk` file**, as in the files of Q-Chem, printed
  the whole energy as the integration error. Now it prints `none` and no error.
- **`apost3d.py` (pySCF)** writes the occupied orbitals first. pySCF orders them by energy, and with
  an empty one below an occupied one (ROHF of MnO, excited states) the results were those of
  another state. A CASSCF or FCI with another spin than `mol` now gets its own
  numbers of electrons: for a triplet from a singlet `mol`, EOS was wrong.
  Fractional occupations stop. Write such files again. See
  [pySCF](docs/source/guide/wavefunctions.md#pyscf).
- **`DOINT` with `DENS` above 1** stops: the `.int` files had the overlaps of the SCF
  orbitals and the charges of the other density. `DFTDM1` with a Hilbert-space scheme
  stops too.
- **GEOS with more beta than alpha electrons** gave oxidation states that did not add up to
  the charge. Very small systems (one atom, H2 as one fragment) broke the run or
  gave a wrong distance to the runner-up assignment.
- **ENPART of a CASSCF or CI** with `HF` or a functional in `# ENPART` stops and asks for
  `CASSCF` or `CISD`. The word was ignored, and the summary gave it as the functional.
- **Faster local spin analysis** of single determinants (`SPIN`, open shells): it uses all
  the threads, and its time has its own line. It was printed as EFFAO before.
- **Job names** can have 240 characters with their folder. From 56 characters the files
  were not found, or the run crashed.
- **More input checks**: a `# FRAGMENTS` block with more atom numbers than its
  counts say stops the run (the atoms left over went to another fragment, with
  other oxidation states). `SCATT-FACT`, `OS-CENTROID` and `ELCOUNT` stop with
  a Hilbert-space scheme (before, a crash, no result or an unrelated message).
- **Speed and memory**: every real-space analysis is faster and needs less
  memory, most of all for large molecules. With about 100 atoms on a
  150 x 590 grid, a population analysis takes minutes instead of hours. See
  [# GRID](docs/source/input/grid.md).
- **OpenBLAS with OpenMP recommended**: large molecules run up to four times
  faster with it than with the other builds of OpenBLAS. On Debian and
  Ubuntu it is `libopenblas-openmp-dev`, on openSUSE
  `libopenblas_openmp-devel`, on Fedora and RHEL the build script finds it
  by itself. The results are the same with all of them. See
  [Which OpenBLAS](docs/source/installation.md#which-openblas).

### Fixed

- **EOS of an open-shell CASSCF or CI with `DM 1`**: when the `.fchk` file
  has no value of S², the real-space schemes took the beta density equal to
  the alpha one.
- **`TFVC` with short bonds between a 5d metal with an ECP and H**: the
  border could be placed at the outer shell of the metal and not at the
  density minimum of the bond, which gave wrong charges (Ir in IrH₃ with
  bonds of 1.50 Å: +9.57, now +0.46).

## [5.0.2] — 2026-12-15

### Changed

- **GEOS**: the quantity printed as RSD in 5.0.1 is the occupation
  distance d_occ, and its gap to the runner-up Delta d_occ: new labels
  (`d_occ of the electron assignment`, `Delta d_occ (runner-up)`, try
  column `d_occ`), every value unchanged. See
  [GEOS](docs/source/methods/geos.md#checking-the-result).
- **Results file 1.2**: `rsd` and `delta_rsd` of the `geos` block renamed
  `d_occ` and `delta_d_occ`, `rmsd` unchanged. See
  [Results file](docs/source/developer/json-output.md#geos).

## [5.0.1] — 2026-12-15

### Changed

- **GEOS**: the deviation of the EFO occupations from the electron
  assignment, RSD_occ, is no longer divided by the number of electrons
  (`RSD` in place of `RMSD` in the output), and ΔRSD_occ, the gap to the
  runner-up assignment, is printed after it. The oxidation states do not
  change. See [GEOS](docs/source/methods/geos.md#checking-the-result).
- **Results file 1.1**: `rsd` and `delta_rsd` in the `geos` block, `rmsd`
  keeps its 1.0 value. See
  [Results file](docs/source/developer/json-output.md#geos).

### Fixed

- **GEOS**: an electron assigned where there is no EFO (a try on a
  closed shell, whose unpaired density is empty) counts in RSD_occ as
  occupation 0. It was left out, which lowered the RSD of that try.

## [5.0] — 2026-11-12

Version 5.0 brings two oxidation-state analyses for open-shell systems
(GEOS, and OSLO for unrestricted wavefunctions), wavefunctions from ORCA,
meta-GGA functionals in ENPART and a machine-readable results file. The
program builds with free compilers and libraries only, comes with a test
suite and a [documentation site](https://apost3d.readthedocs.io), and
stops with a clear message where version 4 crashed or gave wrong numbers.
Some version 4 inputs need small changes, listed first.

### Changes you must make to your inputs

- **One atomic definition** in `# METHOD`. Without one the run uses
  `TFVC` and warns (version 4 used Becke atoms with fixed radii, now the
  `BECKE` keyword), and more than one stops the run. See
  [# METHOD](docs/source/input/method.md#atomic-definition).
- **EOS and GEOS need fragments**: `DOFRAGS` and a `# FRAGMENTS` block.
  For one oxidation state per atom, make every atom a fragment. See
  [Fragments](docs/source/guide/fragments.md).
- **Grids are set in `# GRID`**: `RADIAL`/`ANGULAR` for every analysis,
  `RADIAL_2E`/`ANGULAR_2E` for ENPART. The grid on the command line
  (`apost3d job 70 434`), `MOD-GRIDTWOEL`, `FINEGRID` (now `ANGULAR 974`),
  `phb1`/`phb2`, `rr00` (now `R0_2E`) and `THRESH2` stop the run with a
  message. See [# GRID](docs/source/input/grid.md).
- **Keywords are whole words**, and three `# OSLO` keywords are written
  with an underscore: `FOLI_TOLERANCE`, `BRANCH_ITERATION` and
  `PRINT_NONORTHO` (the old spellings stop). See
  [# OSLO](docs/source/input/oslo.md).
- **ENPART takes one method**: more than one of `HF`, a functional
  keyword, `LIBRARY`, `CASSCF` and `CISD` stops. `LDA` is gone (it meant
  Slater exchange only): use `SVWN`, `SVWN5`, or `LIBRARY` with
  `EX_FUNCTIONAL 1`. Range-separated hybrids, VV10 functionals and
  Hilbert-space atoms (`MULLIKEN`, `LOWDIN`) stop before any energy is
  computed. See [# ENPART](docs/source/input/enpart.md).
- **ENPART results change with two new defaults.** In KS-DFT, atom pairs
  with a bond order below `THREBOD` (now 0.005, `THREBOD 50`, was 100)
  take their whole exchange-correlation term from the multipolar
  expansion. In the systems checked the results stay within 0.04 kcal/mol
  of computing every pair, but the interaction and self terms of
  fragments joined by many weak pairs can change by equal and opposite
  amounts (about 11 kcal/mol between the two rings of ferrocene). `THREBOD -1` computes every pair. The
  zero-error correction is applied only when the two-electron error
  exceeds 0.25 kcal/mol (`TWOELTOLER 0.25`, `TWOELTOLER 0.00` applies it
  always, as version 4 did). See [ENPART](docs/source/methods/enpart.md).
- **Analyses that version 4 read but did not compute stop**: `EDAIQA`,
  `TOPOLOGY`, `DAFH`, `SHANNON`, `WFN` and `READINT` in `# METHOD`, and
  `DMRG` in `# DM`.
- **Results of fixed bugs**: the entries marked "Results change" under
  Fixed give different numbers than version 4.

### New

- **Results file** `<jobname>.apost.json`: every run writes its results
  (wavefunction, molecule, fragments, populations, bond orders, local
  spin, EFFAO, EOS, GEOS, OSLO and ENPART) in a machine-readable file,
  for the APOST3Dview visualizer and for scripts. See
  [Results file (JSON)](docs/source/developer/json-output.md).
- **GEOS**: oxidation states of open-shell systems from the paired and
  unpaired densities. Paired orbitals with a negative occupation are
  reported apart. GEOS is not published yet: see the warning on the
  [GEOS](docs/source/methods/geos.md) page.
- **OSLO for unrestricted wavefunctions** (UHF, UKS), and branching:
  `BRANCH_ITERATION` (`BRANCH_ALPHA`, `BRANCH_BETA`) follows an
  alternative assignment, and a warning names close alternatives. See
  [OSLO](docs/source/methods/oslo.md).
- **EFO orbital files**: EOS and GEOS write their effective fragment
  orbitals to `<jobname>-EOS-EFOs.fchk` (`-GEOS-`) for any orbital
  viewer, and with `BECKE`, `BECKE-RHO` or `TFVC` also the orbitals
  before the multiplication by the fragment's weight
  (`-EFOs-unweighted.fchk`). See
  [Visualizing orbitals](docs/source/guide/visualization.md).
- **ORCA wavefunctions**: `utils/orca2fchk.py` converts ORCA 6
  calculations (RHF, UHF, ROHF, RKS, UKS, ROKS and single-root CASSCF,
  with pseudopotentials), checked against pySCF (and Gaussian 16 for
  ENPART) on transition-metal complexes. See
  [Preparing the wavefunction](docs/source/guide/wavefunctions.md#orca).
- **ENPART needs a calculation without density fitting**, in every
  program (ORCA: `NoRI`). `orca2fchk.py` and `apost3d.py` print a note
  when it was used. See
  [Density fitting and ENPART](docs/source/guide/wavefunctions.md#density-fitting-and-enpart).
- **ENPART with meta-GGA functionals** and their global hybrids,
  restricted and unrestricted, and functional keywords that reproduce the
  Gaussian 16 functionals of the same name (`SVWN`, `SVWN5`, `BLYP`,
  `BP86`, `PBE`, `B3LYP`, `B3PW91`, `B3P86`, `PBE0`, `BHANDHLYP`,
  `M062X`). See
  [# ENPART](docs/source/input/enpart.md#predefined-functionals).
- **ENPART atomic and classical interaction energies**: `ATOMIC
  ENERGIES` (self and additive energy of each atom) and `CLASSICAL
  INTERACTION ENERGIES`, also per fragment. See
  [ENPART](docs/source/methods/enpart.md#reading-the-output).
- **Cube options**: `SPACING` and `PADDING` in `# CUBE` set the grid and
  the box, `NEG_EFOS` writes the negative paired orbitals of GEOS, and by
  default every orbital gets a cube file. See
  [# CUBE](docs/source/input/cube.md).
- **`VERBOSE 1`** in `# METHOD` also prints the intermediate matrices
  (for now of ENPART). See [# METHOD](docs/source/input/method.md#options).
- **Exit code 1** when a run stops on an error, so job scripts can
  detect it. See [Running a calculation](docs/source/guide/running.md).
- **Test suite**: `make test` checks a build against reference results,
  and `make test-strict` also compares the whole output. See
  [Installation](docs/source/installation.md#3-check-the-build).
- **Documentation site** at
  [apost3d.readthedocs.io](https://apost3d.readthedocs.io).

### Changed

- **Build with free tools only**: gfortran and OpenBLAS replace the Intel
  compiler and MKL, and libxc 7.1.2 (was 4.2.3) is downloaded and built
  on the first compilation when no suitable one is installed.
  `make_compile.sh` checks every prerequisite first. The build is
  portable by default (`ARCH=native` optimizes for the build machine
  only) and uses 8 threads. See [Installation](docs/source/installation.md).
- **Faster**: diagonalization through LAPACK, and OpenMP in the
  numerical integration, ENPART, EFFAO/EOS, OSLO and the cube files.
- **Size limits**: 8000 basis functions and 500 atoms (were 3000 and
  350), and a larger file stops with a message. See
  [Preparing the wavefunction](docs/source/guide/wavefunctions.md#what-the-file-must-contain).
- **Output**: one aligned layout throughout, sections that start with
  the atomic definition, and value columns named after it (`TFVC`,
  `Lowdin`, ...). The orbital energies of `<jobname>-OSLOs.fchk` are the
  FOLI values. No number changes. See
  [Output files](docs/source/guide/output.md).
- **ENPART output**: every term printed once with its final value, the
  two-electron integration error in its own section, the exact exchange
  already scaled (`EXACT-EXCHANGE SHARE`), and the final matrix named
  `IQA ENERGY TERMS (TFVC)` (was `FUZZY ATOMS ... ENERGY COMPONENTS`). No
  number changes. See
  [ENPART](docs/source/methods/enpart.md#reading-the-output).
- **Input checks**: a misspelled job name, a missing file or block, a
  wrong fragment list, a value that can't be read, a grid that is not a
  Lebedev grid or a `.nao` file of another calculation stop the run with
  a message naming the problem, instead of a Fortran error, a silent
  default or wrong results. See
  [Troubleshooting](docs/source/troubleshooting.md).
- **`utils/apost3d.py`** (pySCF) rewritten: pySCF 2.7 and newer, g
  functions, CASCI, the RDMs of FCI and closed-shell CCSD and CISD, and the
  functional's name in the `.fchk`. Existing scripts work unchanged. See
  [Preparing the wavefunction](docs/source/guide/wavefunctions.md#pyscf).

### Fixed

- **OSLO**: an orbital found from several equivalent fragments is shared
  among them (ethane as two CH₃: 0/0, was −1/−1), incomplete fragments
  stop the run, Mulliken fragment populations no longer give NaN FOLI
  values, and few electrons per channel no longer write past the arrays.
  Results change.
- **OSLO runs that failed**: with Gaussian 09 or pySCF files (writing
  `<jobname>-OSLOs.fchk`), together with ENPART, and without beta
  electrons. A false close-alternative warning is gone.
- **EFFAO and EOS with `LOWDIN-DAVIDSON`** used plain Löwdin orbitals.
  Results change.
- **EOS and GEOS**: the frontier orbitals behind R(%) follow the
  electron assignment (the last digits change in pseudo-degenerate
  cases), the net occupation of a fragment sums its listed orbitals only,
  an `EFF_THRESH` that leaves too few orbitals stops, `EFFAO-U` alone no
  longer crashes, and the negative paired EFOs reach the `.fchk` file
  also with a linearly dependent basis.
- **Orbital `.fchk` and cube files**: values below 1e-99 lost their
  exponent letter (`1.27052287-118`) and are now written as 0. The EFO
  and OSLO files of ROHF/ROKS wavefunctions get Beta blocks and keep the
  density blocks of the input.
- **ENPART with pseudopotentials** no longer stops (`ECP Matrix not
  found`), and the reference electron-nuclear energy of pySCF files
  includes the ECP energy (it distorted the zero-error correction).
  Results change.
- **POLAR field energies** counted the charge-transfer term twice: the
  total is now **μ**·**F**. Results change.
- **Kohn-Sham `.fchk` files** whose functional name contains HF, MP or CI
  (M06HF, HFS, mPW1PW91, the KCIS functionals) were reported as
  Hartree-Fock, MP or CI, and the KCIS ones were analysed as correlated
  wavefunctions. Results change for them.
- **`DENS n`** counts the densities the same way in Gaussian, Q-Chem and
  pySCF files (with Q-Chem, `DENS 2` read the third density). Results
  change.
- **Bond orders of correlated wavefunctions**: the exchange-only bond
  orders of the 1-RDM include the spin-density term, and Mayer's
  improved bond orders are printed with the populations. A correlated
  non-singlet without `# DM` gets no bond orders. Results change for non-singlets.
- **Iterative Hirshfeld** converges to 10⁻⁶ (was 5×10⁻⁴, which left
  charges up to 7×10⁻⁴ off). Results change.
- **Cube files**: no orbital-index line (strict readers shifted the
  data), the printed norm is right (it was 5–10% low), and the file
  names keep the whole job name.
- **Element labels and `.int` files**: Sm (was printed as Sn), every
  element up to Z = 118, and the `NET CHARGE` of atoms with an ECP.
- **`get_energy_g16`** stops on an incomplete Gaussian output instead of
  appending wrong energies, and has no limit of 3000 basis functions.

### Removed

- **Davidson spin decomposition matrix** of `SPIN`: its spin-density
  term had the wrong sign.
- **POLAR, and ENPART in an electric field, for correlated
  wavefunctions**: untested code, they now stop.
- **Programs** `apost3d-eos` (`apost3d` does everything it did),
  `group_frag` (ENPART with `DOFRAGS` prints its fragment terms) and
  `eos_alt`.
- **`efo_occ.dat` and `efo_coeff.dat`**: the EFOs of every scheme are in
  `<jobname>-EOS-EFOs.fchk`.
- **`get_energy`** (Gaussian 09) is deprecated: still built, no longer
  documented.
