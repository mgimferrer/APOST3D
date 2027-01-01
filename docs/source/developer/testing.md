# Running the test suite

The regression suite runs a set of complete calculations (RKS/UKS DFT, HF,
CASSCF, FCI, with population analysis, EFFAO, EOS, GEOS, OSLO, local spin
and ENPART, from Gaussian, Q-Chem, pySCF and ORCA inputs) and compares their output with
stored references. It is the way to check a new build and the safety net
when changing the code.

```bash
ulimit -s unlimited       # once per terminal: the ENPART tests need more than 8 MB of stack
make test                 # build if needed, then run every test (8 threads, fewer on a smaller machine)
make test NTHREADS=4      # same, with 4 threads
make test-strict          # layout and wording differences fail too
```

`NTHREADS` has the same meaning as for `bash make_compile.sh`. Every run
saves the output of each test in `tests/report/outputs/` and a summary in
`tests/report/last_run.txt` and `last_run.html`.

## What is checked

Each test is checked in three ways:

- **Manifest checks**: selected quantities (energies, charges, oxidation
  states, ...) listed in `tests/manifest.json`, each with its tolerance.
- **Full output vs reference**: every number printed is compared with
  `tests/reference/<name>.apost`. Integers must match, and decimals may differ
  by at most 5 units of their last printed digit, which allows a rounding
  change on another machine or compiler but not a real change, and two
  values within 1e-8 of each other are always equal (digits beyond that,
  printed only with `FULLPRECISION` or `POLAR`, are numerical noise that
  changes between machines). One exception: in the OSLO orbital tables,
  the FOLI of an orbital with a fragment population below 0.001 is
  compared to 1e-5 relative, since it behaves like 1/population and its
  last digits change between compilers. Timings, the thread count and
  the date are ignored.
- **Results file**: `<name>.apost.json` must exist, be valid JSON and
  say how the run ended, and match `tests/reference/<name>.apost.json`
  (`tests/compare_json.py`: same structure, text and integers, reals
  within a relative 1e-9 or an absolute 1e-8 au, 6.3e-6 for values in
  kcal/mol and 1e-6 for values in percent, and the thread count, date and
  run id are ignored). Two
  values defined only to round-off have their own tolerance: `fit_percent`
  to 1e-4 % (the split of a degenerate pair of EFOs is arbitrary) and
  ENPART's `damping` to 1e-6 relative. See
  [Results file (JSON)](json-output.md).
- A test whose numbers depend on the compiler's code generation sets
  its own absolute tolerance, `"abs_tol"` in its manifest entry, used
  in place of 1e-8 in both comparisons. The QTAIM tests use 2e-4: each
  basin surface is found by bisection to 1e-3 bohr, so a build with other
  floating-point instructions (`ARCH=native` with fused multiply-add, Apple
  M1) moves charges by up to 2e-5 and bond orders and OSLO values by up
  to 7e-5. Two generic builds (gfortran 12 and 13) give identical numbers.
  `make test-strict` passes for them between generic builds only: on such a
  build a small L(A) may change its exponent, and the largest |L(A)| may
  be printed for another of two equivalent atoms.

The full-output comparison has two levels:

| Command | A changed number | Layout or wording differs |
|---|---|---|
| `make test` | fails | note only (blank and border lines are not compared) |
| `make test-strict` | fails | fails |

At both levels a "changed number" is one beyond the tolerance above (5
units of the last printed digit, or 1e-8): `make test-strict` adds the
text and layout, not a tighter tolerance.

`make test` is for everyday development: rewording the output doesn't
break it, a changed number does. `make test-strict` is for the same code
on another machine or compiler, or before a release.

```text
  [32/86]  H2O-SVWN                       dft enpart tfvc rks lda functional-keyword
           (0s)
           ✓  Normal Termination                     found in output
           ✓  Total KS-DFT energy (au)               got -76.05056   ref -76.05056   Δ 0.0e+00   [abs 2e-06]
           ...
           ✓  Full output vs reference               335 numbers agree (largest deviation 0 of 5 last-digit units)
           ✓  Results file vs reference              same values
           PASSED  (11/11 checks)
  ...
  86 PASSED   (127s total)
```

A failing full-output check lists the lines that differ:

```text
           ✗  Full output vs reference               1 number(s) changed on 1 line(s)
                  in 'IQA ENERGY TERMS (TFVC)':
                    ref   399: 1  O   -74.525615   -0.529236   -0.529236
                    new   399: 1  O   -74.525625   -0.529236   -0.529236   <- -74.525615 -> -74.525625 (off by 10 in the last digit)
```

## Running the runner directly

For a single test, a group of tests, or more detail:

```bash
python3 tests/run_tests.py --filter H2O          # tests whose name contains H2O
python3 tests/run_tests.py --tags enpart         # tests with this tag
python3 tests/run_tests.py --verbose
python3 tests/run_tests.py --help
```

`--nthreads N` sets the threads (default 1, `make test` passes
`NTHREADS`), `--ulps K` changes the allowed deviation to `K` units of the last digit,
`--strict` selects the strict level, `--no-full` skips the full-output
comparison, `--output-dir DIR` saves the outputs elsewhere.

Two outputs can be compared directly:

```bash
python3 tests/compare_outputs.py tests/reference/C2H6-B3LYP.apost tests/report/outputs/C2H6-B3LYP.apost
python3 tests/compare_outputs.py --ref-dir tests/reference --out-dir tests/report/outputs
```

## Checking a build on another machine

Clone or copy the whole repository (the test inputs are in `tests/`),
build as usual, and run `make test-strict NTHREADS=<n>`. A passing suite
means the new build prints the same text and layout as the developers'
machine, with every number within 5 units of its last printed digit.

## Updating the references

After an intended change of the output, rewrite the references with
`make update-ref` and commit them together with the code change. Do this
for wording and layout changes too: a number that changes on a reworded
line can only be reported as a wording difference. `make update-ref`
writes the `.apost` and `.apost.json` references (not the manifest
values) and skips a test whose manifest checks fail. If
manifest values must change as well, review the change and run
`python3 tests/run_tests.py --update-ref --update-manifest`, which writes
them at full printed precision.

A test with `"orbital_reference": true` in its manifest entry also keeps
the orbital `.fchk` files of the same run (`-EOS-EFOs`, `-GEOS-EFOs`,
their `-unweighted` versions, `-OSLOs`, `-OSLOs-preortho`) in
`tests/reference-orbitals/`, rewritten
with its references. They pair with its `.apost.json` reference through
the run id, as the APOST3Dview tests expect, so keep both from the same
run: restoring one of them with `git checkout` means restoring both.
These files are not compared with new runs.

To check that a code change leaves the results unchanged (a refactor,
an OpenMP region, a new output layout), `tests/verify_change.sh` builds
a base commit and the working tree and compares their outputs at one
thread ([Testing a change](cleanup-protocol.md#testing-a-change)).

## Active test cases

| System | Description | Tags |
|--------|-------------|------|
| `H2O-T-B3LYP` | Water, triplet UKS B3LYP: TFVC, ENPART, local spin, fragments O and H2, `VERBOSE 1`. `THREBOD 2000` treats the H–H pair with the multipolar expansion | `dft enpart spin tfvc uks openshell hybrid threbod multipolar fragments verbose` |
| `CH3F` | Fluoromethane, RKS: TFVC, fragment OSLO | `dft oslo tfvc rks fragments` |
| `CH3F-pySCF` | Fluoromethane, RKS B3LYP from pySCF (`utils/apost3d.py`): TFVC, fragment OSLO and its `.fchk` export, on the default grid and with the borders of 5.0 (`QUADRATURE LEGACY`, `BORDER LEGACY`) | `dft oslo tfvc rks fragments pyscf` |
| `HF-G-pySCF` | Hydrogen fluoride, RHF from pySCF with cc-pVQZ (g shells) on F: TFVC. The Mulliken charges equal pySCF's, which checks the order and normalization of every shell type | `hf tfvc rhf pyscf g-functions` |
| `H2O-MP2-DENS2` | Water, RMP2 from Gaussian 16 with `density=current`: `DENS 2` analyses the MP2 density (TFVC). The Mulliken charges equal Gaussian's own | `h2o tfvc rmp2 dens gaussian` |
| `H2O-MP2-DENS2-ENPART` | Same file: ENPART with `DENS 2` must stop (the orbitals belong to the SCF density) | `h2o rmp2 dens gaussian expected-stop` |
| `H2-T-OSLO` | H2 triplet, UKS B3LYP from pySCF: fragment OSLO with no beta electrons and more linear-dependency candidates than electrons | `dft oslo tfvc uks fragments openshell pyscf` |
| `C2H6-OSLO-2CH3` | Ethane, RKS B3LYP, two CH₃ fragments: the C–C bond, found from both, is shared half and half (oxidation states 0/0) | `dft oslo tfvc rks fragments shared` |
| `H2-S-OSLO` | H2 singlet, UKS B3LYP from pySCF: the orbital of each spin channel shared between the two atoms. `BRANCH_ALPHA`/`BRANCH_BETA` reported as not applicable | `dft oslo tfvc uks fragments pyscf shared branching` |
| `H2-T-OSLO-CLOSE` | H2 triplet at 0.60 Å, UKS B3LYP from pySCF: the first selection takes both alpha orbitals (Δ-FOLI 0.30), so the close-alternative check is skipped | `dft oslo tfvc uks fragments openshell pyscf` |
| `C3H7F-OSLO-CLOSE` | 1-Fluoropropane, RKS B3LYP/6-31G* from pySCF, fragments CH₃, CH₂, CH₂ and F: the CH₃–CH₂ bond is found from both sides (overlap 0.99962, Δ-FOLI 0.074) with an orbital still left, so the close-alternative warning suggests `BRANCH_ITERATION 13` | `dft oslo tfvc rks fragments pyscf branching` |
| `CH3F-OSLO-BRANCH` | Fluoromethane, RKS: `BRANCH_ITERATION 6` gives the C–F bond to CH₃ (+1/−1), with a higher sum of FOLI values | `dft oslo tfvc rks fragments branching` |
| `FeCO2-PBEPBE` | FeCO2 complex (charge +2), RKS PBE: TFVC, fragment EOS with per-EFO occupations | `dft eos effao tfvc rks fragments` |
| `FeO4-2` | Ferrate(VI), RKS, Q-Chem `.fchk`: TFVC, fragment OSLO | `dft oslo tfvc rks fragments qchem` |
| `C2H6-B3LYP` | Ethane, RKS B3LYP: full ENPART with `THREBOD` and a 40 × 146 two-electron grid, the largest ENPART case | `dft enpart tfvc rks threbod` |
| `H2O-Dimer-RHF` | Water dimer, RHF: ENPART (HF), `THREBOD 10` (6 pairs by the multipolar expansion), fragments | `hf enpart tfvc rhf threbod multipolar fragments` |
| `H2O-Dimer-RHF-NOREF` | Same water dimer without the reference energies in the `.fchk`: ENPART reports the raw integration error, no zero-error correction | `hf enpart tfvc rhf threbod multipolar fragments noref` |
| `H2O-RHF-FIELD` | Water, RHF from Gaussian 16 in a field of 0.005 au along z: ENPART field terms (restricted) and the POLAR dipole decomposition | `hf enpart tfvc rhf field polar` |
| `H2O-T-UB3LYP-FIELD` | Water triplet, UKS B3LYP in a field of 0.005 au along x: ENPART field terms (unrestricted) and POLAR | `dft enpart tfvc uks openshell hybrid field polar` |
| `HI-ECP-pySCF` | Hydrogen iodide, RHF/def2-SVP from pySCF with the def2 pseudopotential on I: ENPART (HF), ECP matrix from the `.fchk` added to the E-N terms | `hf enpart tfvc rhf pyscf ecp` |
| `HI-ECP-G16` | Same molecule from Gaussian 16, energies and ECP matrix appended by `get_energy_g16`: ENPART (HF), the ECP matrix printed with 6 significant digits leaves −0.08 kcal/mol in the E-N reference | `hf enpart tfvc rhf gaussian ecp` |
| `H2O-Dimer-RHF-OSLO` | Same water dimer: ENPART and fragment OSLO in one input (OSLO after the energy decomposition), `VERBOSE 1` | `hf enpart oslo tfvc rhf fragments verbose` |
| `FeCN5NO3--UBLYP` | [Fe(CN)₅NO]³⁻ doublet, UKS BLYP: LOWDIN, EFFAO, EOS, 7 fragments | `dft lowdin effao eos uks fragments openshell` |
| `NaBH3--UHF` | NaBH3 anion, UHF: MULLIKEN, EOS with gross occupations | `hf uhf mulliken eos fragments` |
| `NaBH3--UHF-DAVIDSON` | Same wavefunction: LOWDIN-DAVIDSON, EFOs in the Davidson-Löwdin basis, EOS | `hf uhf lowdin eos effao fragments openshell` |
| `FeCN5NO3--UBLYP-t2` | Same complex, UKS BLYP: unrestricted OSLO with Löwdin atoms, 7 fragments | `dft oslo lowdin uks fragments openshell` |
| `LiH-35-CAS22` | LiH, CASSCF(2,2) from pySCF (`pySCF` in `# DM`): ENPART (CASSCF), every pair computed, and correlated local spin | `hf enpart casscf dm pyscf spin tfvc` |
| `H2O-CAS44` | Water, CASSCF(4,4)/STO-3G from pySCF (O–H σ active space): post-HF ENPART with all pairs, fragments O and H2, `CORRELATION`, `VERBOSE 1`, zero-error correction applied | `casscf enpart tfvc pyscf dm fragments correlation verbose spin` |
| `H2O-CISD` | Water, CISD/STO-3G from pySCF (written as a CAS with every orbital active): post-HF ENPART, fragments, `CORRELATION` without the correction (`TWOELTOLER 100`) | `cisd enpart tfvc pyscf dm fragments correlation spin` |
| `NaBH3--B3LYP-GEOS` | NaBH3 anion, broken-symmetry UKS B3LYP: GEOS, 2 fragments, two negative paired EFOs | `dft geos effao tfvc uks fragments openshell` |
| `LiH-32-FCI` | LiH at 3.2 Å, pySCF FCI/cc-pVTZ: GEOS with a negative paired EFO, `Fit (%)`, `CUBE` with `NEG_EFOS` | `fci geos effao tfvc pyscf fragments cube negative-efo` |
| `CH3F-EFFAO-U` | Fluoromethane, RKS: EFFAO-U with 2 fragments, paired/unpaired EFOs without oxidation states (empty unpaired channel). `RADIAL` and `ANGULAR` alone change parts of the default grid | `dft effao tfvc rks fragments` |
| `H2O-T-BLYP` | Water, triplet UKS BLYP given as libxc ids (`LIBRARY`): ENPART, every pair computed | `dft enpart tfvc uks openshell libxc-ids` |
| `H2O-TPSS` | Water, RKS TPSS given as libxc ids: ENPART with a pure meta-GGA, every pair computed | `dft enpart tfvc rks meta-gga libxc-ids` |
| `H2O-T-M062X` | Water, triplet UKS M06-2X given as libxc ids: ENPART with a hybrid meta-GGA (exact-exchange fraction 0.54), every pair computed | `dft enpart tfvc uks openshell meta-gga hybrid libxc-ids` |
| `H2O-WB97X` | Water, ωB97X (libxc id 464): range-separated hybrids are not supported, ENPART must stop with a message | `dft enpart tfvc rks expected-stop` |
| `H2O-SVWN` | Water, Gaussian 16 SVWN: predefined functional keyword, LDA family | `dft enpart tfvc rks lda functional-keyword` |
| `H2O-SVWN-BORDER-LEGACY` | The same with BORDER LEGACY in # GRID: the borders of 5.0 and its ENPART energies | `dft enpart tfvc rks lda functional-keyword grid` |
| `H2O-BHANDHLYP-pySCF` | Water, pySCF RKS BHandHLYP: the `BHANDHLYP` keyword, whose long libxc name is printed in full | `dft enpart tfvc rks hybrid functional-keyword pyscf` |
| `H2O-M062X` | Water, Gaussian 16 M06-2X: the `M062X` keyword, a hybrid meta-GGA at the default `THREBOD` | `dft enpart tfvc rks meta-gga hybrid functional-keyword` |
| `H2O-Dimer-BLYP` / `H2O-Dimer-B3LYP` | Water dimer, BLYP / B3LYP at the default `THREBOD`: 7 weak pairs by the multipolar expansion. B3LYP also with two water fragments | `dft enpart tfvc rks threbod multipolar` (B3LYP: also `hybrid fragments`) |
| `H2-TWO-AIM` | H2 with two atomic definitions in `# METHOD`: the run must stop while reading the input | `input expected-stop` |
| `CH3F-EOS-LOWDIN` | Fluoromethane, RKS, Lowdin atoms: closed-shell Hilbert-space EOS, beta assigned as alpha | `dft eos effao lowdin rks fragments` |
| `H2-T-EOS` | H2 triplet, UKS from pySCF: EOS with no beta electrons | `dft eos effao tfvc uks fragments` |
| `H2-S-EOS` | H2 singlet, UKS from pySCF: EOS with one electron per channel shared between the two atoms (fractional assignment), R 50 and 100 after the split | `dft eos effao tfvc uks fragments` |
| `N2-EOS` | N₂, RHF from pySCF: three electrons per spin shared by three EFOs of each atom. R 50, and the value after the split uses the next EFO after all of them | `hf rhf eos effao tfvc pyscf fragments` |
| `CH3F-GEOS` | Fluoromethane, RKS: GEOS on a closed shell, same oxidation states as EOS | `dft geos effao tfvc rks fragments` |
| `LiH-32-FCI-LINDEP` | LiH at 3.2 Å, pySCF FCI/aug-cc-pVDZ with one near-linear dependency removed: GEOS with a negative paired EFO in a basis with fewer independent functions than basis functions | `fci geos effao tfvc pyscf fragments negative-efo lindep` |
| `H2O-DOINT` | Water, RKS (the H2O-SVWN wavefunction), TFVC: DOINT writes one `.int` file per atom (lower triangle) and the `.files` list, whose matrices add up to the identity. `CUBE` without an EFO analysis (warning, no cube file) | `dft rks tfvc doint cube` |
| `NaBH3--UHF-DOINT` | NaBH₃⁻, UHF, Mulliken atoms: DOINT for an unrestricted wavefunction (alpha and beta blocks, whole matrices) | `hf uhf mulliken doint` |
| `LiH-35-CAS22-DOINT` | LiH at 3.5 Å, CASSCF(2,2) with `# DM PYSCF`, TFVC: DOINT in the natural-orbital basis | `casscf pyscf tfvc doint` |
| `H2O-IAO-DOINT` | Water, RHF, IAO atoms: DOINT for a closed shell, files named `iao_` | `hf rhf iao doint qchem` |
| `CH3F-NAO-DOINT` | Fluoromethane (the CH3F-NAO files), NAO atoms: DOINT, files named `nao_` | `dft rks nao doint` |
| `CH3F-EOS-CUBE` | Fluoromethane, RKS, TFVC: EOS with fragments F and CH₃, a cube file for every EFO with net occupation below 1 | `dft rks tfvc eos effao fragments cube` |
| `H2-CUBE-PADDING` | H2 singlet, UKS from pySCF, TFVC: EFFAO with cube files in a large box (`PADDING 30`, `SPACING 2.0`). The values below 10⁻⁹⁹ in its corners are written as 0, and the coarse grid gives the norm-above-1.1 warning | `dft effao tfvc uks cube` |
| `CH3F-BECKE-RHO-EOS` | Fluoromethane, RKS, Becke atoms with radii from the density (`BECKE-RHO`): populations and EOS with fragments F and CH₃, on the default grid of 5.0 (`QUADRATURE LEGACY`) | `dft rks becke-rho eos effao fragments` |
| `H2O-BECKE-EFFAO` | Water, RKS, Becke atoms with fixed radii (`BECKE`): populations and EFFAO per atom | `dft rks becke effao` |
| `NaBH3--UHF-UEFFAO` | NaBH₃⁻, UHF, TFVC: UEFFAO per atom, without EOS | `hf uhf tfvc effao` |
| `CH3F-OSLO-MULLIKEN` | Fluoromethane, RKS: OSLO with Mulliken atoms. Orbitals with a negative Mulliken population are no candidates | `dft rks oslo mulliken fragments` |
| `CH4-OSLO-EQUAL` | Methane, RKS PBE0/def2-SVP from pySCF in a random orientation, every atom a fragment: OSLO with Löwdin atoms and `ROTATE_EQUAL_SPREADS`. The three equivalent C orbitals have equal spreads and are [rotated to the most localized choice](../methods/oslo.md#orbitals-with-equal-spreads), so they are selected together | `dft rks oslo lowdin fragments pyscf` |
| `H2O-IAO-OSLO` | Water, RHF/def2-TZVP from Q-Chem 6.3: OSLO with IAO atoms in `# METHOD`, the same values as the OSLO of Q-Chem | `hf rhf oslo iao fragments qchem` |
| `CH2-T-IAO-OSLO` | CH₂ triplet, UHF/def2-TZVP from Q-Chem 6.3: OSLO with one set of IAOs per spin, the same FOLI values as Q-Chem. Three beta OSLOs span two orbitals, shared by their weights | `hf uhf openshell oslo iao fragments shared qchem` |
| `HBr-PP-IAO-OSLO` | HBr, RHF/cc-pVTZ-PP from pySCF: OSLO with IAO atoms (MINAO-PP) | `hf rhf ecp oslo iao fragments pyscf` |
| `PtCl2NH32-IAO-REVISED-OSLO` | cis-PtCl₂(NH₃)₂, RKS from ORCA, ECP on Pt: OSLO with `IAO-REVISED` atoms | `dft rks oslo iao fragments orca transition-metal ecp` |
| `H2O-LOWDINW-OSLO` | Water, RHF: OSLO with `LOWDIN-W` atoms must stop | `input oslo lowdin expected-stop` |
| `CH3F-HIRSH` | Fluoromethane, G16 RKS B3LYP/6-31G(d) with Cartesian d: Hirshfeld atoms from `densoutput` (`gen_hirsh`, same level), populations and EOS with fragments F and CH₃ | `dft rks hirsh eos effao fragments` |
| `CH3F-HIRSH-IT` | The same, iterative Hirshfeld atoms: the iteration table, populations and EOS, on the default grid of 5.0 (`QUADRATURE LEGACY`) | `dft rks hirsh-it eos effao fragments` |
| `CH3F-NAO` | The same wavefunction, NAO atoms from the NBO `AONAO=W` file: the charges are NBO's natural charges. EOS with fragments F and CH₃ | `dft rks nao eos effao fragments` |
| `H2O-NAO-pVDZ` | Water, G16 RKS B3LYP/cc-pVDZ (spherical d), NAO atoms: the charges are NBO's natural charges | `dft rks nao` |
| `CH3F-OSLO-NAO` | The CH3F-HIRSH wavefunction: OSLO with NAO atoms | `dft rks oslo nao fragments` |
| `CH2-T-CAS66` | CH₂ triplet, ROHF-based CASSCF(6,6)/6-31G from pySCF, `DM 2`: exchange-only bond orders of the 1-RDM (with its spin density), Mayer's improved bond orders, exchange-correlation bond orders (DI) and correlated local spin | `casscf dm pyscf spin tfvc openshell` |
| `CH2-T-CAS66-DM1` | The same with `DM 1`: both bond-order matrices in the population analysis, no local spin | `casscf dm pyscf tfvc openshell` |
| `CH2-T-CAS66-NODM` | The same without `# DM`: no bond orders or valences for a non-singlet, with a note | `casscf pyscf tfvc openshell` |
| `CH2-T-CAS66-DM1-EOS` | EOS with `DM 1`: 5 alpha and 3 beta electrons, the two H share one of each spin | `casscf dm pyscf tfvc eos effao openshell fragments` |
| `CH2-T-CAS66-NODM-EOS` | EOS without `# DM`: must stop and ask for the 1-RDM | `casscf pyscf tfvc eos openshell fragments expected-stop` |
| `HF-G-ORCA` | Hydrogen fluoride, RHF from ORCA 6 (`utils/orca2fchk.py`) with cc-pVQZ (g shells) on F, the geometry of `HF-G-pySCF`: TFVC. The Mulliken charges equal ORCA's, which checks the order and signs of every shell type | `hf tfvc rhf orca g-functions` |
| `HI-ECP-ORCA` | Hydrogen iodide, RHF/def2-SVP from ORCA with the def2 pseudopotential on I: ENPART (HF), with the ECP matrix written by `orca2fchk.py` | `hf enpart tfvc rhf orca ecp` |
| `H2O-B3LYP-CPCM-ORCA` | Water, RKS B3LYP-D3BJ with CPCM from ORCA (`NoRI`): ENPART with ORCA's B3LYP (libxc 475). The reference energies leave out the solvent and dispersion terms | `dft enpart tfvc rks orca hybrid libxc-ids solvent` |
| `OH-UKS-ORCA` | Hydroxyl radical, UKS B3LYP from ORCA: local spin and ENPART. Mulliken charges and spin populations equal ORCA's | `dft enpart spin tfvc uks openshell orca libxc-ids` |
| `CH2-T-ROHF-ORCA` | CH₂ triplet, ROHF/def2-TZVP from ORCA: ENPART (HF). Mulliken charges and spin populations equal ORCA's | `hf enpart tfvc rohf openshell orca` |
| `CH2-T-ROHF-GEOS-ORCA` | The same ROHF triplet: GEOS with C, H, H as fragments, C(−2). The EFO `.fchk` files get Beta blocks for the unpaired EFOs and keep both densities of the input | `hf geos effao tfvc rohf openshell fragments orca` |
| `CH2-T-ROHF-OSLO-ORCA` | The same ROHF triplet: OSLO with C, H, H as fragments, C(−2). Both OSLO `.fchk` files (`PRINT_NONORTHO`) get Beta blocks for the beta OSLOs | `hf oslo tfvc rohf openshell fragments orca` |
| `FeCl4-EOS-ORCA` | [FeCl₄]⁻ sextet, UKS B3LYP/def2-SVP from ORCA (3d metal, no pseudopotential): EOS with atomic fragments, Fe(+3), Cl(−1) | `dft eos effao tfvc uks openshell fragments orca transition-metal` |
| `FeCl4-GEOS-ORCA` | The same wavefunction: GEOS, five unpaired electrons on Fe | `dft geos effao tfvc uks openshell fragments orca transition-metal` |
| `PdCl4-EOS-ORCA` | [PdCl₄]²⁻, RKS B3LYP/def2-SVP from ORCA (4d metal with the def2 pseudopotential): EOS with atomic fragments, Pd(+2), Cl(−1) | `dft eos effao tfvc rks fragments orca transition-metal ecp` |
| `PdCl4-GEOS-ORCA` | The same wavefunction: closed-shell GEOS | `dft geos effao tfvc rks fragments orca transition-metal ecp` |
| `H2O-CAS44-ORCA` | The `H2O-CAS44` state from ORCA's CASSCF (`ORCA` in `# DM`, RDMs built by `orca2fchk.py`): the same post-HF ENPART | `casscf enpart tfvc orca dm fragments correlation verbose spin` |
| `CH2-T-CAS66-ORCA` | The `CH2-T-CAS66` triplet from ORCA's CASSCF, `DM 2`: bond orders and correlated local spin | `casscf dm orca spin tfvc openshell` |
| `H2O-RM06HF-METHOD` | The `H2O-M062X` Gaussian 16 file with `RM06HF` in the method field (Mulliken only): a functional name containing HF reads as KS-DFT, not Hartree-Fock | `dft rks fchk-header` |
| `H2O-TPSSH-ORCA` | Water, RKS TPSSh/def2-TZVP from ORCA (`utils/orca2fchk.py`): ENPART with ORCA's TPSSh as libxc 457, a hybrid meta-GGA, on a 40 × 146 two-electron grid. The pure exchange-correlation energy equals ORCA's | `dft enpart tfvc rks orca meta-gga hybrid libxc-ids` |
| `MnCl4-ROKS-ORCA` | [MnCl₄]²⁻ sextet, ROKS B3LYP/def2-TZVP from ORCA: EOS with Mn and each Cl as fragments, Mn(+2), Cl(−1), R 100 %. Mulliken charges and spins equal ORCA's | `dft eos effao tfvc roks openshell fragments orca transition-metal` |
| `Cu2OH2NH34-BS-ORCA` | [Cu₂(μ-OH)₂(NH₃)₄]²⁺, broken-symmetry UKS B3LYP/def2-SVP from ORCA: EOS with each Cu, OH and NH₃ as fragments, Cu(II)/Cu(II), R 97.11 %. Mulliken charges and the opposite Cu spins equal ORCA's | `dft eos effao tfvc uks openshell broken-symmetry fragments orca transition-metal` |
| `PtCl2NH32-ECP-ORCA` | cis-PtCl₂(NH₃)₂, RKS PBE0/def2-TZVP from ORCA, def2 pseudopotential on Pt only and def2-TZVPD on one Cl (per-atom basis): OSLO with Pt, each Cl and each NH₃ as fragments, Pt(+2), Cl(−1). Mulliken charges equal ORCA's | `dft oslo tfvc rks fragments orca transition-metal ecp` |
| `H2O-ANGULAR-5810` | Water, RKS SVWN/cc-pVDZ (the H2O-DOINT file) — TFVC populations on the largest Lebedev-Laikov angular grid, 40 × 5810, on the M4 quadrature of the default grid | `dft tfvc rks grid` |
| `H2O-ANGULAR-1000` | Water (the H2O-DOINT file) with ANGULAR 1000 in # GRID, not a Lebedev-Laikov grid: the run must stop while reading the input and list the 32 allowed values | `input expected-stop grid` |
| `H2O-QTAIM-RADIAL-ODD` | Water (the H2O-DOINT file), QTAIM with RADIAL 81 in # GRID: with QTAIM, RADIAL is the number of points per ray, half inside the beta-sphere and half in the rest of the basin, so it must be even and at least 12. The run must stop while reading the input | `input expected-stop grid` |
| `H2O-LEGACY` | Water (the H2O-DOINT file), TFVC populations with QUADRATURE LEGACY and BORDER LEGACY in # GRID: the default grid of 5.0, 40 × 146 points, and its borders, with its numbers | `tfvc populations grid` |
| `LiF-80-TFVC` | LiF at 8.0 Å, RKS PBE0 / def2-TZVP (Gaussian 16), TFVC: a border where the density is 7e-9, found between the points of the scan | `tfvc populations dft rks` |
| `H2O-TFVC-PRESET` | Water (the H2O-DOINT file), TFVC populations with PRESET LARGE in # GRID: 100 × 974 points, M4 radial quadrature, pruned shells | `tfvc populations grid` |
| `H2O-PRESET-CHANGED` | Water (the H2O-DOINT file), TFVC with PRESET LARGE, and its angular points and pruning changed by ANGULAR and PRUNING: 100 × 590 points in every shell | `tfvc populations grid` |
| `CH3F-HIRSH-PRESET` | Fluoromethane (the CH3F-HIRSH wavefunction and densoutput), Hirshfeld populations with PRESET DEFAULT in # GRID: 75 × 590 points, M4, pruned shells, as with TFVC | `hirsh populations grid` |
| `H2O-QTAIM-PRESET` | Water (the H2O-DOINT file), QTAIM with PRESET LARGE: the sizes of the QTAIM presets, 2030 rays of 80 points, not those of the other atoms | `qtaim populations grid` |
| `H2O-PRESET-ENPART` | Water (the H2O-DOINT file), ENPART with PRESET in # GRID: ENPART has a grid of its own, the run must stop while reading the input | `input expected-stop grid` |
| `H2O-PRESET-MULLIKEN` | Water (the H2O-DOINT file), Mulliken atoms with PRESET in # GRID: they need no grid, the run must stop while reading the input | `input expected-stop grid` |
| `H2O-QTAIM-PRESET-BAD` | Water (the H2O-DOINT file), QTAIM with PRESET HUGE in # GRID, not a preset: the run must stop while reading the input and list DEFAULT, LARGE and VERYLARGE | `input expected-stop grid` |
| `B2H6-QTAIM` | Diborane, PBE0-D3BJ/def2-TZVP from Gaussian 16, QTAIM at 170 rays: two B-H-B bridges close one ring critical point (B1 H3 B2 H4), written to the results file with the bond critical points. The basins of B and of the bridging H are integrated on combined grids: 3 are enough for B, H needs 5 before the sum of the squared weights is at most 0.5 | `dft rks qtaim gaussian grid` |
| `H2O-CEP31G-QTAIM` | Water, PBE0/CEP-31G from Gaussian 16, 2-electron ECP on O, QTAIM: the density of the orbitals has a hole at O, and the density maximum there comes from the core density alone. The search for the maxima must find one at every nucleus | `dft rks qtaim ecp gaussian` |
| `TbF3-LCECP-QTAIM` | TbF3, PBE0 with the lcecp-1-SVP ECP of Tb and def2-SVP on F (Gaussian 16), QTAIM: this ECP replaces 54 electrons with the 4f shell in the core, while others of the same size (CRENBL) have 5s and 5p there. The program must take the core density with 4f8. With the other one the charge of Tb is about 0.07 e lower | `dft rks qtaim ecp gaussian` |
| `TbF3-LCECP-TFVCALL` | TbF3 (the TbF3-LCECP-QTAIM file), TFVCALL: the core density of the 54-electron ECP with the 4f shell in the core | `dft rks tfvcall ecp gaussian` |
| `GdF2-CRENBL-TFVCALL` | GdF2+ (octet), UKS PBE0 with CRENBL on Gd and def2-SVP on F (Gaussian 16), TFVCALL: the other ECP of 54 electrons, with 5s and 5p in the core and the seven 4f electrons in the valence | `dft uks openshell tfvcall ecp gaussian` |
| `H2O-TFVC-M4` | Water (the H2O-DOINT file), TFVC populations with the M4 radial quadrature (QUADRATURE M4 in # GRID), 75 × 146 points, radial scale from the basis functions of each atom, pruned shells (the default) | `tfvc populations grid` |
| `H2O-TFVC-LEGENDRE` | Water (the H2O-DOINT file), TFVC populations with the Gauss-Legendre radial quadrature (QUADRATURE LEGENDRE in # GRID), 75 × 146 points, radial scale from the basis functions of each atom, pruned shells (the default) | `tfvc populations grid` |
| `H2O-TFVC-DE` | Water (the H2O-DOINT file), TFVC populations with the double exponential radial quadrature (QUADRATURE DE in # GRID), 75 × 146 points, radial scale from the basis functions of each atom, pruned shells (the default) | `tfvc populations grid` |
| `H2O-TFVC-QUADRATURE-BAD` | Water (the H2O-DOINT file), QUADRATURE GAUSS in # GRID, not a quadrature: the run must stop while reading the input and list the names | `input expected-stop grid` |
| `H2O-QUADRATURE-ENPART` | Water (the H2O-DOINT file), QUADRATURE M4 together with ENPART, which uses its own radial points: the run must stop while reading the input | `input expected-stop grid` |
| `H2O-PRUNING-OFF` | Water (the H2O-DOINT file), the H2O-TFVC-M4 grid with PRUNING OFF in # GRID: 146 angular points in every shell | `tfvc populations grid` |
| `H2O-PRUNING-BAD` | Water (the H2O-DOINT file), PRUNING YES in # GRID, neither ON nor OFF: the run must stop while reading the input | `input expected-stop grid` |
| `H2O-PRUNING-LEGACY` | Water (the H2O-DOINT file), QUADRATURE LEGACY and PRUNING ON in # GRID: the LEGACY radial points are never pruned and the run must stop while reading the input | `input expected-stop grid` |
| `H2O-BORDER-BAD` | Water (the H2O-DOINT file), BORDER EXACT in # GRID: LEGACY is the only value and the run must stop while reading the input | `input expected-stop grid` |
| `H2O-BORDER-HIRSH` | Water (the H2O-DOINT file), BORDER LEGACY with Hirshfeld atoms, which have no borders: the run must stop while reading the input | `input expected-stop grid` |
| `LiH-PRUNING-DIFFUSE` | LiH at 3.2 A (the LiH-32-FCI-LINDEP file, aug-cc-pVDZ), TFVC populations on the pruned 75 × 590 M4 grid. The basis functions of Li are so diffuse that the nearest atom, not the basis set, sets the pruned shells near the nuclei | `tfvc populations grid` |
| `CH3F-HIRSH-IT-M4` | Fluoromethane (the CH3F-HIRSH wavefunction and densoutput), iterative Hirshfeld atoms and overlap populations on a pruned M4 grid of 75 × 302 points: shells with different numbers of angular points | `dft rks hirsh-it populations grid` |
| `H2O-ENPART-TWO-METHODS` | Water, pySCF RKS BHandHLYP, with HF and BHANDHLYP both in # ENPART: only one way of decomposing may be given, so the run must stop before any energy is computed (HF used to win silently) | `input enpart expected-stop` |
| `H2O-CAS44-DM3` | The H2O-CAS44 CASSCF(4,4) water with DM 3: DM takes 1 or 2 only, so the run must stop before reading the .fchk (it used to run as DM 1) | `input dm expected-stop` |
| `H2O-OSLO-FOLI0` | Water, pySCF RKS BHandHLYP, OSLO with FOLI_TOLERANCE 0: n must be 1 to 10 (a tolerance of 10^-n), so the run must stop before OSLO (0 selected every orbital within 1.0, a negative n ended in a Fortran format error) | `input oslo expected-stop` |
| `H2O-FRAGMENTS-SHORT` | Water (the H2O-CAS44 file) with a # FRAGMENTS block whose last atom list is one atom short: the run must stop with a message naming the fragment (it used to end in a Fortran read error) | `input fragments expected-stop` |
| `H2O-INPUT-COMMENTS` | Water, pySCF RHF/STO-3G, comments with ! in every block, also in front of keywords and block headers: EOS with the fragments O, H and H on the default grid, as without the comments | `input eos fragments tfvc rhf` |
| `H2O-UNKNOWN-WORDS` | Water, pySCF RHF/STO-3G, words and a block that the program does not know: they are ignored, and the populations are on the default grid | `input tfvc rhf` |
| `H2O-OSLO-ATOMS` | Water, pySCF RHF/STO-3G, an atomic definition in # OSLO: the run must stop, the atoms are those of # METHOD | `input oslo expected-stop` |
| `H2O-FRAGMENTS-LONG` | Water, pySCF RHF/STO-3G, a # FRAGMENTS block with two atoms for a fragment of one: the run must stop, or the second atom goes to another fragment | `input fragments expected-stop` |
| `H2O-ATOMS-RANGE` | Water, pySCF RHF/STO-3G, # ATOMS with an atom 4 in a molecule of three: the run must stop | `input effao expected-stop` |
| `H2O-ATOMS-SHORT` | Water, pySCF RHF/STO-3G, # ATOMS with two numbers in place of three: the run must stop | `input effao expected-stop` |
| `H2O-ATOMS-LONG` | Water, pySCF RHF/STO-3G, # ATOMS with two numbers in place of one: the run must stop | `input effao expected-stop` |
| `LiH-FCI-DMN` | LiH, FCI/STO-3G from pySCF, with its RDMs as binary files of the DMn program, which end with a record of zeros: populations and local spin as with the text files | `fci dm spin tfvc` |
| `LiH-DM-NOWORD` | LiH, FCI/STO-3G from pySCF, the text file of the 1-RDM without the word pySCF (pyscf is not a keyword): the run must stop, or it crashes or uses a density without electrons | `input dm fci expected-stop` |
| `LiH-DM-BINARY` | LiH, FCI/STO-3G from pySCF, a binary file of the DMn program given as a file of pySCF: the run must stop | `input dm fci expected-stop` |
| `LiH-DM1-INDEX` | LiH, FCI/STO-3G from pySCF, with the 1-RDM of a larger basis set: the run must stop | `input dm fci expected-stop` |
| `LiH-DM1-ELECTRONS` | LiH, FCI/STO-3G from pySCF, with the 1-RDM of the cation: the run must stop | `input dm fci expected-stop` |
| `LiH-DM2-ELECTRONS` | LiH, FCI/STO-3G from pySCF, with the 2-RDM of the cation: the run must stop | `input dm fci expected-stop` |
| `LiH-DM-GEOMETRY` | LiH, FCI/STO-3G from pySCF, at 3.0 angstrom, with the RDMs of 1.6 angstrom: the numbers of orbitals and electrons are right, and the run must warn that the density is another one | `fci dm spin tfvc` |
| `H2O-CISD-DMN` | Water with stretched bonds, CISD/6-31G from pySCF as a CI .fchk file, which has the SCF density, with its 1-RDM as a binary file of the DMn program: TFVC atoms and GEOS from the density of the 1-RDM, as with the same wavefunction given as a CASSCF | `cisd dm geos tfvc fragments` |
| `CH2-T-UCISD-DMN` | CH2 triplet, UCISD/6-31G from pySCF, with its 1-RDM as a binary file of the DMn program: alpha and beta have other orbitals, and the run must stop | `input dm cisd openshell expected-stop` |
| `OH-UHF-ORDER` | OH, UHF/6-31G*, an empty beta orbital before the occupied ones in the .fchk file: the run must stop, because the first orbitals do not give the density of the file | `hf uhf openshell expected-stop` |
| `OH-ROHF-ORDER` | OH, ROHF/6-31G*, an empty orbital before the singly occupied one in the .fchk file: the run must stop, because the first orbitals do not give the density of the file | `hf rohf openshell expected-stop` |
| `OH-ROHF-NOFLAG` | OH, ROHF/6-31G*, EOS with a .fchk file without the IROHF entry: one set of orbitals and an unpaired electron is ROHF, and the results must be those of the file with the entry (R was 67.075) | `hf rohf openshell eos lowdin fragments` |
| `HF-POINT-LOWDIN` | HF, RHF/6-31G*, with a point without basis functions after the two atoms in the .fchk file, each one a fragment: EOS of Lowdin atoms as without the point (F was +9 and the point -10) | `hf eos lowdin fragments` |
| `H2O-FCHK-NO-ORBITALS` | Water, pySCF RHF/STO-3G, a .fchk file without its orbitals: the run must stop and name the entry (it used to end in a Fortran read error) | `input expected-stop` |
| `H2O-FCHK-CUT` | Water, pySCF RHF/STO-3G, a .fchk file cut in the density: the run must stop and name the entry (it used to end in a Fortran read error) | `input expected-stop` |
| `H2O-FCHK-EMPTY` | An empty .fchk file: the run must stop and say it | `input expected-stop` |
| `H2O-ENPART-NOENERGY` | Water, pySCF RHF/STO-3G, ENPART with a .fchk file without its SCF energy: no integration error of the total energy is given (the whole energy used to be printed as the error) | `hf enpart tfvc` |
| `H2O-MP2-QCHEM` | Water, RMP2/cc-pVDZ from Q-Chem, whose Total SCF Density is the MP2 density: a warning, and the charges of the MP2 density (-1.161163 for O from Gaussian 16 with DENS 2, -1.205450 for its SCF density) | `mp2 tfvc qchem` |
| `H2O-MP2-QCHEM-OSLO` | Water, RMP2/cc-pVDZ from Q-Chem (the H2O-MP2-QCHEM file), OSLO: the density is not the one of the orbitals, and the run must stop as with DENS 2 | `mp2 oslo qchem expected-stop` |
| `OH-ROHF-DENSITY` | OH, ROHF/6-31G*, a .fchk file with a wrong total density (twice the alpha one, 10 electrons), as some versions of Gaussian can write: a warning, and the results of the right file, because the density comes from the orbitals | `hf rohf openshell eos lowdin fragments` |
| `HF-POINT-MIDDLE` | HF, RHF/6-31G*, with a point without basis functions between the two atoms in the .fchk file, each one a fragment: EOS of Lowdin atoms as without the point (R was 100) | `hf eos lowdin fragments` |
| `HF-SHELLS-MIXED` | HF, RHF/6-31G*, a .fchk file with a shell of H between those of F: the run must stop, because the functions of an atom must be together | `hf input expected-stop` |
| `MnO-ROHF-pySCF` | MnO (sextet), ROHF/def2-SVP from pySCF, which has an empty orbital below a singly occupied one: apost3d.py writes the occupied ones first. Mulliken charges of pySCF (-0.021723 for Mn) and EOS | `hf rohf pyscf openshell eos tfvc fragments` |
| `CH2-T-CAS22-pySCF` | CH2 triplet, CASSCF(2,2)/6-31G from a singlet molecule of pySCF: the file has the electrons of the CASSCF (5 alpha, 3 beta). EOS with its 1-RDM as from a triplet molecule | `casscf pyscf openshell eos tfvc fragments` |
| `H2O-MP2-DENS2-DOINT` | Water, RMP2/cc-pVDZ from Gaussian 16 (the H2O-MP2-DENS2 file), DOINT with DENS 2: the .int files hold the SCF orbitals, not the MP2 density, and the run must stop | `dm input expected-stop` |
| `H2O-MP2-QCHEM-DOINT` | Water, RMP2/cc-pVDZ from Q-Chem (the H2O-MP2-QCHEM file), DOINT: the .int files would hold the overlaps of the SCF orbitals with the charges of the MP2 density, and the run must stop | `mp2 doint qchem expected-stop` |
| `H2-T-DFTDM1-LOWDIN` | H2 triplet (the H2-T-EOS file), DFTDM1 with Lowdin atoms, which have no grid: the run must stop | `input lowdin expected-stop` |
| `H2-MINIMAL-GEOS` | H2, RHF/STO-3G, GEOS with the molecule as one fragment: fewer EFOs than electrons, and the distance of the rejected move counts the two electrons without an EFO (2.44949, the square root of 6) | `hf geos tfvc fragments` |
| `C-T-MINIMAL-GEOS` | C atom (triplet), ROHF/STO-3G, GEOS of one Lowdin atom: as many unpaired EFOs as unpaired electrons (the run used to break) | `hf rohf openshell geos lowdin fragments` |
| `OH-GEOS-BETA` | OH, UHF/6-31G*, with one beta electron more than alpha (spin=-1 in pySCF), GEOS: the oxidation states of the same wavefunction with alpha and beta exchanged (they were 0 and +1, with R of 50.4) | `hf uhf openshell geos tfvc fragments` |
| `H2O-JOB-NAME-OF-MORE-THAN-SIXTY-CHARACTERS-TO-TEST-THE-NAMES-OF-FILES` | Water, pySCF RHF/STO-3G, a job name of 70 characters: the EFO file and the list of the .int files have the whole name (names longer than 60 characters used to be cut) | `hf eos lowdin fragments` |
| `He2-CATION-GEOS` | He2+, ROHF/STO-3G, GEOS of two Lowdin atoms: the oxidation states add up to the charge. The pair used to be moved to unpaired EFOs that do not exist, one electron was lost and the sum was +2 | `hf openshell geos lowdin fragments` |
| `LiH-CAS22-ENPART-HF` | LiH, CASSCF(2,2) (the LiH-35-CAS22 files), HF in # ENPART: a correlated wavefunction has the correlated decomposition only, and the run must stop and ask for CASSCF (the word used to be ignored, and the summary gave it as the functional) | `casscf enpart tfvc expected-stop` |
| `LiH-CAS22-ENPART-B3LYP` | LiH, CASSCF(2,2) (the LiH-35-CAS22 files), a functional in # ENPART: a correlated wavefunction has the correlated decomposition only, and the run must stop and ask for CASSCF (the word used to be ignored, and the summary gave it as the functional) | `casscf enpart tfvc expected-stop` |
| `LiH-35-CAS22-AIMALL-INT` | LiH, CASSCF(2,2) (the LiH-35-CAS22 file) with AIMALL-INT: the .int files of AIMAll hold the atomic overlap matrices of the occupied orbitals of a single determinant, so a correlated wavefunction must stop before any .int file is read | `casscf expected-stop aimall-int` |
| `H2O-MP2-DENS2-AIMALL-INT` | Water, RMP2/cc-pVDZ from Gaussian 16 (the H2O-MP2-DENS2 file), AIMALL-INT with DENS 2: the .int files hold the SCF orbitals, so the MP2 density must stop before any .int file is read | `h2o rmp2 dens gaussian expected-stop aimall-int` |
| `H2O-AIMALL-INT-NOFILES` | Water (the H2O-DOINT file), AIMALL-INT without the H2O-AIMALL-INT-NOFILES_atomicfiles folder that AIMAll writes: the run must stop naming the first missing .int file | `h2o expected-stop aimall-int` |
| `H2O-QTAIM-EOS` | Water, RKS (the H2O-DOINT file), QTAIM: critical points, basin grid and its integration quality, EOS with three fragments (O -2, H +1, H +1), DOINT .int files whose sum is the identity. No unweighted EFO file with QTAIM, the output says why | `dft rks qtaim eos effao fragments doint` |
| `CH3F-QTAIM-GEOS-OSLO` | Fluoromethane, RKS (the CH3F file), QTAIM: the C basin has L(A) above 1e-3 and is integrated on combined grids. GEOS and OSLO with fragments F / CH3, both F -1 and CH3 +1 | `dft rks qtaim geos oslo effao fragments` |
| `H2O-T-B3LYP-QTAIM` | Water triplet, UKS B3LYP (the H2O-T-B3LYP file), QTAIM: spin populations, local spin and unrestricted EOS with fragments O / H2 | `dft uks qtaim spin eos effao fragments` |
| `HI-ECP-G16-QTAIM` | HI, RHF/def2-SVP with an ECP on I from Gaussian 16 (the HI-ECP-G16 file), QTAIM: the I core density from the stored table shapes the basins, and the charges count the core electrons in the basins where they lie | `hf rhf qtaim ecp gaussian` |
| `IrH3-TFVC` | IrH3, PBE0/def2-SVP from Gaussian 16, 60-electron ECP on Ir, Ir-H bonds of 1.50 A: TFVC. The outer shell of Ir has a density maximum about as far from the midpoint of the bond as the Ir-H minimum. The border must be the minimum (Ir +0.46, with the maximum +9.57) | `dft rks tfvc ecp gaussian transition-metal` |
| `IrH3-TFVC-STOP` | IrH3 as in IrH3-TFVC with the bonds shortened to 1.40 A: the extremum closest to the midpoint is the maximum of the outer shell of Ir. TFVC must stop and recommend TFVCALL | `tfvc ecp expected-stop` |
| `HI-LANL2DZ-TFVC` | The HI-LANL2DZ-TFVCALL file with TFVC: with the 46-electron ECP the density of the orbitals has no maximum on I and the border falls next to its nucleus. TFVC must stop and recommend TFVCALL | `tfvc ecp expected-stop` |
| `HI-LANL2DZ-TFVCALL` | HI, B3LYP/LANL2DZ from Gaussian 16, 46-electron ECP on I (only 5s and 5p stay, no density maximum at I): with the I core density TFVCALL finds the border in the bond (I about +0.2, TFVC +6.4), and the charges count the core electrons where they lie | `dft rks tfvcall ecp gaussian` |
| `CH3F-TFVCALL` | The CH3F run with TFVCALL: no atom has an ECP, so every number is that of TFVC (the reference values are those of CH3F) | `dft oslo tfvcall rks fragments` |
| `PtCl2NH32-TFVCALL` | cis-PtCl2(NH3)2 (the PtCl2NH32-ECP-ORCA file), 60-electron ECP on Pt: TFVCALL with OSLO. A small part of the Pt core lies in the ligands and counts there in the charges | `dft oslo tfvcall rks fragments orca transition-metal ecp` |
| `HI-ECP-G16-TFVCALL` | HI, RHF/def2-SVP, 28-electron ECP on I (the HI-ECP-G16 file): ENPART (HF) with TFVCALL. The energies are those of the orbitals, without the core densities | `hf enpart tfvcall rhf gaussian ecp` |
| `HI-TFVCALL-NOCORE` | The HI-LANL2DZ-TFVCALL file with the nuclear charge of I set to 8, as if an ECP replaced 45 electrons: no core density for that size, the run must stop and list the sizes available. The nuclear charges then do not match the number of electrons, which gives a warning | `tfvcall ecp expected-stop` |
| `HI-LANL2DZ-TFVCALL-EOS` | The HI-LANL2DZ-TFVCALL file with EOS, CUBE, DOINT and SCATT-FACT: TFVCALL with a large ECP core in the analyses that write files. The charges of the .int and .xrsf files count the core electrons as the output does | `dft rks tfvcall ecp eos cube doint fragments gaussian` |
| `HI-LANL2DZ-TFVCALL-POLAR` | The HI-LANL2DZ-TFVCALL file with POLAR: the atomic dipoles and bond charges are those of the orbitals, without the ECP core densities, and add up to the dipole moment | `dft rks tfvcall ecp polar gaussian` |
| `NaH-LANL2DZ-TFVC` | NaH, PBE0/LANL2DZ from Gaussian 16, 10-electron ECP on Na: the density of the orbitals has no extremum between the atoms. TFVC must stop and recommend TFVCALL | `tfvc ecp expected-stop gaussian` |
| `Li2-CEP31G-TFVC` | Li2, PBE0/CEP-31G from Gaussian 16, 2-electron ECP on Li: the density has a maximum at the middle of the bond. It is the right border and far outside the cores, so TFVC must not stop | `dft rks tfvc ecp gaussian` |
| `HF-GHOST-TFVC` | HF with the basis functions of a ghost O atom, PBE0/6-31G(d,p) from Gaussian 16: TFVC finds no border with an atom without a nucleus. The run must stop, name the ghost atom and not blame an ECP | `tfvc expected-stop gaussian` |
| `CH2-T-QCHEM-OSLO` | CH₂ triplet, UHF/def2-TZVP from Q-Chem 6.3 after an OSLO calculation: the beta orbitals in the file are not orthonormal. The run must stop and name the spin | `hf openshell tfvc expected-stop input` |
| `CH2-T-QCHEM-EOS` | CH₂ triplet, UHF/def2-TZVP from Q-Chem 6.3, TFVC, EOS: the file has the coefficients before the energies, and the EFO `.fchk` must be written | `hf uhf openshell tfvc eos effao fragments qchem` |
| `CH2-T-CAS66-LOWDIN-GEOS` | CH₂ triplet, CASSCF(6,6), Löwdin atoms: GEOS in Hilbert space, electrons and unpaired electrons add up to those of the density | `casscf openshell lowdin geos effao fragments` |
| `NaBH3--UHF-MULLIKEN-GEOS` | NaBH₃⁻, broken-symmetry UHF, Mulliken atoms: GEOS with gross occupations and one negative paired EFO | `hf uhf openshell mulliken geos effao fragments` |
| `H2O-IAO` | Water, RHF from Q-Chem 6.3, IAO atoms: charges as Q-Chem and Molpro, bond order as Molpro, EOS | `hf iao rhf qchem eos effao fragments` |
| `H2O-IAO-REVISED` | The same with `IAO-REVISED` atoms: charges, bond order and R of EOS as an independent script | `hf iao rhf qchem eos effao fragments` |
| `CH2-T-IAO` | CH₂ triplet, UHF from Q-Chem 6.3: one set of IAOs per spin, charges as Q-Chem, SPIN adds up to the exact values, EOS | `hf iao uhf openshell qchem spin eos effao fragments` |
| `CH2-T-IAO-REVISED` | The same with `IAO-REVISED` atoms: charge, bond order and R of EOS as an independent script, SPIN adds up to the exact values | `hf iao uhf openshell qchem spin eos effao fragments` |
| `CH2-T-ROHF-IAO` | CH₂ triplet, ROHF from Q-Chem 6.3: charges as Q-Chem, SPIN, EFFAO of the total density of an open shell, a cube file | `hf iao rohf openshell qchem spin effao cube fragments` |
| `FeCl2-IAO` | FeCl₂ quintet, UHF from Q-Chem 6.3: open-shell 3d metal, charges as Q-Chem, SPIN, EOS with Fe(II) | `hf iao uhf openshell qchem transition-metal spin eos effao fragments` |
| `ZnH2-IAO` | ZnH₂, RHF from Q-Chem 6.3: the charge of Zn as Molpro (Q-Chem has no 2p shell in its free-atom set of Zn) | `hf iao rhf qchem` |
| `KH-IAO` | KH, RHF from Q-Chem 6.3: the free-atom functions of K, charges as Q-Chem | `hf iao rhf qchem` |
| `AuH-IAO` | AuH, RHF/def2-TZVP from pySCF, ECP of 60 electrons: charge and bond order as Molpro | `hf iao rhf ecp pyscf transition-metal` |
| `HI-IAO` | HI, RHF/def2-TZVP from pySCF, ECP of 28 electrons: charge as the IAOs of pySCF | `hf iao rhf ecp pyscf` |
| `HBr-PP-IAO` | HBr, RHF/cc-pVTZ-PP from pySCF, ECP of 10 electrons: charge and bond order as Molpro, EOS | `hf iao rhf ecp pyscf eos effao fragments` |
| `CuH-PP-IAO` | CuH, RHF/cc-pVTZ-PP from pySCF, ECP of 10 electrons: one d shell of Cu, where Molpro has two | `hf iao rhf ecp pyscf transition-metal` |
| `SrH2-IAO` | SrH₂, RHF/def2-TZVP from pySCF: the approximate free-atom functions of Sr, with their warning | `hf iao rhf ecp pyscf` |
| `HI-LANL2DZ-IAO` | HI/LANL2DZ, ECP of 46 electrons: no free-atom functions for it, the run must stop | `iao ecp expected-stop` |
| `LiH-35-CAS22-IAO` | LiH at 3.5 Å, CASSCF(2,2): IAO does not work for multireference wavefunctions, the run must stop | `casscf iao expected-stop` |
| `CH2-T-IAO-GEOS` | CH₂ triplet, UHF, IAO atoms: GEOS, with the note on the unpaired electrons | `hf uhf openshell iao geos effao fragments qchem` |
| `HF-GHOST-IAO-GEOS` | HF with a ghost O atom, IAO atoms: GEOS with a fragment that has no functions | `iao geos effao fragments gaussian` |
| `C-SMALLBASIS-IAO` | C atom without p functions: the basis set cannot hold the IAOs, the run must stop | `iao expected-stop input` |
| `H2O-LOWDIN-SCATT-FACT` | SCATT-FACT with Hilbert-space atoms: the run must stop | `input lowdin expected-stop` |
| `CH3F-NAO-GEOS` | Fluoromethane, RKS, NAO basis: GEOS of a closed shell, oxidation states and R as EOS in `CH3F-NAO` | `dft rks nao geos effao fragments` |
| `LiH-32-FCI-DAVIDSON` | LiH at 3.2 Å, FCI, Löwdin-Davidson atoms: EFFAO-U and the cube files of negative paired EFOs | `fci lowdin effao fragments cube` |
| `CH2-T-NAN` | CH₂ triplet, UHF/def2-TZVP from Q-Chem 6.3 with a `NaN` written into the first beta orbital. The run must stop | `hf openshell tfvc expected-stop input` |
| `HF-GHOST-TFVCALL` | The HF-GHOST-TFVC file with TFVCALL: a ghost atom is not an atom with an ECP. The run must stop with the same message | `tfvcall expected-stop gaussian` |
| `LiH-35-CAS22-QTAIM` | LiH at 3.5 A, CASSCF(2,2) with the pySCF RDMs (the LiH-35-CAS22 files), QTAIM: populations from the 1-RDM, delocalization indices and local spin from the 2-RDM | `casscf pyscf dm qtaim spin` |
| `Li2-QTAIM-NNA` | Li2, RHF/6-311+G(d) at 2.673 A from Gaussian 16: the density has a maximum between the nuclei (a non-nuclear attractor), not supported yet. The run must stop after naming it | `hf rhf qtaim gaussian expected-stop` |
| `B2-QTAIM-NNA` | Triplet B2, UPBE0/def2-SVP at 1.63 A from pySCF (utils/apost3d.py): two flat non-nuclear attractors 0.30 bohr apart, on either side of the bond midpoint, so only the gradient paths from the bond point between them find them. The run must stop after naming both | `dft uks qtaim pyscf expected-stop` |
| `H2O-QTAIM-ENPART` | Water (the H2O-DOINT file), QTAIM with ENPART: an energy partition on the basins is not available. The run must stop before any grid is built | `h2o qtaim enpart expected-stop` |
| `H2O-QTAIM-CUBE` | Water (the H2O-DOINT file), QTAIM with EOS and CUBE: no cube files with QTAIM. The run must stop before any grid is built | `h2o qtaim cube expected-stop` |
| `H2O-QTAIM-POLAR` | Water (the H2O-DOINT file), QTAIM with POLAR: the atomic dipoles on QTAIM basins are not yet checked against AIMAll's. The run must stop before any grid is built | `h2o qtaim polar expected-stop` |

## Adding a test

1. Place `SystemName.fchk` and `SystemName.inp` in `tests/inputs/`. Any
   other file the input needs goes there too, listed in the entry's
   `extra_input_files` (step 3): the runner copies only those.
2. Run it once in a scratch folder (not in `tests/inputs`, which must
   not collect output files) and check the output:
   ```bash
   mkdir /tmp/newtest && cp tests/inputs/SystemName.* /tmp/newtest && cd /tmp/newtest
   ulimit -s unlimited
   $APOST3D_PATH/apost3d SystemName > SystemName.apost 2>&1
   ```
3. Add an entry to `tests/manifest.json`: copy a similar test and adapt
   its description, tags, patterns and reference values. Choose each
   tolerance from the table below, according to the printed precision of
   the quantity.
4. Run `python3 tests/run_tests.py --filter SystemName --no-full` until
   the checks pass.
5. Write the reference output at 8 threads, like the others:
   `python3 tests/run_tests.py --nthreads 8 --filter SystemName --update-ref`
   (`--filter` matches substrings: check that it selects only the new
   test).
6. Commit the inputs, the reference output and the manifest entry
   together. List the keywords the test covers in the entry's
   `keywords` (`make coverage` counts only those) and add a new keyword
   to `tests/keywords.json`.

| Quantity | `tol_abs` |
|---|---|
| Total energy, integration error (au) | `2e-6` |
| Integration error (kcal/mol) | `1e-2` |
| IQA atom and pair terms, charges, populations, spin populations, bond orders, valences | `2e-5` |
| EFO net/gross occupation (fragment level) | `2e-4` |
| EFO occupation, per EFO (`Net`/`Gross` rows) | `2e-3` |
| EOS electrons per fragment, oxidation states | `0.05` |
| EOS last occupied / first unoccupied occupation | `2e-3` |
| Reliability index R(%) | `0.02` |
| OSLO FOLI values | `2e-4` |
| `Fit (%)` | `0.05` |
| `Norm in cube` | `1e-3` |
| Integer counts (orbitals, pairs, iterations) | `0.5` |

A manifest check looks like:

```json
{
  "label": "Human-readable name",
  "type": "float",
  "section": "REGEX",
  "pattern": "REGEX",
  "match_index": 1,
  "ref": -76.2241116,
  "tol_abs": 1e-4
}
```

`type` is `float` (the default, and `pattern` has one capture group),
`present` or `absent`. `section` (float checks only) restricts the
search to the output after that marker, and `match_index` (1-based)
picks one of several matches.

Two more types check the files a run writes, in place of the output:

```json
{"label": "One .int file per atom", "type": "files", "glob": "*.int", "count": 3}
{"label": "Cube files", "type": "cube_files", "glob": "*.cube", "count": 15}
{"label": "EFO .fchk", "type": "fchk_files", "glob": "*-EFOs-unweighted.fchk", "count": 1}
```

`files` passes when exactly `count` files match `glob`, and with a
`pattern` when each of them also contains a match of it. `cube_files` also
reads every matching file and checks the cube layout: the extra line of
orbital indices only with a negative atom count, then exactly one value
per grid point, each a readable number (a value written without its
exponent letter, `0.11975-111`, fails). `fchk_files` also reads every matching file and checks
its real blocks: every value carries its exponent letter (Fortran's
`E16.8` drops it from a three-digit exponent, `1.27052287-118`), and each
block holds the `N=` values of its header. An optional `"blocks"` list
names headers every file must have (e.g. `"Beta MO coefficients"`).

A test must exit with code 0. A test of an expected stop declares the
code of the stop in its entry, next to `timeout`: `"expected_rc": 1` (the
code of every `STOP`). `"abs_tol"` sets the test's absolute tolerance
(see above). `"orbital_reference": true` keeps the test's
orbital files as references (see [Updating the
references](#updating-the-references)).
