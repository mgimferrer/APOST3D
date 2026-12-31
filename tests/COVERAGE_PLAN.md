# APOST-3D Test Coverage Plan — AIM scheme × analysis tool

Map for growing `tests/manifest.json` into a solid regression suite. The
compatibility notes below come from the keyword dispatch in
`sources/main.f` and the routines it calls, i.e. from what the code does,
not only from what is documented on the
[hosted docs site](https://apost3d.readthedocs.io).

**Status: 2026-10-07.** 24 tests, 38/97 keywords covered (`make coverage`,
39%). Typical calculations for each method are being supplied and their
code cleaned, so expect this to move quickly; update the matrix below as
each test lands.

---

## QTAIM

Basin grids from the zero-flux surfaces (`qtaim.f`), outside the matrix
below. Covered: closed-shell EOS, DOINT and the missing unweighted EFO
file (`H2O-QTAIM-EOS`), combined grids, GEOS and OSLO
(`CH3F-QTAIM-GEOS-OSLO`), UKS with SPIN and EOS (`H2O-T-B3LYP-QTAIM`),
ECP core densities (`HI-ECP-G16-QTAIM`), a density maximum that only the
core gives (`H2O-CEP31G-QTAIM`), an ECP of 54 electrons with the 4f shell in
the core (`TbF3-LCECP-QTAIM`), CASSCF RDMs
(`LiH-35-CAS22-QTAIM`), a ring critical point and the results-file
`qtaim` block (`B2H6-QTAIM`, 170 rays, basins on 3 and on 5 combined
grids). Every QTAIM test sets `"abs_tol": 2e-4`: the surfaces are
bisected to 1e-3 bohr, so a build with other floating-point instructions
moves charges by up to 2e-5.

---

## The AIM schemes

Real-space (numerical integration, `wat.f`/`numint.f`): `TFVC`,
`BECKE-RHO`, `BECKE` (fixed radii, tested by `H2O-BECKE-EFFAO`), `HIRSH`,
`HIRSH-IT`, and `TFVCALL`, which is `TFVC` with the ECP core densities
added in the search of the borders (`khi`). `HIRSH`/`HIRSH-IT` need an external
atomic-density file, `densoutput`, in the working directory: the one in
`tests/inputs/` (H, C, O, F at B3LYP/6-31G(d) with Cartesian d) fits only
wavefunctions at that level.

Hilbert-space (basis-set overlap, `mulliken.f`/`util.f`): `MULLI`,
`LOWDIN`, `LOWDIN-DAVIDSON` (`tolow`, its own `davidson_lowdin` basis for
populations and EFOs), `NAO-BASIS` (distinct, needs a `.nao` file),
`LOWDIN-W` (distinct; EFFAO/EOS stop with it), `IAO` (`iao.f`, one set of
atomic overlap matrices per spin in open shells). Populations and bond orders
with `IAO`: closed shells `H2O-IAO`, `ZnH2-IAO`, `KH-IAO`, ECPs `AuH-IAO` (60
electrons), `HI-IAO` (28), `HBr-PP-IAO` and `CuH-PP-IAO` (10), `SrH2-IAO`
(approximate functions), open shells
`CH2-T-IAO` (UHF), `CH2-T-ROHF-IAO`, `FeCl2-IAO` (3d metal), these three with `SPIN`.
`EOS` with `IAO`: `H2O-IAO`, `HBr-PP-IAO` (ECP), `CH2-T-IAO`, `FeCl2-IAO`. `EFFAO` with `IAO` and the
total density of an open shell, with `CUBE`: `CH2-T-ROHF-IAO`.

---

## Combinations the code refuses

Don't write tests expecting these to work:

- A `.fchk` file whose orbitals are not orthonormal or have a `NaN`: stop, with
  every atomic definition (`CH2-T-QCHEM-OSLO`, `CH2-T-NAN`).
- `HIRSH` + `DOATOMS`, `EOS` + `DOATOMS`: stop.
- `GEOS`/`EFFAO-U` + `LOWDIN-W`, or + `DOATOMS`: stop
  (since `f607504`; before, the first was silently skipped and the second
  ran UEFFAO instead).
- `TFVC` or `BECKE-RHO` with a border inside an ECP core: stop
  (`HI-LANL2DZ-TFVC`, at a minimum, `IrH3-TFVC-STOP`, at a maximum). With an
  ECP and no extremum: stop (`NaH-LANL2DZ-TFVC`). A right maximum runs
  (`Li2-CEP31G-TFVC`).
- `TFVC`, `TFVCALL` or `QTAIM` with ghost atoms: stop (`HF-GHOST-TFVC`,
  `HF-GHOST-TFVCALL`).
- `IAO` with an element or an ECP without free-atom functions: stop
  (`HI-LANL2DZ-IAO`). `IAO` with a multireference or other correlated wavefunction: stop
  (`LiH-35-CAS22-IAO`). `IAO` with `DENS` above 1, or `DOINT` in an open shell: stop.
- `TFVCALL` or `QTAIM` with an ECP that has no core density: stop
  (`HI-TFVCALL-NOCORE`).
- `BORDER` with a value that is not `LEGACY` or without borders: stop
  (`H2O-BORDER-BAD`, `H2O-BORDER-HIRSH`).
- `ENPART` + any Hilbert-space scheme: stop.
- `LOBA` + any Hilbert-space scheme: stop.
- `OSLO` on a multireference (CASSCF/CISD/FCI) wavefunction: stop.
- `ENPART`/`OSLO` + `DENS` above 1: stop (`H2O-MP2-DENS2-ENPART`).
- `AIMALL-INT` with a correlated wavefunction or `DENS` above 1: stop
  (`LiH-35-CAS22-AIMALL-INT`, `H2O-MP2-DENS2-AIMALL-INT`). Its runs on
  AIMAll `.int` files stay out of the suite (AIMAll output in a public
  repository): checked by hand before a change.
- `QTAIM` + `ENPART`, `POLAR`, `CUBE`, `DFT-DM1`, `SCATT-FACT` or
  `ELCOUNT`: stop (`H2O-QTAIM-ENPART`, `H2O-QTAIM-POLAR`,
  `H2O-QTAIM-CUBE`). A non-nuclear attractor:
  stop (`Li2-QTAIM-NNA`, at the bond midpoint, and `B2-QTAIM-NNA`, away
  from it).

---

## Tool × AIM-scheme matrix

**✅** tested (test name) · **①** distinct code path, untested, do first ·
**②** untested, lower value · **➖** refused by the code (see above) ·
**≈dup** same routine as another cell in the row.

| Tool | TFVC | BECKE-RHO | HIRSH / HIRSH-IT | MULLI | LOWDIN | LOWDIN-DAVIDSON | NAO-BASIS | LOWDIN-W | IAO |
|---|---|---|---|---|---|---|---|---|---|
| **Populations / bond orders** (always computed) | ✅ all TFVC tests | ✅ `CH3F-BECKE-RHO-EOS` | ✅ `CH3F-HIRSH`, `CH3F-HIRSH-IT` | ✅ `NaBH3--UHF` | ✅ `FeCN5NO3--UBLYP` | ✅ `NaBH3--UHF-DAVIDSON` | ✅ `CH3F-NAO` (Cartesian d), `H2O-NAO-pVDZ` (spherical d) | ② | ✅ `H2O-IAO`, `CH2-T-IAO`, `AuH-IAO`, `H2O-IAO-REVISED`, ... |
| **EFFAO / EOS** (`effao.f`) | ✅ `FeCO2-PBEPBE` (closed-shell, beta skipped), `NaBH3--UHF-UEFFAO` (UEFFAO per atom), `FeCl4-EOS-ORCA` (3d metal, UKS), `PdCl4-EOS-ORCA` (4d metal, ECP), `MnCl4-ROKS-ORCA` (ROKS), `Cu2OH2NH34-BS-ORCA` (broken-symmetry UKS; unweighted EFO `.fchk` with values below 1e-99) | ✅ `CH3F-BECKE-RHO-EOS` | ✅ `CH3F-HIRSH`, `CH3F-HIRSH-IT` | ✅ `NaBH3--UHF` | ✅ `FeCN5NO3--UBLYP` (open-shell, both spins) | ✅ `NaBH3--UHF-DAVIDSON` | ✅ `CH3F-NAO` | stop | ✅ `H2O-IAO`, `CH2-T-IAO`, `CH2-T-IAO-REVISED`, `HBr-PP-IAO` (ECP), `CH2-T-ROHF-IAO` (`EFFAO`) |
| **GEOS / EFFAO-U** (`ueos.f`) | ✅ `NaBH3--B3LYP-GEOS`, `LiH-32-FCI`, `CH3F-EFFAO-U` (EFFAO-U alone), `FeCl4-GEOS-ORCA` (3d metal, UKS), `PdCl4-GEOS-ORCA` (4d metal, ECP), `CH2-T-ROHF-GEOS-ORCA` (ROHF: Beta blocks added to the `.fchk`) | ② | ② | ✅ `NaBH3--UHF-MULLIKEN-GEOS` | ✅ `CH2-T-CAS66-LOWDIN-GEOS` | ✅ `LiH-32-FCI-DAVIDSON` (EFFAO-U) | ✅ `CH3F-NAO-GEOS` | stop | ✅ `CH2-T-IAO-GEOS` |
| **CUBE** | ✅ `CH3F-EOS-CUBE`, `LiH-32-FCI` (`NEG_EFOS`) | ② | ② | ② | ② | ≈dup | ② | ② | ✅ `CH2-T-ROHF-IAO` |
| **OSLO** (`oslo.f`) | ✅ `CH3F`, `FeO4-2`, `CH3F-pySCF` (pySCF `.fchk`), `H2O-Dimer-RHF-OSLO` (after ENPART), `H2-T-OSLO` (no beta electrons), `C3H7F-OSLO-CLOSE` (close-alternative warning), `PtCl2NH32-ECP-ORCA` (ORCA, ECP on the metal only, per-atom basis), `CH2-T-ROHF-OSLO-ORCA` (ROHF: Beta blocks added to the `.fchk`) | ② | ② | ✅ `CH3F-OSLO-MULLIKEN` | ✅ `FeCN5NO3--UBLYP-t2` | ≈dup of LOWDIN | ✅ `CH3F-OSLO-NAO` (`# OSLO NAO-BASIS`) | not an OSLO option | ✅ `H2O-IAO-OSLO`, `CH2-T-IAO-OSLO`, `HBr-PP-IAO-OSLO` (`# OSLO IAO`), `PtCl2NH32-IAO-REVISED-OSLO` (both constructions) |
| **ENPART** (`enpart.f`, `enpart_dft.f`) | ✅ `H2O-T-B3LYP`, `C2H6-B3LYP`, `H2O-Dimer-RHF`, `HI-ECP-pySCF` (pseudopotential), `LiH-35-CAS22`, `H2O-T-BLYP`, `H2O-SVWN`, `H2O-Dimer-BLYP`, `H2O-Dimer-B3LYP`; ORCA files: `HI-ECP-ORCA`, `H2O-B3LYP-CPCM-ORCA`, `OH-UKS-ORCA`, `CH2-T-ROHF-ORCA` (ROHF), `H2O-CAS44-ORCA`, `H2O-TPSSH-ORCA` (hybrid meta-GGA, libxc 457) | ① | ① | ➖ | ➖ | ➖ | ➖ | ➖ | ➖ |
| **SPIN** (`corr.f`) | ✅ `H2O-T-B3LYP`, `LiH-35-CAS22`, `CH2-T-CAS66` (triplet CASSCF), `OH-UKS-ORCA`, `CH2-T-CAS66-ORCA` (`DM/ORCA`) | ② | ② | ② | ② | ≈dup | ② | ② | ✅ `CH2-T-IAO`, `CH2-T-ROHF-IAO`, `FeCl2-IAO` |
| **LOBA** (`loba.f`) | ① | ② | ② | ➖ | ➖ | ➖ | ➖ | ➖ | ➖ |
| **EDAIQA** | ① (needs two extra `.fchk`) | ② | ② | ? | ? | ? | ? | ? | ? |
| **POLAR** | ✅ `H2O-RHF-FIELD`, `H2O-T-UB3LYP-FIELD` | ② | ② | ? | ? | ? | ? | ? | ➖ |
| **DOINT** | ✅ `H2O-DOINT` | ② | ② | ✅ `NaBH3--UHF-DOINT` | ② | ② | ② | ② | ✅ `H2O-IAO-DOINT` |
| **SCATT-FACT**, **TOPOLOGY** | charges only, `HI-LANL2DZ-TFVCALL-EOS` | ② | ② | ? | ? | ? | ? | ? | ➖ |

The `.fchk` method field (line 2) is read as a whole word:
`H2O-RM06HF-METHOD` checks that a functional name containing `HF`
reads as KS-DFT.

`TFVCALL` takes the same code as `TFVC` in every tool, so it is tested for
what differs. The borders and charges: a large core (`HI-LANL2DZ-TFVCALL`), a
60-electron core with OSLO (`PtCl2NH32-TFVCALL`), a large core with EOS, CUBE,
DOINT and SCATT-FACT, whose files give the charges (`HI-LANL2DZ-TFVCALL-EOS`),
and with POLAR (`HI-LANL2DZ-TFVCALL-POLAR`), the two cores of 54 electrons
(`TbF3-LCECP-TFVCALL`, `GdF2-CRENBL-TFVCALL`). No change without ECPs
(`CH3F-TFVCALL`, the numbers of `CH3F`) and in the energies of ENPART
(`HI-ECP-G16-TFVCALL`).

Borders of `TFVC`: a minimum of 7e-9 between distant atoms (`LiF-80-TFVC`), the
minimum and not the outer shell of the metal (`IrH3-TFVC`), and those of 5.0
(`H2O-SVWN-BORDER-LEGACY`).

Grids: `H2O-ANGULAR-5810` runs the largest Lebedev-Laikov angular grid
(40 × 5810), `H2O-ANGULAR-1000` stops on a value that is not a
Lebedev-Laikov grid.

Still untested regardless of scheme:
- **Interfaces:** `WFN`, `DM/DMRG` (Q-Chem files, recognized by the program (`CH2-T-QCHEM-EOS`, `H2O-IAO`), `DM/PYSCF` and `DM/ORCA`
  are tested; ORCA wavefunctions come through `utils/orca2fchk.py`,
  tested by the 15 `*-ORCA` tests, and need no keyword).
- **Other keywords:** `OS-CENTROID`, `DOATOMS`, and the `ENPART`
  functional keywords other than `SVWN`/`BLYP`/`B3LYP` and `EXC_FUNCTIONAL`
  (all keywords were checked ad hoc against Gaussian 16 wavefunctions,
  2026-10-01; `LIBRARY` + `EX_/EC_FUNCTIONAL` covered by `H2O-T-BLYP`),
  `CISD` (pySCF CISD is read as `CASSCF`), `ANALYTIC`.

---

## Recommended order

1. **`LOBA`** (TFVC + `DOFRAGS`): it blocks its file's cleanup pass.
2. **`EDAIQA`**, **`SCATT-FACT`**, **`TOPOLOGY`**: lower
   urgency.

Prefer reusing an `.fchk` already in `tests/inputs/` when the
combination is chemically sensible, rather than generating a new one.

## Open questions

- Does `ueffaolow_frag`'s NAO special case give EOS results different from
  plain Löwdin on real systems? Only a run will tell.
- Hilbert-space compatibility of `EDAIQA`/`POLAR`/`SCATT-FACT`/`TOPOLOGY`
  hasn't been traced: look for a stop or disable in `main.f` before writing
  such a test.

## When a new test is added

Follow `CLAUDE.md` → Test Suite → "Adding a test", then update the status
line and the matrix cell (✅ with the test name) here.
