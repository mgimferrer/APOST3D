# Block section # DM

Gives the files with the reduced density matrices (RDMs) of a correlated
wavefunction (CASSCF, CISD, FCI, ...), needed by `SPIN` and `ENPART` for
such wavefunctions. The block is read when `DM 1` (1-RDM only) or `DM 2`
(1- and 2-RDM) is set in `# METHOD`.

| Line | Content |
|---|---|
| 1st line after `# DM` | File name of the 1-RDM (any name, with its extension) |
| 2nd line (only with `DM 2`) | File name of the 2-RDM |
| any later line | The program that wrote the files: `pySCF` (written by `utils/apost3d.py`) or `ORCA` (written by `utils/orca2fchk.py`). Write the name exactly so. Without it, the files are read as binary files of the DMn program. |

```text
# METHOD
TFVC
SPIN
DM 2
#
# DM
mol.dm1
mol.dm2
pySCF
#
```

- The RDMs must belong to the wavefunction of the `.fchk` file, in its
  molecular-orbital basis, and that wavefunction must be a correlated one
  (CASSCF, FCI, CI): with a single-determinant `.fchk` the run stops. With pySCF, `utils/apost3d.py` writes the three
  files together (see [Preparing the wavefunction](../guide/wavefunctions.md)).
- The run stops when a file can't be read as a file of the program given, or when
  it doesn't fit the `.fchk` file: an orbital that does not exist, a 1-RDM
  with another number of alpha or beta electrons, or a 2-RDM whose trace is not
  N(N−1).
- RDMs of another geometry or state can have the right numbers of orbitals and
  electrons. For a CASSCF or FCI, the program compares the density of the 1-RDM
  with the one of the `.fchk` file and prints a warning when they differ.
- The 1-RDM replaces the density of the `.fchk` file in every analysis, and also
  when the atoms are defined from it. The `.fchk` file of a CI or
  coupled-cluster calculation usually has the SCF density only.
- The RDMs are read in one set of orbitals. An unrestricted CI or coupled cluster
  has other orbitals for beta, and the run stops. Use a CASSCF or FCI on RHF or
  ROHF orbitals.
- A correlated wavefunction that is not a singlet needs at least `DM 1`
  for its spin populations, bond orders and valences: without it they are
  not printed.
- `EOS` and `UEFFAO` need at least `DM 1` when the numbers of alpha and beta
  electrons are different: without it the run stops. `EFFAO`, `GEOS` and
  `EFFAO-U` use the total density and work with the `.fchk` file alone.
- `DM 2` also switches on the [local spin analysis](../methods/spin.md).
