# Input file

A calculation reads two files with the same name: the wavefunction,
`jobname.fchk` (see [Preparing the wavefunction](../guide/wavefunctions.md)),
and the input file `jobname.inp`, which says what to compute. This section
describes the keywords of the input file, block by block.

## Structure

The input file is plain text made of **blocks**. Each block starts with a
header line (`# METHOD`, `# FRAGMENTS`, ...) and ends with a line holding
only `#`. Inside a block, each keyword goes on its own line, in any order:

```text
# METHOD
TFVC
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

`# METHOD` is always required: it holds the [atomic definition](../guide/aim.md),
the analyses to run and the general options. The other blocks are needed
only by the keywords that use them:

| Block | Needed when | Page |
|---|---|---|
| `# METHOD` | always | [# METHOD](method.md) |
| `# FRAGMENTS` | `DOFRAGS` | [# FRAGMENTS](fragments.md) |
| `# ENPART` | `ENPART` | [# ENPART](enpart.md) |
| `# GRID` | optional: to change the integration grids | [# GRID](grid.md) |
| `# OSLO` | `OSLO` | [# OSLO](oslo.md) |
| `# CUBE` | `CUBE` | [# CUBE](cube.md) |
| `# DM` | `DM 1` or `DM 2` | [# DM](dm.md) |

[Input examples](examples.md) shows complete inputs for the common
analyses.

## Rules

- **Keywords and block names are case-sensitive**: write them exactly as
  in this reference (`TFVC`, `# METHOD`, `RADIAL_2E`, `pySCF`). The only
  exception are the functional names in `# ENPART` (`B3LYP`, `b3lyp`, ...).
- **Values** follow the keyword after a space or an `=`: `DM 2`, `DM=2`
  and `DM = 2` are the same. A keyword without its value takes the
  default (except `VERBOSE`, which needs 0 or 1, `ROTATION_2E`, which needs its
  two angles, and `PRESET`, `QUADRATURE`, `PRUNING` and `BORDER`, which need a
  name). A value that can't be read (e.g. `THREBOD 2.5`, which must be an
  integer) stops the run, showing the line.
- **Spaces, not tabs**: a keyword next to a tab character is not read.
  Only the first 80 characters of each line are read.
- **Comments** start with `!`, in every block: the rest of the line is not
  read. Put a `!` in front of a keyword to switch it off without deleting it
  (`! EOS`). A file name in `# DM` can't contain a `!`.
- **Words that are not keywords are ignored**, without a message. Also
  everything outside the blocks. Any line with a `#` ends the open block, and
  keywords after it are not read.
- **Keywords are whole words**, made of letters, digits, `-` and `_`
  (`FOLI_TOLERANCE`, `LOWDIN-DAVIDSON`): `EOS` is not read inside
  `EOS_THRESH`. A block header is alone on its line (`# OSLO`).
- Check the `INPUT SUMMARY` at the top of the output: it lists the
  analyses and options as the program understood them, with the defaults of
  the options that were not read. An analysis missing from it was not read, or
  has no use for this wavefunction (`SPIN` in a closed shell, with a note).
