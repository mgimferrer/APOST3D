# Block section # OSLO

Options of the [OSLO](../methods/oslo.md) analysis (`OSLO` in
`# METHOD`). The block is read only when `OSLO` is requested, and it may be
empty. `OSLO` also needs `DOFRAGS` in `# METHOD`.

## Fragment populations

Scheme used for the fragment populations that enter the FOLI. Give at
most one, the run stops with more. Without any, the atoms of `# METHOD` are used. An
orbital whose population on a fragment is 10⁻⁵ or less (Mulliken
populations can be slightly negative) is not a candidate of that
fragment.

| Keyword | Scheme |
| ------- | ------ |
| `MULLIKEN` | Mulliken |
| `LOWDIN` | Löwdin |
| `LOWDIN-DAVIDSON` | Löwdin-Davidson |
| `NAO-BASIS` | Natural atomic orbitals (needs the `.nao` file, see [Preparing the wavefunction](../guide/wavefunctions.md)) |
| `IAO` | [Intrinsic atomic orbitals](../guide/aim.md#iao-atoms), separate ones for alpha and beta |
| `IAO-REVISED` | The same, with the [revised construction](../guide/aim.md#revised-iaos) |

## Options

| Keyword | Value | Default | Description |
| ------- | ----- | ------- | ----------- |
| `FOLI_TOLERANCE` | integer *n*, 1 to 10 | 3 | Orbitals whose FOLI is within 10⁻ⁿ of the lowest one are selected together in an iteration. |
| `PRINT_NONORTHO` | | off | Also write the OSLOs before orthogonalization to `<jobname>-OSLOs-preortho.fchk`. The final OSLOs are always written to `<jobname>-OSLOs.fchk`. |
| `ROTATE_EQUAL_SPREADS` | | off | Rotate the candidates of a fragment that have equal spreads to the most localized choice, so that their FOLI values don't depend on the orientation of the molecule. **Not in the OSLO paper**, see [Orbitals with equal spreads](../methods/oslo.md#orbitals-with-equal-spreads). |
| `BRANCH_ITERATION` | integers | none | At each iteration listed (e.g. `BRANCH_ITERATION 5` or `BRANCH_ITERATION 5 9`, at most 20, and a lone `0` means none), select the orbitals at the next FOLI value instead of the lowest one. For an unrestricted wavefunction, in both the alpha and the beta part. See [Close alternatives and branching](../methods/oslo.md#close-alternatives-and-branching). |
| `BRANCH_ALPHA`, `BRANCH_BETA` | integers | none | The same, for the alpha or the beta part of an unrestricted wavefunction only (the run stops with a restricted one). |
