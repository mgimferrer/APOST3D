# OSLO - Oxidation states from localized orbitals

`OSLO` assigns oxidation states to fragments by localizing the occupied
orbitals onto the fragments, one at a time, and giving each electron pair
(or electron, for open shells) to the fragment on which its orbital is
most localized. The **oxidation state localized orbitals** (OSLOs) themselves are a
useful picture of the bonding between fragments, and the **fragment
orbital localization index** (FOLI) measures how clearly each orbital
belongs to one fragment.

```{admonition} Cite
:class: note

M. Gimferrer, A. Aldossary, P. Salvador and M. Head-Gordon, *J. Chem.
Theory Comput.*, **2022**, 18, 309-322. See [How to cite](../citations.md).
```

## How it works

1. **Fragment-centered localization.** For each fragment F, the occupied
   orbitals are combined into orbitals of minimal radial spread around a
   reference point $\mathbf R_F$, the center of the fragment's atoms
   weighted by their atomic numbers (printed under `Charge centre R_F of each fragment`, in Å). This is a
   single diagonalization of the spread matrix
   $L^F_{ij} = \int \psi_i(\mathbf r)\,|\mathbf r-\mathbf R_F|^2\,\psi_j(\mathbf r)\,d\mathbf r$
   in the occupied space: no iterations, no multiple minima. For an atom,
   the orbitals of smallest spread are its core orbitals. The integrals are
   analytic, so the spreads do not depend on the atomic definition or on
   the grid. Equal spreads leave the choice of the orbitals open, see
   [Orbitals with equal spreads](#orbitals-with-equal-spreads).
2. **FOLI.** For each of these orbitals, the populations $N^i_G$ on all
   fragments G give Pipek's delocalization measure
   $D_i = 1/\sum_G (N^i_G)^2$, and the FOLI on its own fragment F,

   $$
   D^F_i = \sqrt{D_i / N^i_F}.
   $$

   A FOLI of 1 means an orbital entirely on fragment F, 2 means an orbital
   shared equally between two fragments, and larger values mean more
   delocalization, or an orbital centered on F but mostly elsewhere. An
   orbital with a population on F of 10⁻⁵ or less is not a candidate of
   F (Mulliken populations can even be slightly negative).
3. **Iterative selection.** Among the candidates of all fragments, the one
   with the lowest FOLI is selected, together with every other candidate
   within the tolerance (0.001 by default) of it. The selected orbitals
   are orthogonalized and removed from the occupied space, and step 1 is
   repeated in the space left, until every occupied orbital has been
   assigned. Core and lone-pair orbitals go first. The orbitals of the
   bonds between fragments, the ones that decide the oxidation states, come
   last, and are better localized for having the others removed first.
   When the selected orbitals are the same orbital found from several
   fragments (e.g. a bond between two equivalent fragments, with equal
   FOLI on both sides), it is assigned once and **shared** among those
   fragments: half and half for two equivalent fragments.
4. **Oxidation states.** Each OSLO gives its electrons (two in a
   restricted calculation, one per spin orbital in an unrestricted one) to
   the fragment on which it is most localized, and a shared orbital gives
   each fragment its share. The oxidation state of a fragment is the sum
   of the nuclear charges of its atoms minus its electrons. A pair shared half and half
   gives one electron to each fragment (a homolytic assignment of that
   bond), and unequal shares give fractional oxidation states.

For an unrestricted wavefunction the procedure is done separately for the
alpha and the beta orbitals.

The **Δ-FOLI** of an iteration is the gap between the selected FOLI and the
next candidate. In the **last iteration** it measures how clear the
assignment of the least localized orbital, and so the whole result, is:
above about 0.5 the assignment is usually clear (above 1, clearly ionic),
and smaller values mean an increasingly covalent bond between the fragments.
A last FOLI close to 1 means the last orbital is well localized.

## Requirements and input

- A **single-determinant** wavefunction (HF or KS-DFT, restricted or
  unrestricted). The run stops for CASSCF, CISD or FCI wavefunctions.
- **Fragments** (`DOFRAGS` and a [`# FRAGMENTS` block](../input/fragments.md)),
  with every atom in a fragment. The run stops otherwise.
- An **atomic definition** in `# METHOD`: a real-space one (use `TFVC`, or
  [`TFVCALL` with an ECP](../guide/aim.md#atoms-with-an-ecp)) or a
  **Hilbert-space** one (`IAO`, `LOWDIN`, ...), for the fragment
  populations. Only `LOWDIN-W` stops the run.
- A [`# OSLO` block](../input/oslo.md), always needed, but it may be empty. A
  scheme in it (`MULLIKEN`, `LOWDIN`, `LOWDIN-DAVIDSON`, `NAO-BASIS`, `IAO` or
  `IAO-REVISED`) sets the atoms that decide which fragment each OSLO belongs
  to (the fragment populations in the FOLI). Without a scheme there, they are
  the atoms of `# METHOD`. Both ways give the same OSLOs: `IAO` in `# METHOD`
  uses these atoms for the whole run, `IAO` in `# OSLO` only for OSLO.

```text
# METHOD
TFVC
OSLO
DOFRAGS
#
# OSLO
FOLI_TOLERANCE 3
#
# FRAGMENTS
2
1
2
-1
#
```

Here, for fluoromethane, fragment 1 is the F atom (atom 2) and fragment 2
the CH₃ group (all the other atoms).

## Reading the output

The excerpts come from the input above (CH₃F, RKS, test `CH3F`).

The section starts with how the spreads are computed (analytic integrals), the atoms
used for the fragment populations, the FOLI tolerance and the charge
centre of each fragment.

**Iterations.** Each iteration lists, per fragment, its candidate
orbitals with their spread (bohr²), population on the fragment and FOLI,
then the selected ones:

% source: tests/reference/CH3F.apost
```text
  ---------------
    ITERATION 1
  ---------------

  Fragment 1: candidate orbitals
  Orb.     Spread  Frag. pop.      FOLI
  -------------------------------------
     1   14.20209     0.02652   6.30608
  ...
     8    1.27933     0.99746   1.00381
     9    0.04119     0.99999   1.00002
  -------------------------------------
  ...
  Lowest FOLI value (fragment 1)          :        1.00002
  Next FOLI value (fragment 1)            :        1.00381

  Selected orbitals
  Orb.  Frag.      FOLI
  ---------------------
     9      1   1.00002
     9      2   1.00066
  ---------------------
  OSLOs selected                          : 2
  Delta-FOLI                              :        0.00380
  Orbitals left to assign                 : 7
```

In the first iteration the F 1s (FOLI 1.00002) and the C 1s (1.00066,
within the tolerance) are selected together. In the sixth and last
iteration the only orbital left, the C–F bond, is assigned to fluorine
with a FOLI of 1.355 against 2.714 for the CH₃ candidate, a Δ-FOLI of
1.359: a clear ionic assignment.

**Summary.** The selected OSLOs, in the order they were assigned (the
order of the orbitals in the `.fchk` file), with the iteration that
selected each, its FOLI and its fragment populations before
orthogonalization, then the populations after it, followed by the
oxidation states:

% source: tests/reference/CH3F.apost
```text
  ------------------
    SELECTED OSLOs
  ------------------

  Before orthogonalization
  OSLO              1         2         3         4         5
  Iteration         1         1         2         3         3
  FOLI        1.00002   1.00066   1.00381   1.03684   1.03683
  -----------------------------------------------------------
  Frag.   1   0.99999   0.00044   0.99746   0.97597   0.97598
  Frag.   2   0.00001   0.99956   0.00254   0.02403   0.02402
  -----------------------------------------------------------

  OSLO              6         7         8         9
  Iteration         4         5         5         6
  FOLI        1.04790   1.06203   1.06201   1.35474
  -------------------------------------------------
  Frag.   1   0.03104   0.03988   0.03987   0.80052
  Frag.   2   0.96896   0.96012   0.96013   0.19948
  -------------------------------------------------
  ...
  -----------------------------
    FRAGMENT OXIDATION STATES
  -----------------------------

  Frag.  Oxidation state
  ----------------------
      1            -1.00
      2             1.00
  ----------------------
  Total             0.00
```

The last OSLO (number 9) is the C–F bond, 80% on fluorine: F(−1) and
CH₃(+1). For an unrestricted wavefunction the iterations and summaries
appear twice (`ALPHA ELECTRONS`, `BETA ELECTRONS`).

**Shared orbitals.** With ethane split into two CH₃ fragments (test
`C2H6-OSLO-2CH3`), the C–C bond comes last, found from both fragments with
the same FOLI (2.00000). It is one orbital, shared:

% source: tests/reference/C2H6-OSLO-2CH3.apost
```text
  Shared orbital: the 2 selected OSLOs span 1 orbital
  Frag.     Share
  ---------------
      1   0.50000
      2   0.50000
  ---------------
```

Each CH₃ gets one electron of the C–C pair, and both oxidation states are
0.00. The line `Fractional values: orbitals shared between fragments (see
the iterations)` follows whenever an orbital is shared, even when the
oxidation states come out whole.

## Orbitals with equal spreads

```{admonition} Not in the OSLO paper, off by default
:class: important

`ROTATE_EQUAL_SPREADS` in [`# OSLO`](../input/oslo.md) is an addition to
the method published in *J. Chem. Theory Comput.* **2022**, 18, 309-322.
Without the keyword, OSLO works as published. If you use it, mention it
when you describe the method.
```

**The problem.** Two or more candidates of a fragment can have the same
spread, like the three equivalent orbitals that C finds in CH₄. The
spread matrix then doesn't define them: any rotation among them has the
same spread. Their populations on the other fragments do change with the
rotation, and so does their FOLI. Without a rule, the rounding of the
integrals decides, and the same molecule can give other values on another
computer or in another orientation. In TiCl₄ (PBE0/def2-SVP, Löwdin
populations), four orientations gave a last Δ-FOLI between 1.72 and 2.56.
When the FOLI values of equivalent orbitals come out different, they are
also selected one by one, although the tolerance is there to select them
together.

**When to use it.** For molecules where the central fragment has a
symmetric environment (tetrahedral, octahedral), above all when the value
of the last Δ-FOLI matters. In most molecules it changes nothing. With
every atom a fragment and Löwdin populations, it changed a result in 4 of
42 molecules of the test suite: the last Δ-FOLI of FeO₄²⁻, FeCl₄⁻ and
MnCl₄²⁻, and the order of the selection in 1-fluoropropane. The oxidation
states were the same with and without it in every molecule tested.

**What it does.** Candidates of a fragment whose spreads differ by less
than 10⁻⁴ bohr² form a group. Inside each group, the orbitals are rotated
to the largest value of

$$
\sum_{i\in\mathrm{group}} \frac{1}{D_i}
= \sum_{i\in\mathrm{group}} \sum_G \left(N^i_G\right)^2 ,
$$

that is, to the most localized orbitals according to Pipek's measure
$D_i$, the one already used in the FOLI. It is the localization of Pipek
and Mezey (*J. Chem. Phys.* **1989**, 90, 4916-4926), with fragments
instead of atoms and only among orbitals of equal spread. The populations
$N^i_G$ are those of the FOLI (from `# OSLO` or `# METHOD`). The space of
the orbitals does not change. A group is left as it is when the rotation
gains less than 10⁻⁵ in that sum, because then the choice doesn't matter.

Nearly equal spreads count too, not only the ones that are equal by the
symmetry of the molecule. A CH₃ group in a molecule without that symmetry
can have two C–H orbitals with spreads closer than 10⁻⁴ bohr². The
published method is well defined there, and the keyword gives other
orbitals: that is the case of 1-fluoropropane above.

**In the output**, a line under the candidates of the fragment names each
group that was rotated. In methane with every atom a fragment and Löwdin
populations (test `CH4-OSLO-EQUAL`), iteration 2 finds three equivalent
orbitals on C:

% source: tests/reference/CH4-OSLO-EQUAL.apost
```text
  Fragment 1: candidate orbitals
  Orb.     Spread  Frag. pop.      FOLI
  -------------------------------------
     1    4.64750     0.54764   2.12398
     2    4.64750     0.54764   2.12398
     3    4.64750     0.54764   2.12398
     4    3.59295     0.42446   2.99311
  -------------------------------------
  Orbitals 1 to 3: equal spreads, rotated to the most localized choice
```

The three have the same FOLI and are selected together. Without the
keyword, in this orientation of the molecule, their FOLI values are 2.190,
2.219 and 2.221, and they are selected one at a time.

## Close alternatives and branching

The order in which the OSLOs are selected can decide the result in
borderline cases. After each selection, the program looks at the next
candidates, those at the next FOLI value beyond the tolerance. Under
`Next OSLOs against the selected ones` it lists each of them with its overlap
with the selected orbitals: 1 means it is one of them (or a combination
of them) found from another fragment, 0 a different orbital. If an
overlap is above 0.9 and the Δ-FOLI is below 0.5, two fragments
compete for the same orbitals, and the program prints a warning with the
input line that follows the alternative. In 1-fluoropropane with the
fragments CH₃, CH₂, CH₂ and F (test `C3H7F-OSLO-CLOSE`), iteration 13
selects the CH₃–CH₂ bond for CH₃, while CH₂ finds the same bond with a
FOLI value only 0.073 higher, and the other C–C bond is still left:

% source: tests/reference/C3H7F-OSLO-CLOSE.apost
```text
  Selected orbitals
  Orb.  Frag.      FOLI
  ---------------------
     2      1   2.03044
  ---------------------
  OSLOs selected                          : 1
  Delta-FOLI                              :        0.07293
  Orbitals left to assign                 : 1

  Next OSLOs against the selected ones
  Orb.  Frag.      FOLI    Overlap
  --------------------------------
     1      2   2.10337    0.99962
  --------------------------------
  Largest overlap with the selected OSLOs :        0.99962
  WARNING: close alternative selection. The next OSLO is nearly one of the
  ...
    BRANCH_ITERATION 13
```

Following it (`BRANCH_ITERATION 13`) gives the bond to CH₂: the oxidation
states of CH₃ and that CH₂ become +1 and −2 instead of −1 and 0, with a
sum of FOLI values of 20.085 instead of 20.018: the first assignment
gives the better localized OSLOs, by a small margin.

The check is skipped when the selection takes every orbital still left:
every candidate then lies in the space of the selected orbitals (an
overlap of 1 by construction), and the Δ-FOLI already tells how clear the
assignment is. It is not checked in a branching iteration either.

**Branching.** `BRANCH_ITERATION n` in [`# OSLO`](../input/oslo.md)
selects, at iteration n, the orbitals at the next FOLI value instead of
the lowest one, and the procedure carries on from there. The output marks
it with `Branching: FOLI value ... selected instead of ...`. To compare the two
results, each run prints at the end of the iterations (per spin channel)

% source: tests/reference/CH3F.apost
```text
  Sum of the FOLI values                  :        9.60486
```

and a lower sum means OSLOs that are better localized overall. For an
unrestricted wavefunction, `BRANCH_ITERATION` acts on both channels and
`BRANCH_ALPHA`/`BRANCH_BETA` on one. The iteration numbers are those of
the output of each channel.

## Files written

- `<jobname>-OSLOs.fchk`: a copy of the input `.fchk` with the final OSLOs
  as its orbitals, in the order they were assigned, their FOLI values in
  place of the orbital energies (0 after the last OSLO), and the matching
  density, for any orbital viewer. Every OSLO run writes it.
- `<jobname>-OSLOs-preortho.fchk`: the OSLOs before orthogonalization,
  with `PRINT_NONORTHO` in `# OSLO`.

See [Visualizing orbitals](../guide/visualization.md).

## Checking the result

- **Look at the last iteration**: its FOLI and Δ-FOLI tell how clear the
  assignment is. For a Δ-FOLI below about 0.5, look at the last OSLOs in
  the `.fchk` file: a visibly shared orbital means a covalent bond, where
  the ionic assignment is a close call.
- **Several orbitals selected together** in a late iteration, in a molecule
  without symmetry, can change the result: rerun with a tighter tolerance
  (`FOLI_TOLERANCE 4`), so that orbitals are selected one by one.
- **A close-alternative warning**: rerun with the branching line it
  prints and compare, see
  [Close alternatives and branching](#close-alternatives-and-branching).
- **Compare population schemes** in borderline cases, e.g. `TFVC` in
  `# METHOD` against `IAO` in `# OSLO`.

## Comparing with Q-Chem

Q-Chem has OSLO too. With the same orbitals, atoms (`MULLIKEN`, `LOWDIN`,
or `IAO` with `min_basis minao`) and tolerance (0.01 in Q-Chem,
`FOLI_TOLERANCE 2` here), the spreads, populations and FOLI values agree
to all the decimals that Q-Chem prints. Two things differ:

- **The last Δ-FOLI.** Q-Chem takes 3 as the largest value of the next
  FOLI, so its Δ-FOLI is smaller when the next candidate is above 3.
- **Shared orbitals.** When the selected OSLOs are linearly dependent,
  Q-Chem gives the same share to each one, and APOST-3D the weight of each
  one in the orbitals that they span. The oxidation states are then
  different fractional numbers.

The `.fchk` file that Q-Chem writes after an OSLO calculation can hold
orbitals that are not orthonormal. Use the file of a run without `oslo`,
see [Q-Chem](../guide/wavefunctions.md#q-chem).
