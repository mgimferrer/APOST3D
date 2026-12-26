# Running a calculation

Put `jobname.fchk` and `jobname.inp` in the same folder, go there, and run

```bash
ulimit -s unlimited
export OMP_NUM_THREADS=8
$APOST3D_PATH/apost3d jobname > jobname.apost 2>&1
```

- **The job name has no extension**: `apost3d water`, not
  `apost3d water.inp` (the run stops with a message). The program adds
  `.fchk` and `.inp` itself.
- `ulimit -s unlimited` lifts the limit on the stack memory of the shell.
  Without it, larger systems crash with a segmentation fault.
- `OMP_NUM_THREADS` sets the number of CPU cores used. Without it, all
  available cores are used.
- All results go to the standard output, here saved in `jobname.apost`
  (`2>&1` also keeps the error messages there). Other files (orbitals,
  cubes) are written into the same folder (see
  [Output files](output.md)).

A run is complete when the output ends with

% source: tests/reference/CH3F.apost
```text
  ...Normal Termination of APOST-3D...
```

If this line is missing, the run stopped early and the last lines of the
output (usually a line starting with `STOP`) say why (see
[Troubleshooting](../troubleshooting.md)). The program then exits with
code 1 (0 after a normal end), so scripts can test it directly. A crash
(not a `STOP`) also gives a nonzero code.

## Integration grid

Real-space analyses integrate on an atomic grid of radial × angular points
around each atom. The default is 75 × 590, with fewer angular points in the
shells that need fewer (150 × 590 for ENPART and POLAR),
printed at the top of the output:

% source: tests/reference/CH3F.apost
```text
  ----------------------------------------
    SETTING ATOMIC GRIDS FOR INTEGRATION
  ----------------------------------------

  Grid preset                             : DEFAULT
  Radial points                           : 75
  Angular points                          : 590
  Radial quadrature                       : M4 (Treutler-Ahlrichs)
  Radial scale                            : per atom, from its basis functions
  Pruning                                 : 26 to 590 angular points per shell
  Grid points                             : 120570
```

`QTAIM` builds its own grid along rays that follow each basin, 590 rays
of 80 points by default (see [QTAIM atoms](qtaim.md)).

A different grid is set in the input, in the optional
[`# GRID` block](../input/grid.md). The simplest way is a
[preset](../input/grid.md#presets), `DEFAULT`, `LARGE` or `VERYLARGE`, whose
sizes depend on the atomic definition:

```text
# METHOD
TFVC
#
# GRID
PRESET LARGE
#
```

Without a preset the grid is `DEFAULT`. The number of points can also be
given directly:

```text
# GRID
RADIAL 70
ANGULAR 434
#
```

The angular number must be one of the Lebedev grids listed in
[# GRID](../input/grid.md), from 6 to 5810 points, and the radial one
between 1 and 500, otherwise the run stops. For ENPART these set the
one-electron grid, and its two-electron grid has its own keywords in the
same block. ENPART and POLAR take no preset (see
[ENPART and the LEGACY grid](../input/grid.md#enpart-and-the-legacy-grid)).

The default grid is accurate enough for production results, such as those
of a publication. In a benchmark of 525 molecules every charge was within
3 × 10⁻⁴ of a much larger grid (see [Presets](../input/grid.md#presets)).
It is as accurate as `RADIAL 150` with `ANGULAR 590`, the grid that ENPART
and POLAR use, with about a quarter of its points. The sum of the atomic
populations, printed in the population analysis, shows the integration
error (e.g. 18.002 for 18 electrons): use `PRESET LARGE` if that sum is
clearly off, or to see whether a result still changes with the grid.

Version 5.0 had a smaller default grid. To repeat its numbers, see
[The grid of version 5.0](../input/grid.md#the-grid-of-version-50).

## On a cluster

A job script for SLURM (other queueing systems work the same way):

```bash
#!/bin/bash
#SBATCH --job-name=mol
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00

module load gcc openblas      # the modules loaded for the build, if any
export APOST3D_PATH=/home/user/APOST3D
ulimit -s unlimited
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

cd $SLURM_SUBMIT_DIR
if ! $APOST3D_PATH/apost3d mol > mol.apost 2>&1; then
  echo "APOST-3D stopped early, see the end of mol.apost"
fi
```

APOST-3D runs on a single node (it is parallelized with OpenMP threads,
not MPI): ask for one task with several CPUs. The job needs the libraries
of the build: the modules loaded to compile it, and the `LD_LIBRARY_PATH`
of an OpenBLAS of your own ([Installation](../installation.md#special-setups)).

## Time and memory

Population analysis, effective orbitals, EOS, GEOS, OSLO and local spin take
seconds to minutes for molecules of a few dozen atoms. ENPART is much more
expensive: its two-electron integrations grow with the square of the
grid, see [ENPART](../methods/enpart.md#grids-and-cost). The cost of each
step is printed after it:

% source: tests/reference/FeCN5NO3--UBLYP.apost
```text
  TIMING CPU  :: Population analysis                               0.10 s
  TIMING WALL :: Population analysis                               0.10 s
```

(CPU time is summed over all threads, and WALL is the elapsed time.)
