# Installation

Installing APOST-3D takes three steps: install a few standard packages,
run one build script, and run the test suite to check the result. Everything
used is free and open source, and no compiler or library license is needed.

## 1. Install the prerequisites

You need a Fortran compiler (**gfortran 10 or newer**), `make`, the
**OpenBLAS** linear algebra library, **CMake** and **Python 3** (for the
test suite). On most systems one command installs them all:

**Debian, Ubuntu, Linux Mint**

```bash
sudo apt update
sudo apt install gfortran gcc make libopenblas-openmp-dev cmake python3 curl
```

`libopenblas-openmp-dev` is the OpenBLAS that shares the threads of
APOST-3D. The usual `libopenblas-dev` works too, but large molecules run
slower with it (see [Which OpenBLAS](#which-openblas)).

**Fedora, RHEL, Rocky Linux, AlmaLinux**

```bash
sudo dnf install gcc-gfortran gcc make openblas-devel cmake python3 curl
```

**openSUSE**

```bash
sudo zypper install gcc-fortran gcc make libopenblas_openmp-devel cmake python3 curl
```

**macOS** (with [Homebrew](https://brew.sh))

```bash
xcode-select --install       # command-line tools (make, python3), if not yet installed
brew install gcc openblas cmake
```

**HPC cluster** (no administrator rights): load the compiler and OpenBLAS
modules, for example

```bash
module load gcc openblas      # names differ between clusters: see `module avail`
```

and, if the cluster's CMake is older than 3.21, get a recent one with
`pip install --user cmake`. If the cluster has no OpenBLAS module,
install your own copy in your home folder (conda, spack, or from source)
and point at it with `OPENBLAS_DIR` (see [Special setups](#special-setups)).

The program needs these libraries also when it runs: load the same
modules in your job scripts (see [Running on a cluster](guide/running.md#on-a-cluster)).
Build with libraries the compute nodes have too: an OpenBLAS found in the
login node's own system folders (`/usr/lib64`) may be missing on the
nodes. Running `make test` once as a job, not on the login node, checks
both.

Check the compiler version:

```bash
gfortran --version            # must say 10 or higher
```

The exchange-correlation library [libxc](https://libxc.gitlab.io/) is also
needed, but you don't have to install it. If libxc 7.0 or newer is already
installed (with its Fortran interface, built by the same gfortran), the
build script uses it. Otherwise it downloads and compiles its own copy the
first time (this is what CMake and curl are for).

## 2. Build the program

```bash
git clone https://github.com/mgimferrer/APOST3D.git
cd APOST3D
bash make_compile.sh
```

The first build takes a few minutes, most of it compiling libxc, and later
builds take seconds. If something is missing (`make`, a recent enough
gfortran, OpenBLAS, CMake, curl), the script stops with a clear message and
the command to fix it, before compiling anything (see [Troubleshooting](troubleshooting.md)). The compiler
prints some warnings about old Fortran constructs in a few files: they are
expected. At the end the script launches each program once and lists
them:

```text
--- Binaries produced ---
  ✓  /home/user/APOST3D/apost3d  (...)
...
--- Smoke test (launching each binary) ---
  ✓  apost3d launches correctly
...
  Build complete: ...
```

The programs are written into the repository folder: `apost3d` (the main
program) and the [utilities](tools/utilities.md) in `utils/`.

Finally, tell your shell where APOST-3D is, so that job scripts can find it.
Add this line to your `~/.bashrc` (or `~/.zshrc` on macOS), replacing the
path with the folder you cloned:

```bash
export APOST3D_PATH=/home/user/APOST3D
```

Open a new terminal (or run `source ~/.bashrc`) for it to take effect.

The build script and `make test` don't read this variable: they always
build and test the copy of APOST-3D they belong to. A second copy (a new
version, a branch) can be built and tested next to the first, and job
scripts keep running the copy that `APOST3D_PATH` names.

## 3. Check the build

```bash
cd $APOST3D_PATH
ulimit -s unlimited
make test
```

`ulimit -s unlimited` lifts the limit on the stack memory of the shell.
With the usual limit of 8 MB, the ENPART tests crash with a segmentation
fault (exit code -11 in the test report).

`make test` runs every calculation of the test suite and compares every number
they print with stored reference outputs. It takes a few minutes and
should end with one line, the number of tests and `PASSED`, for example

```text
  181 PASSED   (320s total)
```

with no `FAILED` line before it.

If a test fails, the output says which values differ (see
[Running the test suite](developer/testing.md) for how to read it).

You are ready: continue with the [tutorial](tutorial.md).

## Build options

`make_compile.sh` accepts these options:

| Option | Effect |
|---|---|
| `NTHREADS=<n>` | Number of parallel compile jobs. Default 8, or fewer if the machine has fewer CPUs. Use a small value on a shared login node. `make test` takes the same option for its threads (`make test NTHREADS=4`). |
| `ARCH=native` | Optimize for the CPU of the machine that compiles. By default the program runs on every CPU of its family (x86-64 or arm64), which is what you want on a cluster with nodes of different ages, or when compiling on a login node. With `ARCH=native` it may be somewhat faster, but can stop with `Illegal instruction` on older CPUs. Any other `gcc -march` value also works, e.g. `ARCH=x86-64-v3`. |
| `clean` | Remove everything compiled and rebuild from scratch. |
| `help` | List all options. |

For example `bash make_compile.sh NTHREADS=4`. Changing the compiler or
`ARCH` triggers a full rebuild automatically, and changing the OpenBLAS
or libxc used (`OPENBLAS_DIR`, `LIBXC_DIR`) relinks the programs. `ARCH` also works with
`make` directly (where `-j` sets the number of compile jobs), but there a
change of compiler or `ARCH` needs `make clean` first, and `make clean`
only removes the compiled files.

## Updating

```bash
cd $APOST3D_PATH
git pull
bash make_compile.sh
ulimit -s unlimited
make test
```

## Special setups

You only need this section if the build script could not find something
by itself.

**OpenBLAS in a nonstandard location.** The script looks for OpenBLAS in
this order: the `OPENBLAS_DIR` variable, `pkg-config` (which covers most
conda, spack and package-manager installations), Homebrew, and finally
the default linker path. To use a specific copy, point at the folder that
contains its `lib/` and `include/`:

```bash
export OPENBLAS_DIR=/path/to/openblas
bash make_compile.sh
```

The program then needs that `lib/` folder when it runs too: add
`export LD_LIBRARY_PATH=/path/to/openblas/lib:$LD_LIBRARY_PATH` to your
`~/.bashrc` and to your job scripts.

**An existing libxc.** If libxc is already installed (a distribution
package, conda, Homebrew's `libxc`), the script finds it through
`pkg-config` and does not build its own. It must be libxc 7.0 or newer, built
with the same gfortran. If an installed copy gives build errors, build the bundled
one with `bash compile_libxc.sh` and point at it with
`LIBXC_DIR=$APOST3D_PATH/libxc-7.1.2`. To use a specific copy:

```bash
export LIBXC_DIR=/path/to/libxc       # the folder with lib/ and include/
bash make_compile.sh
```

**A machine without internet access.** The script downloads libxc from
`gitlab.com`. On a machine that cannot, download
<https://gitlab.com/libxc/libxc/-/archive/7.1.2/libxc-7.1.2.tar.gz>
elsewhere, copy it into the APOST-3D folder as `libxc-7.1.2.tar.gz`, and
run `bash make_compile.sh`: the file is used instead of downloading (and
checked against the same checksum).

**CMake too old.** libxc needs CMake 3.21 or newer. `pip install --user
cmake` installs a recent one without administrator rights.

**macOS.** Homebrew's OpenBLAS is found automatically. The script also
signs the programs so that macOS lets them run. If one is still blocked,
see [Troubleshooting](troubleshooting.md).

To compile with `make` directly instead of the script, see
[Building with make](developer/building.md).

## Which OpenBLAS

There are three builds of OpenBLAS, and the results are the same with all
of them. The build script prints which one it found:

| `OpenBLAS threads` | Where it comes from | With APOST-3D |
|---|---|---|
| `OpenMP` | `libopenblas-openmp-dev` (Debian, Ubuntu), `openblas-devel` (Fedora, RHEL), `libopenblas_openmp-devel` (openSUSE), `conda install "openblas=*=openmp*"` | Recommended: the matrix products of large molecules use all the threads |
| `threads of its own (pthreads)` | `libopenblas-dev` (Debian, Ubuntu), `openblas-devel` (openSUSE), conda's default | One thread, set by APOST-3D: the threads of OpenBLAS and those of the program would slow each other down |
| `none` | some HPC modules | One thread |

The OpenBLAS of Homebrew has an OpenMP library of its own, and also gets one
thread.

With one thread in OpenBLAS, small molecules take the same time, and those
with several hundred basis functions three to four times longer. If both
packages of Debian or Ubuntu are installed, the system uses
`libopenblas-dev`. The commands

```bash
sudo apt install libopenblas-openmp-dev
sudo apt remove libopenblas-pthread-dev libopenblas0-pthread
bash make_compile.sh
```

leave only the OpenMP one and build the program again. APOST-3D doesn't
change the threads of OpenBLAS when the variable `OPENBLAS_NUM_THREADS` is
set.
