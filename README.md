# TESSERACT G4CMP Simulations

G4CMP model of a two-channel TESSERACT sensor: a 10 × 10 × 1 mm³ Si absorber with two channels of 25 QETs each. This README covers installing Geant4/G4CMP, building the simulation, and running it on a local machine or on NERSC. For more information on simulation specifics, check out `TESSERACT_G4CMP_Overview.pdf`.

**Tested versions:** Geant4 v11.4.1, G4CMP `g4cmp-V10-05-00`, CMake ≥ 3.16, C++17.

---

## 1. Installation

All steps use one base directory. Each package gets a source, build, and install directory (`XXXXX`, `XXXXX-build`, `XXXXX-install`). Set the base directory once per terminal:

```bash
export BASE=$HOME          # change if you want everything somewhere else
```

### Step 1: Check prerequisites

**macOS:**
```bash
uname -m                   # arm64 (Apple Silicon) or x86_64
xcode-select -p            # Command Line Tools; if missing: xcode-select --install
cmake --version            # need ≥ 3.16; install with: brew install cmake
clang++ --version
```

**Linux:** you need `git`, `cmake`, `g++` (C++17), and `make`.

### Step 2: Clone Geant4 v11.4.1

```bash
cd $BASE
git clone --branch v11.4.1 --depth 1 \
    https://github.com/Geant4/geant4.git geant4-v11.4.1
```

### Step 3: Configure Geant4

```bash
cmake \
    -S $BASE/geant4-v11.4.1 \
    -B $BASE/geant4-v11.4.1-build \
    -DCMAKE_INSTALL_PREFIX=$BASE/geant4-v11.4.1-install \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_STANDARD=17 \
    -DGEANT4_BUILD_MULTITHREADED=ON \
    -DGEANT4_INSTALL_DATA=ON
```

`GEANT4_INSTALL_DATA=ON` downloads the physics datasets (about 2 GB) during the build, so you need an internet connection. To enable the OpenGL viewer, add `-DGEANT4_USE_OPENGL_X11=ON` (Linux) or `-DGEANT4_USE_QT=ON` (requires Qt).

### Step 4: Build and install Geant4

```bash
cmake --build   $BASE/geant4-v11.4.1-build -j8
cmake --install $BASE/geant4-v11.4.1-build
```

This takes roughly 20–60 minutes. Set `-j` to about the number of CPU cores you have.

### Step 5: Validate Geant4

```bash
source $BASE/geant4-v11.4.1-install/bin/geant4.sh
geant4-config --version                          # should print 11.4.1
find $BASE/geant4-v11.4.1-install -name Geant4Config.cmake
```

Note the directory that `find` prints. Passes as `Geant4_DIR` in Step 7.

### Step 6: Clone G4CMP and check out the tested release

```bash
cd $BASE
git clone https://github.com/G4CMP/G4CMP.git
cd $BASE/G4CMP
git fetch --all --tags
git checkout g4cmp-V10-05-00
git describe --tags --always                     # should print g4cmp-V10-05-00
```

Don't use `--depth 1` here. A shallow clone may not include the release tags.

### Step 7: Configure G4CMP

Set `Geant4_DIR` to the directory containing `Geant4Config.cmake` from Step 5:

```bash
cmake \
    -S $BASE/G4CMP \
    -B $BASE/G4CMP-build \
    -DCMAKE_INSTALL_PREFIX=$BASE/G4CMP-install \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_STANDARD=17 \
    -DGeant4_DIR=$BASE/geant4-v11.4.1-install/lib/Geant4-11.4.1 \
    -DINSTALL_EXAMPLES=ON
```

### Step 8: Build and install G4CMP

```bash
cmake --build   $BASE/G4CMP-build -j8
cmake --install $BASE/G4CMP-build
```

### Step 9: Load and validate

```bash
source $BASE/geant4-v11.4.1-install/bin/geant4.sh
source $BASE/G4CMP-install/share/G4CMP/g4cmp_env.sh

echo "$G4CMPINSTALL"     # G4CMP install directory
echo "$G4CMPLIB"         # G4CMP library directory
echo "$G4LATTICEDATA"    # crystal configuration files (CrystalMaps)
ls "$G4CMPLIB"           # should list libG4cmp
```

If all three variables print paths and the library is listed, the installation worked.

### Environment script (every new terminal)

Both setup scripts must be sourced in every new terminal before building or running. Save this as `setup_env.sh` at the top of the repository:

```bash
#!/bin/bash
export BASE=$HOME
source $BASE/geant4-v11.4.1-install/bin/geant4.sh
source $BASE/G4CMP-install/share/G4CMP/g4cmp_env.sh
```

Then run `source setup_env.sh` each session.

---

## 2. Building this simulation

```bash
source setup_env.sh
cd $BASE
git clone <this-repo-url> tesseract-g4cmp

cmake \
    -S $BASE/tesseract-g4cmp \
    -B $BASE/tesseract-g4cmp-build \
    -DCMAKE_INSTALL_PREFIX=$BASE/tesseract-g4cmp-install \
    -DCMAKE_CXX_STANDARD=17
cmake --build $BASE/tesseract-g4cmp-build -j8
```

The executable g4cmpQuasiparticle.cc appears in `tesseract-g4cmp-build/`.

---

## 3. Running on your own computer

A Geant4 simulation is controlled by a **macro**. A minimal macro example:

```
# example.mac
/control/verbose 1
/run/verbose 1
/run/initialize

/g4cmp/phononBounces 10000          # bounce cap per phonon
/g4cmp/temperature 0.05 K

/gps/pos/centre 0 0 -499 um         # source position
/run/beamOn 10                      # number of events
```

Run it in **batch mode** (no visualization) by passing the macro on the command line:

```bash
source setup_env.sh
cd $BASE/tesseract-g4cmp-build
./g4cmpQuasiparticle.cc example.mac
```

Or start an **interactive session** and run the macro from the Geant4 prompt, which is useful with visualization:

```bash
./g4cmpQuasiparticle.cc
```
```
/control/execute example.mac
```

Type `exit` to leave the session.

### Part 1 and Part 2 macros

The simulation is split into two stages, each with its own macro:

- **Part 1 (Si → Al): `TESSERACT_recoil_3eV_batch.mac`.** Launches 3 eV recoils at a chosen source position and follows phonon transport through the silicon. Phonons absorbed in the Al fins are handled by G4CMP's Kaplan film model. For each event it records the QP energy created in the fins (with channel, position, and time) and the energy absorbed directly in the W TES (with time). Depends on the surface coefficients T (Si–Al transmission), W (Si–W absorption), and S (specularity), set in DetectorConstruction.cc or when sending in the macro.
- **Part 2 (Al → W): `TESSERACT_QP.mac`.** Launches QPs at fixed positions in a single Al fin and records which ones reach the W TES and their arrival delays. Depends only on the Al–W QP absorption P, set before running:
  ```bash
  TESSERACT_ALW_QP_ABS=0.6 ./g4cmpQuasiparticle.cc TESSERACT_QP.mac
  ```

### Output size

Saving every step produces large files. Use `/tesseract/output/phononStepStride` and `/tesseract/output/qpStepStride` to save every Nth step, or save only what you need, before running many events.

### More G4CMP examples

General G4CMP examples (phonon transport, charge transport, quasiparticle propagation, and sensor geometries) are in the `examples/` folder of the [G4CMP GitHub repository](https://github.com/G4CMP/G4CMP/tree/master/examples). Each example has its own README explaining how to build and run it. Because G4CMP was configured with `-DINSTALL_EXAMPLES=ON` in Step 7, the examples are also built as part of the installation.

The quasiparticle tutorial (`examples/quasiparticle`) is a good introduction to the BogoliubovQP processes, superconducting lattice parameters, and boundary definitions used in Part 2 of this simulation.

---

## 4. Running at NERSC (Perlmutter)

The full parameter scans (525 Part 1 settings × 16 source positions) are too large to run on a laptop. Each setting at each position is an independent run, so they parallelize well.

### One-time setup

Log in:
```bash
ssh <username>@perlmutter.nersc.gov
```

Load a compiler and CMake, then follow Section 1 with `BASE` set to a directory in `$HOME` or your project space:

```bash
module load PrgEnv-gnu cmake
export BASE=$HOME/g4
```

Build on a login node. Geant4 takes a while, so `-j8` is a reasonable limit there.

On NERSC, add the module loads to `setup_env.sh` so they're applied in every session and job:

```bash
module load PrgEnv-gnu cmake
export BASE=$HOME/g4
source $BASE/geant4-v11.4.1-install/bin/geant4.sh
source $BASE/G4CMP-install/share/G4CMP/g4cmp_env.sh
```

### Where to put files

- **Installs and code:** `$HOME` or `/global/cfs/cdirs/<project>` (persistent)
- **Simulation output:** `$SCRATCH` (fast and large, but **files not accessed for 8 weeks are purged**, so copy finished results elsewhere)

### Pilot job

Run a small test in the `debug` queue first, to confirm the environment works and to measure how long one run takes.

`test_job.sh`:
```bash
#!/bin/bash
#SBATCH -A <account>
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -t 00:30:00
#SBATCH -N 1
#SBATCH -J g4cmp_test
#SBATCH -o logs/%x_%j.out

source $HOME/tesseract-g4cmp/setup_env.sh
cd $SCRATCH/g4cmp_runs
srun -n 1 $BASE/tesseract-g4cmp-build/g4cmpQuasiparticle.cc <run-macro>.mac
```

```bash
mkdir -p logs $SCRATCH/g4cmp_runs
sbatch test_job.sh
squeue -u $USER          # check status
```

### Full parameter scan on one node

A Perlmutter CPU node has 128 physical cores. The most efficient way to run thousands of independent single-core simulations is to request one whole node and keep all 128 cores busy, starting a new run as soon as one finishes. GNU `parallel` handles this.

First, write one line per run in `runs.txt` (setting, then source position):
```
T0.28_W0.2_S0.6 -1250 -1250
T0.28_W0.2_S0.6 -1250 1250
...
```

`scan_job.sh`:
```bash
#!/bin/bash
#SBATCH -A <account>
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N 1
#SBATCH -t 24:00:00
#SBATCH -J part1_scan
#SBATCH -o logs/%x_%j.out

source $HOME/tesseract-g4cmp/setup_env.sh
module load parallel
export G4FORCENUMBEROFTHREADS=1     # one thread per run; parallel provides the concurrency

SCANDIR=$SCRATCH/p1_scan
mkdir -p $SCANDIR

run_one() {
    setting=\$1; x=\$2; y=\$3
    outdir=$$SCANDIR/$$setting/x$${x}_y$${y}
    mkdir -p "$$outdir" && cd "$$outdir" || return 1
    [ -f DONE ] && return 0                         # skip runs that already finished
    <command that runs one setting at position (x, y)> > run.log 2>&1 \
        && touch DONE
}
export -f run_one
export SCANDIR

parallel -j 128 --colsep ' ' \
    --joblog $SCANDIR/joblog.txt --resume \
    run_one {1} {2} {3} :::: runs.txt
```

```bash
sbatch scan_job.sh
```

- `-j 128` runs one simulation per physical core. When a run finishes, the next line of `runs.txt` starts immediately.
- `G4FORCENUMBEROFTHREADS=1` stops each Geant4 process from starting its own worker threads, which would oversubscribe the node.
- If the job hits its time limit, resubmit the same script. `--resume` and the `DONE` markers skip completed runs.
- The `regular` queue allows up to 48 hours. If the scan needs more, split `runs.txt` into chunks and submit one node per chunk.
- Before analysis, check that every run finished: count the `DONE` files and compare with the number of lines in `runs.txt`, and check `joblog.txt` for nonzero exit codes.

### Copying results

To copy results from a remote machine to your own computer, run `rsync` from your computer:

```bash
rsync -avP <username>@<remote-host>:<remote-path>/ <local-path>/
```

`-a` keeps file structure and timestamps, `-v` lists files as they copy, and `-P` shows progress and lets an interrupted transfer resume where it stopped. At NERSC, use the data transfer nodes (`dtn01.nersc.gov`) for large transfers rather than the login nodes. Note that `$SCRATCH` won't expand on your own computer, so run `echo $SCRATCH` on the remote machine and paste the full path.

---

## 5. Analysis

Example analysis notebooks are in the `AnalysisTools/` folder.

---

## Troubleshooting

- **`Could not find a package configuration file provided by "Geant4"`:** `Geant4_DIR` is wrong. Use the directory printed by the `find` command in Step 5.
- **`G4LATTICEDATA` is empty or crystal files aren't found:** you didn't source `g4cmp_env.sh` in this terminal.
- **Missing Geant4 data errors at runtime:** you didn't source `geant4.sh`, or the data download in Step 4 failed. Rerun the build with an internet connection.
- **No QPs reach the tungsten:** G4CMP diffuses QPs only in 2D (the XY plane). QPs must be created at a z-position inside the film that the tungsten occupies.
- **Simulation never finishes:** check that phonons have a loss channel and that the bounce cap is set. With no absorption anywhere and no cap, phonons can bounce indefinitely.

## References

- G4CMP: M. H. Kelsey *et al.*, Nucl. Instrum. Methods Phys. Res. A **1055**, 168473 (2023); https://github.com/G4CMP/G4CMP
- Geant4: https://geant4.web.cern.ch
- Measured device: R. Anthony-Petersen *et al.*, arXiv:2410.16510
- NERSC Perlmutter documentation: https://docs.nersc.gov
