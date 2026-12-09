# TESSERACT G4CMP Simulations

G4CMP model of a two-channel TESSERACT sensor: a 10 × 10 × 1 mm³ Si absorber with two channels of 25 QETs each. This README covers installing Geant4/G4CMP, building the simulation, and running it on a local machine or on NERSC. For more information on simulation specifics, check out `TESSERACT_G4CMP_Overview.pdf`.

**Tested versions:** Geant4 v11.4.1, G4CMP commit `6d3985b2f1b6b776930f42b37b79fef173c74962` (G4CMP-662 branch), CMake ≥ 3.16, C++17.

The G4CMP-662 branch contains a revised walk-on-spheres quasiparticle transport that removes a geometric bias toward the large-area portions of the detector. All final results used this commit. Release tags such as `g4cmp-V10-05-00` do not include this change and will not reproduce the results in `TESSERACT_G4CMP_Overview.pdf`.

A prebuilt Docker image with exactly these versions is available as `kaelaniadcock/tesseract-g4cmp:geant4-11.4.1-g4cmp-6d3985b2-amd64`. It was used for the NERSC scans (see Section 4).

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

### Step 6: Clone G4CMP and check out the tested commit

```bash
cd $BASE
git clone https://github.com/G4CMP/G4CMP.git
cd $BASE/G4CMP
git fetch --all --tags
git checkout 6d3985b2f1b6b776930f42b37b79fef173c74962
git rev-parse HEAD                               # should print 6d3985b2f1b6b776930f42b37b79fef173c74962
```

Don't use `--depth 1` here. A shallow clone may not include the tested commit.

<!-- TODO: confirm 6d3985b2 is reachable from the main G4CMP repo. If the G4CMP-662 branch lives on a fork or unmerged branch, give its URL/branch name here. -->

### Step 7: Configure G4CMP

Set `Geant4_DIR` to the directory containing `Geant4Config.cmake` from Step 5:

```bash
cmake \
    -S $BASE/G4CMP \
    -B $BASE/G4CMP-build \
    -DCMAKE_INSTALL_PREFIX=$BASE/G4CMP-install \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_STANDARD=17 \
    -DGeant4_DIR=$BASE/geant4-v11.4.1-install/lib/cmake/Geant4 \
    -DINSTALL_EXAMPLES=ON
```

On some Linux systems Geant4 installs into `lib64/` instead of `lib/`. If CMake can't find Geant4, use the path from Step 5.

<!-- TODO: verify INSTALL_EXAMPLES is the correct CMake option name at this G4CMP commit -->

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

The executable `g4cmpQuasiparticle` appears in `tesseract-g4cmp-build/`. (`g4cmpQuasiparticle.cc` is the source file, not the program.)

### Part 1 and Part 2 need different builds

Part 1 kills QPs before they are tracked. This is set at compile time, not in a macro:

```cpp
// QuasiparticleActionInitialization.cc, line 23
constexpr G4bool kKillQuasiparticlesBeforeTracking = true;
```

Leave this `true` for Part 1. For Part 2, set it to `false` and rebuild. A Part 1 build will run the Part 2 macro without errors but will not track any QPs. To avoid rebuilding each time, you can keep two build directories (for example `tesseract-g4cmp-build-p1` and `tesseract-g4cmp-build-p2`).

---

## 3. Running on your own computer

A Geant4 simulation is controlled by a **macro**. A minimal macro example:

```
# example.mac
/control/verbose 1
/run/verbose 1
/run/initialize

/g4cmp/phononBounces 10000                # bounce cap per phonon
/g4cmp/temperature 0.05 K

/tesseract/source/position 0 0 -499 um    # source position
/run/beamOn 10                            # number of events
```

<!-- TODO: confirm /g4cmp/temperature exists at this G4CMP commit, and confirm the argument format of /tesseract/source/position -->

Source positions are set with the simulation's own `/tesseract/source/...` commands, not with `/gps/`. To randomize the recoil location instead of using a fixed position, use `/tesseract/source/randomize`. <!-- TODO: add argument format -->

Run it in **batch mode** (no visualization) by passing the macro on the command line:

```bash
source setup_env.sh
cd $BASE/tesseract-g4cmp-build
./g4cmpQuasiparticle example.mac
```

Or start an **interactive session** and run the macro from the Geant4 prompt, which is useful with visualization:

```bash
./g4cmpQuasiparticle
```
```
/control/execute example.mac
```

Type `exit` to leave the session.

### Runtime configuration (environment variables)

Geometry, film model, and surface and QP parameters are read from environment variables when the program starts. Set them on the command line or `export` them before running.

| Variable | Sets | Default | Final scans |
|---|---|---|---|
| `TESSERACT_GEOMETRY` | Detector geometry | <!-- TODO --> | `full` |
| `TESSERACT_FILM_MODEL` | Phonon absorption model in the Al fins | <!-- TODO --> | `kaplan` |
| `TESSERACT_SIAL_TRANS` | T: Si–Al phonon transmission | <!-- TODO --> | scanned |
| `TESSERACT_SIW_ABS` | W: Si–W phonon absorption | <!-- TODO --> | scanned |
| `TESSERACT_SPEC_FACES` | S on the top and bottom faces | <!-- TODO --> | scanned (equal to sides) |
| `TESSERACT_SPEC_SIDES` | S on the side walls | <!-- TODO --> | scanned (equal to faces) |
| `TESSERACT_QP_MODE` | QP preset: physical tungsten, or `uniformity` | physical (`kTrueTungsten`) | physical |
| `TESSERACT_ALW_QP_ABS` | P: Al–W QP absorption (physical preset only) | <!-- TODO --> | scanned in Part 2 |

**Uniformity test.** `TESSERACT_QP_MODE=uniformity` selects the `kUniformityTest` preset. This gives tungsten the same QP gap and transport parameters as aluminum and lets QPs cross the Al–W interface freely, so W is indistinguishable from Al. QP death locations should then be uniform. This was used to validate the G4CMP-662 transport. `TESSERACT_ALW_QP_ABS` has no effect in this mode.

### Part 1 and Part 2 macros

The simulation is split into two stages, each with its own macro and build (see Section 2):

- **Part 1 (Si → Al): `TESSERACT_recoil_3eV_batch.mac`.** Launches 3 eV recoils at a chosen source position and follows phonon transport through the silicon. Phonons absorbed in the Al fins are handled by G4CMP's Kaplan film model. For each event it records the QP energy created in the fins (with channel, position, and time) and the energy absorbed directly in the W TES (with time). Depends on the surface coefficients T (Si–Al transmission), W (Si–W absorption), and S (specularity), set through the environment variables above:
  ```bash
  TESSERACT_GEOMETRY=full TESSERACT_FILM_MODEL=kaplan \
  TESSERACT_SIAL_TRANS=0.31 TESSERACT_SIW_ABS=0.8 \
  TESSERACT_SPEC_FACES=0.6 TESSERACT_SPEC_SIDES=0.6 \
      ./g4cmpQuasiparticle TESSERACT_recoil_3eV_batch.mac
  ```
- **Part 2 (Al → W): `TESSERACT_QP.mac`.** Launches QPs at fixed positions in a single Al fin and records which ones reach the W TES and their arrival delays. Depends only on the Al–W QP absorption P, set before running:
  ```bash
  TESSERACT_ALW_QP_ABS=0.6 ./g4cmpQuasiparticle TESSERACT_QP.mac
  ```

<!-- TODO: confirm whether Part 2 also needs TESSERACT_GEOMETRY=full -->

### Output size

Saving every step produces large files. Use `/tesseract/output/phononStepStride` and `/tesseract/output/qpStepStride` to save every Nth step, or save only what you need, before running many events. The production scans turn step output off entirely (`writeTrackSteps false`) and use only `TESSERACTEventSummary.csv` (see Section 5).

### More G4CMP examples

General G4CMP examples (phonon transport, charge transport, quasiparticle propagation, and sensor geometries) are in the `examples/` folder of the [G4CMP GitHub repository](https://github.com/G4CMP/G4CMP/tree/master/examples). Each example has its own README explaining how to build and run it. Because G4CMP was configured with `-DINSTALL_EXAMPLES=ON` in Step 7, the examples are also built as part of the installation.

The quasiparticle tutorial (`examples/quasiparticle`) is a good introduction to the BogoliubovQP processes, superconducting lattice parameters, and boundary definitions used in Part 2 of this simulation.

---

## 4. Running at NERSC (Perlmutter)

The full parameter scans (525 Part 1 settings × 16 source positions) are too large to run on a laptop. Each setting at each position is an independent run, so they parallelize well.

The final scans were run inside the Docker image through Shifter, as Slurm job arrays. This is the recommended method because it pins the exact Geant4 and G4CMP build. A native build with GNU `parallel` is described afterward as an alternative.

Log in:
```bash
ssh <username>@perlmutter.nersc.gov
```

### Where to put files

- **Installs and code:** `$HOME` or `/global/cfs/cdirs/<project>` (persistent)
- **Simulation output:** `$SCRATCH` (fast and large, but **files not accessed for 8 weeks are purged**, so copy finished results elsewhere)

### Recommended: Shifter container and job arrays

Pull the image once:

```bash
shifterimg pull kaelaniadcock/tesseract-g4cmp:geant4-11.4.1-g4cmp-6d3985b2-amd64
```

Clone this repository to `$HOME/g4/tesseract-g4cmp`. <!-- TODO: state whether the simulation is built inside the image or from the clone, and give the build command if needed -->

The scan has three pieces. `make_tasks.sh` writes the task list, with one line per (setting, source position). `run_task.sh` runs a single task: it sets the `TESSERACT_*` variables, writes the macro, and runs `g4cmpQuasiparticle` with `writeTrackSteps false`. `scan.sbatch` is a Slurm job array in which each array element runs a slice of the task list inside the Shifter image, using `xargs -P` to keep every core busy. `scan.sbatch` sources the Geant4, G4CMP, and repository setup scripts itself.

```bash
cd $HOME/g4/tesseract-g4cmp
./make_tasks.sh
sbatch scan.sbatch
```

<!-- TODO: confirm where make_tasks.sh writes the task list and whether scan.sbatch needs --array=... on the command line -->

**Note:** as shipped, `make_tasks.sh` reproduces an earlier scan with 5 T × 6 W × 6 S = 180 settings at a 5 × 5 × 7 = 175-point grid. The final analysis used 525 settings at a 4 × 4 grid with x, y ∈ {−3750, −1250, 1250, 3750} µm and z = −499 µm, 10 events per location, and a bounce cap of 10⁴ (output directory `p1_4x4_cap10000`). Edit the grid in `make_tasks.sh` to reproduce the final scan. <!-- TODO: update make_tasks.sh or add a flag for the final grid -->

The repository also contains an entrypoint script that the Dockerfile does not use (there is no `COPY` or `ENTRYPOINT` for it). It isn't needed with `scan.sbatch`. <!-- TODO: remove it, or wire it into the Dockerfile -->

### Alternative: native build

#### One-time setup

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

With `BASE=$HOME/g4`, Section 2 clones the repository to `$HOME/g4/tesseract-g4cmp`, which is the path the job scripts below use.

#### Pilot job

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

source $HOME/g4/tesseract-g4cmp/setup_env.sh
cd $SCRATCH/g4cmp_runs
srun -n 1 $BASE/tesseract-g4cmp-build/g4cmpQuasiparticle <run-macro>.mac
```

```bash
mkdir -p logs $SCRATCH/g4cmp_runs
sbatch test_job.sh
squeue -u $USER          # check status
```

#### Full parameter scan on one node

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

source $HOME/g4/tesseract-g4cmp/setup_env.sh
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

<!-- TODO: replace the placeholder with the real run command: set the TESSERACT_* variables from $setting, write a macro with /tesseract/source/position $x $y -499 um, and run $BASE/tesseract-g4cmp-build/g4cmpQuasiparticle on it (run_task.sh already does this and could be called here) -->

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

The analysis tools expect different outputs. The scan pipeline (`run_task.sh` and the final notebook) uses `TESSERACTEventSummary.csv`, with step output turned off. `combine_grid.py` reads per-step track CSVs, so runs meant for it must have `writeTrackSteps` enabled. In `combine_grid.py`, `CAP` is set to 2500. Change it to 10000 to match the final runs, or the `at_cap` flag will be wrong. (`GAP` in that script is unused.)

The helper scripts `probscan.sh`, `rerun_grid.sh`, and `status.sh` are personal macOS tools. They hardcode paths under `/Users/darkmatter/...` and the macOS system Python, and `status.sh` uses the macOS-only `stat -f`. To use them elsewhere, replace the paths with `$BASE`, call `python3`, and use `stat -c` on Linux. The reference numbers printed by `probscan.sh` (baseline 73.5, measured 28.92) are from an earlier analysis.

---

## Troubleshooting

- **`Could not find a package configuration file provided by "Geant4"`:** `Geant4_DIR` is wrong. Use the directory printed by the `find` command in Step 5.
- **`G4LATTICEDATA` is empty or crystal files aren't found:** you didn't source `g4cmp_env.sh` in this terminal.
- **Missing Geant4 data errors at runtime:** you didn't source `geant4.sh`, or the data download in Step 4 failed. Rerun the build with an internet connection.
- **No QPs reach the tungsten:** G4CMP diffuses QPs only in 2D (the XY plane). QPs must be created at a z-position inside the film that the tungsten occupies.
- **Part 2 runs but no QPs are tracked:** the build still has `kKillQuasiparticlesBeforeTracking = true`. Set it to `false` and rebuild (Section 2).
- **NERSC jobs fail immediately with missing files:** the path to `setup_env.sh` in the job script doesn't match where you cloned the repository. With `BASE=$HOME/g4`, it is `$HOME/g4/tesseract-g4cmp/setup_env.sh`.
- **Results differ from `TESSERACT_G4CMP_Overview.pdf`:** check that G4CMP is at commit `6d3985b2` (G4CMP-662 branch) and not a release tag.
- **Simulation never finishes:** check that phonons have a loss channel and that the bounce cap is set. With no absorption anywhere and no cap, phonons can bounce indefinitely.

## References

- G4CMP: M. H. Kelsey *et al.*, Nucl. Instrum. Methods Phys. Res. A **1055**, 168473 (2023); https://github.com/G4CMP/G4CMP
- Geant4: https://geant4.web.cern.ch
- Measured device: R. Anthony-Petersen *et al.*, arXiv:2410.16510
- TESSERACT dark matter limits: T. K. Bui *et al.* (TESSERACT Collaboration), arXiv:2503.03683
- NERSC Perlmutter documentation: https://docs.nersc.gov
