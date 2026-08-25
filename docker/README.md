# TESSERACT G4CMP Docker environment

This image pins the simulation environment to:

- Ubuntu 22.04
- Geant4 11.4.1 with its matching datasets
- G4CMP `g4cmp-V10-05-00`
- C++17

ROOT is not installed because the current TESSERACT executable does not link
against ROOT.  Add it only when an output or analysis component actually needs
it.

## Build the image

Install and start Docker Desktop.  From the repository's `docker` directory:

```bash
cd /Users/darkmatter/tesseract-g4cmp/docker
docker compose build
```

The default platform is `linux/amd64`, matching the previous QuIPS image.  On
an Apple Silicon Mac, a native test image can instead be built with:

```bash
DOCKER_PLATFORM=linux/arm64 docker compose build
```

Do not alternate architectures under the same image tag without rebuilding.
Use `docker image inspect tesseract-g4cmp:geant4-11.4.1-g4cmp-10.05` if you need
to check which architecture is currently present.

## Enter the container

```bash
docker compose run --rm tesseract
```

The entrypoint automatically loads both Geant4 and G4CMP.  Confirm them with:

```bash
geant4-config --version
echo "$G4CMPINSTALL"
echo "$G4LATTICEDATA"
```

The local repository is mounted read/write at:

```text
/tools/tesseract-g4cmp
```

A named Docker volume preserves the Linux build directory at:

```text
/tools/tesseract-g4cmp-build
```

## Configure and build the TESSERACT executable

Inside the container:

```bash
cmake \
  -S /tools/tesseract-g4cmp \
  -B /tools/tesseract-g4cmp-build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_STANDARD=17

cmake --build /tools/tesseract-g4cmp-build --parallel 2
```

## Run a macro

Inside the container:

```bash
cd /tools/tesseract-g4cmp-build

./g4cmpQuasiparticle \
  /tools/tesseract-g4cmp/G4Macros/TESSERACT_vis.mac
```

For production simulations, use a batch macro that ends with `/run/beamOn N`.
Files written anywhere under `/tools/tesseract-g4cmp` remain in the local Git
working tree.  Put generated files in a Git-ignored `output/` directory.

## Optional visualization on macOS

Batch simulations do not need a display.  To open the X11 OpenGL viewer from
Docker Desktop, install and start XQuartz, allow network-client connections,
and authorize the local Docker connection before entering the container:

```bash
xhost +localhost
```

The Compose file sends the container display to `host.docker.internal:0`.
Restrict or revoke the XQuartz authorization when visualization is finished.

## Stop or clean up

Leaving a `docker compose run --rm` shell removes that temporary container but
keeps the image and named build volume.  To remove the named build volume:

```bash
docker compose down --volumes
```

That command deletes the container-side TESSERACT build directory.  It does
not delete the source repository mounted from macOS.
