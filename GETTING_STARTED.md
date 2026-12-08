# Getting started with LISFLOOD-FP 8.3

This guide takes you from the downloaded release to a first flood simulation on
the GPU in about 15 minutes. Inputs, parameter-file keywords and outputs are
those of LISFLOOD-FP 8.2. Only the choice of GPU back end is new.

LISFLOOD-FP 8.3 runs its GPU solvers on NVIDIA GPUs (CUDA) and runs FV1 on
Apple GPUs (Metal). Everything else runs on the CPU.

## 1. Get the code

Download `LISFLOOD-FP-8.3.zip` from https://doi.org/10.5281/zenodo.13121119
and unzip it, or clone this repository:

```bash
git clone https://github.com/ihaseeburrehman/LISFLOOD-FP-8.3.git
```

All commands below are run in that folder.

## 2. Build

### Linux with an NVIDIA GPU

You need:

- a C++14 compiler (tested with GCC 8.5);
- CUDA 11.4 or later (tested with 12.6);
- NetCDF;
- CMake.

On a cluster, load them as modules, for example
`module load cuda/12.6 netcdf4/4.9.3 cmake/3.28.3`.

Set `CMAKE_CUDA_ARCHITECTURES` to your GPU, for example 70 for a V100, 80 for
an A100 or 90 for an H100:

```bash
cmake -S source -B build -DCMAKE_BUILD_TYPE=Release -D_CONFIG=$PWD/config.float.cmake -DCMAKE_CUDA_ARCHITECTURES=80
```

```bash
cmake --build build -j 16
```

### Mac with Apple silicon (M1 or later)

Install Xcode with its command-line tools, then the libraries:

```bash
brew install cmake libomp netcdf
```

```bash
cmake -S source -B build -DCMAKE_BUILD_TYPE=Release -D_CONFIG=$PWD/config.float.cmake -DOpenMP_CXX_FLAGS="-Xclang -fopenmp -I/opt/homebrew/opt/libomp/include" -DOpenMP_C_FLAGS="-Xclang -fopenmp -I/opt/homebrew/opt/libomp/include" -DOpenMP_CXX_LIB_NAMES=omp -DOpenMP_C_LIB_NAMES=omp -DOpenMP_omp_LIBRARY=/opt/homebrew/opt/libomp/lib/libomp.dylib
```

```bash
cmake --build build -j 8 --target lisflood generateDG2DEM generateDG2start
```

The Mac build writes `metal_fv1_kernels.metallib` next to `build/lisflood`.
Keep the two files together.

## 3. Check the build

```bash
build/lisflood -version
```

This prints `LISFLOOD-FP 8.3` among its start-up lines. Then run the quick
test, which takes a few minutes. On NVIDIA:

```bash
tests/quick_test.sh build/lisflood
```

On a Mac:

```bash
GPU=metal tests/quick_test.sh build/lisflood
```

It runs four small test cases that come with the model and ends with
`QUICK TEST PASSED`.

## 4. Run your first simulation

The dam break in `paper/cases/dambreak` releases a 1 m column of water over a
dry, flat, frictionless bed. Its parameter file `dambreak.par` is:

```
resroot         r
DEMfile         dambreak.dem.asc
startfile       dambreak.start
fv1
fpfric          0.0
sim_time        60
initial_tstep   0.1
massint         10
saveint         20
```

| Keyword | Meaning |
|---|---|
| `resroot` | name prefix of the output files |
| `DEMfile` | terrain, ESRI ASCII grid |
| `startfile` | initial water depth, same grid |
| `fv1` | solver: also `fv2`, `dg2` or `acc` |
| `fpfric` | Manning's n of the floodplain |
| `sim_time` | simulated time, s |
| `initial_tstep` | first time step, s |
| `massint` | interval of the mass-balance log, s |
| `saveint` | interval of the output grids, s |

Run it from that folder. Use the path to your build, here `../../../build/lisflood`.

On an NVIDIA GPU:

```bash
../../../build/lisflood -cuda dambreak.par
```

On an Apple GPU:

```bash
../../../build/lisflood -metal dambreak.par
```

Instead of the option, you can add the line `cuda` or `metal` to the `.par`
file. Without either, the model runs on the CPU. On a Mac, FV1 runs on the
Apple GPU and the other solvers on the CPU. Add `-v` to see which device is
used, for example `Metal: Using GPU: Apple M1 Max`.

## 5. Read the results

The outputs are written next to the `.par` file. Grids are ESRI ASCII; open
them in QGIS or read them with `numpy.loadtxt(path, skiprows=6)`.

| File | Contents |
|---|---|
| `r-0000.wd`, `r-0001.wd`, … | water depth every `saveint` seconds, m |
| `r-0000.elev`, … | water surface elevation, m |
| `r.max` | maximum depth over the run, m |
| `r.mass` | mass balance every `massint` seconds |

## 6. Go further

- **Real cases.** `paper/cases/ea_test4` (UK Environment Agency benchmark 4)
  and `paper/cases/alzette` (July 2021 flood, 10.6 million cells) are complete
  examples with boundary conditions, rainfall and friction grids.
  `paper/README.md` reproduces every number and figure of the paper.
- **All keywords.** Rainfall, boundary conditions, friction grids and the other
  solvers are those of LISFLOOD-FP 8.2. The developers document them with case
  studies at https://www.seamlesswave.com/LISFLOOD8.0 and, for the adaptive
  solver, https://www.seamlesswave.com/Adaptive.
- **Full test suite.** See `tests/README.md`.

## Common problems

| Symptom | Fix |
|---|---|
| The CUDA build succeeds but runs fail | `CMAKE_CUDA_ARCHITECTURES` does not match your GPU (`nvidia-smi` shows the model): rebuild with the right number |
| `lisflood` fails to start with a library error on a cluster | a `LD_LIBRARY_PATH` set in `~/.bashrc` overrides the modules: run `unset LD_LIBRARY_PATH` and load the modules again |
| `metal` is ignored or the Metal kernels are not found on a Mac | keep `metal_fv1_kernels.metallib` in the same folder as `lisflood` |
