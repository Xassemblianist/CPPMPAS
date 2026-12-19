# Run and verify the RG forecast

RG is a two-hour real-data forecast on the global 240 km `x1.10242` mesh with the `mesoscale_reference` physics
suite. This guide uses CPPMPAS 1.2.0, the CPU FP64 build and the published MPAS-Atmosphere v8.4.2 inputs and
outputs. Sections at the end cover the GPU, several MPI ranks and the FP32 build.
[RG reference release](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg-004)

## Get the inputs

Run the commands from the CPPMPAS repository root in Bash. You need a C++20 compiler, CMake 3.24 or later,
NetCDF-C development files, and Python 3 with `netCDF4` and `numpy`. The download script uses GitHub CLI (`gh`),
`curl`, `tar`, `zstd` and `sha256sum`. Authenticate GitHub CLI before fetching the releases.

```bash
data="$PWD/../cppmpas-test-data"
tag=mpas842-dbl-rg-004
ci/data.sh fetch common "$data/download-common"
ci/data.sh extract common "$data/download-common" "$data"
ci/data.sh fetch "$tag" "$data/download-$tag"
ci/data.sh extract "$tag" "$data/download-$tag" "$data"
ref="$data/refs/$tag/RG"
```

`ci/data.sh` verifies the downloads against `ci/data.tsv` and checks the extracted reference against its own
checksums. RG supplies the starting state, namelist, stream definitions and reference outputs. The common inputs
provide `mpasbuild/tables` for `--tables` and `rrtmg` for `--rrtmg`. The latter contains `rrtmg_lw_tables.bin`
and `rrtmg_sw_tables.bin`. [Download manifest](../ci/data.tsv)

## Build and run

The CMake paths also let CTest find RG if you run the step check below.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCPPMPAS_REFS_DIR="$data/refs" \
  -DCPPMPAS_MPAS_TABLES="$data/mpasbuild/tables" \
  -DCPPMPAS_CPPWRF_RRTMG="$data/rrtmg"
cmake --build build --parallel
```

Use a fresh output directory. The command uses the same model arguments as `dycore_run_RG_streams`, with shell
paths substituted for the CMake variables. Keep the stream lists beside `streams.atmosphere`. With `--streams`,
the namelist supplies the run duration. The ordered scalar names come from the namelist's active packages.
`--every 0` disables the extra per-step files. [CTest recipes](../tests/CMakeLists.txt) · [CLI usage](../tools/cppmpas.cpp)

```bash
out="$PWD/build/test_work/dycore_RG_streams"
mkdir -p "$out"
build/cppmpas run "$ref/init/x1.10242.init.nc" "$out" \
  --namelist "$ref/forecast/namelist.atmosphere" \
  --streams "$ref/forecast/streams.atmosphere" \
  --scalars qv,qc,qr,qi,qs,qg --every 0 \
  --tables "$data/mpasbuild/tables" --rrtmg "$data/rrtmg"
```

RG uses WSM6. For a case with either Thompson scheme, pass `--thompson` with that reference run's Thompson table
directory. For limited-area or surface-update runs, use `--lbc-dir` or `--sfc-dir` when the files are stored outside
the streams file's directory. [CLI usage](../tools/cppmpas.cpp)

## Compare with MPAS

The comparison pairs NetCDF files by name and compares values and metadata at tolerance 0, skipping only the
value of the random `file_id` attribute. Expect `SAME 5 file(s), 702 variable(s)`. Check `restart_timestamp`
separately. A matching `cmp` produces no output.

```bash
python3 -I tools/mpas_compare.py "$ref/forecast" "$out"
cmp "$ref/forecast/restart_timestamp" "$out/restart_timestamp"
```

## Run the step check

`dycore_run_RG` tests the same case with a separate steps namelist. Its model command is quoted below.
`DYCORE_RG_LONG_LIST` is assembled in CMake from the fields checked in the forecast and restart snapshots.
[CTest step recipe](../tests/CMakeLists.txt)

```cmake
'${EXE}' run '${REF_RG}/init/x1.10242.init.nc' '${W}/dycore_RG' --namelist '${REF_RG}/steps/namelist.atmosphere' --scalars qv,qc,qr,qi,qs,qg --steps 12 --write-at 6,7,12 --write-fields ${DYCORE_RG_LONG_LIST} --tables '${CPPMPAS_MPAS_TABLES}' --rrtmg '${CPPMPAS_CPPWRF_RRTMG}'
```

CTest expands those paths and the field list. `dycore_RG_mpas_compare` uses `tools/mpas_compare.py` to compare
the 11 reference step files, steps 0 through 10. It expects 165 compared variables across those files.

```bash
ctest --test-dir build --output-on-failure -R '^(dycore_run_RG|dycore_RG_mpas_compare)$'
```

## Run on the GPU

The CUDA build needs NVIDIA CUDA Toolkit 12.1 or later. `cppmpas_gpu run` takes the same arguments as
`cppmpas run`, and its output is compared with the same reference in the same way. This is the command of
`gpu_dycore_run_RG_streams`. [CTest recipes](../tests/CMakeLists.txt)

```bash
cmake -S . -B build-cuda -DCMAKE_BUILD_TYPE=Release -DCPPMPAS_ENABLE_CUDA=ON \
  -DCPPMPAS_REFS_DIR="$data/refs" \
  -DCPPMPAS_MPAS_TABLES="$data/mpasbuild/tables" \
  -DCPPMPAS_CPPWRF_RRTMG="$data/rrtmg"
cmake --build build-cuda --parallel
build-cuda/cppmpas_gpu device

gout="$PWD/build-cuda/test_work/gpu_dycore_RG_streams"
mkdir -p "$gout"
build-cuda/cppmpas_gpu run "$ref/init/x1.10242.init.nc" "$gout" \
  --namelist "$ref/forecast/namelist.atmosphere" \
  --streams "$ref/forecast/streams.atmosphere" \
  --scalars qv,qc,qr,qi,qs,qg --every 0 \
  --tables "$data/mpasbuild/tables" --rrtmg "$data/rrtmg"
python3 -I tools/mpas_compare.py "$ref/forecast" "$gout"
cmp "$ref/forecast/restart_timestamp" "$gout/restart_timestamp"
```

Expect the same `SAME 5 file(s), 702 variable(s)`.

**Known issue: sandboxed container runtimes.** Under a sandboxed runtime such as gVisor, one `cudaMallocManaged` of
2 GiB or more can hang; RRTMG's chunk buffers reach that size on a GPU with about 20 GB or more free. Set
`export CPPMPAS_RRTMG_CHUNK=1024` before the run. The chunk only groups columns into launches, so the results are
unchanged (bit-identical).

**Known issue: nvcc 13.0 with g++ 13 as the host compiler.** With CUDA 13.0.88 and g++ 13.3 (for example
Kaggle's image), the CUDA unit of the Noah LSM initialization fails to compile in libstdc++'s iterator concepts.
Configure with an older host compiler, for example `-DCMAKE_CUDA_HOST_COMPILER=g++-12`.

## Run on several MPI ranks

Configure with `-DCPPMPAS_MPI=ON` to build `cppmpas_mpi`. A run on N ranks is compared with MPAS's own run on N
ranks, because MPAS's results depend on the rank count and partition. Use one rank without `--partition`
or two or four ranks with the reference partition.
Fetch `mpas842-dbl-rgp4-001` as above for RG on 4 ranks, then run its tests. [MPI test recipes](../tests/mpi.cmake)

```bash
ctest --test-dir build --output-on-failure -R '^mpi_dycore_.*RGP4'
```

`cppmpas_mpi run` takes `--partition` with the partition file of the reference
(`package/x1.10242.graph.info.part.4` in the RGP4 archive). [Limits on several ranks](STATUS.md)

## Run the FP32 build

The FP32 build is compared with MPAS built with `PRECISION=single`, so it needs the single-precision reference of
RG. `CPPMPAS_FP32` is on by default, so the build above already made `build/cppmpas_fp32`. It takes the same
arguments as `cppmpas run`. This is the command of `fp32_dycore_run_RG_streams`.
[FP32 test recipes](../tests/fp32.cmake)

```bash
tag32=mpas842-sgl-rg-002
ci/data.sh fetch "$tag32" "$data/download-$tag32"
ci/data.sh extract "$tag32" "$data/download-$tag32" "$data"
ref32="$data/refs/$tag32/RG"
out32="$PWD/build/test_work/fp32_dycore_RG_streams"
mkdir -p "$out32"
build/cppmpas_fp32 run "$ref32/init/x1.10242.init.nc" "$out32" \
  --namelist "$ref32/forecast/namelist.atmosphere" \
  --streams "$ref32/forecast/streams.atmosphere" \
  --scalars qv,qc,qr,qi,qs,qg --every 0 \
  --tables "$data/mpasbuild/tables" --rrtmg "$data/rrtmg"
python3 -I tools/mpas_compare.py "$ref32/forecast" "$out32"
```

Expect `SAME 5 file(s), 702 variable(s)`. The FP32 build reads the float RRTMG tables from the same `--rrtmg`
directory. On CUDA, `build-cuda/cppmpas_fp32_gpu` takes the same arguments. Both examples use one rank.
With MPI enabled, use `cppmpas_fp32_mpi` or `cppmpas_fp32_mpi_gpu` for RG on two or four ranks.
See [FP32 limits](VERIFICATION.md#fp32) for configurations with FP64 references alone.
