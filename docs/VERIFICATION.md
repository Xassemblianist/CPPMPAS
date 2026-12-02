# Verification at `b4a43b8`

## CUDA

The FP64 CUDA build at `b4a43b8` passed all 2,309 GPU tests, with reference comparisons at tolerance 0.
The run used one NVIDIA A100-SXM4-40GB (`sm_80`, compute capability 8.0) on a GCP VM, driver 590.48.01 and CUDA
13.0. The Release build used nvcc 13.0.48 and g++ 14. All 56 reference archives (49 small-mesh, 7 large-mesh)
passed their checksum checks.

| CTest group | GPU tests passed | CPU fixtures passed |
| --- | ---: | ---: |
| Device and backend checks | 6 / 6 | 0 / 0 |
| Small-mesh short suite | 1,863 / 1,863 | 49 / 49 |
| Small-mesh long suite | 341 / 341 | 32 / 32 |
| Large-mesh forecasts | 10 / 10 | 0 / 0 |
| Large-mesh comparisons | 89 / 89 | 4 / 4 |
| **Total** | **2,309 / 2,309** | **85 / 85** |

The GPU counts exclude the CPU fixtures, which are counted separately. The device checks include
`gpu_no_fp_minmax`: the `sm_80` device code holds no FP64 `min`/`max` instruction. The separate delayed-launch
sweep (`CPPMPAS_ASYNC_DELAY=20000`) passed 1,813 of 1,813 GPU tests and its 3 CPU fixtures. All 21 GPU mutants
run (64-69 and 71-85) were killed. The CUDA build has no MPI, so it has no
several-rank tests.

## CPU

At `b4a43b8`, the CPU workflow (run 46873374016, the full suite) passed all 4,099 CPU tests: 2,741 in the short
suite and 1,358 in the long suite, including the several-rank MPI tests. The 2,287 GPU tests skip in the CPU build.
[CPU workflow](../.github/workflows/cpu_suite.yml) · [Maintainer CI](../CONTRIBUTING.md#maintainer-ci)

See the case catalog for CPU and CUDA coverage and the reference index for datasets.
[Case catalog](STATUS.md) · [Reference releases](REFERENCES.md)

See the [timing report](../tools/timing/README.md#cppmpas-a100-timing) for performance measurements.
