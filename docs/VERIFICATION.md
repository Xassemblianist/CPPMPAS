# Launch verification

The FP64 CUDA build at `6fb43ae` passed all 2,067 GPU tests, with reference comparisons at tolerance 0.
The run used one NVIDIA A100-SXM4-40GB (`sm_80`), driver 590.48.01, CUDA driver API 13.1 and runtime 13.0.
The Release build used nvcc 13.0 and g++ 14.4. All 29 reference archives passed their checksum checks.

| CTest group | Passed |
| --- | ---: |
| Device and backend checks | 6 / 6 |
| Small-mesh short suite | 1,780 / 1,780 |
| Small-mesh long suite | 204 / 204 |
| Large-mesh forecasts | 10 / 10 |
| Large-mesh comparisons | 93 / 93 |

The group totals include CPU fixtures. All seven RGTHA GPU tests passed. They cover the step output, the CPU
comparison, the 24 h forecast and the restart from 12:00. The separate delayed-launch sweep passed 1,737 checks.

The CPU coverage and datasets are listed in the [README](../README.md#status) and
[reference releases](REFERENCES.md). The [CPU workflow](../.github/workflows/cpu_suite.yml) is dispatched for each
commit before it is pushed to `main` (`tools/ci/ci_submit.sh`); for `6fb43ae` it passed all 2,766 CPU tests
(the GPU tests skip in the CPU build). See the [timing report](../tools/timing/README.md#cppmpas-a100-timing) for performance measurements.
