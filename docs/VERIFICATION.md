# Launch verification

The FP64 CUDA build at `6d8cdbc` passed all 2,110 GPU tests, with reference comparisons at tolerance 0.
The run used one NVIDIA RTX PRO 6000 Blackwell Server Edition (`sm_120`), driver 580.82.07, CUDA driver API 13.0
and runtime 13.0. The Release build used nvcc 13.0.88 and g++ 14.4. All 35 reference archives passed their
checksum checks.

| CTest group | Passed |
| --- | ---: |
| Device and backend checks | 6 / 6 |
| Small-mesh short suite | 1,800 / 1,800 |
| Small-mesh long suite | 233 / 233 |
| Large-mesh forecasts | 10 / 10 |
| Large-mesh comparisons | 93 / 93 |

The group totals include CPU fixtures. The device checks include `gpu_no_fp_minmax`: the `sm_120` device code
holds no FP64 `min`/`max` instruction. The separate delayed-launch sweep passed 1,747 checks.

See the case catalog for CPU and CUDA coverage and the reference index for datasets.
[Case catalog](STATUS.md) · [Reference releases](REFERENCES.md)

At `6d8cdbc`, the CPU workflow passed all 2,948 CPU tests. GPU tests skip in the CPU build.
[CPU workflow](../.github/workflows/cpu_suite.yml) · [Maintainer CI](../CONTRIBUTING.md#maintainer-ci)

See the [timing report](../tools/timing/README.md#cppmpas-a100-timing) for performance measurements.
