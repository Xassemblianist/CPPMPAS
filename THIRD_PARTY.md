# Third-party components and notices

CPPMPAS's project-owned code is available under GPL-3.0-or-later. The terms below govern material from other projects. Keep the applicable notices with source distributions and in accompanying materials for binary distributions where the upstream terms require them.

## Additional permission under GNU GPL version 3, section 7

As copyright holder of CPPMPAS's own code, Ömer Kaan Yılmaz grants permission to convey that code combined with
the parts listed below derived from AER RRTMG and UCAR Noah-MP. Those parts remain under AER's and UCAR's terms.
CPPMPAS as distributed with those modules may be used, modified, and redistributed free of charge, but not sold.
The permission applies only to the combination with those parts. CPPMPAS's own code remains GPL-3.0-or-later.
Other third-party material remains under its upstream terms. You may remove this additional permission from your
copies of CPPMPAS's own code under section 7.

## Source components

| Component | CPPMPAS paths and origin | Terms |
| --- | --- | --- |
| MPAS-Atmosphere v8.4.2 and MPAS framework | Ports under `src/core_atmosphere/`, `src/operators/`, and parts of `src/core/`, `src/io/` and `src/physics/`. The two generated files `src/core/namelist_table.inc` and `src/io/registry_atm_table.inc` include MPAS Registry material. | LANS/UCAR BSD-style terms, including U.S. Government rights, modification marking, notice retention and no endorsement without permission. See the full notice below and the [bundled MPAS license](licenses/MPAS-LICENSE.txt). [MPAS v8.4.2 license](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/LICENSE). |
| NCAR MMM-physics | The reference pin is `a4baf7f` (`mmm-physics-a4baf7f.tar.gz` in `ci/data.tsv`). Ports include GWDO, MYNN PBL and surface layer, YSU, New Tiedtke, WSM6, radar and revised MM5 surface-layer code under `src/physics/`. | BSD-3-Clause, Copyright (c) 2022, National Center for Atmospheric Research. See the [MMM-physics license](licenses/MMM-PHYSICS-LICENSE.txt) and the notice below. The gamma calculation in `mp_radar.hpp` also has Numerical Recipes ancestry. [MMM-physics license](https://github.com/NCAR/MMM-physics/blob/main/LICENSE). |
| NOAA-GSL UGWP ([NOAA-GSL/UGWP](https://github.com/NOAA-GSL/UGWP), tag `MPAS_20241223` = `c1c893e`, the pin of MPAS v8.4.2's `Externals.cfg`; `ugwp-c1c893e.tar.gz` of the reference build) | `src/physics/bl_ugwp.hpp` (`bl_ugwp.F`) and `src/physics/ugwp_ngw.{hpp,cpp}` (`bl_ugwpv1_ngw.F`, `cires_ugwpv1_initialize.F`, `cires_ugwpv1_module.F`, `cires_ugwpv1_solv2.F`, `cires_ugwpv1_triggers.F`, `cires_tauamf_data.F`): the UGWP orographic and non-stationary gravity wave drag that MPAS-Atmosphere v8.4.2 builds from it, ported to C++ by CPPMPAS (statement-by-statement translation; see the notice below). | Apache-2.0, Copyright 2026, NOAA, UCAR/NCAR CU/CIRES. The pinned tag predates the licence file, which the copyright holders added upstream in [4108d49](https://github.com/NOAA-GSL/UGWP/commit/4108d491470c2576a7c1e97cc6a38bf454590193) (2026-11-04, now `LICENSE.md`) for the repository. See the [Apache License 2.0](licenses/Apache-2.0.txt). |
| Weather Research and Forecasting model (WRF) physics | MPAS v8.4.2 `physics_wrf` modules and WRF-lineage ports carried over from CPPWRF. The ports under `src/physics/` include Kessler (`mp_kessler.hpp`), Noah land, ice and drivers (`sf_noah.hpp`, `sf_noah_ice.hpp`, `module_sf_noahdrv_kernels.hpp`), WRF-lineage physics wrappers, Grell–Freitas (`cu_gf.hpp`, `module_cu_gf.*`), WRF-v4.1.4-based Thompson (`mp_thompson.hpp`, `mp_thompson_init.*`), Kain–Fritsch (`cu_kf.hpp`, `cu_kf_tables.*`, `module_cu_kfeta.*`), original Tiedtke (`cu_tiedtke.hpp`, `module_cu_tiedtke.*`), Thompson cloud fraction (`mp_thompson_cldfra3.hpp`), the original MM5 surface layer (`sf_sfclay.hpp`), RRTMG shortwave aerosol optics (`ra_rrtmg_sw_aerosols.hpp`, `ra_rrtmg_sw_aerosols_tables.inc`), the 1-d ocean mixed layer (`sf_oml.hpp`, `module_sf_oml.F`) and the CAM radiation (`src/physics/cam/`, from `module_ra_cam.F` and `module_ra_cam_support.F`, with MPAS's driver and init in `mpas_atmphys_radiation_cam.*`; the runtime tables `CAM_ABS_DATA.DBL` and `CAM_AEROPT_DATA.DBL` come from MPAS through `--tables`). See the Kessler, Noah, Thompson, Grell–Freitas, Kain–Fritsch and original Tiedtke rows of [SHARED_WITH_CPPWRF.md](SHARED_WITH_CPPWRF.md). | NCAR/UCAR's [WRF Public Domain Notice](licenses/WRF-LICENSE.txt) and disclaimer below. Separately licensed code has its own terms, including AER RRTMG and Numerical Recipes. Separate CAM / CESM terms for the CAM radiation port are not checked. [UCAR WRF Public Domain Notice](https://www2.mmm.ucar.edu/wrf/site/access_code/public_domain_notice.html). |
| Shared CPPWRF code | `SHARED_WITH_CPPWRF.md` records the source commits, shared owner-written GPU/build helpers and physics kernels. | The owner-written portions follow CPPMPAS's project license here. The license of each upstream portion follows its entry in this document. |
| GNU C Library `libm` and `libmvec` | GNU C Library 2.41 and Debian 13 x86-64 builds. `src/core/{glibc_math.hpp,glibc_math_tables.hpp,libm.hpp,libmvec_x86.hpp,libmvec_tables.hpp}` and, for the FP32 build, `src/core/{glibc_mathf.hpp,glibc_mathf_compat.hpp,libmvec_f4.hpp,libmvec_f4_tables.hpp}` contain modified source or machine-code translations, extracted tables and C++ wrappers (`src/core/glibc_mathf_host.cpp`, the `extern "C"` definitions around them, is copied unchanged from CPPWRF `492d33c9`, as recorded in SHARED_WITH_CPPWRF.md). `libmvec_tables.hpp` also includes reciprocal outputs measured on an Intel Core i7-10750H. | LGPL-2.1-or-later for the covered GNU C Library portions. Retain the original notices and mark the changes and dates. Include a copy of the [LGPL](licenses/LGPL-2.1.txt), glibc's applicable notices, corresponding source and any materials needed for the applicable relinking or replacement route when distributing covered binaries. The embedded CPU/GPU math is subject to these terms. [glibc 2.41 LGPL text](https://github.com/bminor/glibc/blob/glibc-2.41/COPYING.LIB), [glibc 2.41 third-party notices](https://github.com/bminor/glibc/blob/glibc-2.41/LICENSES), [LGPL 2.1 §§1–6](https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html). |
| CORE-MATH inside glibc | `src/core/glibc_mathf.hpp` (`SPDX-License-Identifier: GPL-3.0-or-later AND LGPL-2.1-or-later AND MIT`) also ports the correctly rounded single-precision functions `atanf`, `atan2f`, `tanf`, `tanhf`, `log10f`, `asinf`, `acosf`, `erff`, `tgammaf` and `sinhf` (and their coefficient tables) from Debian 13's GNU C Library 2.41 sources, which incorporate them from the CORE-MATH project (https://core-math.gitlabpages.inria.fr/, INRIA / Université de Lorraine / CNRS). | MIT License (`MIT`), compatible with the GNU General Public License version 3. |
| Sun fdlibm inside glibc | Portions of `src/core/glibc_math.hpp` port sources with Sun notices, including `e_log10.c`, `s_tanh.c`, `s_expm1.c`, `e_sinh.c`, `s_erf.c`, `e_lgamma_r.c` and `s_log1p.c`. | Preserve the SunPro permission notice below. [Example upstream file](https://github.com/bminor/glibc/blob/glibc-2.41/sysdeps/ieee754/dbl-64/e_log10.c#L4-L9). |
| Atmospheric & Environmental Research (AER) RRTMG LW/SW | RRTMG stage and kernel headers under `src/physics/rrtmg/`, the RRTMG-lineage portions of `src/physics/module_ra_rrtmg.*`, and the external RRTMG coefficients and CPPWRF table dumps. See the four RRTMG rows of [SHARED_WITH_CPPWRF.md](SHARED_WITH_CPPWRF.md). `kissvec.hpp` includes the KISS PRNG marked public domain in the upstream Fortran, alongside McICA code. | Legacy WRF/MPAS sources give [AER notices](licenses/LicenseRef-AER-RRTMG.txt) with a no-sale condition. Retain each applicable notice on each copy. Scope of the legacy grant to the separate driver/loader files and dumps is subject to upstream verification. AER also publishes BSD-3-Clause RRTMG LW/SW releases. Applicability of those grants to the exact WRF/MPAS portions and input tables is not checked. [AER RRTMG LW](https://github.com/AER-RC/RRTMG_LW/blob/master/LICENSE.md), [AER RRTMG SW](https://github.com/AER-RC/RRTMG_SW/blob/master/LICENSE.md), [MPAS RRTMG LW source](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/src/core_atmosphere/physics/physics_wrf/module_ra_rrtmg_lw.F#L2056-L2066), [MPAS RRTMG SW source](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/src/core_atmosphere/physics/physics_wrf/module_ra_rrtmg_sw.F#L1360-L1370). |
| UCAR Noah-MP (Noah-MP v5 as vendored by MPAS v8.4.2, `src/core_atmosphere/physics/physics_noahmp`) | `src/physics/noahmp/` (CPPWRF's port of WRF 4.8.0's Noah-MP with MPAS's revision as parameters, `SHARED_WITH_CPPWRF.md`), `src/physics/mpas_atmphys_driver_lsm_noahmp.*` (MPAS's driver, init and `drivers/mpas` transfers) and the runtime `NoahmpTable.TBL` supplied through `--tables`. | [UCAR's Noah-MP license](licenses/LicenseRef-UCAR-NoahMP.txt) (also below): use, modification and redistribution are granted, but the software or any work containing it may not be sold, licensed or transferred for a fee. Retain the notice. [MPAS Noah-MP license](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/src/core_atmosphere/physics/physics_noahmp/LICENSE.txt). |
| Numerical Recipes Software 2.02 | `gammln` (`src/physics/mpas_atmphys_functions.hpp:14–29`), `wgamma` (same file, lines 31–32) and `wgamma_lane` (`src/physics/mp_radar.hpp:96–111`) translate the gamma routines distributed by MPAS-Atmosphere v8.4.2. See `src/core_atmosphere/physics/mpas_atmphys_functions.F` [lines 98–121](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/src/core_atmosphere/physics/mpas_atmphys_functions.F#L98-L121) and [144–151](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/src/core_atmosphere/physics/mpas_atmphys_functions.F#L144-L151), and `src/core_atmosphere/physics/physics_mmm/mp_radar.F90:295–342` from [MPAS's pinned MMM-physics external](https://github.com/NCAR/MMM-physics/blob/a4baf7f/mp_radar.F90#L295-L342). | CPPMPAS carries these routines for bit identity under the same terms MPAS-Atmosphere v8.4.2 distributes them. The rights holder is Numerical Recipes Software (Copr. 1986–92). [Publisher's licensing terms](https://www.numerical.recipes/licenseinfo.html). |

George H. Bryan, NCAR Mesoscale and Microscale Meteorology Division, authored the ported `getcape` routine in the MPAS convective diagnostics. The upstream routine is provided without warranty. [MPAS source attribution](https://github.com/MPAS-Dev/MPAS-Model/blob/v8.4.2/src/core_atmosphere/diagnostics/mpas_convective_diagnostics.F#L604-L615).

## Cases, tables and external build inputs

- NCAR's Schaer mountain-wave, supercell and Jablonowski–Williamson baroclinic-wave inputs are fetched for tests. The tracked MW restart namelist adapts the NCAR forecast namelist. The tracked RGR restart namelist comes from `mpas842-dbl-rgr-001`. The redistribution terms for the case archives and the underlying RGR configuration are not checked. [NCAR idealized test cases](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/idealized.html).
- `docs/REFERENCES.md`, `ci/data.tsv` and `tools/colab/drive_manifest.tsv` identify reference releases, runtime tables and their checksums. The separate input and build releases include MPAS source, MPAS-Data tables, Thompson and AER RRTMG coefficients, and mesh and forcing inputs. The hashes, filenames and links do not establish redistribution rights. Check each provider's terms before redistributing a table, archive or reference output. [MPAS-Data](https://github.com/MPAS-Dev/MPAS-Data).
- The reference build also has the NOAA-GSL UGWP dependency (Apache-2.0, see the source components above). The CPPMPAS test stub at `tests/cu_gwdo_column/stubs.F90:256–417` copies declarations and comments from the MPAS wrapper. [NOAA-GSL UGWP](https://github.com/NOAA-GSL/UGWP).
- CPPMPAS uses an externally installed NetCDF-C library. Builds can also use an OpenMP runtime and the NVIDIA CUDA Toolkit. These retain their own terms. A distributed CI image or binary bundle can include Debian package contents, additional runtime libraries or a separately built glibc-derived test preload. Include the applicable notices and fulfill any source or redistribution terms for what the bundle actually contains. [NetCDF-C copyright](https://docs.unidata.ucar.edu/netcdf-c/current/copyright.html), [GCC Runtime Library Exception](https://gcc.gnu.org/runtime-library-exception.html), [NVIDIA CUDA Toolkit terms](https://docs.nvidia.com/cuda/eula/contents.html).

## License and attribution texts

### MPAS v8.4.2

```text
Copyright (c) 2013-2019,  Los Alamos National Security, LLC (LANS) (Ocean: LA-CC-13-047;
Land Ice: LA-CC-13-117) and the University Corporation for Atmospheric Research (UCAR).

All rights reserved. 

LANS is the operator of the Los Alamos National Laboratory under Contract No.
DE-AC52-06NA25396 with the U.S. Department of Energy.  UCAR manages the National
Center for Atmospheric Research under Cooperative Agreement ATM-0753581 with the
National Science Foundation.  The U.S. Government has rights to use, reproduce,
and distribute this software.  NO WARRANTY, EXPRESS OR IMPLIED IS OFFERED BY
LANS, UCAR OR THE GOVERNMENT AND NONE OF THEM ASSUME ANY LIABILITY FOR THE USE
OF THIS SOFTWARE.  If software is modified to produce derivative works, such
modified software should be clearly marked, so as not to confuse it with the
version available from LANS and UCAR.

Additionally, redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1) Redistributions of source code must retain the above copyright notice, this
list of conditions and the following disclaimer.

2) Redistributions in binary form must reproduce the above copyright notice,
this list of conditions and the following disclaimer in the documentation and/or
other materials provided with the distribution.

3) None of the names of LANS, UCAR or the names of its contributors, if any, may
be used to endorse or promote products derived from this software without
specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### NOAA-GSL UGWP

```text
Copyright 2026, NOAA, UCAR/NCAR CU/CIRES

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
```

Modifications (Apache-2.0 section 4(b)): the UGWP source of tag `MPAS_20241223` (`c1c893e`) was ported to C++ by
CPPMPAS in `src/physics/bl_ugwp.hpp` and `src/physics/ugwp_ngw.{hpp,cpp}`; each file states this in its header. The
upstream repository has no NOTICE file.

### NCAR MMM-physics

```text
BSD 3-Clause License

Copyright (c) 2022, National Center for Atmospheric Research
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### WRF Public Domain Notice as supplied with MPAS v8.4.2

```text
------------------------
WRF PUBLIC DOMAIN NOTICE
------------------------

WRF was developed at the National Center for Atmospheric Research
(NCAR) which is operated by the University Corporation for
Atmospheric Research (UCAR). NCAR and UCAR make no proprietary
claims, either statutory or otherwise, to this version and
release of WRF and consider WRF to be in the public domain for
use by any person or entity for any purpose without any fee or
charge. UCAR requests that any WRF user include this notice on
any partial or full copies of WRF. WRF is provided on an "AS
IS" basis and any warranties, either express or implied,
including but not limited to implied warranties of
non-infringement, originality, merchantability and fitness for a
particular purpose, are disclaimed. In no event shall
UCAR be liable for any damages, whatsoever, whether direct,
indirect, consequential or special, that arise out of or in
connection with the access, use or performance of WRF, including
infringement actions.
```

The bundled [licenses/WRF-LICENSE.txt](licenses/WRF-LICENSE.txt) adds: WRF® is a registered trademark of the University
Corporation for Atmospheric Research (UCAR).

### UCAR Noah-MP as supplied with MPAS v8.4.2

```text
USE OF THIS SOFTWARE IS SUBJECT TO THE FOLLOWING TERMS AND CONDITIONS:

1. License. Subject to these terms and conditions, University Corporation for Atmospheric Research (UCAR)
grants you a non-exclusive, royalty-free license to use, create derivative works, publish, distribute,
disseminate, transfer, modify, revise and copy the Noah-MP software, in both object and source code
(the "Software"). You shall not sell, license or transfer for a fee the Software, or any work that in any
manner contains the Software.

2. Disclaimer of Warranty on Software. Use of the Software is at your sole risk. The Software is provided
"AS IS" and without warranty of any kind and UCAR EXPRESSLY DISCLAIMS ALL WARRANTIES AND/OR CONDITIONS OF
ANY KIND, EXPRESS OR IMPLIED, INCLUDING, BUT NOT LIMITED TO, ANY WARRANTIES OR CONDITIONS OF TITLE,
NON-INFRINGEMENT OF A THIRD PARTY'S INTELLECTUAL PROPERTY, MERCHANTABILITY OR SATISFACTORY QUALITY AND
FITNESS FOR A PARTICULAR PURPOSE. THE PARTIES EXPRESSLY DISCLAIM THAT THE UNIFORM COMPUTER INFORMATION
TRANSACTIONS ACT (UCITA) APPLIES TO OR GOVERNS THIS AGREEMENT. No oral or written information or advice
given by UCAR or a UCAR authorized representative shall create a warranty or in any way increase the scope
of this warranty. Should the Software prove defective, you (and neither UCAR nor any UCAR representative)
assume the cost of all necessary correction.

3. Limitation of Liability. UNDER NO CIRCUMSTANCES, INCLUDING NEGLIGENCE, SHALL UCAR BE LIABLE FOR ANY
DIRECT, INCIDENTAL, SPECIAL, INDIRECT OR CONSEQUENTIAL DAMAGES INCLUDING LOST REVENUE, PROFIT OR DATA,
WHETHER IN AN ACTION IN CONTRACT OR TORT ARISING OUT OF OR RELATING TO THE USE OF OR INABILITY TO USE THE
SOFTWARE, EVEN IF UCAR HAS BEEN ADVISED OF THE POSSIBILITY OF SUCH DAMAGES.

4. Compliance with Law. All Software and any technical data delivered under this Agreement are subject to
U.S. export control laws and may be subject to export or import regulations in other countries. You agree
to comply strictly with all applicable laws and regulations in connection with use and distribution of the
Software, including export control laws, and you acknowledge that you have responsibility to obtain any
required license to export, re-export, or import as may be required.

5. No Endorsement/No Support. The names UCAR/NCAR, National Center for Atmospheric Research and the
University Corporation for Atmospheric Research may not be used in any advertising or publicity to endorse
or promote any products or commercial entity unless specific written permission is obtained from UCAR. The
Software is provided without any support or maintenance, and without any obligation to provide you with
modifications, improvements, enhancements, or updates of the Software.

6. Controlling Law and Severability. This Agreement shall be governed by the laws of the United States and the
State of Colorado. If for any reason a court of competent jurisdiction finds any provision, or portion
thereof, to be unenforceable, the remainder of this Agreement shall continue in full force and effect. This
Agreement shall not be governed by the United Nations Convention on Contracts for the International Sale of
Goods, the application of which is hereby expressly excluded.

7. Termination. Your rights under this Agreement will terminate automatically without notice from UCAR if you
fail to comply with any term(s) of this Agreement. You may terminate this Agreement at any time by destroying
the Software and any related documentation and any complete or partial copies thereof. Upon termination, all
rights granted under this Agreement shall terminate. The following provisions shall survive termination:
Sections 2, 3, 6 and 9.

8. Complete Agreement. This Agreement constitutes the entire agreement between the parties with respect to the
use of the Software and supersedes all prior or contemporaneous understandings regarding such subject matter. 
No amendment to or modification of this Agreement will be binding unless in a writing and signed by UCAR.

9. Notices and Additional Terms. Copyright in Software is held by UCAR. You must include, with each copy of the
Software and associated documentation, a copy of this Agreement and the following notice: 

"The source of this material is the Research Applications Laboratory at the National Center for Atmospheric
Research, a program of the University Corporation for Atmospheric Research (UCAR) pursuant to a Cooperative
Agreement with the National Science Foundation; ©2007 University Corporation for Atmospheric Research. All
Rights Reserved." 

The following notice shall be displayed on any scholarly works associated with, related to or derived from
the Software: 

"The Noah-MP modeling system was developed at the National Center for Atmospheric Research (NCAR) with collaborations 
from university partners. NCAR is sponsored by the United States National Science Foundation."

BY USING OR DOWNLOADING THIS SOFTWARE, YOU AGREE TO BE BOUND BY THE TERMS AND CONDITIONS OF THIS AGREEMENT.
```

### Legacy AER RRTMG

2002–2008 modules

```text
Copyright 2002-2008, Atmospheric & Environmental Research, Inc. (AER).
This software may be used, copied, or redistributed as long as it is
not sold and this copyright notice is reproduced on each copy made.
This model is provided as is without any express or implied warranties.
(http://www.rtweb.aer.com/)
```

Longwave cloud optical properties and optical depth

```text
Copyright 2002-2009, Atmospheric & Environmental Research, Inc. (AER).
This software may be used, copied, or redistributed as long as it is
not sold and this copyright notice is reproduced on each copy made.
This model is provided as is without any express or implied warranties.
(http://www.rtweb.aer.com/)
```

McICA cloud subcolumns

```text
Copyright 2006-2008, Atmospheric & Environmental Research, Inc. (AER).
This software may be used, copied, or redistributed as long as it is
not sold and this copyright notice is reproduced on each copy made.
This model is provided as is without any express or implied warranties.
(http://www.rtweb.aer.com/)
```

### Sun fdlibm

```text
Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.

Developed at SunPro, a Sun Microsystems, Inc. business.
Permission to use, copy, modify, and distribute this
software is freely granted, provided that this notice
is preserved.
```
