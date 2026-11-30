#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/mpas_compare.py for a run whose namelist differs from the reference's only in config_run_duration.

usage: compare_run.py <reference> <candidate> [mpas_compare options]

case_timing.sh shortens a reference forecast by its run duration alone. The stream files carry the namelist as
global attributes (mpas_subdriver.F:532-557), so config_run_duration's value differs from the reference's; its
presence, type and position are still compared, as for file_id (mpas_compare.py RANDOM_ATTRS). Every variable and
every other attribute is compared at tolerance 0, as mpas_compare.py compares them.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mpas_compare  # noqa: E402

mpas_compare.RANDOM_ATTRS = frozenset(mpas_compare.RANDOM_ATTRS | {"config_run_duration"})

if __name__ == "__main__":
    sys.exit(mpas_compare.main())
