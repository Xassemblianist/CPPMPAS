# Contributing to CPPMPAS

Open a pull request on GitHub. Describe the change and list the checks you ran. Use GitHub Issues for questions and bug reports.

- Follow [CONSTITUTION.md](CONSTITUTION.md). Name the Fortran routine you port and keep the reference's operation and loop order.
- Build and run the relevant CTest checks using the [README](README.md#build-and-tests). For model changes, compare against the pinned MPAS v8.4.2 reference at tolerance 0 on each affected backend. Include the case names and results.
- Add an SPDX header to new source files. Identify the origin and license of third-party material and record the applicable notices in [THIRD_PARTY.md](THIRD_PARTY.md).

By contributing you agree that your contribution is licensed under GPL-3.0-or-later.
