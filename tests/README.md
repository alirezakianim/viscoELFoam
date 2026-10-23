# Tests

The test suite runs offline, without OpenFOAM. It checks the case files the
generator writes, the solver's source text (each guard is shown to catch a
planted defect) and the header-only numerical kernels the solver includes. It
cannot show that the solver compiles against OpenFOAM, that a mesh is
accepted, or that a run is correct; only an OpenFOAM 13 build and runs can.

Run it from the repository root:

```
python3 tools/sync_from_workspace.py --check-only            # 56 steps
python3 tools/sync_from_workspace.py --check-only --dry-run  # also the main case's dry run (hours)
```

The script copies the files listed in `tools/manifest.txt` into an empty
temporary directory and runs every step there, so a file a test needs but
the repository lacks makes it fail. Each step is judged by its own exit
status; the run ends with `clean room: N/56 steps passed` and exits 0 only
when all pass. The working tree is not modified.

Requirements: Python 3.10 or later, a C++14 compiler on the path as `c++`,
and SuiteSparse (UMFPACK) headers and library under `$SUITESPARSE_ROOT`
(default `~/.cache/openfoam_blood/suitesparse`) or `/usr`. If SuiteSparse is
installed under another prefix, such as `/usr/local` or `/opt/homebrew`, set
`SUITESPARSE_ROOT` to that prefix.

What each step checks is listed in
[../docs/VERIFICATION.md](../docs/VERIFICATION.md).
