# Verification

What the repository's offline test suite checks, what it cannot check, and how
to run it.

Contents:

1. [Scope](#1-scope)
2. [Running the suite](#2-running-the-suite)
3. [What each test checks](#3-what-each-test-checks)
4. [Scripts outside the suite](#4-scripts-outside-the-suite)

## 1. Scope

The suite runs without OpenFOAM. It checks what can be checked without a
build of OpenFOAM:

- the case files the generator writes;
- the solver's source text, by *pins*: a guard asserts a property of the
  `.C` and `.H` files and, in most guards, proves that the assertion can
  fail, by re-running it on a copy of the source with a planted defect (a
  mutation) that it must catch, and on a no-op edit that it must pass;
- the header-only numerical kernels the solver includes
  (`blockCoupledKernel.H`, `dtBoundKernel.H`, `damagePartitionKernel.H`,
  `fibreReleaseKernel.H`, `networkPressureKernel.H`), compiled from the same
  files the solver includes and tested against closed-form or reference
  values, again with planted defects that must fail;
- the algebra of the constitutive laws, by finite differences;
- the assessors and scorers, on synthetic logs and fields.

It does **not** show that the solver compiles against OpenFOAM, that
`blockMesh` or `checkMesh` accept a mesh, that a time step converges, or that
any computed result is correct. Those need an OpenFOAM 13 build and runs.
Nothing in the suite compares the model with experimental data: the model is
not validated (see [LIMITATIONS.md](LIMITATIONS.md)).

## 2. Running the suite

From the repository root:

```
python3 tools/sync_from_workspace.py --check-only            # the suite
python3 tools/sync_from_workspace.py --check-only --dry-run  # also the main case's dry run (hours)
```

- **Clean room.** The script copies only the files listed in
  `tools/manifest.txt` into an empty temporary directory and runs every step
  there, so a test that needs a file the repository does not ship fails.
  Nothing in the working tree is written.
- **Steps.** 14 steps, 38 unit checks and 4 compiled kernel tests (56 in
  all); each is judged by its own exit status, and a failing step prints the
  tail of its output.
- **Result.** The last line reads `clean room: 56/56 steps passed` and the
  exit status is 0 only if every step passed. The longest step is the
  block-coupled check (several minutes); the whole suite takes several
  minutes on a laptop.
- **`--slow`** runs the slow checks; the list is empty in this release.
- **`--dry-run`** adds `cases/AM2020_planar_mural_detachment/scripts/dry_run.py`,
  which drives the assessor end to end on synthesised OpenFOAM-shaped logs
  and fields, in many scenarios, and checks that it excludes the children it
  should and that its exit status is right with a good, a failing or an
  empty build log and with none. It takes hours.
- **Other options.** `--workspace`, `--prune` and `--export-repo-form` are
  for the author, who copies the curated files from a private research
  workspace; they are not needed to test a clone.

Requirements: Python 3.10 or later, a C++14 compiler on the path as `c++`,
and SuiteSparse (UMFPACK) for the block-coupled kernel tests
([INSTALL.md](INSTALL.md#8-requirements-of-the-test-suite)). On macOS a
floating-point trap can be held up by the system crash reporter; the
trap test then reports *inconclusive* (exit 2) after 240 s rather than
passing.

Any single check can also be run from the repository root, for example
`python3 -B scripts/check_s26_dt_bounds.py`. Checks that read generated
children (such as `check_case_boundaries.py`) need
`cases/AM2020_planar_mural_detachment/runs/` to exist first; the clean room
creates it in its first step.

## 3. What each test checks

### Case generation and staging

| Step | Checks |
| --- | --- |
| generate every child (`create_cases.py`) | every child of the controls file generates; the generator's own refusals (resolution floors, output budget, solver refusals mirrored) pass |
| runner staging (`check_runner_staging.py`) | copying `cases/` the way the Colab runner does, every case's generator still finds everything it imports |
| fvSchemes coverage, and `--self-test` (`check_fvschemes_coverage.py`) | every divergence the solver requests either carries a scheme name or is one of the unnamed calls known to work, and every requested scheme is defined in every generated child |
| refused dictionary values, and `--self-test` (`check_refused_dictionary_values.py`) | the solver's tables of built-in (78) and deleted (22) keys equal independently typed lists, both are refused, the solver reads none of those keys elsewhere, and no generated dictionary names one |
| OpenFOAM integer entries, and `--self-test` (`check_openfoam_integer_entries.py`) | every integer-typed OpenFOAM entry the generator writes is an integer token; the self-test refuses a real failed `controlDict` kept as a fixture |
| case boundaries (`check_case_boundaries.py`) | every field in `0/` gives every mesh patch a condition that exists, with constraint patches matched |
| throat mesh (`check_throat_mesh.py`) | the throat-bent mesh, synthesised offline: wall profile, no inverted or zero-volume cell, minimum volume, skew; each check is shown to fail on a broken profile |
| notebook batch selector (`check_notebook_batch_selector.py`) | the notebook's `BATCH` is the newest batch it defines, every child a batch names exists, and each launch's runner command parses and carries exactly the earlier-release libraries its children need |

### Block-coupled step and time-step bounds

| Step | Checks |
| --- | --- |
| block-coupled step (`check_s19_block_coupled.py`) | the block kernel test (`s19_block_kernel_test.cpp`) compiled against the solver's `blockCoupledKernel.H` and UMFPACK passes; each kernel mutation (Rhie-Chow removed, drag scaled, non-orthogonal correction lagged, stale symbolic factorisation, Kelvin-Voigt transpose dropped, nonzero wall weight) fails its check; source pins on the switch, its refusals and the Kelvin-Voigt coefficient |
| S27 kernel tests (`s27_kernel_tests.py`) | `s27_dt_kernel_test.cpp` and `s27_block_kernel_test.cpp` against the live kernels: the applied network-pressure slope, the `be` relaxation gate, the masked skeleton face correction, the logged argmax cells; 24 planted negatives fail |
| S28 kernel tests (`s28_kernel_tests.py`) | `s28_dt_kernel_test.cpp`: the torn-face factor of the network-diffusion bound, its refusal under `contentRatio`, its log-only instruments, with planted negatives; the solver shares one torn set and packing scale between the force and the bound |
| `check_s27_wiring`, and `--self-test` | the solver's `.C` calls the S27 kernel functions with the right arguments at the right sites; each of the `.C` mutants fails |
| `check_s28_wiring`, and `--self-test` | the S28 rate is the S27 rate times the torn factor, and the force functions are unchanged; each mutant fails |
| `check_s26_dt_bounds` | `s26_dt_kernel_test.cpp` passes, also with floating-point traps on (and a kernel with the `r <= 4` early return removed must crash); `dtWave` and `dtKV` are logged and not applied; the applied bounds read the right operators |
| kernel test `s26_dt_kernel_test` | the elastic stability, `be` positivity and `be` accuracy bounds under floating-point traps |

### Network mechanics

| Step | Checks |
| --- | --- |
| `check_b_transport_algebra`, and `--self-test` | the `be` evolution law by finite differences, including the orientation of the velocity gradient; the self-test plants a transposed gradient |
| `check_neohookean_algebra`, and `--self-test` | the neo-Hookean stress and energy algebra by finite differences |
| kernel test `s16_partition_kernel_test` | the damage partition's donor-share transport and limiter (`damagePartitionKernel.H`): positivity, conservation, the negative controls |
| kernel test `s17_fibre_kernel_test` | the pending fibre (`fibreReleaseKernel.H`): projection to one fibre, rotation and stretch update, stiffness and stress splits, `lambda_f` from tension |
| kernel test `s18_fpe_kernel_test` | the guarded divisions of `networkPressureKernel.H` with floating-point traps on; the unguarded variant (`unfixed`) must trap, or the pass proves nothing |
| `check_network_pressure_law` | the network-pressure law the solver has, `convexExcess`: zero at the deposited fraction, bulk modulus `K` at the reference, strictly monotone, a barrier at each end, and a partial pressure that never softens; planted wrong laws, each of which must lose the property it targets; the solver's refusal of `phiSMax <= skeletonVolumeFraction` and pins on the C++ that implements the law |
| `check_s12_intrinsic_drag` | the drag is the occupancy times the network's own Kozeny-Carman drag at its intrinsic density, at both drag sites |
| `check_s14_network_rupture` | rupture at the critical stretch: label transport, removal of ruptured network from the stress and from `be` memory, stress-free mixing of deposits |
| `check_s15_composition_label_and_damage` | the composition label `thetaH/theta` and the progressive damage law in their current forms |
| `check_s23_torn_network` | the torn set, its stress weight and face rule, the volumetric tear, the Kelvin-Voigt requirement and its time floor; also compiles and runs `s23_torn_kernel_test.cpp` |
| `check_d74_refI` | the passive intact reference `thetaNetRefIntact` is read by nothing but its own bookkeeping |

### Phase representation and platelets

| Step | Checks |
| --- | --- |
| `check_phase_indicator_basis`, `check_phase_normal_basis`, `check_phase_weight_basis_split`, `check_indicator_recentred_in_mag` | the move from the deleted phase field `c` to the content is complete: indicator, normal, face weights and magnitudes use the content form, scaled by `skeletonVolumeFraction` where required |
| `check_platelet_bind_localisation` | deposition is localised by the interface delta, as the platelet sink is |
| `check_platelet_fluid_carrier` | the free-platelet transport receives the fluid's own flux in its declared convention |
| `check_platelet_diagnostic_semantics` | the platelet diagnostics report raw and effective quantities distinctly |
| `check_oi62_platelet_ratio` | the platelet ratio `w` and its diffusive conductance where `q` is below `qFloor` or negative, with planted defects |
| `check_zero_diffusivity_safety` | every use of `D` is safe when `D = 0` |
| `check_stage2_case_generation` | the generator refuses free-platelet configurations that would run and silently deposit nothing |
| `check_stage2_content_seeding` | `seed_stage2_content.py` reproduces the solver's own seeding of the contents |

### Source consistency

| Step | Checks |
| --- | --- |
| `check_dictionary_read_forms` | a key written with dimensions is not read as a bare scalar |
| `check_field_dimensions` | a field has the same dimensions in every case template |
| `check_registry_lookups_resolve` | every field the code looks up by name in the object registry is created by the library |
| `check_per_step_state_is_primed` | every per-step difference state is initialised in the constructor |
| `check_scheme_coverage` | every named divergence the solver uses is defined in every case that runs it |
| `check_runner_controls_keys` | every controls key a Colab runner reads exists |

### Assessors and scorers

| Step | Checks |
| --- | --- |
| `check_content_record_parser` | the assessor's parser of `PHASE_CLOT_CONTENT` lines refuses malformed and incomplete records |
| `s16_offline_checks self-test`, `s17_offline_checks self-test` | self-tests of two analysers whose other modes read returned runs |
| `s27_continuation_gates --self-test`, `--plant` | the S27 run scorer on synthetic chains; each planted defect must make the self-test fail |
| `s28_gates --self-test` | the S28 run scorer's planted negatives |

## 4. Scripts outside the suite

`scripts/` also holds tools the suite does not run: run scorers and analysers
that read returned runs (`s19b_e1_score.py`, `s26_smoke_compare.py`,
`s261_smoke_compare.py`, `s262_wideclot_compare.py`, `s26_do_nothing_check.py`,
`run_digest.py`), the evidence archiver used by the Colab runner
(`archive_openfoam_evidence.py`), further checks that the clean room does not
run (`check_restart_driver.py`, `check_one_core_runner.py`,
`check_s21_config_equivalence.py`, `check_s25_5a_table.py`,
`check_s25_restart_cap_refusals.py`, `check_saddle_mesh.py`,
`check_phase_clot_time_scale.py`), a helper imported by another check
(`check_content_consumer_map.py`), a mesh-width probe (`na03_width.py`) and a
C++ query tool that needs a compilation database of the author's
environment (`cxx_query.py`). The suite does not exercise them, and they are
not guaranteed to run in a fresh clone.
