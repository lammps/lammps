---
applyTo: "tools/regression-tests/**,examples/**"
---

# Regression Tests and Example Inputs

The inputs in `examples/` double as regression tests: `tools/regression-tests/run_tests.py`
runs them and compares their thermo output (PotEng, TotEng, Press, Temp, E_vdwl) with
the reference log files next to them.  For a pull request, CI by default only checks
that every input can still be read and set up (builder `check-examples` at
https://ci.lammps.org: `run_tests.py` with `config_skiprun.yaml`, which adds the
`-skiprun` flag).  The comparison with the reference logs runs after each merge into
`develop` on the builders `regression-serial`, `regression-parallel`,
`regression-openmp`, and `regression-kokkos` (summaries of the runs at
https://dashboard.lammps.org).  For a pull request it runs only with the label
`regression_tests` (builders `pr-regression-<set>`), which for now is meant for pull
requests that update reference logs or change the regression tester.  Their status
on GitHub shows the numbers of passed and failed inputs and of those fixed or newly
failing compared to `develop`; the log of the step `regression` lists them by name,
plus the inputs in the example folders that the pull request changes.  They fail only
when LAMMPS does not compile or a set is incomplete, never for failed inputs.  Without
that label a change of results shows up only after the merge: run the affected folders
locally when a change can alter the output of a style or command that the examples
use.  Full documentation: `tools/regression-tests/README` and
`tools/regression-tests/REPORTING.md`.

```bash
python3 -m venv testenv && source testenv/bin/activate
pip install numpy pyyaml
python3 tools/regression-tests/run_tests.py --lmp-bin=build/lmp \
    --config-file=tools/regression-tests/config_quick.yaml --examples-top-level=examples
```

## Conventions for example inputs

- Input scripts must be named `in.<name>`; other names are never collected.
- Reference logs are named `log.<date>.<name>.<compiler>.<N>` (e.g.
  `log.8Apr21.melt.g++.4`).  `<name>` must match the input script, or the input is
  silently left unchecked; `<N>` counts MPI ranks times OpenMP threads.
- Make results independent of the number of MPI ranks: use `velocity ... loop geom` when
  atoms come from `create_atoms` (the default `loop all` is fine with `read_data`).
- Print at least one of the compared quantities (PotEng, TotEng, Press, Temp, E_vdwl), e.g.
  add `pe` to a `thermo_style custom` command.  Without any of them the tester reports "all 0
  checks passed", whatever the input computes.
- Keep runs short; production-sized runs hit the test timeout.
- Take the number of steps of a single `run` command from an index style variable
  (`variable maxsteps index 10000` and `run ${maxsteps}`).  When a run drifts apart from
  its reference log only through rounding, list the input with fewer steps in the
  `maxsteps` section of the test configuration (`config*.yaml`) instead of changing the
  input; see "Testing only the first steps of a run" in the README for the conditions.
- Examples for styles in a package go under `examples/PACKAGES/<name>/`.

## Gotchas

- Before recreating a reference log, find out why the results changed: a log records
  whatever the code does, including a bug.  Two different compilers that agree with each
  other but not with the log point to a change of the code; when they also differ from each
  other, it is rounding, and a new log does not help.
- Compare against the reference logs only with a binary compiled without fused
  multiply-add instructions (`-ffp-contract=off`, see the README): GCC on ARM64, on
  RHEL 10 compatible distributions (x86-64-v3), or with `-march=native` generates them
  by default, and then many inputs fail for that reason alone.
- Create reference logs for 4 MPI processes with Open MPI, like the CI tests: MPICH adds up
  global sums in a different order, and some runs then drift apart (see the README).
- Local runs execute inside `examples/` and overwrite tracked output files written by the
  inputs (logs, images, data files), and they leave untracked `log.<name>.<N>` files and
  other output behind.  Before committing run `git restore examples/`, then list the
  untracked files with `git clean -n examples/<folder>` and remove them with
  `git clean -f examples/<folder>`.  Never delete them with a pattern like
  `log.*.[124]`: it also matches the tracked reference logs (`log.<date>.<name>.g++.1`).
  Check `git status --short examples/` afterwards.
- `progress.yaml`/`reference.yaml` are keyed by the input's basename, so duplicate names in
  different folders collide there (the JUnit and JSON results use full paths).
