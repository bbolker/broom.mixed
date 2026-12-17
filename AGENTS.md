# Instructions for AI coding agents

This file is for AI coding agents (and the people running them) working on a
clone or fork of broom.mixed. The full contribution guidelines are in
[`.github/CONTRIBUTING.md`](.github/CONTRIBUTING.md); the points below are the
ones that matter most for automated or LLM-assisted work.

## Before opening an issue or pull request

- **Do not open issues or pull requests on the upstream repository
  (`bbolker/broom.mixed`) without explicit approval from the human you are
  working for**, who must have reviewed the content.
- **No bulk submissions.** Do not open multiple issues or PRs as part of an
  automated sweep. Collect the problems in a single issue and wait for a
  maintainer's response before opening any PR.
- **Open an issue before a PR** for anything beyond a trivial fix, and wait
  for the maintainers to agree that the change is wanted.
- **Disclose LLM assistance** in every issue, PR, and comment you draft, and
  say whether the problem was encountered in real use or found by code review.

## Writing issues and PRs

- Keep descriptions short and plain: the problem, a minimal reproducible
  example, the fix, and the tests that were run. Human maintainers read every
  word; long, exhaustive write-ups make review harder, not easier.
- One problem per PR.
- Don't claim tests pass unless you ran them; report the command and result.

## Code changes

- The R package is at the top level of the repository. The tidiers for each
  modeling package are in `R/<package>_tidiers.R` (e.g. `R/lme4_tidiers.R`).
- Documentation is generated with roxygen2: edit the comments in `R/` and run
  `roxygen2::roxygenise()`; don't edit `man/*.Rd` by hand.
- Add a NEWS entry to `NEWS.md` and regression tests under
  `tests/testthat/`. The modeling packages are in Suggests, so guard tests
  with `skip_if_not_installed()`. Gate tests that take more than a few
  seconds (e.g. Bayesian fits) behind `skip_on_cran()`.
- Follow the existing conventions for tidied output (column names such as
  `effect`, `component`, `group`, `term`, `estimate`, `std.error`).
- Any user-visible change, including a bug fix, breaks backward compatibility
  and may break users' code and downstream packages. Changes to the rows,
  columns or column names of tidied output count. Flag such changes
  explicitly in the PR description.
- Keep changes minimal and focused; don't reformat or refactor unrelated
  code.
