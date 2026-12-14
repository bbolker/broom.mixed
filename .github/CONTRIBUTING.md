# Contributing to broom.mixed

Thank you for your interest in improving broom.mixed! Bug reports,
documentation fixes, and code contributions are all welcome.

## Reporting problems

- Please open an [issue](https://github.com/bbolker/broom.mixed/issues) with
  a minimal reproducible example: the smallest data set and model that show
  the problem, and the `tidy()`, `glance()` or `augment()` call that gives
  the wrong result.
- Include the output of `packageVersion("broom.mixed")` and of
  `packageVersion()` for the package that fitted the model (e.g. lme4,
  glmmTMB, brms), and `sessionInfo()` if the problem might depend on your
  platform.
- If the problem is in the model fit itself rather than in how broom.mixed
  reports it, please report it to the maintainers of the modeling package.
- Please search existing issues first; if your problem is already reported,
  add to that discussion rather than opening a new issue.

## Pull requests

- For anything beyond a small, obvious fix (e.g. a typo), please **open an
  issue first** so we can agree that the change is wanted and on how to make
  it. This saves effort on both sides.
- Keep each pull request focused on a single problem. If you have found
  several problems, separate PRs are easier to review than one large one.
- Include a NEWS entry (`NEWS.md`) and regression tests
  (`tests/testthat/`). The modeling packages are only suggested, so use
  `skip_if_not_installed()` for them. If the new tests add more than a few
  seconds of check time (e.g. fitting Bayesian models), put them behind
  `skip_on_cran()`.
- Documentation is generated with roxygen2: edit the comments in `R/` and
  run `roxygen2::roxygenise()`, rather than editing the files in `man/`.
- Remember that any user-visible change, even one that fixes a bug, breaks
  backward compatibility and may break users' code and tests in downstream
  packages. This includes changing the rows, columns or column names of
  tidied output. Point out such changes explicitly in the PR description.
- Run the relevant tests locally before submitting, and say which tests you
  ran.

## Contributions written with AI/LLM assistance

Using an LLM or coding agent to help find problems, write code, or write the
text of an issue or PR is OK. Please read the
[contributor pledge](https://contributorpledge.com) and consider signing.

When using a coding agent:

- **Disclose it.** Say in the issue or PR that you used an LLM, and roughly
  for what (finding the problem, writing the fix, writing the tests, writing
  the description).
- **You are responsible for every line.** Review the code, tests and text
  yourself before submitting, and be ready to explain and defend each change
  in your own words. We are happy to discuss ambiguous points in the issue or
  PR.
- **Your PR will be read by human beings.** Keep issue and PR descriptions
  *concise*: state the problem, the fix, and how it was tested. Please don't
  paste long LLM-generated explanations (or have your agent post them).
- **Tell us whether you hit the problem in real use.** Problems you
  encountered in your own work are especially valuable. If a problem was found
  by an automated or LLM-assisted code review, say so; such reports are still
  welcome, but we may prioritize them differently. In particular, we would like
  to know the reasons for/context in which you are running code audits or test
  suites; is this for a company that is basing a consulting platform in part on
  this package?
- **No bulk or automated submissions.** Please don't open many issues or PRs
  at once from an automated pipeline. Open one issue that collects the
  problems you found, and wait for a response before opening PRs.

We may close issues or PRs that don't follow these guidelines.
