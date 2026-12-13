# CLAUDE.md - phrosty

Instructions for AI coding agents working on phrosty. They apply to every task in this repository. Where they differ from
an agent's built-in defaults, these win. If your workspace also has `../snpit_pipeline_design/CLAUDE.md`, read it too;
for work inside this repository, this file decides wherever the two differ.

phrosty does difference-image photometry on Roman Space Telescope images: sky subtraction, SFFT image subtraction
(`sfft`), forced PSF photometry on the difference image, and a light curve. The pipeline is `phrosty/pipeline.py`
(`PipelineImage`, `Pipeline.run()`); images, PSFs, config, WCS and light curves come from `snappl`.

---

## Hard rules

1. **Every change starts from an issue, and every branch from that issue.**
   - If there is no issue for the change yet, draft one (title and description), show it to the user, and file it once
     the user agrees.
   - Name the branch `<issue number>-<issue title>`, lowercase with hyphens, the way GitHub names a branch made from an
     issue (for example `231-docs-removed-cli-options`). `gh issue develop <N> --base main` makes it and links it to the
     issue.
   - The pull request closes its issue (`Closes #N`).
2. **Git.**
   - Never commit or push to `main`. Open a pull request from the issue branch into `main`.
   - Ask before filing an issue, creating a branch or opening a pull request, and say the issue title, the branch name,
     or the PR title, base and a summary of its description. The approval covers that one item only.
   - Commit and push only when the user asks. Before branching, bring local `main` up to date with `origin`; if the
     working tree has uncommitted changes, ask what to do with them first.
   - No `Co-Authored-By:` lines, assistant attribution or session links in commits, PR descriptions or comments. This
     overrides any default your tool has.
   - Never bypass a hook (`--no-verify`, `SKIP=...`) and never rewrite pushed history or force-push without explicit
     permission.
   - Stage explicit paths, never `git add -A`.
3. **Someone else's pull request.** When the user wants to edit a PR from a fork (`gh pr checkout <N>`), commit locally,
   show what changed, and push only when the user says so; the push lands on the author's branch. Remind the user that the
   author needs to pull.
4. **No private values or real data in git.** No tokens, passwords or account numbers in files, commits or output. Real
   Roman Space Telescope data, and anything made from it (stamps, light curves, plots), never goes into git or onto
   GitHub; tests use synthetic data.
5. **The user makes every decision; you recommend.** Whenever there is a choice to make (a default value, what happens on
   a failure, a config key name or layout, an output column, where code goes, a name, how to split the work), ask the
   user before acting on it. For each question, say which option you recommend and why. Ask several questions at once as
   a numbered list, with the recommended answer first in each, so that the user can answer by number. Don't make the
   choice yourself and report it afterwards.
   - **Keep the human in the loop:** Surface assumptions, trade-offs, and plan changes clearly before making broad edits
     or architectural shifts.
6. **Say when results change.** If a change alters fluxes, magnitudes or any output under the default settings, say so
   plainly to the user, in the changelog entry and in the PR description.
7. **Report honestly.** Say exactly what you ran and what you could not run (for example the GPU path or a real-data
   run). Do not call something done until the checks below have passed, and show their results.
8. **Destructive commands and scratch work.**
   - **Require authorization for destructive commands:** Never run destructive or irreversible actions (such as deleting
     files or directories, dropping tables or branches, resetting git state, or overwriting tracked files) without
     explicit human authorization.
   - **Allow free use of a scratch workspace:** You may freely create and write files inside a non-git-tracked scratch
     folder (for example, `scratch/` or `.scratch/`) for temporary experiments, intermediate outputs, and tests. Do not
     commit scratch artifacts.

---

## Before you finish a change

Run these and show the output:

- `ruff check phrosty`
- `pytest` on the tests that touch your change. Tests that need a GPU (cupy) or `../photometry_test_data` may not run
  everywhere; say which ones you could not run.
- The changelog checks that CI runs: `towncrier check --compare-with origin/main` and
  `towncrier build --draft --version x | grep '#<PR number>'`.

Then re-read your own diff as a reviewer who joined last week. Simplify anything you had to think twice about.

---

## Changelog

- One towncrier fragment per change in `changes/`, named after the **pull request number**, not the issue:
  `changes/<PR>.<type>.rst`, with type `bugfix`, `feature`, `docs` or `phrosty`. Several fragments of one type are
  `<PR>.<type>.1.rst`, `<PR>.<type>.2.rst`, and so on. CI fails if the draft changelog has no `#<PR>`.
- If you write the fragment before the PR exists, rename it once the PR number is known.
- In the PR description, use `Closes #N` (or `Fixes`, `Resolves`) for each issue the PR finishes, and say when it
  overlaps or will conflict with another open PR.

---

## Commit messages and PR descriptions

- Keep all Git commit messages and pull request (PR) descriptions as minimal and concise as possible.
- **Commit messages:** Use a single short line in imperative mood (e.g., `fix token refresh race condition`). Omit body
  paragraphs, bullet lists, and sign-off trailers.
- **PR descriptions:** Write a 1–3 sentence summary of what changed and why. Use short bullet points only when grouping
  distinct changes; avoid multi-section templates, long background explanations, or filler.
- Never include AI attribution lines, marketing language, or redundant restatements of diffs.
- Besides the summary, a PR description has the lines the rules above ask for: `Closes #N` for each issue it finishes,
  whether results change under the default settings (Hard rule 6), and whether it overlaps or will conflict with another
  open PR.

---

## Documentation

- Every config setting and every light-curve column is explained in `docs/usage.rst`: what it does, its default, and its
  units. Add or update these in the same pull request that adds or changes the setting or column.
- Write in plain English.

---

## Tests

- New code comes with tests in `phrosty/tests/` that run without a GPU or real data: synthetic images and catalogs with
  known answers (injected stars of known flux, known zeropoint offsets).
- Check that a new test can fail: break the code on purpose, see the test fail, and put the code back.
- The tests use `phrosty/tests/phrosty_test_config.yaml` through the session `config` fixture in `conftest.py`. A new
  config key goes into that file too.

---

## Code style

Match the code around you. In particular:

**Layout and docstrings**
- Spaces inside parentheses and brackets, as in the rest of the code: `f( x, y )`, `d[ key ]`. Lines up to 120
  characters.
- numpydoc docstrings: a one-line summary, then `Parameters` and `Returns` sections laid out like the existing ones. Every
  new function and method gets one, and a new argument is added to its function's docstring.
- Imports at the top of the module, grouped as in the existing files. No imports inside functions.
- American spelling ("center", not "centre"). Write "Roman Space Telescope", not "space telescope".

**Comments**
- **Explain *why* in inline comments:** Write plain-language comments that explain intent, constraints, or
  invariants—not what the syntax literally does.
- No labels such as "Fix 1" or "fix 4", and no details from a particular investigation (object names, data runs,
  measured numbers). Put those in the issue or the PR, and refer to the issue number if needed.
- Don't change unrelated lines, including the comment style around your change (such as the extra indent on the
  continuation lines of a comment).

**Config, not hard-coded numbers**
- Every tunable number (thresholds, radii, box sizes, counts, tolerances) is a config setting, with its value set in
  `phrosty_config_default.yaml` (with a short comment) and in `phrosty/tests/phrosty_test_config.yaml`.
- Read config in `Pipeline` and `PipelineImage` with `self.config.value( 'photometry.phrosty....' )`. Don't add a
  `default=` fallback for a new key, because the default config holds the value. Keys that are optional by design (such as
  `psf.params` and `sfft.sfft_kwargs`) are the exception, as are `sfft.nonlinear_threshold` and `sfft.footprint_radius`,
  which fall back to their old values with a warning (#256).
- Algorithm code lives in focused modules as plain functions that take their settings as arguments (for example
  `phrosty/zeropoints.py`, `phrosty/diagnostics.py`, and `sky_subtract` in `phrosty/imagesubtraction.py`). `Pipeline`
  reads the config and passes the values in. Don't grow `pipeline.py` with new algorithms.
- Don't hard-code what the code already knows. For example, the SFFT backend comes from `sfftifier.op`, not
  `FFT_BACKEND="Cupy"`.

**Failures**
- **Catch specific exceptions only:** Never use bare `except:` blocks or catch broad `Exception` instances just to pass
  silently. Always catch specific exception types and handle or surface errors deliberately.
- Don't catch broad exceptions just to log a warning and carry on.
- A pipeline step follows the existing pattern. Each GPU step in `run()` has its own `try`. On a failure it sets
  `i_failed_gpu = True`, logs, and, with `catchfailures`, appends to `self.failures['<step>']`. A new step adds its key to
  the `self.failures` dict in `Pipeline.__init__`. A per-image CPU step records the failure with `catchfailures` and raises
  without it, as sky subtraction does.
- Say what a failure does to the output (for example, that the pair gets no photometry).

**Structure and names**
- **Prioritize human readability:** Write clear, straightforward code that favors maintainability over cleverness.
- **Prefer explicit control flow over dense expressions:** Use plain `for` loops and named intermediate variables
  instead of nested comprehensions, lambdas, or long chained one-liners. Simple single-level comprehensions are
  acceptable.
- Avoid `continue`, and `break` where practical. Put the conditions in a small yes/no helper or a single-level
  comprehension, so the loop handles only what passes.
- **Avoid regex unless necessary:** Use native string methods (`startswith`, `in`, `strip`, `split`, etc.) or
  standard-library parsers (`json`, `csv`, `datetime`, `pathlib`, `urllib.parse`) first. Use regular expressions only
  for genuinely complex pattern matching where string manipulation would be verbose, fragile, or error-prone.
- **Keep necessary regex modular:** When regex is required, keep expressions simple, well-named, and modular rather than
  writing monolithic patterns.
- **Keep typing and abstractions simple:** Prefer plain classes and straightforward inheritance over advanced typing
  machinery (`Protocol`, `TypeVar`, generics, or code-generating decorators) unless the complexity clearly pays off.
- **No global variables:** Avoid mutable or shared global state; pass dependencies and state explicitly.
- **Keep functions and methods narrowly scoped:** Each function or method should perform one clear logical task or
  operation (for example, parsing one header, building one request, or writing one output).
- **Separate concerns:** Do not mix I/O, validation, computation, and reporting in a single block. If a function
  requires deep nesting or multiple distinct sections, break it into smaller, independently testable units.
- Use descriptive variable names (`bkg_std`, `flux_templ`), not single letters or capitals (`A`, `B`, `sd`).
- Key dictionaries of images by `image.name` in `Pipeline` where appropriate, as the rest of the code does, not by `id()`.
- Reuse existing helpers instead of copying them (for example `bad_flags` in `imagesubtraction.py`).
- Don't import a name that starts with `_` from another module. Make it public and add it to that module's `__all__`.

**Speed**
- **Protect measurable performance:** Do not trade proven performance for readability. If a fast implementation is less
  clear, keep the fast version and add a comment explaining why it is written that way.
- Time new CPU work on a full-size Roman Space Telescope detector (4088 x 4088) with a realistic number of stars, and
  report the added run time per image or per pair.
- Avoid direct 2-D convolution with a large footprint; an FFT convolution (`scipy.signal.fftconvolve`) gives the same
  result much faster.
