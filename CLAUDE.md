# qespace_crystallography: instructions for Claude Code

`qespace_crystallography` is scientific code for the description of crystals:
lattices and their frames (direct and reciprocal basis, UB, Q in explicit
frames), symmetry operations, space groups and magnetic space groups, atoms
and crystals built from them. It is the **foundation** of the qespace suite:
other qespace projects (lattice dynamics, spin waves, instrument models) are
meant to build on it, so **correctness, traceability and a stable, cheap
public API come before speed and features.**

Before planning anything, read the decisions in `decisions/` that touch the
task (design choices as ADRs in `decisions/adr/`, physics conventions as CONVs
in `decisions/conventions/`), then `ARCHITECTURE.md` (module map, test tree)
and `DEV.md` (commands, dependencies, releases). Precedence: this file < an
ADR and this file < a CONV. A CONV defines the physics, never how the code
exposes it (names, arguments, shapes); an ADR decides the design, citing the
CONVs it builds on, and defines no convention. `ARCHITECTURE.md`, `DEV.md`
and `README.md` describe; when they disagree with a rule, the rule wins. Flag
every disagreement to the maintainer.

Lines marked `OPEN:` are not decided yet. Do not decide them yourself; ask.

## 1. Nothing reaches `main` unreviewed

No change reaches `main` before the maintainer has read its diff. The same
holds for subagents and worktrees.

### 1.1 Before you start

1. The working tree must be clean, so the diff shows only your change. If it
   isn't, stop and ask; don't commit other work to make room.
2. **Estimate the work package** and say it in one line: how many logical
   changes (commits, section 9), which modules, what you will test. One change
   → 1.2. Two or more changes that belong together (e.g. a core change and its
   test, then the API using it, then docs) → **suggest a branch** (1.3), with
   its name, and wait for the maintainer's OK. The maintainer may also ask for
   a branch, or for single changes, at any time.

### 1.2 A single change

1. Write the change to the files. Do **not** stage or commit it.
2. Summarise it in chat: what changed, why, how it was checked (numbers), what
   was not checked. Print the proposed commit title and body (section 9).
3. The maintainer reviews the diff, may edit it, and approves by committing or
   by telling you to commit, with the chosen message. Approval covers that
   diff only; anything you change afterwards needs a new review. Follow-up
   edits the change seems to call for (tracking files, pointers) are a change
   of their own: show them and ask. Report a slip at once.
4. One unreviewed change at a time: don't start the next one while the last is
   uncommitted.

### 1.3 A branch

1. Only after the maintainer's OK to the suggested branch, or on their request.
2. One branch per work package, named `<type>/<topic>` (types as in section 9,
   e.g. `feat/reciprocal-frames`), cut from an up-to-date `main`.
3. Commit on the branch without asking, one logical change per commit,
   following section 9, each green on its own (`uv run pytest`).
4. Stop and report after the work package is done or after about 5 commits,
   whichever comes first. If the work turns out larger than estimated, stop
   and say so before going on.
5. The report: the commits (`git log --oneline main..<branch>`), test numbers,
   what was not checked, and the command for the diff
   (`git diff main...<branch>`).
6. Corrections after review are new commits on the branch. The maintainer
   merges (`git merge --no-ff`), or tells you to merge a branch they have
   reviewed. Never merge into `main` or commit on `main` yourself otherwise.

### 1.4 Always

1. Stage explicit paths, never `git add -A` or `git add .`.
2. Never push. Never tag, amend, rebase, reset, force or otherwise
   rewrite history. Delete a branch only after it is merged and the maintainer
   agrees.

## 2. Working with the maintainer

1. The maintainer is a physicist, strong in Python. Explain physics choices in
   physics terms, code choices briefly.
2. Read-only requests ("review", "advise", "plan", "read only") change no files.
3. Plan first for anything touching more than one module, the public API, or the
   physics: show the plan (goal, steps, files, risks, test plan) and wait for OK.
4. Ask when a choice changes the outcome: conventions, units, frames, settings,
   scope, API. Give every question a short ID (`Q1`, `Q2`, ...) so the
   maintainer can answer by ID.
5. Report outcomes with numbers: tests passed / failed / xfailed, deviations
   from references and the tolerance used, versions. Say what was not verified.
   For changes to files the maintainer reads in the diff, give the main
   ideas in a few lines, not the content again; where a line rests on
   earlier decisions, say in a clause what they were.
6. Where you may look and write:
   1. Scratch work (temporary tests, plans, renders) goes to a place of your
      choice, never into tracked files.
   2. Other projects in the qespace folder only on the maintainer's written
      request naming the project and what to look for (e.g. "see `spinwaves`
      for how the lattice was used there"). Read them; don't edit them.
   3. Never read, list or search anything outside the qespace folder. If
      something isn't there, ask where it is.
   4. `tmp/` holds the maintainer's private sources (copyrighted papers, their
      images and text, e.g. the International Tables): never commit, quote or
      publish anything from it.

## 3. This project in the qespace suite

1. **It stands alone.** It works when cloned on its own and never reads the
   qespace workspace, its `RESEARCH/` or another project's files. What the
   suite decides reaches this repository through the maintainer: as a brief
   (a wish: what should be true and why, never how), or as a convention to
   adopt (section 4.4).
2. **It is the bottom layer.** It imports nothing from qespace. Other projects
   import it, so its public API and its conventions are promises: a change to
   either is breaking for them (section 9.2), and is planned with the
   maintainer.
3. **It stays cheap to depend on:**
   1. no runtime dependency beyond numpy; anything else (plotting, GUI,
      spglib) is an optional extra, imported lazily inside functions;
   2. `import qespace_crystallography` reads no data table and configures no
      logging; tables load on first use; modules log to their own logger and
      never configure handlers;
   3. dependency floors are the lowest versions that work, never exact pins.
4. **Scope.** Crystallography only: lattices, frames, symmetry, atoms and
   crystals. Bond shells and symmetry-equivalent pairs belong here; exchange,
   spin-wave or scattering physics don't. Data tables were copied from
   spinwaves in full for safety and are being trimmed: ion data, form
   factors, isotopes and colours are not this project's (the planned
   `qespace_neutrondata` will hold them). Build nothing new on them; when
   unsure whether something belongs here, ask.
5. No local paths (`../...`) in `[tool.uv.sources]`; an unreleased dependency
   is pinned by git commit.
6. Releases are git tags `vX.Y.Z` on `main`, made by the maintainer.
7. Licence: GPL-3.0-or-later (`LICENSE`). Don't copy code under a licence that
   isn't compatible with it; code from elsewhere keeps its notice and is named
   in the commit body.

## 4. The physics is the maintainer's decision

1. Physics conventions are the maintainer's to set, as CONVs in
   `decisions/conventions/`. For this project they include at least: whether
   the reciprocal basis and Q·r carry 2π; the Cartesian frame attached to the
   direct and reciprocal basis, and UB; fractional (uvw, hkl) versus
   Cartesian (xyz) coordinates; units (Å, Å⁻¹); space-group settings and
   origin choices; magnetic-group notation (BNS, OG) and the sign of time
   reversal. Don't pick one; a draft or a part marked `OPEN:` is not decided.
   When code, a reference code or the International Tables disagree, record
   the case as a strict `xfail` with the reason and ask.
2. **Never invent a value silently.** No hard-coded physical constants,
   lattice parameters or tabulated values without a source:
   1. physical constants live in one module, with their source (e.g. CODATA
      year);
   2. literature structures carry units and a reference (DOI, ICSD or
      Bilbao entry) next to the values;
   3. a value that is missing is reported as missing, not guessed.
3. Every quantity in the API and in docstrings states its unit and its frame.
4. **Conventions from elsewhere.** A convention drafted in the qespace
   workspace, or taken from another project, is adopted here as a CONV of
   this project, in its own words and numbering, with its test; it says where
   it came from (`research:CONV-0001`, `lswt:CONV-0003`). Outside this
   repository this project's IDs are cited as `crystallography:CONV-xxxx`.
   Another project's conventions aren't binding here unless adopted.

## 5. Environment

1. Windows. Managed with `uv` only: no `pip`, `conda`, `venv`, `poetry`.
   `python` is not on the PATH; use `uv run`.
2. **Ask before adding any dependency**, runtime or dev, with one sentence on
   why numpy, the standard library or existing code can't do it.
3. Don't change the maintainer's `.venv` for experiments: use
   `UV_PROJECT_ENVIRONMENT=<short temp path>` or
   `uv run --no-project --isolated ...`. Keep temp paths short; deep paths
   break numpy DLL loading.
4. Run `uv` installs one after another, never in parallel (they race in the
   uv cache on Windows).
5. `uv.lock` is tracked. After editing dependencies run `uv lock`; change the
   version only with `uv version`.
6. Preserve a file's line endings when editing it.

## 6. Code

1. The core is computational and needs only `numpy`; no `scipy`. Plotting
   and other optional packages are extras, imported lazily inside functions;
   `import qespace_crystallography` never imports them (section 3.3).
2. Prefer the smallest change that works: plain functions, explicit code, no
   layers or abstractions before a feature needs them. When one is added,
   update `ARCHITECTURE.md` in the same change.
3. Relative imports inside the package (`from .lattice import Lattice`).
4. Reformatting the maintainer's hand-written code is welcome. Do it as its own
   change (`style:`), not mixed into a change of behaviour.
5. Every public module, class and function has a NumPy-style docstring: what it
   does or returns, units, frames, conventions, and array shapes.
6. Validate arguments (shape, orthogonality, a valid group operation) at the
   public boundary, not deep inside computations.
7. Exact where exactness is the point: fractional translations and positions
   stay exact (`Fraction`) where the design says so; don't replace them with
   floats to save time.
8. Numerical checks are relative to the scale of the checked object and use
   tolerances from one config place, read at call time. No ad hoc absolute
   thresholds.
9. numpy 1 and 2 must both work:
   1. arrays hashed via `tobytes()` get an explicit dtype (`np.int64`);
   2. convert numpy scalars with `float()` before `Fraction`;
   3. don't depend on which duplicate `np.unique` keeps on object arrays;
      deduplicate explicitly;
   4. keep numpy scalar reprs (`np.float64(1.0)`) out of strings, labels and
      hashes;
   5. no APIs removed in numpy 2 (`np.float_`, `np.product`, `np.in1d`,
      `ndarray.ptp`, ...).
10. Numerical kernels don't print. Public entry points warn and log once per
    call.

## 7. Tests

1. `tests/` mirrors the package: `qespace_crystallography/<pkg>/<module>.py`
   is tested in `tests/<pkg>/test_<module>.py`. Move and rename tests with
   their modules. No `__init__.py` in `tests/`.
2. Test behaviour through the public entry point and assert a result, not just
   that the code ran. Prefer `parametrize` or tables over copied tests.
3. A bug fix comes with a test that fails without the fix.
4. **Never loosen or delete a test to make it pass.** Fix the code, or record
   the bug as a strict `xfail` with the reason.
5. Check against independent results: group axioms (closure, identity,
   inverses, associativity), group orders and generators against the
   International Tables or the Bilbao Crystallographic Server, the duality of
   direct and reciprocal bases, volumes and metric tensors, round trips
   between frames (uvw ↔ xyz, hkl ↔ Q), known structures with a reference.
6. Every accepted CONV gets a test that names its ID; it may be written after
   the CONV is accepted.
7. Regression reference data are regenerated only after a deliberate change of
   results, and the summary and commit body say so, with the size of the change.
8. Before finishing: `uv run pytest` and the checks `DEV.md` lists.
   `OPEN:` ruff and nox as in qespace_cft?

## 8. Documentation

Keep in sync with the code, in the same change: the module map and test tree in
`ARCHITECTURE.md`, the commands in `DEV.md`, the usage in `README.md`
(copy-pasteable commands). Record significant design decisions as short ADRs
in `decisions/adr/`, and physics conventions as CONVs in
`decisions/conventions/`, each from the `_template.md` there. Only the
maintainer accepts one. An accepted one is edited only editorially (typos,
links, wording that keeps the meaning); any other change is a new one that
supersedes it.

## 9. Commit messages (section 1.2 and 1.3)

1. [Conventional Commits 1.0](https://www.conventionalcommits.org):
   `type(scope): description`, lower-case imperative, no full stop, at most 72
   characters. A body after a blank line says why. Footers last.
2. Types: `feat`, `fix`, `docs`, `test`, `refactor`, `perf`, `style`, `build`,
   `ci`, `chore`. A change that breaks the API, changes computed results or
   changes a convention gets `!` and a `BREAKING CHANGE:` footer saying what
   changed; projects that build on this one read it.
3. One logical change per commit, each commit green on its own (e.g. core
   change and its test, then the API using it, then docs).
4. Staging: see 1.4.

## 10. Definition of done

1. Tests added or updated, `uv run pytest` green (numbers reported).
2. No new dependency without approval; no `OPEN:` decided without the
   maintainer.
3. Docs updated (section 8).
4. A summary for the maintainer: what changed, how it was checked, what was
   not, the proposed commit message, or the branch report (1.3.5) when a
   branch was used. Nothing on `main` until the maintainer has reviewed it
   (section 1).

## 11. Advisor and implementer sessions

The maintainer may work with two kinds of session. A session that is neither
(e.g. a single change on request, 1.2) follows sections 1–10 as before.

1. The **advisor** discusses with the maintainer, writes the decisions the
   maintainer takes (CONVs, ADRs) and the tracking files (`PLAN.md`, and
   `AUDIT.md` or `ROADMAP.md` once they exist), and reviews implementers'
   branches. It may write API mock-ups into `examples/`: a design is judged
   on a mock-up before it is coded. It never changes package code or tests.
   Whenever it writes or changes this file, an ADR or a CONV, it checks that
   each keeps to its domain: this file no design or physics, a CONV no
   implementation, an ADR no convention.
2. An **implementer** carries out `PLAN.md`, section *Now*, and nothing else.
   It starts only on the maintainer's word, with that plan committed on
   `main`, and works in its own git worktree, cut from `main`, on the branch
   the plan names (`<type>/<topic>`, 1.3.2); a branch the tooling gives
   (e.g. `claude/<slug>-<suffix>`) is renamed to it before the first commit.
   The plan is the maintainer's OK to the branch (1.3.1).
3. The implementer touches only the files the plan lists and decides no
   `OPEN:` item and no convention. If something outside the plan seems
   needed, it stops and reports. It reports as in 1.3.5 and stops.
4. The advisor reviews the branch on its own: the scope against the plan's
   files, the tests and checks run by itself, the step's own checks against
   its own data, the accepted ADRs and CONVs, the CONV tests and the commit
   messages. Corrections go back to the same implementer. The maintainer
   merges, or tells the advisor to; the advisor then replaces the plan's
   *Now*.
5. A design is decided in code: a short draft ADR is implemented on a branch,
   corrected in place while the branch is open, and accepted by the
   maintainer when it merges. Signatures and argument lists belong in
   docstrings and tests, not ADRs.
6. Worktrees live under `.claude/worktrees/` inside this repository, so they
   are within the qespace folder (2.6.3); git ignores them.
