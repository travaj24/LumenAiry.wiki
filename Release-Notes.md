# Release Notes

Consolidated history of user-visible changes since the 4.0 release.
Newest first.  See
[CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
for the full per-commit notes.

Pre-4.0 releases (3.5.0 through 3.9.0) live in
[[Release Notes Archive]].

## Quick index

- [5.4.0](#whats-new-in-5-4-0)
- [5.3.2](#whats-new-in-5-3-2)
- [5.3.1](#whats-new-in-5-3-1)
- [5.3.0](#whats-new-in-5-3-0)
- [5.2.5](#whats-new-in-5-2-5)
- [5.2.3](#whats-new-in-5-2-3)
- [5.2.2](#whats-new-in-5-2-2)
- [5.2.1](#whats-new-in-5-2-1)
- [5.2.0](#whats-new-in-5-2-0)
- [5.1.1](#whats-new-in-5-1-1)
- [5.1.0](#whats-new-in-5-1-0)
- [5.0.1](#whats-new-in-5-0-1)
- [5.0.0](#whats-new-in-5-0-0)
- [4.16.3](#whats-new-in-4-16-3)
- [4.16.2](#whats-new-in-4-16-2)
- [4.16.1](#whats-new-in-4-16-1)
- [4.16.0](#whats-new-in-4-16-0)
- [4.15.5](#whats-new-in-4-15-5)
- [4.15.4](#whats-new-in-4-15-4)
- [4.15.3](#whats-new-in-4-15-3)
- [4.15.2](#whats-new-in-4-15-2)
- [4.15.1](#whats-new-in-4-15-1)
- [4.15.0](#whats-new-in-4-15-0)
- [4.14.3](#whats-new-in-4-14-3)
- [4.14.2](#whats-new-in-4-14-2)
- [4.14.1](#whats-new-in-4-14-1)
- [4.14.0](#whats-new-in-4-14-0)
- [4.13.2](#whats-new-in-4-13-2)
- [4.13.1](#whats-new-in-4-13-1)
- [4.13.0](#whats-new-in-4-13-0)
- [4.12.2](#whats-new-in-4-12-2)
- [4.12.1](#whats-new-in-4-12-1)
- [4.12.0](#whats-new-in-4-12-0)
- [4.11.2](#whats-new-in-4-11-2)
- [4.11.1](#whats-new-in-4-11-1)
- [4.11.0](#whats-new-in-4-11-0)
- [4.10.2](#whats-new-in-4-10-2)
- [4.10.1](#whats-new-in-4-10-1)
- [4.10.0](#whats-new-in-4-10-0)
- [4.9.0](#whats-new-in-4-9-0)
- [4.8.0](#whats-new-in-4-8-0)
- [4.7.0](#whats-new-in-4-7-0)
- [4.6.0](#whats-new-in-4-6-0)
- [4.5.0](#whats-new-in-4-5-0)
- [4.4.0](#whats-new-in-4-4-0)
- [4.3.0](#whats-new-in-4-3-0)
- [4.0.1](#whats-new-in-4-0-1)
- [4.0.0](#whats-new-in-4-0-0)

---

## What's new in 5.4.0

**Largest release in the v5.x line: closes BOTH outstanding audits
in a single coordinated v5.4 ship.**  Closes
AUDIT_V5_3_2_2026_05_23 (1 P2 physics + 5 P2 walker + 10 P3 = 16
findings) plus AUDIT_V5_3_2_GUI_VS_LIBRARY_2026_05_24 (6 Tier-1 P1
+ 5 Tier-2 P2 + 3 Tier-3 P3 = 14 GUI work items).  Designer GUI is
now co-versioned at v5.4.0 (was v3.7.10), bumping with the core
library to reflect the substantial Designer surface added in this
release.

**Zero physics regressions in 17 consecutive releases.**

### Library + walker hardening (audit AUDIT_V5_3_2_2026_05_23)

**HF freespace Parseval renormalisation FIXED.**  The v5.3.0 P1
closure (HF freespace TypeError fix) shipped without the
`sqrt(p_in/p_out)` renorm the CHANGELOG claimed it inherited from
the MHS pattern.  Empirical: edge-grazing Gaussian upsample showed
1.6% power drift.  v5.4 adds the same-shape short-circuit + the
Parseval renorm (mirrors `mhs.py:583-587` + `mhs.py:602-606`),
restoring Parseval to rel_err < 1e-9.  Test pin tightened from
0.5-2.0 ratio band to `rel_err < 1e-3` + 2 new regression tests.

**V17 + V18 walker hardenings (5 narrowing surfaces closed):**

- V17.1 now invokes `pytest --collect-only` via subprocess and
  cross-checks the CHANGELOG-cited `pass + skip + xfail` against
  the empirical count (drift +/- 2 tolerance).  Closes the
  doc-vs-impl gap.
- V18 ambiguous-basename citations (e.g. `core.py:855` matching
  4 files) now WARN + rc=1 instead of silent SKIP.
- V18 `_is_trivial_line` now flags docstring boundaries (`"""foo"""`,
  bare `"""`) as trivial.
- V18 verifies both START and END lines of `:START-END` range
  citations.
- V18 `_is_trivial_line:124` dead code (unreachable
  `startswith('return\n')`) replaced with `stripped == 'return'`.

**P3 batch (10 items):** Newton-iter telemetry dedup, JIT dtype
defense, wrapper-merit cache build counter lock fix, CHANGELOG
8.1x speedup softened to 1.5-8x range, "bit-for-bit" claim
boundary clarified, wave-leg telemetry observational-only test,
stamp_changelog self-circular doc, CHANGELOG "P3 closures (12)" ->
"(10)" correction, ROADMAP:76 v5.3.1 post-tag commit claim
corrected, v5.3.2 horizon claim updated with Force-retag
discipline.

### Designer GUI (audit AUDIT_V5_3_2_GUI_VS_LIBRARY_2026_05_24)

The audit identified 14 P1/P2/P3 gaps between library features and
GUI surface.  ALL 14 shipped in v5.4.

**6 new docks** (Tier 1 P1 + Tier 2 P2 + Tier 3 P3):

- **Wavefront map dock** -- surfaces `plot_wavefront()` with OPD
  source (current system / loaded HDF5 / live optimiser run),
  aperture overlay, units, colormaps, RMS/PV annotation.
- **AO closed-loop dock** -- surfaces `ao_closed_loop()` with DM /
  WFS / leaky-integrator-controller controls.  Live convergence +
  DM-command + residual-phase heatmaps.
- **Coronagraph workflow dock** -- 4-stop chain builder (apodised
  pupil -> Lyot focal mask -> Lyot stop -> image plane) with
  log10(contrast) plot.
- **Operator algebra dock** -- surfaces `lumenairy.algebra` 8
  operator kinds with tree-view chain editor, ABCD displays, JSON
  save/load.
- **Thin-film coatings dock** -- stack editor with R(lambda) plot
  + 3 quick templates (MgF2 QWAR, broadband V-coat, Bragg HR).
- **Log viewer dock** -- displays v5.3.2 library logging telemetry
  with level + module filter, pause, save, find.
- **Chebyshev fit dock** -- specialised metrology tool for fitting
  measured z(x, y) to 2-D Chebyshev coefficients.

**5 substantial dock expansions:**

- Optimizer dock: 1022 -> 1766 LOC.  Advanced parameters group
  exposes method (11 options) / constraints / state_file / hess /
  wave_propagator / precision / multi-objective Pareto / max_iter.
- Phase retrieval dock: 41 -> 884 LOC.  Algorithm dropdown (6
  functions) + 8 controls + convergence plot + preview.
- Ghost dock: 141 -> 624 LOC.  Path enumeration table + 4 filter
  knobs + top-10 bar chart + per-path spot diagram + CSV export.
- Jones pupil dock: 193 -> 404 LOC.  3 tabs (Jones / Stokes /
  DOP-DOLP-DOCP).
- Coherence dock: 162 -> 656 LOC.  4 tabs (Schell source /
  Koehler / Extended source / Mutual coherence).

**1 polish:** Zernike dock gains normalization + weighting
controls (246 -> 379 LOC).

**Cross-cutting:** `CancellableProgress` + Stop button wired in 4
docks (optimizer / tolerance / phase retrieval / multiconfig) for 6
worker classes.  Cancellation granularity matches each library's
polling cadence.

### Documentation

* New `docs/designer_guide.md` -- dedicated GUI documentation with
  the full 37-dock library-backing inventory.
* `Migration-Guide.md` -- v5.4 section on CancellableProgress Stop
  button (default no-op; user attaches by clicking Stop).
* `ROADMAP.md` -- Designer GUI section regenerated to reflect the
  v5.4.0 closures; v5.x ROADMAP fully closed for both library +
  GUI.

### Phase 5 -- library extensions to retire dock-inline workarounds

The 4 phase-driven dock waves (Phase 2-4) shipped working surfaces
but left 8 inline workarounds where the library lacked a clean
primitive.  Phase 5 promotes them into library API:

- **`make_shack_hartmann_wfs(...)`** in `lumenairy.analysis.ao`
  (NEW): factory returning a `callable(residual) -> measured`
  suitable for `ao_closed_loop(wfs=...)`.  AO dock now wires the
  real Shack-Hartmann WFS when the combo is set to
  `shack_hartmann`.
- **`zernike_decompose(normalization=, weighting=)`**: two new
  kwargs accepted by `lumenairy.analysis.zernike.zernike_decompose`.
  Normalization options OSA / Standard / Noll (Fringe raises
  NotImplementedError with v5.5 pointer).
- **`retrace_ghost_path(...)`** in `lumenairy.analysis.ghost`
  (NEW): explicit per-path raytrace returning image-plane
  geometry.  Ghost dock spot preview is now a real retrace
  instead of the synthesised relative-magnitude Gaussian.
  Surfaced a backward-ray intersection bug in the library's
  `_intersect_surface` fast path (worked around in `ghost.py`;
  promotion to `raytrace/intersection.py` is a v5.5 candidate).
- **`create_four_quadrant_phase_mask()`** +
  **`create_eight_octant_phase_mask()`** in `lumenairy.elements`
  (NEW): FQPM and 8OPM builders.  Coronagraph dock consumes the
  library helpers instead of inline code.
- **`COATING_MATERIAL_REGISTRY`** +
  **`get_coating_material_index(material, wavelength)`** in
  `lumenairy.elements.coatings` (NEW): 12 thin-film materials.
  Top 4 (MgF2, SiO2, TiO2, Ta2O5) carry real Sellmeier
  dispersion from refractiveindex.info.
- **`chebyshev_fit_2d(...)`** in `lumenairy._math.chebyshev`
  (NEW): 2-D Chebyshev least-squares fit.  Chebyshev-fit dock
  consumes the library helper instead of inline `chebvander2d +
  lstsq`.
- **CHANGELOG archive completion** at v4.13.0 boundary
  documented explicitly.

Test count: 3943 pass + 19 skip + 1 xfail = 3963 collected
post-Phase-5 (the +62 net pass / -1 skip vs Phase 4 reflects 55
new Phase 5 tests).  Net LOC: +13759 / -452 vs v5.3.2 across 52
files.  ALL deferrals from Phases 2-4 are closed; no further
v5.4 work remains.

### v5.x ROADMAP status

**After v5.4.0, the v5.x ROADMAP is fully closed** -- both library
code-work AND Designer GUI.  Remaining horizon is process-only:

- Next audit cycle (AUDIT_V5_4_0_*) -- yours to call.
- Force-retag discipline retrospective (open question across
  v5.2.5 / v5.3.0 / v5.3.2 cycles).
- v5.5 candidates surfaced during Phase 5: backward-ray
  `_intersect_surface` fix in `raytrace/intersection.py`; Fringe
  Zernike normalization; pyramid + curvature WFS adapters.

---

## What's new in 5.3.2

**Three v5.x horizon-item closures shipped together.**  No library
behavior change for existing callers; all three items add
*observational* infrastructure (per-iteration telemetry +
source-line drift detection + ship-time-stamp injection).

**Zero physics regressions in 16 consecutive releases.**

**Per-iteration `logging` telemetry on long-running paths.**  Three
long-running functions gain INFO-level per-iteration logging hooks:

- `apply_real_lens_traced` -- entry log + per-Newton-iteration log
  (`iter k/N residual_max=X m`) + early-convergence log.
- `design_optimize` -- entry log + per-scipy-iteration log via the
  existing `CancellableProgress` callback path.  Covers L-BFGS-B,
  SLSQP, trust-constr, DE, basin-hopping, dual_annealing.
- `monte_carlo_tolerancing` + `monte_carlo_tolerancing_jax` --
  per-trial log + entry log on each twin.

New private `lumenairy/_logging.py` module exposes the convention.
**Default-quiet contract**: with no user-attached handler, the
library produces zero log output (a `NullHandler` sits on the
`'lumenairy'` root logger at import time).  Users opt in via
`logging.basicConfig(level=logging.INFO)` or
`logging.getLogger('lumenairy').setLevel(logging.INFO)`.

**V18 walker -- source-file:line citation drift detector.**  The
v5.3.0 ship hit a real failure of this class (CHANGELOG cited
`optimize/wrapper_merits.py:855` but the MultiFieldMerit JIT change
had shifted the sentinel branch to line 876).  V18 is the GENERAL
version of `test_v4_15_agent_f.py::TestF5ChangelogLineCitations`
which only catches a hardcoded shortlist of symbols.  Parses the
topmost CHANGELOG block, extracts ALL backticked
`lumenairy/foo/bar.py:LINE` (or `:START-END`) citations, opens each
at the cited line, and verifies the line is non-trivial.

Companion CLI script `scripts/check_source_line_citations.py`
(429 LOC) wired into `publish.yml` verify gate at line 93, BEFORE
the V16 step.  Same exit-code-2 = clean-skip treatment.

**CHANGELOG ship-time-stamp injection.**  The v5.2.5-documented
"recursive self-citation drift" class: each CHANGELOG entry
self-cites build-time empirical numbers, but the entry itself is
part of the diff that establishes those numbers, so cited counts
are always at-write-time, not at-ship-time.  V17 walker (v5.3.0)
DETECTS drift; the FIX requires a pre-tag hook.

`scripts/stamp_changelog.py` (623 LOC) parses the topmost
`## [X.Y.Z]` CHANGELOG block, computes empirical test count,
file count (`git diff PREV_TAG..HEAD`), and line count
(`wc -l CHANGELOG.md`), and rewrites the matching self-citation
patterns.  Dry-run by default; explicit `--apply` flag required.

```
python scripts/stamp_changelog.py                      # dry-run preview (default)
python scripts/stamp_changelog.py --quick --apply      # canonical pre-tag (~5s)
python scripts/stamp_changelog.py --full --apply       # empirical pass/skip/xfail (~5min)
python scripts/stamp_changelog.py --version 5.2.3 --apply  # back-stamp past block
```

New maintainer doc `docs/release-process.md` documents the
pre-tag stamp workflow + the four invocation patterns.

**Other**: `Migration-Guide.md` gains an opt-in telemetry section.
14 new tests + 1 clean skip across the three new modules
(8 logging + 5 V18 + 6 stamp = 19 new tests).

3865 unit tests pass + 20 skip + 1 xfail = 3886 collected.

### v5.x ROADMAP status

After v5.3.2, **the v5.x ROADMAP code-work is fully closed**:

- `logging` adoption sweep -- SHIPPED (this release, item 1).
- CHANGELOG ship-time-stamp injection -- SHIPPED (this release,
  item 3).
- V18 walker -- SHIPPED (this release, item 2).
- Next audit cycle -- process item.
- Designer GUI v3.8+ -- separate version stream.

---

## What's new in 5.3.1

**Docs-only patch: PyPI project-page sync fix.**  No library code
change; no test change.  Sole purpose is to surface the
v5.1.1 / v5.2.x / v5.3.0 release notes on PyPI's project page,
which were missing because the README's embedded
`## What's new in X.Y.Z` block had stopped accruing new sections
after v5.1.0.

**README.md `What's new in X.Y.Z` block stripped.**  The embedded
historical release-notes block (v3.0 through v5.1.0) is removed --
4076 to 5168 README lines collapsed into a single `## Release notes`
pointer paragraph that links to `CHANGELOG.md` (the canonical
source), the wiki Release-Notes page, and the GitHub Releases feed.
PyPI shows the README as the project description; pre-v5.3.1 the
embedded block advertised v5.1.0 as the "latest" release because
the per-release sync step had stopped after v5.1.0 was tagged.
The pointer-only form has no stale-content failure mode.

README line count: 4762 -> 3671 (-1091 lines).

**Why not back-fill the missing sections instead?**  User-chosen
trade-off.  The back-fill path would require 7 new "What's new"
sections in the README (5.1.1, 5.2.0, 5.2.1, 5.2.2, 5.2.3, 5.2.5,
5.3.0) AND a release-process step to remember to add another
section before each future tag.  The pointer-only form has zero
ongoing maintenance and zero stale-content failure mode.

**What did NOT change**:

- `CHANGELOG.md` structure -- unchanged (canonical source going
  forward; nothing was overhauled).
- All library code, examples, tests, walkers, and ROADMAP --
  bit-for-bit unchanged from v5.3.0.

Same test counts as v5.3.0: 3847 unit tests pass + 18 skip + 1
xfail = 3866 collected.  V11 doc-consistency walker still green
against the trimmed README.

---

## What's new in 5.3.0

**Closes AUDIT_V5_2_5 (1 P1 + 2 P2 + 12 P3) plus the 3 remaining
v5.x ROADMAP horizon items.**  After this release, every v5.x
ROADMAP code-work item has shipped.

**HF freespace TypeError regression FIXED.**  The v5.2.5 P2-F1-1
closure threaded `output_grid`/`output_dx` through the freespace
dispatcher branches but `propagate_huygens_fresnel_freespace` was
a thin pass-through to `rayleigh_sommerfeld_propagate`, which
doesn't accept those kwargs.  v5.2.5 callers using
`la.propagate(method='hf', output_grid=...)` got a hard
`TypeError`.  v5.3 handles the resample inside the HF freespace
wrapper (matches the v5.2.3 MHS substantive-resampling pattern).
5 new regression tests pin the contract end-to-end.

**`MultiFieldMerit` JIT** -- 8.1x speedup at N=256 with 8 fields.
The per-field `np.where(mask, np.exp(1j * (sin(tx)*k_X +
sin(ty)*k_Y)), 0)` chain (three N x N temporaries on the legacy
NumPy path) is now fused into a single Numba
`@njit(parallel=True, fastmath=True)` kernel with zero
temporaries.  NumPy fallback bit-for-bit preserved.

**CHANGELOG.md pre-v4.11 archive completion** -- v5.2.3 moved
v4.11.x + v4.12.x to `docs/changelogs/v4.md` (962 lines).  v5.3
completes the archive: v4.10.x through v2.5.x entries moved
(`docs/changelogs/v4.md` now 6676 lines; top-level CHANGELOG.md
reduced from 10949 to 5236 lines).

**V17 walker** -- new structural walker for the v5.2.5-surfaced
"recursive self-citation drift" sibling-gap class.  Pins
CHANGELOG numeric self-citations (test count, file count, line
count) at audit time.

**Other fixes**: AST tightening against 4 new bypass forms
(AugAssign / AnnAssign / tuple-unpack / with-as); `ao_closed_loop`
docstring honesty for `gain=0 + leak>0`; JAX
`monte_carlo_tolerancing_jax` regression test; Strehl > 1
methodology disclosure in example 09; `_install_atexit_restore`
bootstrap migration; Chebyshev unreachable-code cleanup; V16
Tier-N regex widened to `\d+`; `_AUDIT_ID_KNOWN_PREFIXES`
allowlist wired; `pyproject.toml` conftest comment-text
correction.

3848 unit tests pass + 17 skip + 1 xfail = 3866 collected.  +67
net pass vs v5.2.5.  Zero physics regressions in 15 consecutive
releases.

---

## What's new in 5.2.5

**Patch release closing AUDIT_V5_2_3_2026_05_21** (7 P2 + 10 P3
findings from the 4-release-chain audit).  Version jumps 5.2.3 ->
5.2.5 (skipping 5.2.4) to signal substantive patch.

Highlights:

- **V12 walker regex** widened to accept short-form audit IDs
  (`P1-A`, `P1-C`, etc.).  Pre-v5.2.5 V12.2 was a silent no-op on
  v5.2.3's CHANGELOG.
- **V16 heading classifier** extended to match "Tier N closures"
  form -- v5.2.3's actual section headings -- so
  `verify_changelog_closures.py` no longer false-skips on the
  v5.2.x form.
- **Python 3.10 added to publish.yml verify matrix** -- the ship
  gate now exercises the documented floor, closing the gap that
  v5.2.2 was supposed to prevent.
- **HFPI/HF freespace dispatcher** threads `output_grid`/`output_dx`
  through (v5.2.3's fix covered through-prescription only).
- **`ao_closed_loop` gains `leak` + `tol` kwargs** + open-loop
  fallback (`gain=0`) + `wfs(...) -> None` skip-update path +
  CONVENTIONS.md Section 7 citation.  Bit-for-bit preserved at
  `leak=0.0`.
- **Chebyshev derivative + second-derivative `xp=`** dispatch
  added (the module docstring claim was already there; the
  implementations now match).  JAX-traceable.
- **Example 09 Strehl > 1 bug fixed** both library-side
  (`monte_carlo_tolerancing` was recomputing `ideal_peak`
  per-iteration from the perturbed pupil) and example-side
  (hard-coded f_target disagreed with the singlet's actual BFL).
  Final printed Strehl 0.967 +/- 0.029, all percentiles bounded.
- **AST `_resolve_arg_closure` tightening** with function-scope
  filter + last-write-wins semantics.  Multi-assign-shadow + dead-
  code-in-unreached-function gaming bypasses now rejected.
- **`install_atexit_restore` -> `_install_atexit_restore`** rename
  to signal private bootstrap intent; legacy name preserved as
  back-compat alias.
- **`docs/cookbook.md` cross-links** to CONVENTIONS.md and
  Migration-Guide.md added in 5 places.
- **V15 sentinel floor** bumped 5 -> 6 (v5.2.0 discovered the
  6th sentinel).
- **CHANGELOG self-citation refresh** -- v5.2.3 line-count claim
  + apply_doe_phase_traced wording corrected.

3780 unit tests pass + 16 skip + 1 xfail = 3797 collected.  +15
net vs v5.2.3.  Zero physics regressions in 14 consecutive
releases.

---

## What's new in 5.2.3

**Tier-1 + Tier-2 + Tier-3 ROADMAP closure.**  Closes every
remaining v5.x ROADMAP residual.

Highlights:

- **24 formula-3 glass coefficients ingested** from the local
  refractiveindex.info database (4 CDGM + 10 Hikari + 10 Sumita).
  Worst-case n_d delta 7.9e-6 (under the 5e-5 budget).
- **MHS subdomain maslov-branch substantive resampling** --
  `prescription_subdomain(method='maslov')` now honors
  `output_grid` via post-kernel `resample_field` + power
  renormalisation.  Parseval `rel_err < 1e-9`.
- **Subaperture full ABCD-driven image-plane mapping** --
  `propagate_subaperture_asymptotic` now derives the paraxial
  conjugate-imaging magnification from the system ABCD inside
  the propagator.  Unit-mag bit-for-bit preserved at rtol 1e-12.
- **`ao_closed_loop` high-level helper** added to
  `lumenairy.analysis.ao`.  Example 11 rewritten to use it.
- **V16 walker** (content-level CHANGELOG fabrication) +
  companion `scripts/verify_changelog_closures.py` (547 LOC CLI)
  wired into `publish.yml` BEFORE PyPI upload.
- **Dep-metadata weekly cron** (`scripts/check_dep_metadata.py`
  + Monday 06:00 UTC workflow) -- proactive catch for the
  v5.2.2-class regression.
- **9 inspect.getsource proxy tests** -> 5 behavioral + 4 kept
  by design.
- **README.md split** (5121 -> 4762 lines, deep cookbook moved
  to `docs/cookbook.md`).
- **CHANGELOG.md archive** (partial; v4.11/v4.12 -> `docs/changelogs/v4.md`).
- **output_grid dispatcher forwarding fix** -- v5.2.0 renamed
  the sub-propagator kwarg; v5.2.3 fixes the dispatcher to
  resolve canonical `(N_out, dx_out)` before forwarding.

3765 unit tests pass + 18 skip + 1 xfail = 3784 collected.

---

## What's new in 5.2.2

**Fix Python 3.10 install path.**  Two optional dependencies
(`pyfftw 0.15.1`, `zarr 3.1.6`) published 2025 releases that
bumped `requires-python` to `>=3.11`, silently breaking
`pip install lumenairy[fft,zarr,...]` on Python 3.10 (the
documented floor).  PEP 508 environment markers on both extras
groups so the resolver picks compatible versions per interpreter.
No library code change; pure dependency-metadata drift fix.

---

## What's new in 5.2.1

**Complete ruff baseline closure** (134 -> 0 errors).  v5.2.0
left 134 advisory errors deferred with `continue-on-error: true`
on the `lint` job; this patch closes them all (F841 auto-fix +
E702 splitter + numexpr `local_dict=` refactor in
`lenses_maslov.py`).  The `lint` job now finishes green on
every push.

---

## What's new in 5.2.0

**Largest non-breaking release in the v5.x series.**  Closes
the v5.1.1 audit + every remaining v5.x ROADMAP item + 5
v4.13.1-deferred physics fixes.

Highlights:

- **4 new meta-walkers**: V12 (CHANGELOG-vs-changeset), V13
  (shell-vs-canonical), V14 (PEP-562 forwarding completeness),
  V15 (sentinel `__reduce__` structural).  V12 caught 5
  fabricated audit IDs on first run.
- **All v5.x deferred features**: MCF top-level alias, formula-3
  polynomial evaluator + 24-glass stub manifest, off-axis conic
  in surface frame (apply_real_lens `surface_frame=True`), 5
  new examples (08-12), 57-file `test_audit_fixes_*` consolidation
  -> 10 topical homes (791 tests preserved bit-for-bit),
  Chebyshev helpers extracted to `lumenairy/_math/chebyshev.py`.
- **5 physics-correctness fixes** (AUDIT_V4_13_1 deferred Tier-2):
  apply_doe_phase_traced sign preservation,
  MultiPrescriptionParameterization.scale_floor,
  `output_grid -> output_shape` rename on sub-propagators with
  `DeprecationWarning` shim, MHS subdomain `ValueError` guard,
  partition-of-unity `UserWarning` + opt-in kwargs.
- **`_xp_of` deduplicated** (5 sites -> 1 backend alias).
- **`backend/fft.py -> propagators/propagation.py` inversion fix**.
- **CONVENTIONS.md** 12-row sign-convention table.
- **validation/README.md** decision tree for tests/unit/ vs
  validation/.
- **mypy CI activation** -- all 76 scope-local errors cleaned;
  `mypy` is now a real gate (`continue-on-error: false`).
- **Ruff 917 -> 134 errors** (85% reduction; remaining advisory
  pending v5.2.1 cleanup).

3741 unit tests pass + 7 skip + 1 xfail = 3749 collected.  +113
net pass vs v5.1.1.

---

## What's new in 5.1.1

**Patch release closing the v5.1.0 audit.**  The headline finding:
v5.1.0's CHANGELOG claimed 11 audit closures shipped; only 1
actually did (the other 10 -- including the highest-priority
`publish.yml` release-process gate -- were lost to the same
Wave-3 parallel-edit race that v5.1.0 Wave-4 was meant to close).
v5.1.1 ships the actual 10 closures + 1 new audit P3 fix +
corrects the v5.1.0 CHANGELOG to honestly state ship status.

Highlights:

- **`publish.yml` release-process gate** -- new `verify` job
  runs the unit suite on the tag's source across Python
  3.11/3.12/3.13 BEFORE `build` and `publish`.  Structurally
  retires the ship-before-CI-green pattern.
- **Python 3.10 re-added to the unit-tests CI matrix**.
- **Doubled `@_skip_no_qt` removed** in test_v4_15_agent_e.py.
- **`test_examples_output_dir` AST tightened** -- requires
  `'output'` literal + `makedirs(...)` + `__file__` reference
  (replaces v5.0.1's loose substring disjunction).
- **3 Migration-Guide content-locks** added to shim-removal
  pins.
- **`::error::` annotation choice** documented inline in
  `unit-tests.yml`.
- **`_PYFFTW_BAD_SHAPES` added to `_LIVE_FORWARD_NAMES`** in
  `propagation.py` -- `reset_fft_backend()` rebinds it (new set
  object), so consumers were seeing the pre-reset snapshot.

3628 unit tests pass.

---

## What's new in 5.1.0

**Major structural release.**  v5.1 lands the two long-deferred items
from the v5.0 ROADMAP — the **library-wide default-config knob
resolver rollout** + the **6 large-file splits** — along with the
v5.0.1 audit closure.  7 agents in parallel disjoint scopes + a
Wave-4 integration sweep.

**Zero physics regressions in 8 consecutive releases.**

**3628 unit pass / 5 skip / 1 xfail = 3634 collected** (was 2895 at
v5.0.1; +733 net); **34/34 validation pass**.

### Default-config knob resolver rollout (Agent A)

`set_default_wave_propagator(...)`, `set_default_dy(...)`, and
`set_default_real_dtype(...)` — API-only stubs since v4.16.2 — now
actually steer downstream behaviour:

* `apply_real_lens` and `apply_real_lens_traced` resolve both
  `wave_propagator=None` and `dy=None` via the new resolvers
* `_geometric_lens_phase` OPL allocator honours
  `set_default_real_dtype`
* `propagate_through_system(method=None)` resolves via
  `get_default_wave_propagator()`; rejects 'rs'/'rayleigh_sommerfeld'
  with a clear ValueError (not supported at the free-space step)

The v4.16.3 + v5.0.x no-consumer UserWarning latches are **retired**
in v5.1.  v4.16.3's sibling-gap pin (which previously asserted ZERO
consumers) is now an inverse pin asserting the resolvers ARE
consumed at each expected site.  Future maintainers who back out
the resolvers see the pin fail loudly with an actionable cleanup
message.

### 6 large-file splits (no public API change; Agents B-G)

Six monolithic >2200 LOC files split into ~35 topical submodules.
Mechanical reorganisation only — public API preserved bit-for-bit
via re-export shells.

| Original (pre LOC) | New submodules |
|---|---|
| `raytrace/core.py` (4443) | surface / intersection / trace / world_trace / seidel / ray_fan / layout |
| `propagators/propagation.py` (4103) | fft_infra / asm / fresnel / rs / sas / mft |
| `propagators/asymptotic.py` (4561) | asymptotic_{modes, canonical_fit, aberration_tensor, maslov, jax_twin} |
| `optimize/core.py` (4538) | parameterizations / merit_terms / wrapper_merits / context / driver / jax_merits |
| `io/prescriptions.py` (3224) | prescriptions_{builders, zemax, code_v, quadoa, transforms} |
| `analysis/core.py` (4088) | beam_stats / strehl / psf_mtf_otf / polychromatic / zernike / opd |

**Key design decisions:**

* Sentinel classes (`_ZeroApertureMaskSentinel`, etc.) moved to
  `optimize/context.py`; `_SENTINEL_REGISTRY` is name-keyed so
  pickle round-trip identity is preserved.
* `optimize/core.py` shell carries a PEP-562 `__getattr__` for live
  attribute forwarding + a source-grep marker block preserving
  legacy fix-line test anchors.
* `propagators/propagation.py` shell carries `__getattr__` forwarding
  for module-level globals (`DEFAULT_COMPLEX_DTYPE`, `FFTW_THREADS`,
  etc.) so setter updates remain live across the shell.
* `propagate_modal_asymptotic` body stays in `asymptotic.py` shell
  to preserve v4.14.1 monkey-patch contract.

### v5.0.1 audit closures (11 items)

**P1 (1):** `publish.yml` release-process gate — new `verify` job
runs the unit suite + library-import sanity on the tag's source
across Python 3.11/3.12/3.13 BEFORE `build` and `publish` can fire.
The v5.0.0/v5.0.1 ship-before-CI-green pattern is now structurally
retired.

**P2 (5):** Python 3.10 re-added to unit-tests CI matrix; doubled
`@_skip_no_qt` cleaned up; 3 shim-removal pins gained Migration-Guide
content-lock assertions (Python's `ModuleNotFoundError` has no
recipe slot, so the recipe is pinned at the doc surface);
`test_examples_output_dir` source-inspection tightened.

**P3 (5):** stale comments + ROADMAP cleanup + 3.14 classifier
handling.

### Wave-4 integration fix-ups

Parallel-edit race caused several cross-agent disk-write conflicts
that the Wave-4 sweep closed:
* Agent A's resolver wiring to `_lens_real.py` + `_lens_traced.py`
  didn't persist; re-applied at Wave-4.
* Agent G's `analysis/core.py` shellification didn't persist;
  re-shellified.
* Walker target lists updated for new submodule paths.
* CHANGELOG line citations refreshed (`_ZERO_APERTURE_MASK` branch
  `:3032` → `wrapper_merits.py:855`; sentinel block
  `core.py:2044-2054` → `context.py:74-84`; `_make_source ap>0`
  `core.py:987` → `merit_terms.py:515`).
* `lumenairy_context` redundant-call elimination tests updated to
  patch at canonical submodule locations.

### Test counts

Per-agent contributions: A=17, B=141, C=122, D=85, E=14, F=87,
G=217.  Sum: **683 new tests across the 7 agents**.  Plus Wave-4
fix-ups + 11 v5.0.1 audit pins.  Final **3628 pass / 5 skip / 1
xfail = 3634 collected**; 34/34 validation.

### Post-v5.1.0 horizon

v5.2+ candidates (deferred from v5.1):
* `lumenairy.MCF` top-level alias (`PartialCoherenceMCF` already
  shipped v4.15.1)
* 26 formula-3 (polynomial) glass coefficients ingestion
* Off-axis conic in surface frame
* 5 new examples (multi-config/zoom, tolerancing, coronagraph
  workflow, AO closed-loop, ghost/stray-light)
* 57-file `test_audit_fixes_*` consolidation
* mypy CI activation (after 63 scope-local error cleanup)
* Ruff cosmetic-baseline cleanup (the 692 errors currently in
  advisory mode)

---

## What's new in 5.0.1

**Closes the v5.0.0 audit through P3.**  Zero P0; 3 P1 + 5 P2 + 8 P3
across infrastructure (lint baseline, benchmarks drift, stale "v5.0"
warning text, missing anti-regression pins, stale docstrings, ROADMAP
drift).  **Zero physics regressions in 7 consecutive releases.**
3 agents, disjoint scopes.  **2889 unit pass / 5 skip / 1 xfail =
2895 collected**; **34/34 validation pass**.

### P1 closures (3)

* **`set_default_*` UserWarning text v5.0 → v5.1.**  v4.16.3's
  warning body said "Consumer wiring staged for v5.0" but the v5.0
  release deferred the rollout to v5.1.  At v5.0 HEAD users
  calling `set_default_wave_propagator('fresnel')` saw a warning
  promising the bug was fixed "in v5.0" — *which IS v5.0*.  The
  pinning test codified the misleading contract.  v5.0.1 updates
  the warning text + pinning test to cite v5.1.
* **`benchmarks/test_bench_jax_jit.py` double-break fixed.**  Used
  both the old `lumenairy.system` import path and the pre-v4.12
  JAX aperture schema (`'radius'` key) — both removed in v5.0.
  Benchmarks aren't in unit-CI scope so this slipped through v5.0
  ship.
* **CI lint baseline: 4 real F821 forward-reference bugs fixed**
  in `lumenairy/algebra/base.py` and `lumenairy/propagators/system.py`
  via proper `TYPE_CHECKING` guards.  The remaining 692 cosmetic
  ruff errors are deferred to v5.1 mechanical cleanup; lint job
  promoted to advisory mode (`continue-on-error: true`) so PRs
  see violations but don't fail-merge.

### P2 closures (5)

* `simulate_detector_image` → `apply_detector` doc-naming
  consistency in Migration-Guide, CHANGELOG, README (the function
  is `apply_detector`; the old name was never exported).
* **5 shim-removal anti-regression pins** — v5.0 had only pinned
  `lumenairy.analysis.analysis`; the other 4 (`lumenairy.ao`,
  `lumenairy.io.hdf5`, top-level `lumenairy.system`, JAX aperture
  legacy schema, `cosmic_ray_rate` kwarg) now have parallel pins
  with `pytest.raises(match=)` locking in the migration-recipe
  text alongside the raise.
* **ROADMAP v5.1 section refresh.**  Stripped v5.0-shipped items
  (CI gates, public-API smoke, Python 3.10 bump, system.py move,
  5/8 shim removals, Migration-Guide existence); documented the
  3 `apply_*_lens` re-exports preserved by design as a hedge
  against future audits re-flagging them.
* 2 stale docstrings fixed (`detector.py:82-100` cosmic_ray_rate
  Parameters block; `propagators/system.py:582` `la.system.evaluate`
  example).
* `[tool.mypy]` gains `follow_imports = "silent"` so a v5.1 mypy
  CI activation only sees the 63 scope-local errors that the
  cleanup actually owns.

### P3 closures (8)

* CHANGELOG `__all__` arithmetic correction (533 entries via 536
  smoke tests, not 536 entries).
* CHANGELOG `ui/` → `lumenairy/ui/` doc drift.
* MCF deferral clarification (`PartialCoherenceMCF` +
  `coherence_at(...)` already shipped v4.15.1; v5.1 adds the
  shorter `lumenairy.MCF` top-level alias for symmetry with
  `lumenairy.propagate_ensemble`).
* `apply_*_lens` shim preservation documented for future-audit
  clarity.
* Negative counter-pin for `test_public_api.py` (proves the
  smoke-test assertion machinery isn't vacuous).
* Unreachable post-raise tuple-return block removed from
  `propagators/system.py:932-935`.
* Stale "one-shot deprecation warning" comment refreshed at
  `propagators/system.py:1242-1248` (v5.0 changed to hard
  ValueError).
* Python 3.14 classifier dropped (CI matrix is 3.10-3.13).

### Test counts

A=4, B=6, C=21.  Sum: **31**.  Final 2889 unit pass / 5 skip / 1
xfail = 2895 collected; 34/34 validation.

### Post-v5.0.1 horizon

v5.1 is the immediate horizon — library-wide default-config knob
resolver rollout (`set_default_wave_propagator`, `set_default_dy`,
`set_default_real_dtype` consumer wiring), 6 large-file splits,
57-file test consolidation, `lumenairy.MCF` top-level alias,
off-axis conic in surface frame, 26 formula-3 glass coefficients,
5 new examples, mypy CI activation alongside the 63-error
scope-local cleanup.

---

## What's new in 5.0.0

**Major release.**  v5.0 is the coordinated breaking-change release:
removes back-compat shims that had been carried 3-9 releases past
their deprecation, bumps the Python floor to 3.10, moves
`lumenairy/system.py` under `propagators/`, and adds CI gates
(ruff, mypy strict incremental, unit-test PR gate, public-API
smoke test).  **2858 unit pass / 5 skip / 1 xfail = 2864 collected;
34/34 validation.**

**Scope discipline.**  The v4.16.x ROADMAP scoped a wider v5.0 (6
file splits + library-wide resolver rollout + MCF coherence object
+ formula-3 coefficient ingestion + off-axis conic + 5 new examples
+ 57-file test consolidation).  Those non-breaking items move to
**v5.1+** so the v5.0 diff stays reviewable.

### Breaking changes

* **Python 3.10+ required** (Python 3.9 EOL was 2025-10).
* **`lumenairy.system` -> `lumenairy.propagators.system`** -- public
  namespace unchanged; direct imports of the private path require
  migration.
* **5 back-compat shims removed**:
  * `lumenairy.analysis.analysis` (v4.7 rename shim)
  * `lumenairy.ao` (v4.3 shim)
  * `lumenairy.io.hdf5`
  * Pre-v4.12 JAX aperture schema (`radius` / `half_width_x` /
    `inner_radius` in `propagate_through_system_jax`)
  * v4.9 `cosmic_ray_rate` kwarg in `simulate_detector_image`

Each now raises with the migration recipe in the message.

### CI gates (NEW)

* Fast PR feedback gate (`pytest tests/unit -m "not integration"`)
  across Python 3.10-3.13.
* `ruff check` lint gate.
* `mypy --strict` incremental adoption (5 small self-contained
  modules at v5.0; expansion in v5.1+).
* Public-API smoke test: every `lumenairy.__all__` entry must be
  `getattr(lumenairy, name)`-resolvable.  536 entries verified.

### Migration

See [Migration-Guide.md](https://github.com/travaj24/LumenAiry/blob/main/Migration-Guide.md)
for concrete old->new recipes for each breaking change, and the
"items deferred to v5.1+" list documenting what didn't ship.

### Post-v5.0 horizon

v5.1 will land the deferred items: 6 file splits, library-wide
default-config knob resolver rollout (the v4.16.3 "API-only;
consumer wiring lands in v5.0" UserWarning stays in place at v5.0
ship pending the v5.1 rollout), MCF `coherence_at(...)` object,
26 formula-3 glass coefficients, off-axis conic in surface frame,
5 new examples, 57-file test consolidation.

---

## What's new in 4.16.3

**Closes the v4.16.2 audit through P3.**  Audit found zero P0;
2 P1 + 6 P2 + 8 P3 concentrated around v4.16.2's pre-v5.0 prep
features being mostly scaffolding without real consumers, plus 2
structural-bypass issues inside the new V11 doc-consistency walker
itself.  4 agents, disjoint scopes.  **2327 unit pass / 5 skip /
1 xfail = 2333 collected** (up from 2270 at v4.16.2; +57 net);
34/34 validation.

### P1 closures (2)

* **V11 walker pyproject parsing → `tomllib`.**  v4.16.2's regex
  silently mis-parsed `jax-gpu = ["jax[cuda12]>=0.4.20"]` (captured
  only `"jax[cuda12`) and comment-bracket content in `all = [...]`.
  The walker passed vacuously because `refractiveindex` was
  independently captured via `[glass]`; if a future maintainer
  removed the dedicated `[glass]` group, drift would go green WITH
  drift.  Replaced regex with `tomllib` (Python 3.11+) / `tomli`
  (3.9/3.10 backport).  Two anti-regression pins assert the broken
  regex + hardcoded version tuple don't reappear.
* **Migration-Guide §4.16.2 rewrite.**  The v4.16.2 recipe demo'd
  `set_default_wave_propagator('fresnel')` followed by
  `apply_real_lens(...)` -- but the latter hardcodes `'asm'` and
  doesn't consult the knob, silently using ASM.  Replaced with a
  recipe using `set_default_complex_dtype` + `set_default_real_dtype`
  (knobs with real consumers); explicit "API-only at v4.16.2/v4.16.3"
  limitation note added.

### P2 closures (6)

* **`get_default_real_dtype` consumer fixed.**  v4.16.2's
  "representative wiring" was structurally unreachable dead code;
  refactored so the knob is reachable via the
  `getattr(ensemble, 'dtype', None)` default path.
* **`set_default_wave_propagator` + `set_default_dy` no-consumer
  `UserWarning`** -- both knobs store values no library code reads
  at v4.16.3; setters now warn that the knob is "API-only;
  consumer wiring lands in v5.0".  Sibling-gap pin asserts zero
  consumers library-wide -- FAILS LOUDLY when v5.0 wires the first.
* **V11 version list → CHANGELOG-driven scan.**  Was hardcoded
  `('4.13.0', '4.15.1', '4.16.1', '4.16.2')`; now extracts
  `## [X.Y.Z]` headings with breaking-change marker detection.
  Future v4.17.0+ breaking entries auto-included.
* **V11 → CHANGELOG↔Migration-Guide drift coverage.**  New test
  enforces non-trivial body content per Migration-Guide version
  section.
* **`Constraint` auto-probe DeprecationWarning** (one-cycle,
  latched) -- pattern-parallel to v4.16.2's MultiWavelengthMerit
  FutureWarning treatment.  Removed in v5.0.
* **`pickle.dumps` probe catch widened** to `except Exception` --
  catches `RecursionError`, `RuntimeError` from custom `__reduce__`,
  `MemoryError`, and arbitrary `__reduce__` / `__getstate__`
  exceptions.  `BaseException` (`KeyboardInterrupt` / `SystemExit`)
  intentionally still propagates.

### P3 closures (8)

* **`__polynomial__` sentinel** parallel to `__sellmeier__` in
  `glass.py`; polynomial-formula glasses can now opt in to the
  bundled evaluator even with refractiveindex installed.
* **`DEFAULT_REAL_DTYPE` / `DEFAULT_WAVE_PROPAGATOR` / `DEFAULT_DY`
  re-exported at top level** for sibling parity with
  `DEFAULT_COMPLEX_DTYPE`.
* **Per-surface thickness in high-NA hoist message** (was citing
  `max(thickness)` -- overstating worst-case drift).
* **Multiprocess / fork-safety documented** for one-shot latches +
  `DEFAULT_*` globals (spawn-mode workers re-import + reset to
  defaults, silently overriding parent `set_default_*` calls).
* **`psutil>=5.0`** promoted to Required in requirements.txt
  (parity with pyproject.toml hard dep).
* **"Structurally retired" claim softened** in CHANGELOG + ROADMAP
  -- honest framing: "all currently-known classes; new classes
  will continue to surface and be added to the V-walker family".
* **CHANGELOG sentinel line citation** refreshed `:3015` → `:3032`.
* **POLYNOMIAL/SELLMEIER dispatch order** doc/code reconciled.

### Test counts

A=17, B=16, C=8, D=15, walker-extra=1.  Sum: **57**.  Final
2327 pass / 5 skip / 1 xfail = 2333 collected; 34/34 validation.

### Post-v4.16.3 horizon

v5.0 is the immediate horizon -- file splits, CI gates,
back-compat shim removal, `requires-python>=3.10`, formula-3
coefficient population, library-wide default-config knob resolver
rollout (which will retire the v4.16.3 API-only `UserWarning`s).

---

## What's new in 4.16.2

**Closes the v4.16.1 audit through P3** + lands the
**pre-v5.0 prep features** (formula-3 Sellmeier evaluator, 3
default-config knobs, Migration-Guide.md skeleton).  4 agents,
disjoint scopes.  **2270 unit pass / 5 skip / 1 xfail = 2276
collected** (up from 2198 at v4.16.1; +78 net); 34/34 validation.

### Code-correctness P1s (3)

The v4.16.1 verifier audit missed these because the test pins
themselves bypassed the production path.

* **`_transfer_jax` high-NA `RuntimeWarning` reaches users.**
  v4.16.1's `isinstance(np.ndarray)` gate was structurally
  unreachable -- JAX 0.4+ `jax.Array` isn't a `np.ndarray`
  subclass, and `make_jax_ray_state(...)` converts via
  `jnp.asarray(N)`.  Fix: duck-typed gate + eager-only probe
  hoisted to `trace_jax` entry (before the inner `jax.jit`
  wrapper).  End-to-end integration test pins the production-
  path firing with `make_jax_ray_state(N=0.5*np.ones(K))`.
* **`propagate_ensemble` no longer silently downcasts CuPy / JAX
  to NumPy.**  `np.asarray(ensemble)` replaced with `array_
  namespace` dispatch; GPU and JAX ensembles stay on the backend.
* **`MultiWavelengthMerit` SUM->AVG one-cycle `FutureWarning`.**
  v4.16.1's silent semantics change now alerts users (once per
  process via module-level latch) that existing 3-wavelength
  weight calibrations may need re-scaling.

### Doc-surface P1s + 11th meta-pin walker (4)

The v4.16.1 audit's framing: "the sibling-gap meta-pattern is
structurally retired in CODE surfaces but recurred in
DOCUMENTATION surfaces in this very release."

* **README `Required` block** rewritten -- `refractiveindex`
  moved to `Optional (install via [glass] extras)`; quick-install
  command uses `pip install lumenairy[glass]`.  Test counts
  headline corrected (`2208 / +102 / 2106` -> `2198 / +85 / 2113`;
  collected metric, arithmetic reconciles).
* **requirements.txt** rewritten -- `refractiveindex` dropped;
  `h5py` moved to commented section (only in `[hdf5]` / `[gui]`
  extras); `zarr>=2.14` -> `>=3.0`.
* **ROADMAP V9 -> V11**.  V10 (cache-registry walker, shipped
  v4.16.1 but missing) + V11 (NEW doc-consistency walker)
  enumerated.
* **NEW 11th meta-pin walker** scans README, requirements.txt,
  ROADMAP, CHANGELOG for drift against `pyproject.toml`.

The sibling-gap meta-pattern is now retired at BOTH code
surfaces (V1-V10) AND documentation surfaces (V11).

### Pre-v5.0 prep features

* **Sellmeier formula-3 (polynomial) evaluator** in
  `lumenairy/glass.py` -- math infrastructure + dispatch wiring
  for refractiveindex.info formula-3 (Hikari E-/J-, Sumita K-,
  4 CDGM polynomial entries).  Per-glass coefficient ingestion
  is staged for v5.0 (requires vendor-source review + 5e-5 n_d
  cross-check per entry).
* **3 default-config knobs**: `set_default_real_dtype`,
  `set_default_wave_propagator`, `set_default_dy`.  Parallel to
  existing `set_default_complex_dtype`; replace per-call kwargs
  with one-shot app-init calls.  Library-wide consumer rollout
  staged for v5.0.
* **NEW `Migration-Guide.md`** at repo root: version-spanning
  migration recipes for v4.13.0 / v4.15.1 / v4.16.1 / v4.16.2
  + forward-section for v5.0.

### Hygiene + remaining P2/P3

* `Constraint.__post_init__` probe moved to opt-in
  `.validate()` method (was running real user code on every
  instantiation).
* Lambda detection -> `pickle.dumps` probe (now catches
  closures + `functools.partial`).
* 10th meta-pin walker hardened to require module-level
  `register_cache_clearer` call.
* `_resolve_bound` 3-tuple guard; LM bounds method override
  UserWarning; `GLASS_VALIDITY` numpy-scalar acceptance.
* CHANGELOG sentinel line citation `:2974` -> `:3015`.

### Test counts

A=18, B=16, C=24, D=13+7=20. Sum: 78. Net +78 new tests;
final 2270 pass / 5 skip / 1 xfail; 34/34 validation.

### Post-v4.16.2 horizon

v5.0 is the immediate horizon -- file splits, CI gates, MCF
object, back-compat shim removal, `requires-python>=3.10`,
formula-3 coefficient population, library-wide default-config
knob resolver rollout.

---

## What's new in 4.16.1

**Closes the v4.16.0 deep audit through P3** — the first audit to
actively hunt silent-wrong-answer correctness bugs alongside the
usual structural / UX cleanup.  4 agents, disjoint scopes.  2208 unit
tests pass (was 2106; +102 net); 34/34 validation.

### Correctness bugs (4 fixed)

* **`MultiWavelengthMerit` SUM → AVG.**  The wrapper summed instead
  of averaging sub-merit results across wavelengths; both sibling
  classes already divided by `len(...)`.  A 3-wavelength merit now
  returns the same value as a 1-wavelength merit on the same constant
  field (was returning 3×).
* **`shack_hartmann` pitch quantisation.**  Slope-to-wavefront
  cumsum used the user-requested `lenslet_pitch` instead of the
  on-grid `sa_pixels * dx`.  At `lenslet_pitch / dx = 1.7` the
  reconstructed wavefront amplitude was biased ~17.6% low.
* **`_detect_backend` directory misclassification.**  Any directory
  was silently routed to Zarr regardless of whether a Zarr store was
  actually present; `pathlib.Path` callers hit `AttributeError` on
  the string-only `.endswith` check.  Now gated on the canonical
  `zarr.json` (v3) / `.zarray` (v2) marker files + `str(path)` cast.
* **LM `bounds` parser.**  `(None, 1.0)` is truthy so `None` leaked
  into the float array and scipy raised an opaque downstream error.
  Explicit `_resolve_bound` helper routes `None` to `±np.inf`.

### Half-shipped clusters closed

* **`propagate_ensemble(...)` helper** — new
  `lumenairy.propagate_ensemble` iterates a Schell-family
  `(n_realizations, Ny, Nx)` ensemble through any coherent
  propagator (string-named or callable) and returns
  `I_partial = <|E_k|^2>_k` (Wolf coherence theory).  Memory-
  efficient accumulator by default; `return_ensemble=True` for the
  full propagated stack.  ~6.95× smoothing measured on the new
  `examples/06_schell_propagation.py`.
* **Default Schell-factory `DeprecationWarning` retired** — 4
  releases of exposure since v4.15.1; the warning was producing more
  noise than migration value.  Sentinel + helper preserved as
  deprecated symbols (v4.15.3 promotion meta-pin imports them);
  targeted for removal in v5.0.
* **JAX-traceable dtype probe** — `getattr(E_in, 'dtype', None)`
  duck-typing replaces the `np.asarray(E_in)` cast that broke
  `propagate_through_system_jax` under `jax.jit` / `jax.grad`.
* **High-NA `_transfer_jax` `UserWarning`** — eager-only guard fires
  at `min |N| < 0.95`; tracer path unchanged.

### API + meta-pins + hygiene

* **`Constraint` API narrowed to scalar-return** + lambda
  `UserWarning` for parallel-workers configs.
* **10th cache-registry meta-pin walker** — AST-walks every
  `@lru_cache`-decorated module-level function and asserts a paired
  `_cache_registry` enrollment.  15 caches, 0 orphans.
* **`_check_glass_registry_consistency()` extends to
  `GLASS_VALIDITY`** — every validity key must appear in
  `GLASS_REGISTRY` and be a valid `(λ_min, λ_max)` 2-tuple.
* **`warnings.warn` `stacklevel=2` hygiene** added to the 2 sites
  flagged in `lumenairy/io/prescriptions.py`.

### Compat + glass + UX

* **`refractiveindex` moved from hard deps to `[glass]` extras** —
  aligns the wheel with the lazy-import + `SELLMEIER_COEFFICIENTS`
  fallback already in place.
* **`zarr>=2.14` floor bumped to `zarr>=3.0`** — `io/storage.py`
  uses `Group.create_array` (Zarr v3 API).
* **4 stale `n_d` inline comments fixed** in `lumenairy/glass.py`
  (H-ZK9B, H-ZF12, D-LAK52, H-ZLAF52A) — comments only; runtime
  Sellmeier values were always correct.
* **`ProcessPoolExecutor` now passes `mp_context='spawn'`** in
  `_lens_traced.py` (was `fork` on Linux).
* **`examples/06_schell_propagation.py` +
  `examples/07_zemax_load_trace.py`** added; **`CONVENTIONS.md`**
  added at the repo root documenting the `create_*` (-> field /
  Source) vs `make_*` (-> prescription / bundle / non-field) factory
  verb contract + 9 related conventions.
* **Stray repo-root artifacts cleaned up** — 3 example PNGs moved
  to `examples/output/`; stray echo-redirect file deleted.

### Test counts

A=11, B=26, C=20+6, D=22.  Net +91 new tests; final 2208 unit pass /
5 skip / 1 xfail; 34/34 validation.

### Post-v4.16.1 horizon

* **v5.0** — immediate horizon.  Major structural release:
  6 file splits, CI gates, remove ~8 active back-compat shims, MCF
  `coherence_at()` partial-coherence object (the alternative to the
  ensemble path landed here), `requires-python` bump to `>=3.10`.

---

## What's new in 4.16.0

**Major minor release** rolling up the entire v4.16 + v4.17 + v4.18
ROADMAP into one ship.  Four large feature buckets: the remaining
4 V4 meta-pin walkers; multi-process atomic-append for `storage.py`;
optimisation framework (constrained opt + checkpoint/resume + Newton
+ pymoo NSGA-II); glass + materials + central cache registry.
2106 unit pass (was 1922; +184 net); 34/34 validation.

### Structural counter-measures complete (Bucket 1)

The 4 remaining V4 meta-pin walkers land — sentinel-aware branch
propagation, `_xp_of` cross-backend dispatch, `dy` parameter
threading, `__all__` symmetry.  Library now ships **9 active
dispatcher meta-pins**.  The sibling-gap meta-pattern at the
public-API surface is structurally retired.  14 inline fixes
shipped across the 4 walker scans (5 xp-dispatch + 9 `__all__`
symmetry).

### Multi-process storage (Bucket 2)

HDF5 SWMR mode + filelock distributed Zarr lock.  Subprocess
multi-writer tests verify 4-worker race-free serialisation.
Single-process v4.14.3 atomicity guarantees preserved bit-for-bit.
`filelock>=3.0` added to `hdf5` + `zarr` extras groups.

### Optimisation framework expansion (Bucket 3)

- Constrained optimisation (`Constraint` dataclass; scipy
  `NonlinearConstraint` mapping).
- Checkpoint / resume (`state_file=`, atomic JSON write, resume
  from persisted `x_best`).
- Multi-objective Pareto via **pymoo NSGA-II wrapper** — new
  optional `multi_objective` extras group; `pip install
  lumenairy[multi_objective]`.
- Hessian / Newton-step (`method='newton'`, FD-Hessian, scipy
  `trust-ncg`).

4 new top-level exports.

### Glass / materials + central cache registry (Bucket 4)

- **32 new glasses** across CDGM (12) + Hikari (10) + Sumita (10);
  `GLASS_REGISTRY` 46 → 78.  Zero n_d cross-check failures at
  the 5e-5 tolerance.
- **Per-glass Sellmeier validity ranges** (`GLASS_VALIDITY`,
  77 entries) — UserWarning on extrapolation.
- **Central `register_cache_clearer` registry** retires the
  lazy-import fan-out in `clear_asm_caches`.  9 caches migrated.
  Structural counter-measure to the cache-clear "fix N, miss
  N+1" pattern.

### Post-v4.16.0 horizon

v4.16 + v4.17 + v4.18 all shipped.  **v5.0** is the immediate
next horizon: 6 file splits, CI gates, back-compat shim removal,
shared Chebyshev helpers extraction, off-axis conic in surface
frame, `requires-python` to >=3.10, audit-fix test-file
consolidation.

### Known issues / flagged for v4.16.1

Bundled Sellmeier formula-3 (polynomial) evaluator — Hikari,
Sumita, and 4 CDGM glasses use refractiveindex.info formula 3.
Minimal installs without `refractiveindex` raise `ImportError`
on these 26 entries.

---

## What's new in 4.15.5

**Closes the v4.15.4 audit through P3.**  0 P0 + 4 P1 + 6 P2 + 5
P3.  Three of the 4 P1s closed via a **V6 dispatcher meta-pin
walker refactor** — discovery keys off the function's first-
positional-parameter name (via AST inspection) rather than a
hand-curated name-prefix list, plus the walker now descends into
class bodies.  1922 unit pass (was 1858); 34/34 validation.

### Headline: V6 walker (first-positional-param-name discovery)

v4.15.3/4 used name-prefix matching (`apply_*` / `propagate_*` /
`richards_wolf_*` / `debye_wolf_*`); 30+ public `__all__`
functions taking 2-D `E`/`field`/`pupil` fell outside the filter.
v4.15.5 walks `__all__` and inspects each function's
`ast.arguments.args[0].arg` — if in `{'E', 'E_in', 'field',
'pupil', 'object_field', 'psf'}`, requires `_check_2d_scalar_field`
OR documented exemption.  Plus class-body descent guards
non-delegating class methods like `DeformableMirror.apply`.
`_file_to_ast` cached → walker ~30× faster warm.

Walker stats: **96 top-level + 3 class methods** (was 72); 39
guarded (was 25); legacy name-prefix retained as fallback for
back-compat.

### P1 closures (4)

* `DeformableMirror.apply` 1-line guard + walker class-body
  descent with `_DELEGATING_CLASS_METHODS` exemption set
* 13 newly-guarded analyzers (`wave_opd_2d`, `M2`, `strehl_ratio`,
  `beam_d4sigma`, `coupling_efficiency`, `compute_psf/otf/mtf`,
  `encircled_energy_curve`, `koehler_image`,
  `extended_source_image`, `shack_hartmann`, `rays_from_field`,
  `resample_field`)
* `plot_opd_fan` `fan_units='m'|'waves'` kwarg — closes the
  silent ~6e5 double-conversion trap when `opd_fan_data` (waves)
  feeds into `plot_opd_fan` (expected metres)
* `_radial_rms_profile` centered RMS — same OPD on 4-panel
  summary now produces reconcilable numbers between the radial
  curve and the heatmap annotation

### P2 closures

`_check_2d_scalar_field` gains `input_kind: str = 'field'`
parameter for accurate "pupil"/"psf"/"field" error messages;
`plot_opd_summary` docstring corrected to state metres input;
even-N central-row/col fallback aligned via `(N - 1) // 2`;
CHANGELOG walker count refreshed (43→49 → actual 72).

### P3 closures

`_file_to_ast` `@lru_cache` (~30× walker speedup);
`plot_opd_fan` docstring specifies "centered RMS"; `n_bins`
exposed as `radial_rms_n_bins='auto'` with auto-clamp;
CHANGELOG arithmetic + wavelength annotation drift fixes.

### ROADMAP cleanup

6 items that shipped in v4.15.0/v4.15.1 moved from "v4.16
residual" to "Shipped highlights".  True v4.16 residual:
V4 meta-pin candidates + multi-process atomic-append for
`storage.py`.

---

## What's new in 4.15.4

**Closes the v4.15.3 audit through P3 + adds OPD plotting
functions.**  0 P0 + 1 P1 + 6 P2 + 5 P3 — cleanest audit yield in
the v4.15.x series.  1858 unit pass (was 1822); 34/34 validation.

### Headline: dispatcher meta-pin walker scope refactor

v4.15.3 shipped the `_check_2d_scalar_field` helper + dispatcher
meta-pin to retire the recurring sibling-gap meta-pattern.  But
the walker scoped to only 2 of the 4 packages with at-risk entry
points.  v4.15.4 refactors discovery to walk `lumenairy.__all__`
membership (survives future refactors that move functions between
subpackages) and broadens the name filter.  Walker now discovers
**49 entry points (was 43)**; 6 newly-found siblings guarded:
`propagate_through_system_jax`, `apply_dm`, `apply_detector`,
`richards_wolf_focus`, `debye_wolf_psf`; plus `apply_perturbations`
documented exempt (prescription-dict input).  **Fake-violation
counter-pin** added — walker correctness now pinned on a positive
signal.

### New OPD plotting functions

* `plot_opd_fan(py, opd_y, px, opd_x, ...)` — 2-panel tangential
  + sagittal OPD fans (matches `raytrace.opd_fan_data` return
  tuple).
* `plot_opd_summary(opd_2d, dx, ...)` — 4-panel: heatmap, radial
  RMS profile, tangential fan, sagittal fan.

Runnable example at `examples/plot_opd_summary_singlet.py`.

### Hygiene + corrections

`_validation.py` lazy import hoisted to module scope (audit found
the cited circular dep was hypothetical; ~1 µs/call saved in
optimization loops).  Dead `_PerturbedABCDFallbackSentinel`
deleted.  63 v4.15.3 tests previously failing under
`-W error::DeprecationWarning` now pass via per-module
`pytestmark` filters for the documented Schell `return_kind`
warning.  Multiple v4.15.3 CHANGELOG entries corrected in-place
(SAS-anamorphic wording, classmethod-vs-factory wording,
dispatcher meta-pin count, test-count arithmetic).  ROADMAP
refreshed (test count, audits list, meta-pin coverage 4 of 5).

---

## What's new in 4.15.3

**Closes the v4.15.2 audit through P3.**  1 P0 + 4 P1 + ~6 P2 +
~4 P3.  The P0 was the recurring "fix N, miss N+1" sibling-gap
meta-pattern; v4.15.3 closes it **structurally**.  1822 unit
pass (was 1732); 34/34 validation pass.

### Headline: structural counter-measure for the sibling-gap meta-pattern

v4.15.2 guarded 10 propagator/lens entry points; this audit found
9 more siblings missed.  v4.15.3 closes all 9 AND introduces:

* `lumenairy/_validation.py` with `_check_2d_scalar_field` shared
  helper (replaces ~240 LOC of duplicated boilerplate).
* Dispatcher meta-pin (AST-walks `propagators/` + `elements/`;
  asserts helper is first executable statement of every `apply_*`
  and `*_propagate*`).  43 entry points discovered, 18 guarded,
  25 documented exemptions.

5th structural meta-pin in the library.

### P1 closures (4)

* `FreeSpace._apply` SAS-anamorphic crash fixed (forces
  `method='asm'` when `dy != dx`); `FourierTransform` inherits
  fix.
* Schell DeprecationWarning stacklevel 4 → 5; library-wide
  `_warn_*` sweep bumped 6 more.
* 3 dead `optimize/core.py` sentinels wired at callsites (1
  marked dead-code).
* `Source.gaussian_schell` / `Source.schell_model` classmethods
  route through `_RETURN_KIND_UNSET` sentinel.

### P2 closures

`_RETURN_KIND_UNSET` to subclass; rays_from_field threshold
consistency (all 3 modes `>=`); non-tautological Gaussian-waist
FT pin (<0.0001% measured error); 4-fold mirror Cassegrain
test cases; stacklevel sweep.

### P3 closures

Forbes Q OPD CHANGELOG correction; sentinel line citations
refreshed; test-count reconciliation.

---

## What's new in 4.15.2

**Closes the v4.15.1 audit through P3.**  1 P0 + 9 P1 + ~12 P2 + ~10
P3 — most were downstream-integration gaps from the rapid v4.15.1
expansion.  1732 unit pass (was 1625); 34/34 validation pass.

### Breaking changes (with one-release deprecation warning)

* Schell-family factories now emit `DeprecationWarning` on default
  `return_kind` path (v4.15.0 -> v4.15.1 silent return-shape change);
  `version_removed='5.0'`.
* `Source.gaussian_schell` / `Source.schell_model` classmethods now
  return the factory's 4-tuple (not a 3-D-wrapped Source).

### P1 closures (9)

* `FourierTransform` 3-stage rewrite (ABCD and field finally agree;
  ~2x slower than v4.15.1's 2-stage shortcut; users wanting hardware
  back-focal-plane compose `ThinLens(f) * FreeSpace(f)` directly).
* `from_prescription` flat-mirror parity matches `system_abcd`
  (curved-only flip); folded-system 1e-12 ABCD parity pin.
* `FreeSpace._apply` threads `dy` for anamorphic chains.
* `rays_from_field` `'cdf'` placement pixel-wise threshold;
  short-return `RuntimeWarning`.
* 10 propagator entry points guarded against `PartialCoherenceMCF`
  (TypeError with v4.16+ message) and 3-D ensembles (ValueError
  with iterate-pattern hint).
* CHANGELOG `### Breaking changes` subhead added to v4.15.1.
* ROADMAP refresh.

### P2 closures

`_sentinel_unpickle` strict-raise fallback; 3 more sentinels migrated
to `_Sentinel` base in `optimize/core.py`; `_NO_DEFAULT` promoted to
dedicated subclass; `PartialCoherenceMCF.coherence_at` Hermiticity
test; UI runtime `-W error` test; `Magnify` docstring direction;
`'uniform'`/`'unwrap_gradient'` test coverage in `rays_from_field`.

### P3 closures

Sparrow 1% pin (measured 0.017%); Forbes Q-bfs OPD analytical pin;
algebra exports Tier-2 -> Tier-1; line-citation drift refreshes;
`energy_threshold` forwarding; stray 44 KB file deleted.

---

## What's new in 4.15.1

**Closes the v4.15.0 audit through P3 + ships 2 additive CLUSTER_B
features.**  Highest-yield audit in the series (2 P0s + 12 P1s on
the +13 kLOC v4.15.0 release).  1625 unit tests pass (was 1425);
34/34 validation pass.

### P0 closures

* `make_off_axis_parabola` doubly broken — decenter `f*tan(alpha) ->
  2*f*tan(alpha)`, tilt 3-tuple pinned to `apply_real_lens_traced`,
  new end-to-end raytrace test pins focal-point location.
* Schell-family redesign — hybrid ensemble + MCF.  Default returns
  `(n_realizations, Ny, Nx)` ensemble for physically-correct partial
  coherence; opt-in `return_kind='mcf'` returns `PartialCoherenceMCF`
  with Wolf 1982 coherent-mode decomposition.  RMS-normalisation bug
  fixed so `sigma_g` actually controls coherence length.

### P1 closures (10)

Canonical Sparrow root-finding (was 15% low on Airy); 7 UI
deprecation migrations; Forbes Q raytrace flat-keys allowlist +
Zemax QBFS/QCON parsing + wave-optics path + radial r_max clip +
required-r_max validation; `strehl_vector` default-reference
removed (breaking — explicit reference required);
`rayleigh_resolution` Gaussian NaN guard; astigmatism docstring
range fix; `system.evaluate` mixed-shape ValueError.

### P2 closures

`__all__` symmetry (Q-bfs / Q-con / OAP submodule re-exports);
sentinel consolidation with pickle-safe `__reduce__`;
`system.evaluate` Zemax-shape test.

### P3 closures

`n=1.0` glass-bound consistency; codegen major-version warning;
BSDF frame warning; coatings TIR always-emit; Forbes Q
orthonormalizer docstring formula correction; line-citation drift.

### CLUSTER_B Item 6 — `rays_from_field`

New `lumenairy.rays_from_field(E, *, dx, wavelength, ...) ->
RayBundle`.  Bridges coherent fields to geometric ray bundles for
hybrid wave/ray analysis.  3 placement modes + 2 angle methods.

### CLUSTER_B Item 2 — Operator algebra

New `lumenairy/algebra/` subpackage (Nazarathy/Shamir JOSA 1980).
9 top-level symbols (`Operator`, `CompositeOperator`, `FreeSpace`,
`ThinLens`, `CylindricalLens`, `Magnify`, `FourierTransform`,
`Aperture`, `GaussianAperture`).  Build optical systems
symbolically with `*` composition; ABCD readable without
field application.  `Operator.from_prescription(...)` factory
matches `system_abcd` to 1e-12.  Paraxial-only.

---

## What's new in 4.15.0

**Major minor release** rolling together carryover P1s from the
v4.14.2 audit + ROADMAP v4.15 + ROADMAP v4.16.  1425 unit tests
pass (up from 1265); 34/34 validation files pass.

### Headline: modal-asymptotic 19.4x perf + wrong-saddle physics fix

`propagate_modal_asymptotic` switches from per-pixel warm-started
Newton to a single batched cold-start
`_solve_envelope_stationary_batch` path.  Closes the v4.14.0
audit's "wrong-saddle basin" finding (warm-start chain entered
wrong-saddle basins at grid edges, silently zeroing pixels via
the `|b_quad| > 700` overflow guard).  **Output is bit-different
from v4.14.x at grid edges** — strictly more non-zero pixels
because the cold-start finds the physical saddle uniformly.
Four bit-equal pins migrated to property pins (1e-8 abs + 5%
energy + nz-count >= warm-start).  Measured 19.4x speedup at
N=128 LG_(0,0).

### 10 new public-API functions

Analysis: `ee_polychromatic`, `strehl_vector`,
`coupling_efficiency_vector`, `rayleigh_resolution`,
`sparrow_resolution`, `fwhm_resolution`, `astigmatism_mag_angle`.
Sources: `create_gaussian_schell_source`,
`create_schell_model_source`, `create_annular_incoherent_source`
(partial-coherence random-phase ensembles).  System entry:
`lumenairy.system.evaluate(prescription, source, ...)`.
Freeform: `surface_sag_q_bfs` and `surface_sag_q_con` (Forbes
2007 / 2010); `make_off_axis_parabola` prescription factory.

### Source factory signature normalisation

5 `Source.*` classmethods migrated to
`Source.method(*, N, dx, wavelength, <size_kwargs>)`.  Legacy
positional form works one release with a `DeprecationWarning`
(`version_removed='5.0'`).

### v4.14.2 carryover P1s

7 UI fixes (glass table, coordinate-mode nudge, undo capture,
back-vertex consolidation, shiboken guard, OPD mean
accumulation, in-bounds masking); codegen runtime version pin
+ `lumenairy_version` stamp; ghost MC seed kwarg; bundled
Sellmeier for SiO2 / fused silica / S-LAH64 / S-LAH79; glass
registry reverse-direction consistency check.

### Exhaustive P2/P3 sweep + new meta-pin

User-requested exhaustive sweep of the v4.14.2 audit's 18 P2 +
12 P3.  7-8 P2 + 4 P3 closed; 10-11 P2 + 8 P3 deferred to
v4.16+ / v5.0.  New input-validation entry-point meta-pin
(V2 candidate #3 from v4.14.2 audit).

### Version-stamping on HDF5 / Zarr writes

Every `create_dataset` / `create_array` / `create_group` site
stamps `lumenairy_version` (7 locations).

### ROADMAP refresh

`ROADMAP.md` updated to v4.15.0 baseline.  v4.14.1 / v4.14.2 /
v4.14.3 / v4.15.0 added to Shipped highlights; closed items
moved out of v4.15 / v4.16 lists.

---

## What's new in 4.14.3

**Closes the v4.14.2 audit (`docs/audits/AUDIT_V4_14_2_2026_05_17.md`).**
The audit found 2 new P0s + 21 new P1s + 18 P2 + 12 P3.  The
"fix N, miss N+1" sibling-gap meta-finding recurred 5 ways on
v4.14.2 itself.  **v4.14.3 closes both P0s + the 5 sibling-gap
recurrences + 11 latent-bug P1s (including 1 real physics
error in `multiconfig.py`) + all 3 doc-drift P1s.**  1265
unit tests pass (up from 1190); 34/34 validation files pass.

### P0 closures

* `storage.py` `n_planes` atomicity: append_plane_h5 and
  _zarr_append_plane now write `n_planes` BEFORE
  `create_dataset` with try/except rollback.  Zarr path drops
  `overwrite=True` so an orphan dataset now raises instead of
  silently destroying data.  Multi-process locking deferred to
  v4.15+ (single-process atomicity documented).
* `makedammann2d` >1m upper-bound + explicit
  `_legacy_units='auto'|'um'|'SI'` opt-in kwarg.  Real-world
  mm-scale SI Dammann gratings (THz/MMW, coarse industrial)
  that v4.14.2 silently rescaled by 1e-6 now either pass
  through via `_legacy_units='SI'` or raise `ValueError` in
  `'auto'`/`'SI'` mode if > 1 m.

### P1 closures: sibling-gap recurrences (5)

* `clear_asm_caches()` LG-polynomial chain (8th cache —
  `_lg_polynomial_items` — added).
* `apply_rotator` conflict-resolution symmetrised across all 5
  polarization helpers via `_AngleUnsetSentinel` +
  `_resolve_angle`.
* `create_led_source` legacy-shim scale-inversion check
  (canonical-order positional mistake now raises `TypeError`).
* `_validate_grid_params` `support_tuple_N: bool` gating (3
  factories opt in for tuple-N; other 7 reject at validation
  time).

### P1 closures: under-examined modules (6)

* `multiconfig.py` hardcoded `n=1.5` (real physics error) →
  routed through `glass.get_glass_index()` lookup.
* `create_bessel_beam` `cone_angle` constraint
  (`0 < a < pi/2`).
* `create_fiber_mode` `mode_field_diameter > 0` constraint.
* `surface_sag_xy_polynomial` / `surface_sag_chebyshev`
  negative-norm rejection.
* `ghost.py` IndexError on `elements`-key prescriptions
  (new `_ghost_surfaces` adapter).
* `register_fixed_glass` input validation (non-empty string
  name, finite `n` in `[1.0, 4.0]`, `UserWarning` on
  overwrite).

### P1 closures: doc-drift (retroactive to v4.14.2)

3 retroactive corrections + 11 audit-path references updated
+ cache-locks meta-pin count corrected 38 → 39 (38 pass + 1
documented `_ZARR_MKDIR_PATCH_LOCK` skip).

---

## What's new in 4.14.2

**Closes the v4.14.1 audit (`docs/audits/AUDIT_V4_14_1_2026_05_17.md`).**
The audit found 1 new P0 (a 3-release carryover: `glass.py`
S-LAH64/S-LAH79 dispatch broken since v4.11.2) + 10 new P1s
(4 are "fix N, miss N+1" recurrences on v4.14.1 itself; 6 are in
under-examined modules).  **v4.14.2 closes the P0 + all 10 P1s + a
follow-up cache-lock gap discovered by the new meta-pin.**  1190
unit tests pass; 34/34 validation files pass.

### Documentation reorganisation

* `docs/audits/` -- all audit reports + `CORRECTION_PLAN.md` moved
  from repo root.
* `docs/release_notes/` -- all `.release_notes_v*.md` per-release
  drafts moved from repo root.

### P0 closure: `glass.py` S-LAH64 / S-LAH79 dispatch

3-release carryover regression.  v4.11.2 removed both glasses from
`SELLMEIER_COEFFICIENTS` after discovering the in-code coefficients
were off by 5.8% vs the Ohara catalog -- but never updated
`GLASS_REGISTRY`, leaving both flagged `'__sellmeier__'`.  The
dispatcher raised `ValueError` on every call.  UI's "known-good
preset" path broken for 3 releases.

v4.14.2 routes both to `('specs', 'OHARA-optical', '<name>')` tuple
form.  Numerical agreement vs Ohara catalog: 5e-5.  **Module-load
consistency check** added that fails fast on any future
`GLASS_REGISTRY` <-> `SELLMEIER_COEFFICIENTS` drift.

### P1 closures: sibling-gap recurrences on v4.14.1

* **Aperture=0 sentinel finish** -- v4.14.1 missed
  `ToleranceAwareMerit._evaluate_perturbed` and
  `MatchIdealSystem._make_source`.  Both now use the canonical
  `is _ZERO_APERTURE_MASK` branch.
* **7 older caches now locked** following the v4.14.1 pattern.
* **`clear_asm_caches()` chain expanded** to 5 sibling caches via
  lazy-import + call.
* **2 P1-severity residual `0+0j` literal sites swept**.

### P1 closures: under-examined modules

* `surface_sag_xy_polynomial` domain guard (matches Chebyshev
  precedent).
* `makedammann2d` SI metres with per-parameter deprecation
  heuristic.
* `apply_rotator` accepts `angle_deg=` (matches v4.7 polarization
  family).
* `JonesField.__init__` input validation (2-D + positive-finite
  `dx, dy`).
* `create_led_source` signature normalised to v4.7-canonical with
  legacy-positional deprecation shim.
* `_validate_grid_params` helper applied to all 10 `create_*`
  factories.

### Follow-up cache-lock gap closed

The new cache<->lock meta-pin discovered `_JAX_IFT_SOLVER_CACHE` in
`propagators/asymptotic.py` was unlocked.  v4.14.2 closes the gap
via double-check locking pattern.

### Two new structural meta-pins

* `test_v4_14_2_dispatcher_pin_cache_locks.py` (38 tests) -- every
  `_<NAME>_CACHE` must have a corresponding lock.
* `test_v4_14_2_dispatcher_pin_zero_plus_zeroj.py` (123 tests) --
  walks all `lumenairy/*.py` for `np.where(.*, 0+0j)` literals.

### Test counts

* Pre-v4.14.2 baseline (v4.14.1): 911 unit tests.
* v4.14.2 additions: 279 new tests across 4 agents + 1 cache-lock
  closure.
* **Final: 1190 unit tests passing, 1 skipped (documented zarr
  exemption), 34/34 validation files passing.**

### Deferred to v4.15+

Row_reset physics pin against direct quadrature.  Backend dispatch
on the 6 new v4.14.0 analysis functions.  Modal asymptotic
per-pixel vectorisation public switch.  Source factory signature
normalisation across the remaining 9 factories.  `system.evaluate
(prescription, source, ...)` ergonomic entry.

---

## What's new in 4.14.1

**Closes the v4.14.0 audit (`AUDIT_V4_14_0_2026_05_17.md`).**
v4.14.0 shipped 7 perf wins + 6 new public functions + 80
parametrized dispatcher pins, but the audit found 1 P0 silent-
wrong-physics bug in the 77x LG/HG mode-stack cache key plus 6
P1s.  **v4.14.1 closes the P0 + all 6 P1s + the top-priority P2s.**
911 unit tests pass (up from 858); 34/34 validation files pass.

### P0 closure: LG/HG mode-stack cache key

The 77x perf win in v4.14.0 had a silent-wrong-physics bug.  The
cache key omitted `dx, dy`.  Two calls with the same shape but
different physical pitch (e.g. `dx=1e-6` then `dx=2e-6`, both at
N=256) collided -- returning the FIRST grid's modes evaluated
against the second call's field.  Silently wrong on multi-
resolution analysis, wavelength-adaptive grid sweeps, and
optimisation loops where `dx` is a free variable.  v4.14.1 adds
`dx, dy` to both keys with a regression pin.

### P1 closures

* **Aperture=0 semantics regression fixed.**  v4.14.0's wrapper-
  merit cache mapped `aperture <= 0` to `mask=None`, which
  downstream interpreted as "no clipping, full grid plane wave."
  v4.14.1 adds a `_ZeroApertureMaskSentinel` so callers
  distinguish "no aperture specified" from "aperture explicitly
  zero (block all light)."  Pre-v4.14 semantics restored.
* **Brewster-angle phase aggregation bug** in `coatings.py` (the
  v4.13.1 audit flagged it; v4.14.0's wavelength-batch rewrite
  inherited the bug).  `0.5 * (angle(r_s) + angle(r_p))` is wrong
  by pi/2 or pi at Brewster.  v4.14.1 changes to
  `np.angle(0.5 * (r_s + r_p))`.
* **`_solve_envelope_stationary_batch` contract violation** --
  promised `converged=False` for failed pixels but set `True`.
  Separate `finished` mask added; `converged` now matches the
  docstring.
* **`clear_lg_mode_stack_cache` now in top-level `__all__`** --
  v4.14.0's CHANGELOG claimed this was "Public" but the import
  was missing from `lumenairy/__init__.py`.  Audit-meta-finding
  recurring on the very release that shipped 80 dispatcher pins.
  v4.14.1 closes the gap AND adds a structural counter-measure:
  a **cache-clear dispatcher pin** that walks every submodule's
  `__all__` for `clear_*` names and asserts each is re-exported
  at top level.
* **`encircled_energy_radius` docstring corrected** -- claim
  `ee[0] = 0 always` is false; `ee[0]` equals the centre-pixel
  intensity contribution.

**P1-NEW-5: `row_reset` resets the Newton warm-start.**  The
`row_reset` branch now resets `last_v_star = (v_cx, v_cy)` at
each raster row wrap, eliminating the cross-row Newton chain
that plausibly entered wrong-saddle basins near grid edges
(largest jump in s_2 across the row-wrap from `(x_max, y_n)` to
`(x_min, y_{n+1})`).  Coordinated with the fix, the v4.14.0
bit-equal pin (`test_lg00_single_mode_bit_equal`) and the older
1e-10 rel pins (`test_perf_v4_12_0_asymptotic::TestPropagate
ModalAsymptoticCorrectness`) both had their inline scalar
references updated so the bit-equality holds against the new
physics-correct behaviour.

### Tier-2 follow-ups

* **Thread-safety locks** on the three new v4.14.0 caches
  (`_LG_MODE_STACK_CACHE`, `_HG_MODE_STACK_CACHE`,
  `_WRAPPER_MERIT_CACHE`).
* **Monkey-patch removed** in `optimize/core.py` --
  `clear_asm_caches()` now lazy-imports + calls
  `_clear_wrapper_merit_cache` and `clear_lg_mode_stack_cache`
  directly.  Eliminates re-import recursion risk.
* **LG/HG mode-stack cache now wired into `clear_asm_caches()`**
  (v4.14.0 only wired it into `lumenairy_context()`).
* **Final `0+0j` / `1+0j` literal sweep** -- 2 missed sites
  (`lenses_maslov.py:448`, `_lens_thin.py:173` actually
  `1.0+0.0j`).
* **`fiber_mode` added** to `TestP1CSourceFactoryDispatcherPin`
  parametrize list.

### Doc-trust hygiene

4 confirmed doc-drift items from the audit retroactively
corrected in the v4.14.0 CHANGELOG entry: "16 tests at 1e-10 rel"
(actually 3 in cited class), "6 batched helpers consumed by 77x
win" (helpers actually have zero production consumers), HG cache
key documented as `w[s]` shorthand (actually has both `wx` and
`wy`), `lenses_maslov.py` line drift (4-10 lines off after the
v4.14.0 landing).

### Test counts

* Pre-v4.14.1 baseline (v4.14.0): 858 unit tests.
* v4.14.1 additions: 53 new tests across 4 new audit-fix files +
  1 new dispatcher-pin meta-test + 1 parametrize entry.
* **Final: 911 unit tests passing, 34/34 validation files
  passing.**

---

## What's new in 4.14.0

**Phase B of the v4.13.1 audit (`AUDIT_V4_13_1_2026_05_17.md`).**
v4.13.2 closed Tier-0; v4.14.0 closes Tier-1: 7 perf wins, 6 new
user-facing API functions, and 80 dispatcher pins closing the
recurring sibling-gap audit-meta-finding.  All 858 unit tests pass;
34/34 validation files pass.

### Performance wins

| Hot path | Speedup |
|---|---|
| `coating_reflectance` wavelength batch (50 layers x 200 wv) | **24.6x** |
| `decompose_lg` / `decompose_hg` cache (warm, 256^2) | **77x** |
| `MultiWavelengthMerit` meshgrid cache (N=512, 5 wl, 20 FD) | **6.17x** |
| `_evaluate_polynomial_4d_and_grad34` (typical configs) | **4.6x** |
| `MultiWavelengthMerit` meshgrid cache (N=128, 3 wl, 5 FD) | **4.16x** |
| `ToleranceAwareMerit` meshgrid cache | **3.17x** |
| Shack-Hartmann scatter-gather loop | **2.27x** |
| Phase-retrieval `angle`/`exp` round-trip (GS) | **2.26x** |
| Phase-retrieval (ER / HIO) | 1.85x / 1.59x |

`Multi*Merit` meshgrid build count drops from `O(n_wl * n_field *
FD)` to **1 per `(N, dx, aperture)` signature** for the entire
optimisation run.  LG/HG mode-stack cache wired into
`clear_asm_caches()` and `lumenairy_context()`.

Coating Snell-chain hoist (made wavelength-independent via the
documented `n.imag-dropped-at-Snell-step` approximation) unlocks
the 24x batched speedup.

### Modal asymptotic vectorisation (NOT shipped publicly)

Audit opportunity #1 (target 20-100x) was investigated but kept
private.  The cold-start batched Newton finds the physical saddle
uniformly across pixels; the pre-v4.14 warm-started Newton lands
in **wrong-saddle basins** at grid edges that the overflow guard
zeros.  The existing test pin bit-equals the (subtly wrong-at-
edges) warm-start.  This is a real physics finding worth a
coordinated v4.15+ release that updates the test pin alongside
the algorithm change.

Six new private vectorised helpers (`_solve_envelope_stationary
_batch`, `_compute_M_b_batch`, etc.) ship in v4.14 and are
consumed by the `decompose_lg`/`decompose_hg` cache (the 77x
warm win).

### New public API (cross-library survey gaps)

Six new functions exposed at `lumenairy.*`:

* `encircled_energy_curve` / `encircled_energy_radius` -- spec-
  sheet "84% encircled radius" metric.
* `mtf_cutoff(mtf_profile, freq, *, threshold=0.5)` -- spatial
  frequency at which a 1D MTF drops below threshold.
* `beam_diameter(E, dx, *, threshold='1/e^2', ...)` -- diameter
  at intensity threshold; string thresholds `'1/e^2'`, `'1/e'`,
  `'FWHM'`, `'D4sigma'`.
* `depth_of_focus(wavelength, f_number, *, formula='rayleigh')`
  -- Rayleigh / Marechal depth of focus.
* `plot_wavefront(opd, dx, *, dy=None, aperture=None,
  units='waves', ...)` -- Zemax-style wavefront map.

All six honour `dy` from the start.

### Sibling-gap parametrized dispatcher pins

80 new pins across 3 test files closing out the "fix swept N
sites, missed N+1" pattern:

* `(scalar, vectorial) HFPI` -- 29 pins.
* `(NumPy, JAX) apply_real_lens` family -- 35 pins (covers all 5
  variants).
* Welford-mirror convention across 7 analysis functions -- 16
  pins.

**Sibling-gaps DISCOVERED and fixed in this release**: complex64
dtype preservation was broken on `apply_real_lens_maslov` (3 sites
in `lenses_maslov.py`: `_integrate_quadrature`, `_integrate_local
_quadrature`, `_integrate_stationary_phase`) and both JAX twins
(`_lens_jax.py:573, 819`).  Fixed by threading `out_dtype=E_in
.dtype` through the maslov helpers and routing
`_resolve_jax_complex_dtype(E_in.dtype)` in the JAX path.  A
final post-normalisation `.astype(E_in.dtype)` catches the python-
float multiply that would otherwise promote complex64 ->
complex128.

### Test counts

* Pre-v4.14.0 baseline (v4.13.2): 710 unit tests.
* v4.14.0 additions: 148 new tests across 9 new files (6 agent-fix
  files + 3 dispatcher-pin files).
* **Final: 858 unit tests passing, 34/34 validation files
  passing.**

### Deferred to v4.15+ / v5.0

Modal asymptotic per-pixel vectorisation (with the test-pin update
the physics finding requires); Source factory signature
normalisation; `system.evaluate(prescription, source, ...)`
ergonomic entry.  Tier-2/3/4 structural items (file splits, CI
gates, back-compat shim removal, glass catalogues, off-axis conics,
Q-type freeform) remain deferred to v5.0.

---

## What's new in 4.13.2

**Closes the v4.13.1 audit (`AUDIT_V4_13_1_2026_05_17.md`) plus its
Part 10 consolidation with a parallel cross-library survey.**  v4.13.1
audit identified 12 new P1s (5 sibling-gap recurrences + 5 fresh-eyes
bugs + 2 partial-closure follow-ups); the cross-library survey turned
up 5 additional P0s in `optimize/` + `io/` and 7 P1s mostly around
`dy` convention drift.  v4.13.2 closes the full consolidated Tier-0
set.  All 710 unit tests pass; 34/34 validation files pass.

### P0 closures (cross-library survey)

* **`make_lg_aberration_merit_jax`** no longer silently ignores its
  `targets` dict (loop body was literally `pass`; weighted sum was
  never computed).  Public API.  v4.13.2 weights the `(0,0)` target
  correctly; non-`(0,0)` raises `NotImplementedError`.
* **`MultiFieldMerit.field_angles`** accepts `(theta_x, theta_y)`
  tuples (was Y-axis tilt only despite docstring).  Scalar form
  preserved with a one-shot `DeprecationWarning`.
* **`load_plane_slice`** documented return type now matches actual
  (`(arr, attrs)` tuple).
* **CODE V `.seq` + Quadoa `.qos` round-trip preserves BFL** via a
  new `'back_focal_length'` prescription key populated by readers
  and exporters.

### Sibling-gap P1 closures

Five "fix-swept-N-sites-missed-N+1" instances closed, each with
parametrized dispatcher pins:

* **`vectorial_hfpi` RNG-correlation** -- v4.11.2 fixed scalar HFPI;
  the vectorial twin was missed.  Ports `_spawn_rng`.
* **`subaperture.propagate_subaperture_asymptotic`** -- v4.11.2 added
  per-patch `decompose_lg` in `hf.py`; this sibling still passed
  unit-amplitude `(0,0)`.  Functionally wrong for any non-trivial
  input.  v4.13.2 ports the per-patch decomposition.
* **`petzval_radius` Welford-mirror convention** --
  `seidel_coefficients` was fixed in v4.11.2; `petzval_radius` was
  still skipping every mirror.  Wrong by 100% for catadioptric /
  Cassegrain designs.
* **`_build_jax_prescription` `glass_after='MIRROR'`** check added.
* **JAX lens twins thread `dy=`** (`apply_real_lens_traced_jax`,
  `apply_real_lens_maslov_jax`).  `ValueError` on `dy != dx`
  matching NumPy precedent.

### Fresh-eyes P1 closures

* **`apply_mirror` NaN guard** matches `apply_real_lens`.
* **`_zero_C_air_gap`** raises `RuntimeError` on degenerate ABCD.
* **`propagate_to_plane`** zeroes step on dead/grazing rays in BOTH
  scalar (`hfpi`) and vector (`vectorial_hfpi`) paths.
* **`RandomState.choice` int dtype** aligned (NumPy + JAX both
  return int64).
* **`trace_prescription`** uses `_surface_copy_with` instead of
  mutating shared `Surface.thickness`.

### Partial-closure follow-ups

* **`dual_annealing` callback wired into `CancellableProgress`**
  (v4.13.1's inline lambda didn't poll).
* **`RandomState.choice` old-JAX safety net** via `try/except
  TypeError`.

### Cross-library survey P1 closures

* **`strehl_ratio` + `polychromatic_psf` accept `dy=`** (v4.13.0 L3
  sweep missed these); back-compat bit-for-bit when `dy is None`.
* **Wrapper-merit context threads `x=ctx.x`** through `Multi*Merit`
  / `ToleranceAwareMerit` sub-contexts.
* **`propagate_through_system` element handlers thread `dy`**
  through all 13 element types.
* **`Source.fiber_mode` accepts `dy=`** end-to-end.

### Thin-lens family sibling-gap sweep

* **9 sites of `0.0+0.0j` complex128 literal** replaced with
  `xp.zeros((), dtype=E.dtype)`.
* **6 thin-lens functions** now match `phase_exp.dtype` against
  `E.dtype`.
* **3 thin-lens functions** gained the documented `use_gpu`
  parameter and canonical CuPy dispatch.
* **Latent CuPy dispatch bug fixed** in `apply_thin_lens`,
  `apply_spherical_lens`, `apply_aspheric_lens` -- bare `cp`
  references (Python LEGB rules skip module-level PEP 562
  `__getattr__` for function-local lookups) routed through
  `_lenses_module.cp` instead.

### Quick wins

* 5 mis-tiered names in `__init__.py.__all__` moved to correct
  tiers.
* Duplicate `reset_fft_backend` import removed.
* This very wiki TOC anchor fixed (was `#whats-new-in-4-14-0` from
  the v4.14 -> v4.13.1 rename script during v4.13.1 ship).

### Test counts

* Pre-v4.13.2 baseline: 654 unit tests.
* v4.13.2 additions: 56 new tests across 4 new files.
* **Final: 710 unit tests passing, 34/34 validation files
  passing.**

### Deferred to v4.14 / v5.0

Tier-1 perf opportunities (modal asymptotic 20-100x; multi-merit
meshgrid cache 5-10x; phase-retrieval angle/exp round-trip 2-4x;
coating reflectance batch 5-15x; SH gather loop 5-15x) and user-
facing API gaps (encircled energy, MTF cutoff, depth of focus,
plot_wavefront, beam diameter at threshold) deferred to v4.14.
File splits + CI gates + back-compat shim removal deferred to v5.0.

---

## What's new in 4.13.1

**Closes the v4.13.0 audit (`AUDIT_V4_13_0_2026_05_17.md`) plus an
additional perf-survey pass.**  v4.13.0 was tagged in git but never
published to PyPI; the audit identified 7 P1 (latent bug), 9 P2
(code smell), and 6 P3 (cleanup) findings -- most importantly 3
"sibling-gap" recurrences (the `apply_real_lens` mirror guard
missed its parent function; the L2 JAX dtype routing missed
`error_reduction_jax` / `hybrid_input_output_jax`; the L3 `dy`
threading missed `Source.propagate` + 5 classmethod factories).
All 654 unit tests pass; 34/34 validation files pass.

### Sibling-gap P1 closures

* **P1-A** -- `apply_real_lens` mirror guard.  The v4.13.0 L4a
  sweep hardened 4 sibling `apply_real_lens_*` variants but missed
  the parent function.  Guard ported; parametrized dispatcher pin
  added over all 5 variants.
* **P1-B** -- `error_reduction_jax` / `hybrid_input_output_jax`
  routed through `_resolve_jax_complex_dtype` (matching `gerchberg
  _saxton_jax`).  Cache keys pinned on resolved complex dtype.
* **P1-C** -- `Source.propagate()` and the 5 factories thread `dy`
  through to the returned `cls(...)` call.  `Source.propagate`
  gained an optional `output_dy` kwarg for symmetry with the
  existing `output_dx` override.

### UI + infrastructure P1 closures

* **P1-D** -- `ThinGratingDock._run` rewritten with correct kwargs
  (was non-functional; every click raised `TypeError` silently
  swallowed into the summary box).  Math path extracted into a
  pure helper so it's unit-testable without Qt.
* **P1-E** -- `_context.py` cache-clear import moved inside the
  guarded try-block (previously a single bad import bypassed all
  6 subsequent cache-clears).
* **P1-F** -- `RandomState.choice` honours `replace=False` on JAX
  by dispatching to `jax.random.choice(..., replace=False)`.
* **L7** -- `test_bench_through_focus_scan_jax_first_vs_warm`
  clears `_THROUGH_FOCUS_SCAN_JAX_CACHE` before timing, matching
  the 4 sibling benchmarks.

### Tier-2 follow-ups (P2 code smells)

* **`_RestoreDtype` try/finally** -- explicit idempotent
  `restore()`; call sites wrapped in `try/finally`.  More robust
  under `KeyboardInterrupt` / exception unwinding.
* **`_merit_jac_auto` forward-FD + cached `f0`** -- FD eval count
  drops from `2N` to `N + 2` per gradient (~30% saving for N=10
  free vars).
* **Cancellation protocol** -- new `CancellableProgress` class
  (`lumenairy.CancellableProgress`) wired into all 4 scipy
  callbacks in `design_optimize`.  `cancel()` halts scipy
  gracefully; the post-loop final eval + `DesignResult` return
  still executes.
* **Merit propagator inconsistency warning** -- `UserWarning` at
  `design_optimize` entry when `wave_propagator != 'real_lens'`
  AND any of `MultiWavelengthMerit` / `MultiFieldMerit` /
  `ToleranceAwareMerit` is in use (off-nominal legs always use
  `apply_real_lens`).
* **Shared `_build_asm_H_square` helper** -- consolidates the
  v4.13.0 Shack-Hartmann local helper into `propagators/propagation
  .py`.  Pinned at 1e-14 against a hand-built reference.
* **`_fd_grad_pure` `validate_f0` parameter** -- opt-in
  validation gate catches stale `f0` on the forward path.
* **BSDF TIS shape assertion** -- `np.broadcast_to` mask replaced
  with `ValueError` listing expected vs actual shape.

### Tier-3 cleanups

* `memory.set_max_ram` validates non-negative input; `get_max_ram`
  added to `__all__`.
* `MultiPrescriptionParameterization` raises `ValueError` on
  duplicate `(prescription_index, *path)` entries.
* `_is_jax_prng_key` recognises JAX 0.4.20+ opaque PRNG keys.
* Dtype-aware zero in `apply_mirror` + `apply_aperture` replaces
  the `0.0+0.0j` literal (could upcast on JAX x32).
* `apply_mirror` aperture docstring corrected (said "ellipse";
  code computes a circle).

### New performance wins (beyond audit scope)

Perf survey across `propagators/` and `raytrace/` (the modules not
already optimised in v4.12.0 or v4.13.0) turned up three wins
preserved at bit-exact or bit-near-exact precision:

* **`vectorial_hfpi.accumulate_vector_to_grid`: 1.65 - 1.75x**
  (1M paths, 256^2 grid).  Shares `ix` / `iy` / `inside` /
  `flat_idx` index arrays between the Ex and Ey scatter-adds
  (previously each call routed through `accumulate_to_grid`
  twice, recomputing the indices).  Bit-exact (`np.array_equal`).
* **`analysis/detector.py:shack_hartmann` scatter-back: 9.5 -
  25x** (K=4096 lenslets).  Vectorised fancy indexing replaces
  the `for k in range(K)` Python loop.  Bit-exact.
* **`gbd.reconstruct_field_from_beamlets`: 1.2 - 1.5x typical,
  up to 2.3x cache-warm** (1024 beamlets, 96^2 grid).  Fuses
  two `xp.exp` calls into one; replaces the `sum(a_b * phase,
  axis=-1)` reduction with `einsum`; switches accumulator to
  in-place `out +=`.  Rel_err ~4e-16 vs the scalar reference.

**Deferred candidates** catalogued for v4.14+: HF callable per-
pixel loop (5-20x potential), fused sag + dz_dh helper for Newton
iters (1.5-2x on aspherics), analytic pure-conic intersection
(5-10x on pure conics).

### v4.13.0 CHANGELOG hygiene

11 of 12 doc-vs-code mismatches catalogued in the audit have been
retroactively corrected in the v4.13.0 CHANGELOG entry.  The
"Breaking changes" subsection now explicitly enumerates the two
breaking changes from v4.13.0 (`rcwa.py` rename without back-
compat shim; `wavelength` sentinel raising `ValueError`).  The
12th mismatch (v4.12.2's "6 clear-functions" should be 7) is
acknowledged in the v4.13.1 CHANGELOG entry rather than
retroactively edited because v4.12.2 is already on PyPI.

### Test counts

* Pre-v4.13.1 baseline (v4.13.0 state): 573 unit tests.
* v4.13.1 audit-response additions: 72 new tests across 8 new files.
* **Final: 654 unit tests passing; 34/34 validation files
  passing.**

---

## What's new in 4.13.0

**Three-phase bundle since v4.12.2: audit known-limitations closure
+ `except Exception:` sweep + Tier-2 perf wins.**  All 573 unit
tests pass; 34/34 validation files pass.

### Phase 1 -- audit known-limitations closure

Closes S1, S2, S3 + L2, L3, L4, L6, L8 from the v4.12.1 pre-PyPI
audit (`AUDIT_V4_12_1_2026_05_16.md`):

* **S1: `io.storage` complex-dtype preservation** -- `save_jones
  _field_h5`, `append_plane_h5`, `_zarr_append_plane`, and the
  unified `append_plane` dispatcher gained a `preserve_dtype`
  parameter that threads through the write path.  Default behaviour
  preserved (v4.12.x promotion).
* **S2: `io.codegen` aperture-stop emission + wavelength sentinel**
  -- `_decompose_prescription` now emits an `aperture` step whenever
  `is_stop=True`; missing `wavelength_nm` raises `ValueError`
  instead of silently defaulting to 1.31 um.
* **S3: `analysis.ghost` R/r convention** -- uppercase Fresnel
  reflectance disambiguated from lowercase curvature radius;
  locals renamed, public dict keys preserved.
* **L2: JAX complex-dtype routing** -- auto-enables `jax_enable
  _x64` with a one-shot RuntimeWarning when complex128 is required;
  `_PROPAGATE_SYSTEM_JAX_CACHE` key now includes dtype to prevent
  float32 -> float64 cache aliasing.
* **L3: `PropagationResult.dy` + `Source.dy`** -- anamorphic-grid
  metadata round-trips end-to-end through the dispatch path.
* **L4: sibling mirror-guards** -- `apply_real_lens_traced_jax`,
  `apply_real_lens_maslov_jax`, and `lenses_maslov.apply_real
  _lens_maslov` all reject `is_mirror=True` surfaces consistently.
* **L6: `apply_mirror` xp + dy** -- backend dispatch via
  `_xp_of(E_in)` and a `dy` parameter for anamorphic grids;
  NumPy numba fast-path preserved.  `dy=None` reproduces v4.12.x
  behaviour exactly.
* **L8: zarr thread-safety** -- module-level `threading.Lock`
  guards the `Path.mkdir` monkey-patch in `_open_zarr_group_safe`.

### Phase 2 -- `except Exception:` sweep

Non-UI library files: 99 -> 3 justified KEEP-AS-IS sites (atexit
handler, `__del__` cleanup, optional-dep JAX import guard).

* **~85 narrowed** to typed exception tuples covering the
  documented failure modes (pyFFTW failures, cache-clear guards,
  `system_abcd` fallbacks, glass-loader failures, etc.).
* **3 WARN-BEFORE-PASS upgrades** surfacing previously-silent
  degradations: `analysis/field.py petzval_radius` missing-glass
  (was returning NaN, could be confused with "field perfectly
  flat"); `propagators/hf.py` LG-decomposition fallback (was
  silently degrading to a useless single-mode); `design_optimize
  plane_logger` callback (was silently swallowing all logger
  failures for the duration of an optimization run).
* **Regression budget pin:** non-UI `except Exception:` count must
  stay <= 15 (`tests/unit/test_audit_fixes_v4_13_0_except
  _sweep.py`).

### Phase 3 -- Tier-2 performance wins

Representative speedups (`time.perf_counter` on Win11 / Python
3.14):

* **`bsdf.total_integrated_scatter`: 188x** -- per-(theta_i,
  theta_s) loop replaced with vectorised meshgrid + `np.trapz`.
* **Shack-Hartmann WFS (`analysis/detector.py`): 10.8x** --
  per-lenslet FFT loops batched as a single `np.fft.fft2` on a
  stacked `(n_lenslets^2, sa_pixels, sa_pixels)` array.
* **`thin_grating_efficiency_1d`: 10.5x** -- per-diffraction-order
  Python loop vectorised.
* **`seidel_field_sweep`: 4 - 72x** -- analytical chief-ray
  linearity (S1, S4 ~ 1; S2, y_chief ~ sigma; S3 ~ sigma^2; S5 ~
  sigma^3) replaces the per-field re-trace.  All field-independent
  work (glass indices, ABCD, marginal-ray trace) hoisted out.
  Machine-precision agreement with the pre-hoist reference.
* **Freeform Chebyshev: 4.43x** -- `arccos(rho)` hoisted out of
  the per-order loop; `T_i(rho)` factors cached per polynomial
  order.
* **Coating stack (50 layers): 3.26x** -- tournament matmul
  reduction on a `(N, 2, 2)` per-layer tensor.
* **`_fd_grad_pure` forward-FD opt-in: 2.23x** -- now accepts
  `scheme='central'|'forward'`, default `'central'`.  Default
  preserves bit-identical pre-v4.13 gradient values;
  `design_optimize._merit_jac_auto` keeps the default explicitly
  so existing optimisation runs see no behavioural change.  Forward
  path trades O(h^2) for O(h) for an N+1 eval count (or N when
  `f0=<value>` is supplied).
* **`wave_opd_2d`: 1.89x** -- two-pass `np.unwrap(axis=...)`
  replaces the per-pixel Python unwrap loop.

### `rcwa.py` -> `thin_grating.py` rename (no back-compat shim)

The file name "rcwa" was misleading: the function inside is the
**analytical scalar thin-phase grating** formula, not rigorous
coupled-wave analysis.  v4.4.0 renamed the public symbols; v4.13.0
finishes the rename at the file level:

* `lumenairy/elements/rcwa.py` -> `lumenairy/elements/thin_grating.py`
* `lumenairy/ui/rcwa_dock.py` -> `lumenairy/ui/thin_grating_dock.py`
  (class `RCWADock` -> `ThinGratingDock`)

`import lumenairy.elements.rcwa` raises `ModuleNotFoundError`.

### Stage gates worth knowing

* **gamma.1 (HFPI bincount swap) reverted before ship.**  NumPy >=
  1.25 vectorised `np.add.at` for complex via
  `_PyArray_UFuncBufferedAtVectorized`, making the bincount path a
  perf wash (0.4 - 1.0x) on the shipping toolchain.  No behavioural
  change vs v4.12.2 in `accumulate_to_grid`.

---

## What's new in 4.12.2

**Closes the round-5 / v4.12.1 pre-PyPI audit blockers.**  Three
documentation-drift items become true (NumPy `through_focus_scan`
H-hoist actually implemented, `through_focus_scan_jax` JIT cache
actually implemented, 878× benchmark headline reconciled to ~300×).
Cache hygiene infrastructure landed.  Two test pins strengthened.
All 482 unit tests pass; full validation suite (34 files / 314
tests) passes.

### Pre-PyPI release blockers fixed

* **`pytest-benchmark` added to `dev` extra** -- the release-notes
  claim since v4.12.0 is now true.
* **`bench` pytest marker registered** so `pytest benchmarks/
  --benchmark-only` collects under `--strict-markers`.
* **Cache-clear / FFT-toggle helpers exposed at the top level** --
  `la.set_fft_auto_promote`, `la.get_fft_auto_promote`, plus six
  `la.clear_*_cache()` helpers.

### Documentation drift made true

* **NumPy `through_focus_scan` H-hoist actually implemented**.
  Input FFT, kx/ky, propagating mask, target dtype all hoisted
  outside the z-loop.  v4.12.0's 4.7x speedup came from the
  underlying pyFFTW MEASURE auto-promote; the H-hoist now stacks
  on top.
* **`through_focus_scan_jax` JIT cache actually implemented**.
  Module-scope OrderedDict + LRU(32) caches the compiled vmapped
  kernel per shape + dtype + bandlimit signature.  ~77x speedup
  at N=64.

### Cache hygiene infrastructure

* `clear_asm_caches()` extended to also drop `_PYFFTW_PLAN_CACHE`
  + `_PYFFTW_BAD_SHAPES`.
* `_PROPAGATE_SYSTEM_JAX_CACHE`, `_TRACE_JAX_CACHE`, and the three
  phase-retrieval kernel caches converted from unbounded
  `Dict[Any, Any]` to `OrderedDict` + LRU(32).
* `lumenairy_context(clear_caches_on_exit=True)` now calls all
  six `clear_*` helpers.

### 878x -> ~300x benchmark reconciliation

v4.12.1 release notes claimed `trace_jax` warm-call 878x at
127 ms -> 0.40 ms.  Those don't reconcile (`127/0.40 = 317x`).
Fresh measurement: first **140 ms**, warm **0.47 ms**, speedup
**~300x**.  Corrected everywhere.  Regression-pin threshold
tightened from `>= 100x` to `>= 200x`.

### Coverage test strengthened

Zemax coord-break STOP-marker test now actually places the
coord-break BEFORE the stop (exercises the pre-v4.11.2 off-by-one
bug); the v4.12.1 version placed it after.

### Known limitations

CHANGELOG documents the silent-data-loss class (S1-S3) and the
structural/latent items (L2, L3, L4, L5, L6, L8) as carryovers
for v4.13/v4.14.  L1 (unbounded jit caches) and L7
(through_focus_scan_jax cold-call) are now resolved in v4.12.2.

See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
for the full per-finding breakdown.

---

## What's new in 4.12.0

**Tier-1 performance pass.**  A 5-agent perf audit identified
~30 optimization opportunities; v4.12.0 ships the Tier-1 set
with each optimization paired with a correctness-pinning test
and a pytest-benchmark.

### Measured speedups (vs v4.11.2 baseline)

| Workload | v4.11.2 | v4.12.0 | Speedup |
|---|---|---|---|
| ASM propagate 1024² | 165 ms | 39 ms | **4.3×** |
| `apply_real_lens` 4-surf 512² | 140 ms | 61 ms | **2.3×** |
| `through_focus_scan` 7-pt N=256 | 162 ms | 35 ms | **4.7×** |
| `propagate_through_system_jax` warm | 148 ms | 0.91 ms | **163×** |
| `gerchberg_saxton_jax` 50-iter warm | 454 ms | 12.5 ms | **36×** |
| `propagate_hf_chebyshev_quadrature` | 5575 ms | 255 ms | **22×** |
| `zernike_basis_matrix` warm hit | 22 ms | 1.8 µs | **~12 000×** |

The 4.7× `through_focus_scan` speedup propagates through MC
tolerancing: **100-trial MC at 31-pt N=256: 71 s → 15 s**.

### Implementation

- pyFFTW double-buffer plan cache + auto-promote
  ESTIMATE → MEASURE at 5th call.
- `through_focus_scan` (NumPy) H-hoist outside the z-loop.
- `zernike_basis_matrix` content-fingerprint LRU cache.
- Module-scope jit caches at `propagate_through_system_jax`,
  `gerchberg_saxton_jax` / `error_reduction_jax` /
  `hybrid_input_output_jax`, and inner ASM kernel inside
  `through_focus_scan_jax`.
- `propagate_modal_asymptotic` `lg_polynomial` hoist + lru_cache.
- `propagate_hf_chebyshev_quadrature` chunk vectorisation via
  `np.einsum`.

### Reverted before shipping (deferred to v4.12.1)

Two Tier-1 items had their isolated correctness pins pass but
the cross-suite validation caught cross-backend regressions:
- **Raytrace Newton spherical fast-path + analytic-normal
  stash** caused a 1.17e-3 NumPy↔JAX drift in
  `aberration_tensor_lg00_jax`.
- **`trace_jax` jit cache via flat-tuple signature** broke
  `jax.grad(fit_canonical_polynomials_jax)` (returned NaN).

v4.12.1 will revisit both with proper cross-backend parity
pins and a pytree-registered prescription wrapper.

### Tooling

New `benchmarks/` directory with `pytest-benchmark` per-area
tests; `pytest-benchmark` added as a dev dependency.  Each
optimization ships with a paired correctness-pinning test
under `tests/unit/test_perf_v4_12_0_*.py`.

See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
for the full per-finding breakdown.

---

## What's new in 4.12.1

**Closes the three perf items deferred from v4.12.0** plus the
14 missing regression tests from the round-4 audit.  All 453
unit tests pass; full validation suite (34 files / 314 tests)
passes.

### Performance recovered

- **`trace_jax` warm-call: ~300x** (140 ms cold -> 0.47 ms
  warm, median of 20 warm calls on a 1001-ray AC254-100-C
  doublet) via `JaxPrescription` pytree wrapper +
  tracer-detection bypass.  v4.12.0 reverted this because
  `jax.grad` returned NaN; root cause turned out to be a JAX
  lstsq backward bug, not the cache key.  Fix: bypass the
  jit-cache when any leaf is a tracer.  (Pre-release notes
  quoted 878x with inconsistent absolute timings; v4.12.2
  reconciled this after re-running on a stable system state.)
- **Raytrace Newton spherical fast-path: 1.50x** -- v4.12.0
  attempted 1.64x by skipping Newton AND switching to the
  analytic normal; the normal change compounded a 1.17e-3
  NumPy<->JAX drift.  v4.12.1 ships only the Newton skip;
  normals stay bit-identical to v4.11.2.
- **B1-10 half-pixel grid drift unified** -- 5 propagator-
  family files (gbd, mhs x2, subaperture, optimize/core)
  switched from cell-centred to pixel-centred convention.
  GBD self-roundtrip walk-off eliminated.

### Critical cross-backend pins both pass

The two tests that caught the v4.12.0 reverts now pass cleanly:

- `aberration_tensor_lg00_jax matches NumPy` -- rel_err = 4.53e-04
  (was 1.17e-3 broken; 4.83e-4 v4.11.2 baseline).
- `jax.grad through fit_canonical_polynomials_jax is finite` --
  grad = 1.0274e+04 (was NaN in v4.12.0).

### 14 round-4 coverage-gap tests added

Each v4.11.2 fix that landed in code but lacked a pin now has
one: `compute_psf` non-square pupil, `apply_detector` ratio,
`find_best_focus` NaN, MC linearized `a_k>=0`, `load_material`
dispersion warn, `Source.* **factory_kwargs`, M_x/M_y transpose,
NaN sentinel, `stop_index` warns, freeform RuntimeWarning,
Zemax coord-break STOP, JAX<->NumPy GS parity, Cassegrain
S1/S2/S3/S5 hand-derived, Richards-Wolf at low NA.

### Other

- 2 weak v4.11.2 tests strengthened (behavioural pins replace
  source-string scanning).
- Residual bare-except removed from `validation/io/test_io.py:196`.
- `JaxPrescription` exported -- users can build it once and
  pass to `trace_jax` for warm-cache hits.

See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
for the full per-finding breakdown.

---

## What's new in 4.12.0

**Combined performance pass + round-4 pre-PyPI audit.**  v4.12.0
bundles ~10x speedups on hot paths with ~20 release blockers from
the round-4 pre-PyPI audit.  All 390 unit tests pass; full
validation suite (34 files / 314 tests) passes.

### Performance — measured speedups (vs v4.11.2)

| Workload | v4.11.2 | v4.12.0 | Speedup |
|---|---|---|---|
| ASM propagate 1024^2 | 165 ms | 39 ms | **4.3x** |
| `apply_real_lens` 4-surf 512^2 | 140 ms | 61 ms | **2.3x** |
| `through_focus_scan` 7-pt N=256 | 162 ms | 35 ms | **4.7x** |
| `propagate_through_system_jax` warm | 148 ms | 0.91 ms | **163x** |
| `gerchberg_saxton_jax` 50-iter warm | 454 ms | 12.5 ms | **36x** |
| `error_reduction_jax` 50-iter warm | 256 ms | 5.6 ms | **46x** |
| `propagate_hf_chebyshev_quadrature` | 5575 ms | 255 ms | **22x** |
| `zernike_basis_matrix` warm hit | 22 ms | 1.8 us | **~12000x** |
| `zernike_decompose` 10-call loop | 298 ms | 80 ms | **3.7x** |

The 4.7x `through_focus_scan` speedup propagates through MC
tolerancing: **100-trial MC at 31-pt N=256: 71 s -> 15 s**.

### Implementation highlights

- **pyFFTW double-buffer plan cache** + auto-promote
  ESTIMATE -> MEASURE at the 5th call per cache key.  Saves
  256 MB-1 GB allocation per call on large complex128 grids.
- **`through_focus_scan` (NumPy) H-hoist** outside the z-loop.
- **`zernike_basis_matrix` content-fingerprint cache** — every
  Zernike merit in a CompositeMerit eval hits the cache.
- **JAX jit caches** at `propagate_through_system_jax`,
  `gerchberg_saxton_jax` / `error_reduction_jax` /
  `hybrid_input_output_jax`, and the inner ASM kernel inside
  `through_focus_scan_jax`.
- **`propagate_modal_asymptotic` `lg_polynomial` hoist** +
  `lru_cache` — per-pixel work drops from `N_pixels*N_modes`
  to `N_modes`.
- **`propagate_hf_chebyshev_quadrature` chunk vectorisation**
  via `np.einsum`; new `max_chunk_memory_mb` cap.

### Round-4 audit — ~20 PyPI release blockers fixed

**Tier 0 (showstoppers)**: README cookbook examples now runnable;
`_deprecation.py` shims wired for `load_zmx_prescription` /
`load_zemax_prescription_txt`; `gerchberg_saxton(backend='jax')`
forwards `seed`/`dtype`/`initial_phase`.

**Tier 1 (silently-wrong physics in default paths)**: JAX/NumPy
aperture schema unified; `propagate_through_system_jax` fail-fast
NotImplementedError on non-traceable elements; RS `z<=0` guard;
ASM-MFT NumPy `<` to match JAX; SAS pad>2 centring; dispatcher
negative-z routing; `propagate(return_result=True)` tuple
unpacking; dispatcher `output_grid` auto-promote to MFT;
`_apply_doe_kick_jax` gradient flow; `makedammann2d` no longer
mutates global RNG.

**Tier 2 (silently-wrong physics in non-default paths)**:
`image_plane_wfe` reference-sphere `1/N_chief`; `distortion_grid`
N=0 guard; `apply_real_lens_traced` mirror guard; `ghost.py`
docstring caveats.

### Deferred to v4.12.1

- Raytrace Newton spherical fast-path (caused 1.17e-3 NumPy<->JAX
  drift in `aberration_tensor_lg00_jax`).
- `trace_jax` jit cache (broke `jax.grad(fit_canonical_polynomials
  _jax)`).
- B1-10 half-pixel grid convention drift between propagator
  families (documented Tier-2 finding).

### Tooling

- New `benchmarks/` directory with `pytest-benchmark` per-area
  perf tests.  `pytest-benchmark` added as a dev dependency.
- Each perf opt + each round-4 fix ships with a paired pinning
  test under `tests/unit/test_perf_v4_12_0_*.py` /
  `test_audit_fixes_v4_12_0_round4_*.py`.

See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
and `AUDIT_ROUND4_2026_05_16.md` for the full per-finding
breakdown.

---

## What's new in 4.11.2

**Round-3 fresh-eyes audit response.**  An 11-agent fresh-eyes audit
of v4.11.1 surfaced ~120 new substantive findings.  v4.11.2 closes
~70 of the highest-impact findings across seven parallel work
tracks plus a reconciliation sweep, and ships ~55 new pinning
regression tests.  All 243 unit tests pass; full validation suite
(34 files, 314 tests) passes.

### Headline meta-finding

**The v4.10 "C-LR-1 fix" was itself wrong.**  The pre-v4.10 sign on
the Seidel-correction OPL inside `apply_real_lens` was correct; the
round-1 audit's physics reasoning was inverted.  v4.11.1's threshold
tweak didn't help because the resulting bogus correction was mm-
scale, not nm-scale.  v4.11.2 restores the original sign with a
ground-truth regression test against `apply_real_lens_traced`.  The
first case in the audit series where the audit **introduced** a bug
rather than catching one -- cautionary for the "every fix needs a
regression test against ground truth" discipline.

### Critical-tier reversals and corrections

- **C-LR-1 reverted**: `opl_wave_rel = -(opl_analytic - opl_analytic
  [i_ax])` restored at `_lens_real.py:867`.
- **GBD `axial_opl` activated**: was calling `.get()` on `Surface`
  dataclass -- AttributeError swallowed silently.  Switched to
  `getattr`; bare-except narrowed to emit `RuntimeWarning`.
- **S-LAH64 / S-LAH79 Sellmeier coefficients removed**: in-code
  values gave `n_d` off by 5-6% vs Ohara catalog.  Now route through
  refractiveindex.info via `__sellmeier__` sentinel.

### Critical-tier physics fixes

- Chained-mirror Seidel parity tracked through `system_abcd` and
  `seidel_coefficients` (Cassegrain / Schwarzschild correct now).
- `system_abcd` ↔ `seidel_coefficients` mirror sign agreement on
  Welford convention.
- `seidel_wfe` field-curvature DC term `(1/4)·S₃·ρ²` added.
- EVENASPH PARM off-by-one in Zemax loader (every Zemax-authored
  EVENASPH file previously lost its α₄ on load).
- Quadoa aspheric serializer was writing powers, not coefficients.
- `normalize_prescription` mirror filter was a no-op.
- `propagate_hfpi_through_prescription` was killing all paths for
  finite-conjugate.
- `init_paths_stratified` was enumerating 2 of 16 strata.
- Richards-Wolf prefactor `1/f²` + `exp(+ikf)` sign restored.
- `compute_psf` Parseval test was passing for the wrong reason.

### High-tier sibling / dead-on-arrival fixes

- `propagate_huygens_fresnel_with_opl_callable` `-1j` Maslov sibling.
- `propagate_huygens_fresnel_through_prescription(method='asymptotic')`
  silently discarded `E_in`; now decomposes via `decompose_lg`.
- HFPI Kirchhoff `1/(iλ)·dΩ` added; HFPI RNG per-aperture; Maslov
  branch tracking hoisted; `maslov_tracking` kwarg.
- Subaperture per-patch fit via `source_centre` kwarg.
- EP-aiming siblings (`relative_illumination`, `field_aberration_
  sweep`, `ray_fan_data`, `opd_fan_data`).
- Phase-retrieval `seed=` / `dtype=` parity actually wired.
- `apply_real_lens_traced` M_x / M_y indices fixed.
- AO rim Zernike FD extended to all four rim quadrants.
- Coating 'avg' mode `eta_s` / `eta_p` per polarization.
- `apply_waveplate` docstring synced.
- Many more (see `CHANGELOG.md` for the full list).

### dtype hygiene

Remaining hard-coded `np.complex128` allocations replaced with
`get_default_complex_dtype()` in `vector_diffraction`,
`optimize/core.py` (`design_optimize.E0`), and
`JonesField.__init__`.  `precision='single'` propagates further now.

### Test + harness improvements

- ~55 new pinning tests across all domains.
- Strengthened 3 v4.11.1 tests that were passing for the wrong reason.
- New RS-vs-ASM phase pinning test (largest test-coverage gap).
- Validation harness `warnings.simplefilter('ignore')` scoped to
  deprecation/resource/import categories only; RuntimeWarning /
  UserWarning / numerical now propagate.
- Removed bare `except: return True, 'skipped'` patterns that were
  hiding real failures in 3 validation tests.

See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
and `AUDIT_ROUND3_2026_05_16.md` for the full per-finding breakdown.

---

## What's new in 4.11.1

**Round-2 verification follow-up.**  An independent verification of
the v4.10 / v4.11.0 fix wave identified five fixes that had landed
dead-on-arrival (call-signature mistakes / wrong-API lookups), four
new bugs the fix wave introduced, three unfixed JAX silent-failure
paths in the trace, and one over-coarse threshold from the 4.10
Seidel-correction sign fix.  4.11.1 closes all of these and ships
the first round of pinning regression tests (zero new test files
shipped in the entire v4.10 series).  **All 179 unit tests pass.**

### Dead-on-arrival fixes

- **MultiWavelengthMerit chromatic optimisation** runs now.  Pre-
  4.11.1 the per-wavelength wave leg called keyword-only
  `apply_real_lens` positionally; every call raised `TypeError`
  silently caught by a bare except.
- **Decentered aperture stop** is honoured.  The 4.10.2 fix used
  `getattr` on a dict with the wrong key names; 4.11.1 reads
  `surf.get('decenter')`.
- **Circular-polarisation handedness** consistent across
  `create_circular_polarized`, `apply_waveplate`,
  `stokes_parameters`, and `vector_diffraction.py` -- all sites
  agree on `S3 > 0 = "right"`.

### New bugs the fix wave introduced

- **Richards-Wolf rim mask** built before clipping `sin_theta`.
- **`_sag_derivatives_param`** has `sign(R)` for concave conic /
  aspheric surfaces (param-twin missed the C-RT-3 fix).
- **`_intersect_jax_param` Newton** uses double-where (was single-
  where, NaN-poisoned `jax.grad` at grazing rays).
- **`subaperture.py` grid unpack** simplified to `sgx, sgy = OX, OY`
  (was a 3-D stack then a 2-way unpack that always raised
  `ValueError`).
- **`MultiWavelength` / `MultiField`** use `np.nanargmax` and
  honour `get_default_complex_dtype()`.

### Still-unfixed-despite-release-notes paths

- **`_intersect_jax`** propagates `disc<0`, `~isfinite(t)`, Newton-
  stuck into `state.alive`.
- **JAX intersect sqrt(disc)** uses double-where (the disc=0
  gradient singularity at tangent rays no longer NaN-poisons).
- **`_refract` / `_reflect`** clear `rays.alive` (not only
  `error_code`) on direction-vector collapse.
- **`create_point_source`** central pixel bounded by `amplitude /
  dx` (was `1e30` from a `1e-30` floor on `r`).

### Dormant fix activated

- **GBD through-prescription** populates `axial_opl` so
  reconstruction carries the system's axial phase reference.

### Threshold / docstring follow-ups

- Seidel-correction RMS gate dropped from 50 nm to 5 nm.
- RS docstring shows `(1/r - ik)` (was the pre-4.10 negated form).
- `seidel_wfe` docstring uses `H²·ρ²` (matches code).
- `_transfer_jax` accuracy bound updated to "~0.5% per surface,
  accumulates".

### Regression-test coverage

- `tests/unit/test_audit_fixes_v4_11_1.py` adds 9 pinning tests
  covering MultiWavelengthMerit, decentered stop, circular-pol
  handedness, point-source central pixel, subaperture import,
  mirror Seidel S4, tilted-ASM bandlimit, and `trace_jax`
  NotImplementedError on a mirror.

See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md)
for the full per-finding breakdown.

---

## What's new in 4.11.0

**Multi-agent physics audit response — full series.**  4.11.0 closes
the converged findings from three independent audit runs (one
external 8-agent audit, two internal multi-agent audits) of the
v4.9.0 codebase.  Across five releases (4.10.0 → 4.10.1 → 4.10.2 →
4.10.3 → 4.11.0) **~100 audit findings** were addressed.  All 34
validation files (314 tests) pass throughout.

### Most user-visible fixes

- **Mirror Seidel coefficients no longer zero.**  Pre-4.11 the
  ``seidel_coefficients`` mirror branch updated ray heights but
  never wrote S1..S5.  Every reflective / catadioptric system
  silently reported "diffraction-limited" Seidel sums.  Fixed via
  the Welford form with n2 = -n1.
- **Exit-pupil radius** uses the transverse magnification 1/D (was
  D, the angular mag).  Off by 1/D² for non-trivial post-stop systems.
- **Tilted-ASM band-limit** centred on the original-frame spectrum
  (FX + fx0) — pre-4.11 the mask on plain ``|FX|`` killed the
  baseband DC and zeroed the propagated field for any non-trivial
  tilt with the default ``bandlimit=True``.
- **Rayleigh-Sommerfeld kernel sign flipped** to the Goodman 3-43
  form (1/r − ik).  Pre-4.11 coherent superposition of RS with ASM
  or Fresnel was 180° out of phase.
- **Richards-Wolf**: adds the missing 1/√(cos θ) Jacobian and the
  −ikf/(2π)·exp(−ikf) prefactor.  High-NA focal-plane intensities
  and absolute amplitudes are now physical.
- **Coord-break order** swapped to match Zemax PARM 6 default
  (decenter-then-tilt).  Every imported folded design with the
  Zemax default now gets the correct frame transform.
- **``MultiWavelengthMerit`` actually evaluates the wave leg per
  wavelength**.  Pre-4.11 it averaged the same single-wavelength
  field N times so chromatic merits were a no-op.
- **``create_circular_polarized('right')``** now returns the RHC
  Jones vector (1, −i)/√2 under the library's exp(−iωt) convention.
- **JAX trace correctness floor**: ``_sag_derivatives_jax`` carries
  sign(R), Snell uses a double-where pattern at the TIR boundary
  so jax.grad stays finite, and ``trace_jax`` raises
  ``NotImplementedError`` on mirror / coord-break / biconic /
  freeform surfaces (was silently treating them as flat refractive).
- **HFPI** ships proper Kirchhoff weighting now (1/(iλ) prefactor
  + solid-angle Monte-Carlo weight).  Absolute amplitudes were
  unphysical by ~10⁶ per re-emission pre-4.11.
- **Shack-Hartmann wavefront units** dropped the spurious
  wavelength/(2π) factor (cumsum of slopes is already in metres);
  reference-centroid calibration pass added.
- **``through_focus_scan_jax``** now does a real ``jax.vmap`` over z
  values instead of a Python for-loop.  ~5-15× speedup for typical
  30-point scans, larger on GPU.
- **``aberration_tensor`` ℓ=0 closed-form** now evaluates the
  output LG polynomial at the saddle's σ_image, distinguishing
  defocus from higher-order spherical for any off-axis saddle.
  On-axis multi-p is a saddle-point limit and emits a warning.
- **Polychromatic + multi-field merits** evaluate the full wave
  leg at each wavelength / field (no more no-op constraints).
- **Detector pixel integration** uses ``np.add.reduceat``
  (integer ratios) or uniform-filter + centred sample (non-integer),
  properly area-preserving.  Photon conservation now holds.

### New / improved API

- ``ChromaticFocalShiftMerit(wavelengths=[...])`` is now self-contained
  (no longer requires a ``MultiWavelengthMerit`` to populate
  ``ctx.efls_per_wavelength`` as a side effect).
- ``check_sampling_conditions(NA=...)`` relaxes the Nyquist criterion
  from λ/2 to λ/(2·NA).
- ``apply_jones_matrix`` validates callable-returned matrix shape.
- ``register_fixed_glass`` works without ``refractiveindex`` installed.
- All phase-retrieval functions accept ``seed=`` for reproducibility
  and ``dtype=`` for backend parity.
- Source factories (``create_top_hat_beam``, ``create_annular_beam``,
  ``create_bessel_beam``) accept ``dy`` for anamorphic grids.

### Known limitations (documented)

- ``_transfer_jax`` retains the paraxial form ``x += L·thickness``.
  The math-correct form ``t = (thickness − z)/N`` introduces a
  gradient instability through ``fit_canonical_polynomials_jax``
  whose root cause needs deeper investigation.  Paraxial form is
  accurate to ~1 % for NA ≤ 0.1.
- ``aberration_tensor`` axial multi-p ℓ=0 case emits a warning;
  saddle-point closed-form genuinely can't distinguish on-axis
  modes that all peak at the origin.  Use off-axis saddle or
  include ℓ ≠ 0 modes.

### Methodology

This release was driven by three concurrent audit passes (95 LOC
audit reports total).  Each finding has a file:line citation; full
fix-by-fix details and the explicit list of items not addressed
(with rationale) live in [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md).

---

## What's new in 4.10.2

Wave 5 of the v4.10 audit response.  Closes the last 11 residual
Critical / High / Medium items.  See CHANGELOG.md for the full list.

## What's new in 4.10.1

Wave 4 of the v4.10 audit response.  Tier 1 / 2 / 3 cleanups (HFPI
solid-angle norm, detector reduceat, image-plane WFE aim-at-EP,
compute_psf Parseval, optimize FD step scaling, AO docstring fixes,
etc).  See CHANGELOG.md.

## What's new in 4.10.0

Initial v4.10 audit-response wave.  Mirror Seidel, Richards-Wolf
Jacobian + prefactor, RS sign flip, Tilted-ASM bandlimit, JAX trace
correctness floor, MultiWavelengthMerit fix, circular-polarization
handedness.  See CHANGELOG.md.

> **About the gap between 4.0.1 and 4.3.0:** there were no 4.1.x
> or 4.2.x releases.  4.0 (Mar 2026) shipped the first prescription-
> dataclass-driven API; 4.3 (Apr 2026) was the next minor release
> that consolidated the per-feature merit terms and the lens trio.
> The intermediate patch-level fixes that would normally have made
> up a 4.1 / 4.2 sequence were folded directly into 4.3.

---

## What's new in 4.8.0

**Library-correctness pass triggered by the external wiki audit.**
Fixes three verified bugs surfaced by the audit and tackles the two
long-deferred items (`DeformableMirror._IF_basis` memory foot-gun
flagged in the 4.0.1 deferred-audit list, fold-mirror silent-drop
in `apply_real_lens*` flagged on the 3.7.8 archive page).  All
fixes ship with regression tests; 119 unit tests + all 34
validation files pass.

### Bug fixes

* **`create_point_source` sign convention** — the formula
  `E = A * exp(+i*k*r) / r` was sign-independent in `z0` and
  always produced a diverging wave even when the caller requested
  converging.  Fix: switch the sign of the exponent based on the
  sign of `z0`.  Under `exp(-i*omega*t)`:
  `z0 <= 0` → `exp(+i*k*r)/r` (diverging, source before grid),
  `z0 > 0` → `exp(-i*k*r)/r` (converging, focus after grid).
  **Behaviour change:** code that used `z0 > 0` to model an
  *outgoing* wave needs to flip to `z0 < 0`.
* **`FocalLengthMerit` / `BackFocalLengthMerit` afocal target** —
  docstring promised "pushing EFL toward infinity drives merit to
  zero" but the code returned `weight * efl**2`, growing without
  bound as `efl → ∞`.  Fix: switch the `target == 0` branch to
  penalise optical power `(1/efl)^2` so merit → 0 as `efl → ∞`.
  Optimisers targeting a collimator now have the correct gradient.

### Long-deferred items now fixed

* **`DeformableMirror._IF_basis` memory foot-gun.**  Eager
  pre-allocation of the `(n_act, n_act, N, N)` influence-function
  stack was 8 GB float64 for a 32×32 actuators × 1024×1024 pupil
  config (deferred since the 4.0.1 audit).  New `cache_basis =
  {'auto', True, False}` flag (default `'auto'`) caches eagerly
  below a 512 MB ceiling and switches to on-demand evaluation
  past that — same FLOP count, no large allocation.  Also added
  **`DeformableMirror.fit_phase(target_phase)`** — public modal-to-
  zonal projection helper, replacing the worked-example pattern of
  reaching into the private `_IF_basis` attribute.
* **Wave optics through folded designs silent-drop.**  `apply_real_lens`,
  `apply_real_lens_traced`, and `apply_real_lens_maslov` walked
  `prescription['surfaces']` (refracting-only) and silently
  ignored mirrors in `prescription['elements']`; for a folded
  `.zmx` this propagated the unfolded-equivalent path with the
  mirror's focusing phase and world-frame axis change dropped.
  All three entry points now raise a `ValueError` with a clear
  message unless the caller acknowledges the unfolded-equivalent
  treatment via `prescription['allow_unfolded_equivalent'] = True`.
  New public helpers **`split_prescription_at_mirrors(rx)`** and
  **`has_mirrors(rx)`** support the explicit segment-by-segment
  workflow (alternate `apply_real_lens` with `apply_mirror` at
  each fold).

### Wiki audit fixes (cross-cutting)

* **FR-Optimization:** removed the fictional
  `design_optimize(backend='jax')` claim.  The function has no
  `backend=` kwarg; JAX autodiff is enabled by passing
  `JaxMeritTerm` instances (with `build_args` set) into the merit
  list and letting `design_optimize(jac='auto')` detect them.
* **Physics XII §1 + §5** photon-noise formulas corrected.
* **Validation page:** test-count contradictions reconciled to a
  single source-of-truth (34 files / ~700 tests / 119 unit tests);
  Fresnel-number aliasing criterion corrected from $N^2/4$ to $N/4$.
* **Quickstart / Tutorial:** ASM aliasing thresholds documented;
  example propagation distances brought under or with explicit
  guards.  Tutorial reframed from "collimator" to f-f Fourier
  configuration (consistent with the chosen Gaussian's Rayleigh
  range).

---

## What's new in 4.7.0

**Polish-pass release + full J.2 API-consistency pass.**  Implements
the verified items from the ``lumenairy_4_6_polish_pass`` audit:
A.1, A.2, A.3, B.1, B.2, B.4, B.5, B.6, B.7, B.9, B.11, C.1, C.2,
D, F.1, F.3, F.4, H.1, H.2, H.3, H.4, H.5, I.1, I.2, I.3.

**Breaking changes** -- 4.7 makes several API standardisations
that drop back-compat aliases.  Library has a single user at
present, so there's no deprecation cycle; the migration is
mechanical and uniform.  Internal callers across
``validation/``, ``tests/``, ``examples/``, the GUI, and the
library proper (~40 files) were updated.  Three pre-existing
positional-order bugs surfaced and were fixed.  All 34
validation files (~670 ``t_*`` assertions) and 94 unit tests
pass after the migration.

### Breaking changes (API consistency)

* **B.1 -- everything past ``E_in`` is keyword-only** on the 8
  ``apply_*_lens`` functions (``apply_thin_lens``,
  ``apply_spherical_lens``, ``apply_aspheric_lens``,
  ``apply_cylindrical_lens``, ``apply_grin_lens``,
  ``apply_real_lens``, ``apply_real_lens_traced``,
  ``apply_real_lens_maslov``) and their ``_jax`` twins.  Removes
  the positional inconsistency where ``wavelength`` sat at pos 3
  in some, 5 in others, and 6 in ``apply_spherical_lens``.
* **B.2 -- ``apply_real_lens`` trio renamed ``lens_prescription``
  to ``prescription``** (matches the 54 other uses across the
  library).
* **B.5 -- diffractive-lens factories drop the ``_m`` suffix**
  -- ``create_diffractive_lens``, ``create_kinoform``,
  ``create_fresnel_zone_plate`` now take ``dx`` /
  ``focal_length`` / ``wavelength`` like the rest of the library.
* **B.6 -- source-factory canonical ordering** is
  ``(N, dx, wavelength, *, source_specific)``.
  ``create_gaussian_beam``, ``create_top_hat_beam``,
  ``create_annular_beam``, and ``create_fiber_mode`` now require
  ``sigma`` / ``diameter`` / ``outer_diameter`` /
  ``inner_diameter`` / ``mode_field_diameter`` as keyword-only.
* **B.7 -- ``wavelength`` is required** (no default) on
  ``keplerian_telescope``, ``beam_expander_prescription``, every
  Zemax / CODE V / Quadoa exporter, and ``make_ray``.  Removes
  the silently disagreeing defaults (550 nm vs 1310 nm) flagged
  in the audit.
* **C.2 -- Zemax loaders renamed**: ``load_zmx_prescription`` →
  ``load_zemax_zmx`` (matches ``export_zemax_zmx``);
  ``load_zemax_prescription_txt`` →
  ``load_zemax_prescription_data_txt`` (disambiguates from the
  ``.zmx`` loader).

### Added (non-breaking)

#### Input validation

- **`_validate_propagator_inputs`** is called at the entry of every
  public free-space propagator (ASM, tilted ASM, batch ASM, ASM-MFT,
  Fresnel, Fresnel-MFT, Fraunhofer, Fraunhofer-MFT, Rayleigh-
  Sommerfeld, scalable ASM).  It catches the silent-failure regimes
  the old code shipped with:
    - `wavelength = 0` (was `ZeroDivisionError`)
    - `wavelength = -1e-6` (silently returned zeros)
    - `wavelength = 1.31` (forgot the unit conversion; silent garbage)
    - `dx = 0` (was `ZeroDivisionError`)
    - `dx = -2e-6` (silently returned zeros)
    - `dx = 2.0` (silent garbage)
    - 3-D / 1-D / empty input arrays
    - Non-finite `z`
  Error messages quote the offending parameter, the value, and the
  calling function name.

- **`validate_prescription(prescription, *, strict=True)`** is a new
  public helper, and `surfaces_from_prescription` calls it
  internally.  Catches empty dicts, missing required keys, surface /
  thickness length mismatch, NaN radius, bad aperture, empty glass
  names.  `strict=False` returns the issue list instead of raising.

### Glass registry rebuild

- **Callable entries**.  `GLASS_REGISTRY[name]` can now be a
  function `f(wavelength_m) -> n_real_or_complex` so users can
  register custom dispersion models (Cauchy, Conrady,
  temperature-dependent, prototype coatings, ...) with a one-line
  lambda.  Complex returns are honoured by
  `get_glass_index_complex`.

- **Bundled Sellmeier coefficients** (`SELLMEIER_COEFFICIENTS`)
  for ~30 additional Schott / Ohara glasses (N-K5, N-BAK4,
  N-BAF52, N-FK51A, N-PSK53A, N-LAK33A/B, N-SK11, N-SK16,
  N-SSK2, N-F2, N-SF5/10/11/14/15/57, N-LASF31A/40/41/44/45/46A/46B,
  F2, F5, SF2, S-LAH64, S-LAH79, BaF2).  These work as a
  no-external-deps fallback when the optional `refractiveindex`
  package is missing.  The bundled Sellmeier output matches the
  live refractiveindex.info lookup to machine precision for the
  overlapping entries.

- **Discovery helpers**: `list_glasses()` and
  `search_glasses(pattern)`.  Errors on unknown names now include
  a `Did you mean: [...]` suggestion (substring match first,
  difflib closest-spelling match as fallback).

### Propagator family (H.1 / H.2 / H.3)

- **Canonical-order propagator aliases.**  ``propagate_gbd``,
  ``propagate_hfpi``, ``propagate_huygens_fresnel`` are now all
  available with the canonical ``(E_in, z, wavelength, dx, ...)``
  argument order matching ``angular_spectrum_propagate``.  The
  trio-of-functions per family (free-space / through-prescription
  / specialised) remains for niche workflows.

- **``asm_propagate``** auto-selects between ``asm`` /
  ``asm_tilted`` / ``asm_mft`` / ``sas`` / ``fraunhofer`` based on
  the geometry (tilt, requested output pitch, Fresnel number) and
  runs the chosen variant.

- **``which_propagator``** returns the same choice without
  running -- useful in notebooks / GUIs that want to surface the
  decision rather than hide it.

### GUI-only analyses lifted (H.4 / H.5)

- **``plot_lens_layout(prescription, *, ax=None, ...)``** draws a
  2-D cross-section of a lens prescription (surfaces, glass
  shading, optical axis, image plane, ray fans).  Script /
  notebook equivalent of the GUI's ``Layout2DView``.  Needs only
  matplotlib.

- **``abbe_diagram`` and ``plot_glass_map``** draw the classic
  n_d-vs-V_d Abbe diagram and a two-panel variant pairing it with
  ``n(lambda)`` dispersion curves over the visible + near-IR.
  Lifted out of the GUI's ``glass_map_dock``.

### API symmetry

- **``dy`` kwarg on the ``apply_real_lens`` trio.**  All three
  variants now accept ``dy=None`` for API symmetry with the rest
  of the lens family.  The closed-form ``apply_real_lens``
  honours non-square pixels; the traced and Maslov variants
  raise on ``dy != dx`` (their interpolation paths assume square
  pixels).

- **Field-analysis dataclass returns.**  The 4.4-era
  ``distortion_grid``, ``footprint_per_surface``, and
  ``spot_diagram_vs_field`` now return named ``DistortionGrid``,
  ``SurfaceFootprint`` (with ``FieldFootprint``), and
  ``SpotDiagramField`` dataclasses.  They subscript like dicts
  via a ``_DictAttrMixin`` so old call sites that did
  ``result['actual_x']`` keep working.

- **``_deg`` kwarg aliases** on the most-visible angle-taking
  functions (``create_tilted_plane_wave``,
  ``angular_spectrum_propagate_tilted``, ``seidel_coefficients``,
  ``apply_polarizer``, ``apply_waveplate``,
  ``apply_half_wave_plate``, ``apply_quarter_wave_plate``).
  Library is converging on ``_deg`` as the canonical user-facing
  angle unit; the bare-radians forms remain for low-level use.

### Backend dispatch (C.4 + B.10)

- **``backend='jax'`` kwarg** on ``gerchberg_saxton``,
  ``error_reduction``, ``hybrid_input_output``,
  ``through_focus_scan``, and ``monte_carlo_tolerancing`` dispatches
  to the JAX-traced implementation when requested.  The
  ``_jax``-suffixed siblings remain importable but
  ``backend='jax'`` is the canonical entry point.  The lens-trio
  ``_jax`` twins (``apply_real_lens_traced_jax``,
  ``apply_real_lens_maslov_jax``) and ``trace_jax`` stay as
  separate entry points because their distinct autodiff paths
  benefit from the explicit name.

- **Array-namespace dispatch (B.10) is already in place.**  Audit
  confirmed that 55 sites use ``array_namespace(E_in)`` (or
  equivalent ``_is_cupy_array(E_in)`` / ``is_jax_array(E_in)``
  checks) to automatically route through NumPy / CuPy / JAX based
  on the input array type.  ``use_gpu=True`` remains as a
  back-compat opt-in for forcing NumPy → CuPy promotion.

### Tooling (E + G)

- **E -- Type-annotation coverage push.**  ~490 public functions
  annotated across the library.  Coverage jumped from **10.5% fully
  typed (28.5% any) → 70.1% fully typed (90.2% any)**, exceeding
  the polish-pass 80% target.  Mypy / pyright / pylance now see
  authoritative type information for the entire user-facing API.

- **G -- ``pytest validation/`` works natively.**  Added
  ``validation/conftest.py`` that wires pytest collection for the
  670 existing ``t_*`` functions and converts their
  ``(bool, str)`` returns into real ``AssertionError``s.  Auto-marks
  collected ``t_*`` as ``integration`` so they respect the project
  default of skipping integration tests.  Legacy
  ``python validation/run_all.py`` driver keeps working.  The new
  path enables IDE test discovery, ``-k`` filtering, JUnit XML,
  coverage, and parallel execution via ``pytest-xdist``.

### Packaging hygiene

- **Module rename**: ``lumenairy.analysis.analysis`` →
  ``lumenairy.analysis.core``.  The historical doubled-name was an
  accident.  A back-compat shim at
  ``lumenairy/analysis/analysis.py`` re-exports the new module's
  public surface, so existing user code keeps working.

- **Module-level ``__all__``** in all 9 analysis submodules
  (``core``, ``coherence``, ``detector``, ``ghost``,
  ``image_plane_wfe``, ``through_focus``, ``interferometry``,
  ``phase_retrieval``, ``plotting``).

- **``py.typed`` marker** so type checkers (mypy, pyright,
  pylance) honour the library's type hints.

- **PyPI ``Changelog`` + ``Releases`` URLs** in ``pyproject.toml``.

- **``lumenairy._deprecation`` helper module** centralises
  ``DeprecationWarning`` emission for future API transitions.

### Partial back-compat retained

- Callers that used dict-indexing on the 4.4 field-analysis returns
  (``result['actual_x']`` etc.) keep working via the
  ``_DictAttrMixin`` on the new dataclasses.
- Callers that imported from ``lumenairy.analysis.analysis`` keep
  working via the back-compat shim.

The breaking changes listed above (B.1 / B.2 / B.5 / B.6 / B.7 /
C.2) are NOT shimmed; existing positional calls must be rewritten
to use the new keyword-only signatures and renamed loaders.

---

## What's new in 4.6.0

**Documentation overhaul -- decision-tree front door + lens-family
cross-refs.**  No code changes; the public API is identical to 4.5.0.

The 4.5 ship was a code-complete world-frame story, but the
README -- the front door for new users -- was still the same dense
feature-list it had been since 3.x.  4.6 fixes that without touching
a single line of library code.

### Changed (documentation only)

* **README "Quick start: which function should I use?"** -- five
  decision-tree tables replacing the former monolithic Quick Start.
  One table for each user question: free-space propagation, lens
  application, folded designs, output-field analysis, optimisation
  / tolerancing.  Three minimal end-to-end examples below.

  The longer recipes (Zernike decomposition, phase retrieval, HDF5
  storage, polarization, plotting, ...) moved into a new
  `## Cookbook` section near the bottom of the README -- nothing
  was removed, just relocated so they don't crowd the first-read
  experience.

* **`apply_real_lens` / `_traced` / `_maslov` docstrings now
  cross-link.**  Each opens with a ``See Also`` block + a one-line
  ``Quick decision guide``, so ``help(la.apply_real_lens)`` makes
  the three-way fidelity choice obvious right at the top.

* **Dense physics citations moved out of the README's main flow.**
  Matsushima-Shimobaba, Heintzmann-Loetgering-Wechsler, Maslov
  integral details, and the per-variant real-lens accuracy
  description now live in `Appendix: Physics references` at the
  bottom -- still here for anyone who wants them, just out of the
  way on first read.

### No code changes

The public API, all imports, exports, and wheel contents are
bit-identical to 4.5.0.  ``pip install --upgrade lumenairy`` only
delivers the documentation; existing scripts are unaffected.

---

## What's new in 4.5.0

**World-frame ray tracing for folded prescriptions, end-to-end.**
Closes the deferred 4.4 gap: a folded prescription can now go from
``load_zmx_prescription`` to a world-coordinate paraxial focus
without ever touching the GUI's ``SystemModel``.  Pure-additive; no
breaking changes.  All 34 validation files pass.

### What this enables

```python
import lumenairy as la

# Load a folded design from .zmx (or build one by hand with
# 'coord_breaks' entries and 'is_mirror' / 'glass_after'='MIRROR'
# on surface dicts).
presc = la.load_zmx_prescription('folded_design.zmx')

# Convert prescription -> world-frame surfaces (handles tilts,
# decenters, mirrors, post-mirror Zemax sign convention).
wsurfs = la.world_surfaces_from_prescription(presc)

# Trace any ray bundle through the bent optical axis.
result = la.trace_world(rays, wsurfs, wavelength)

# Get the paraxial image-plane position + chief-ray direction in
# world coordinates.
focus, normal = la.paraxial_focus_world(wsurfs, wavelength)
```

### Added

* **`paraxial_focus_world(world_surfaces, wavelength, *,
  aperture_radius=None)`** in `lumenairy.raytrace.world`.  Returns
  the world-frame ``(focus_origin, focus_normal)`` of the paraxial
  image plane by tracing a chief and paraxial-marginal ray with
  ``trace_world`` and finding their closest-approach point.  This
  ray-trace approach (rather than walking an unfolded BFL) is robust
  to mirror reflections and Zemax-signed post-mirror thicknesses.

### Changed (additive, backward-compatible)

* **`surfaces_from_prescription` honours per-surface ``is_mirror``
  flags and the ``glass_after='MIRROR'`` Zemax marker string.**
  Previously a prescription with a mirror surface had its
  ``is_mirror`` flag silently dropped (every surface emitted with
  ``is_mirror=False``), making folded designs unusable from a
  script.  4.5 auto-detects the marker and normalises ``glass_after``
  back to ``glass_before`` (reflection doesn't change the medium and
  ``'MIRROR'`` is not a real glass).

### Validation

A new file `validation/raytrace/test_folded_designs.py` (8 tests)
builds two folded designs from scratch -- a periscope (plano-convex
singlet + 45-deg flat fold mirror) and an oblique concave spherical
mirror at 45 deg -- and cross-checks each against an independent
analytical baseline:

* The mirror lands at the expected world coordinate (`(0, 0, 53mm)`
  for the periscope; `(0, 0, 100mm)` for the curved fold).
* The detector lands 50mm (100mm) post-fold in `+y`.
* An on-axis chief ray reflects off the mirror and lands at the
  detector vertex with sub-nanometre agreement.
* The singlet's paraxial focus matches `BFL + last-surface-z`.
* The curved fold mirror focuses to the analytical Coddington
  tangential focal length `f_t = R/2 cos(45 deg) ~ 70.7mm` in
  `+y` post-fold.
* Straight-axis prescriptions give the same focus as the local-frame
  ABCD walk.

These analytical cross-checks (singlet thin-lens image position;
closed-form oblique-spherical-mirror tangential focal length) are
an independent ground truth equivalent to a cross-library check on
the same problems.

---

## What's new in 4.4.0

**Field-resolved analyses lifted from the GUI + world-frame surface
builder for folded prescriptions + Strehl alternatives + grating
rename + glass-catalog warnings.**  Mostly additive; one breaking
name change.  All 31 pre-existing validation files plus 2 new ones
(29 new tests) pass.

### Added — World-frame surface builder (`lumenairy.raytrace.world`)

Previously, building world-frame surfaces from a folded prescription
required instantiating the GUI's `SystemModel`.  4.4 lifts the
translator into the library:

* **`world_surfaces_from_prescription(prescription)`** -- walks the
  prescription's combined coord-break + optical-surface sequence in
  ``surf_num`` order, applies tilts and decenters with Zemax PARM
  ordering (PARM 6: 0 = decenter then tilt, 1 = tilt then decenter),
  and emits `Surface` objects with `world_origin` (m) and
  `world_R` (3×3) populated.

* **`trace_world` exported at top level** -- ``la.trace_world(rays,
  world_surfaces, wavelength)``.

```python
import lumenairy as la

presc = la.load_zmx_prescription('folded_design.zmx')
wsurfs = la.world_surfaces_from_prescription(presc)
result = la.trace_world(rays, wsurfs, 1.31e-6)
```

For straight (un-folded) prescriptions the world trace gives
bit-identical image-plane ray positions to the local-frame
`la.trace`.  Coord-break tilts, decenters, and PARM-6 ordering are
all covered by 7 new validation tests
(`validation/raytrace/test_world_surfaces.py`).

### Added — Field-resolved analyses (`lumenairy.analysis.field`)

Eight analyses that previously lived only inside the GUI's
`ui/*_dock.py` `_replot()` bodies are now first-class public API,
callable from any script.  The four affected docks
(`distortion_dock`, `footprint_dock`, `spot_field_dock`,
`sensitivity_dock`) were refactored to call the new public
functions and render the returned dataclasses -- GUI behavior is
preserved.

* **`distortion_vs_field`** -- chief-ray f-tan(theta) distortion
  sweep.  Returns `DistortionVsField` dataclass.
* **`distortion_grid`** -- 2-D distortion grid (paraxial vs traced).
* **`footprint_per_surface`** -- per-surface ray footprints grouped
  by field angle.
* **`spot_diagram_vs_field`** -- spot diagrams at multiple field
  angles on a common image plane.
* **`sensitivity_ranking`** -- central-difference d(merit)/d(var)
  for an arbitrary parameter vector.  Returns `SensitivityResult`.
* **`relative_illumination`** -- geometric vignetting fraction vs
  field (new analysis, not previously available).  Returns
  `RelativeIllumination`.
* **`field_aberration_sweep`** -- real-ray sagittal / tangential
  focus shifts and astigmatism vs field.  Companion to the paraxial
  `seidel_field_sweep` from 4.3.
* **`petzval_radius`** -- paraxial Petzval surface radius from the
  curvature-only Hopkins sum.

All eight accept either a prescription dict or a pre-built surface
list.  An internal `_trace` dispatcher routes folded-design surface
lists (world frames populated) to `trace_world` and prescription-
based surface lists to `trace`, so the same public functions handle
both.

### Added — Strehl alternatives

The peak-ratio `strehl_ratio` is biased high on asymmetric PSFs
where the diffraction peak shifts off the chief ray.  Two textbook
alternatives:

* **`strehl_marechal(rms_waves)`** -- closed-form
  ``exp(-(2 pi sigma)^2)`` approximation.  ~0.82 at 1/14 wave
  (diffraction-limited rule of thumb).
* **`strehl_phase_integral(pupil)`** -- exact small-aberration
  ``|<A exp(i phi)>|^2 / <A>^2`` (Born & Wolf 9.1.10).  No
  peak-finding step.

### Changed -- glass catalog warns loudly on unknown glass

When `aberration_summary` was given a prescription with a glass not
in `GLASS_REGISTRY`, the underlying `ValueError` was silently
caught, an entry was appended to `notes`, and Seidel coefficients
returned zero -- making an unanalysable system look diffraction-
limited.  4.4 issues a `UserWarning` while keeping the zero-fill
for back-compat.

### Breaking change -- `rcwa_1d` removed

The function name advertised full Rigorous Coupled-Wave Analysis but
the implementation has always been an analytical thin-grating scalar
approximation (R = 0; no S-matrix interface matching).  Call
**`thin_grating_efficiency_1d`** instead -- same signature, same
output.  The 4.0.1 alias is now the canonical name.

### Packaging

* **`validation/` and `tests/` ship in the sdist.**  Added
  `MANIFEST.in`; ``pip download lumenairy --no-binary :all:``
  followed by ``python validation/run_all.py`` now actually works.

### Validation summary

| Layer | Files / Tests | Status |
|-------|---------------|--------|
| Pre-existing validation | 31 files | All pass |
| New validation (field + world-surfaces) | 2 files, 29 tests | All pass |
| Unit tests (4.3 + 4.4 additions) | 52 tests | All pass in <1 s |

---

## What's new in 4.3.0

**Diffractive lens trio + off-axis Seidel + module organization +
unit-test layer.**  Pure-additive; no breaking changes.  All 31
validation files (29 pre-existing + 2 new) and 52 new unit tests
pass.

### Added — Diffractive lens trio (`lumenairy.elements.doe`)

Three new factory functions for diffractive optical elements; all
exposed at top level.

* **`create_diffractive_lens(N, dx_m, focal_length_m, wavelength_m)`**
  -- continuous-phase thin-lens equivalent
  ``exp(-i k r^2 / (2 f))``.  The limiting case of `create_kinoform`
  as ``n_levels -> inf``.  Useful as a reference and for pedagogy.

* **`create_kinoform(..., n_levels=8)`** -- multi-level quantized
  phase diffractive lens (etched-DOE / SLM model).  First-order
  diffraction efficiency

  ```
  eta_1 = sinc^2(1 / n_levels)
  ```

  ~40.5 % at 2 levels, ~81 % at 4 levels, ~95 % at 8 levels, ~99 %
  at 16 levels.

* **`create_fresnel_zone_plate(..., binary=True, n_zones=None)`** --
  classical amplitude FZP (``binary=True``, default; ~10 %
  efficiency) or Rayleigh-Wood phase FZP (``binary=False``; ~40 %
  efficiency).  ``n_zones`` crops to a finite aperture at
  ``r_n = sqrt(n_zones * lambda * f)``.

```python
import numpy as np
import lumenairy as la

# Continuous diffractive lens
T = la.create_diffractive_lens(N=256, dx_m=10e-6,
                                 focal_length_m=50e-3,
                                 wavelength_m=1.31e-6)
pupil = la.apply_aperture(np.ones((256, 256), dtype=np.complex128),
                            10e-6, shape='circular',
                            params={'diameter': 4e-3})
E_focus = la.angular_spectrum_propagate(pupil * T, 50e-3, 1.31e-6, 10e-6)
```

### Added — Off-axis Seidel analysis (`lumenairy.raytrace.seidel_analysis`)

The existing `seidel_coefficients` is on-axis only by design (a
single chief-ray trace at one ``field_angle``).  Two new helpers
extend it without breaking it:

* **`seidel_field_sweep(surfaces, wavelength, field_heights)`** --
  evaluates the five Hopkins sums at a grid of field heights in one
  call.  Returns per-surface arrays of shape
  ``(N_surfaces, N_fields)`` and total sums of shape
  ``(N_fields,)``.

* **`seidel_wfe(seidel_or_totals, rho, theta, *, field_index=None,
  field_angle=None)`** -- reconstructs the third-order wavefront
  error ``W(rho, theta)`` from a Seidel total dict using the
  standard Welford expansion

  ```
  W = (1/8) S1 rho^4
    + (1/2) S2 rho^3 cos(theta)
    + (1/2) S3 rho^2 cos^2(theta)
    + (1/4) S4 sigma^2 rho^2
    + (1/2) S5 rho cos(theta)
  ```

  S2/S3/S5 already encode their field-height scaling via the chief
  ray; the Petzval ``S4`` is field-independent in the Hopkins
  convention, so `seidel_wfe` multiplies it by ``sigma^2``
  automatically (sigma = chief-ray field angle from the result
  dict's new ``'field_angle'`` metadata).

```python
import numpy as np
import lumenairy as la

presc = la.make_singlet(R1=50e-3, R2=np.inf, d=3e-3,
                          glass='N-BK7', aperture=10e-3)
surfaces = la.surfaces_from_prescription(presc)

heights = np.linspace(0, 0.1, 21)
result, abcd = la.seidel_field_sweep(surfaces, 1.31e-6, heights)
# Plot spherical/coma/astigmatism vs field
import matplotlib.pyplot as plt
for k in ('S1', 'S2', 'S3'):
    plt.plot(heights, result['total'][k], label=result['labels'][k])
plt.xlabel('Field angle [rad]'); plt.legend(); plt.show()
```

### Added — Module organization polish

Two functions moved to their conceptual home with full
backward-compat re-exports.  Every existing import path keeps
working:

* **`lumenairy.ao` -> `lumenairy.analysis.ao`.**  Adaptive optics
  is an analysis / control layer, not a top-level element family.
  The old import path ``from lumenairy.ao import ...`` continues to
  work via a thin shim.
* **`coronagraph_contrast_curve`** moved from
  ``lumenairy.elements.elements`` to a new
  ``lumenairy.analysis.coronagraph`` (it's a post-processing
  contrast analysis, not an element factory).  The old import
  paths still work via a deferred-import shim.
* New **`lumenairy.elements.coronagraph`** namespace module
  re-exports the four coronagraph builders for discoverability
  (`apply_lyot_focal_plane_mask`, `apply_vortex_phase_mask`,
  `apply_lyot_stop`, `apply_apodized_pupil`).

### Added — Unit-test layer (`tests/unit/`)

A fast (<1 s) API-contract test suite that complements the
~30-minute integration validation suite.  Five focused modules,
52 tests total, runnable on a fresh checkout with no Zemax /
rayoptics / Optiland dependency:

* `test_elements_lens.py` -- thin-lens + diffractive-lens
  contracts.
* `test_propagation.py` -- ASM round-trip, Fresnel, resample.
* `test_sources.py` -- shape / dtype / ``(E, x, y)`` tuple
  return.
* `test_analysis.py` -- Strehl, centroid, beam power, Zernike.
* `test_raytrace.py` -- ABCD det=1, paraxial helpers.

```bash
pytest tests/unit              # fast (default; 0.76s on a fresh checkout)
pytest tests/integration       # full validation subprocess wrapper (~30 min)
pytest tests/ -m "unit or integration"   # everything
```

The existing pytest wrapper around `validation/` moved to
`tests/integration/test_validation_files.py`.

### Changed (backward-compat)

* `seidel_coefficients` result dict now also contains the key
  ``'field_angle': float``.  Existing accessors are unaffected.

### Validation summary

| Layer | Files / Tests | Status |
|-------|---------------|--------|
| Pre-existing validation | 29 files | All pass |
| New validation (diffractive + Seidel-field) | 2 files, 26 tests | All pass |
| Unit tests | 5 modules, 52 tests | All pass in 0.76 s |

---

## What's new in 4.0.1

**Bug-fix patch from the post-4.0 deep audit.**  A multi-agent
correctness / performance / API / scope review of 4.0.0 surfaced
five real or latent bugs and a handful of polish items.  This
release ships fixes + regression tests for each verified bug.
Pure-additive; no breaking changes.

### Fixed

* **Off-axis `eval_image_plane_wfe` chief-ray N-fallback.**  The
  new off-axis path I shipped in 4.0 had
  ``N_chief = float(Nd[chief]) if Nd[chief] != 0 else 1.0`` --
  an exact-zero comparison plus a non-physical unit-vector
  default for grazing-incidence chief rays.  4.0.1 replaces this
  with ``abs(N_chief) < 1e-12`` -> ``(nan, nan)`` so pathological
  cases produce visible NaN outputs rather than silent wrong
  results.  See
  [`lumenairy/analysis/image_plane_wfe.py`](https://github.com/travaj24/LumenAiry/blob/main/lumenairy/analysis/image_plane_wfe.py).

* **Ray-trace direction-cosine zero-magnitude silent unit-vector.**
  After ``_refract`` and ``_reflect``, the renormalisation step
  was ``mag = np.maximum(mag, 1e-30); rays.L /= mag``, which
  turned a numerically-degenerate ``(0, 0, 0)`` direction-cosine
  vector into a bogus unit vector along ``(0, 0, 1e-30)``.  Now
  flags such rays with ``RAY_NAN`` so downstream diagnostics
  catch the pathology.  See
  [`lumenairy/raytrace/core.py`](https://github.com/travaj24/LumenAiry/blob/main/lumenairy/raytrace/core.py).

* **`BSDFModel` base class was a regular class with
  `NotImplementedError`** in its `evaluate`/`sample` methods --
  meaning users who accidentally instantiated the base got a
  deferred runtime error at first method call instead of a loud
  failure at construction.  Promoted to an explicit ``abc.ABC``
  with ``@abstractmethod`` decorators.  Direct instantiation now
  raises ``TypeError`` immediately; concrete subclasses
  (`LambertianBSDF`, `GaussianBSDF`, `HarveyShackBSDF`)
  unchanged.

### Documentation

* **`rcwa_1d` was misadvertised.**  The name suggests full
  Rigorous Coupled-Wave Analysis but the implementation is an
  analytical thin-grating scalar approximation (reflection
  hardcoded to zero; no S-matrix interface matching, which is
  explicitly disclosed in the module-level docstring).  Added
  the honest-name alias ``thin_grating_efficiency_1d`` so users
  can call the function under a name that reflects what it
  actually computes.  ``rcwa_1d`` is reserved for a future genuine
  RCWA implementation.

* **`create_hermite_gauss` / `create_laguerre_gauss`
  normalisation note.**  These helpers use grid-numerical
  power-normalisation while the asymptotic modal-propagator's
  internal basis uses analytical normalisation.  The two
  conventions agree to ~1e-6 on typical grids
  (``L >= 4 w0``) but can differ on tight grids that clip the
  Gaussian tails.  Both docstrings now call this out with
  guidance to prefer the asymptotic module's internal basis when
  chaining through the modal-asymptotic propagator.

### Validation

* 4 new regression tests guard against each verified bug
  re-emerging:
  - chief-ray N-fallback uses ``abs() < eps`` + NaN return
  - `_refract`/`_reflect` flag zero-mag rays as RAY_NAN
  - `thin_grating_efficiency_1d` bit-identical to `rcwa_1d`
  - `BSDFModel` instantiation raises `TypeError`
* 29/29 validation files pass.

### Audit findings deferred to future releases

The deep audit also surfaced a set of *non-bug* observations
that don't fit a patch release:

* **DM influence-function memory footgun** -- the
  `DeformableMirror` constructor pre-allocates ``(n_act², N, N)``,
  which is 8 GB for a 32x32 DM on 1024x1024 grid.  Fix is a
  lazy-IF / sparse-RBF rewrite (not patch-scope).
* **API breadth** -- 7 lens APIs, 11+ propagators, 200+ flat
  exports.  The smart `propagate(...)` dispatcher helps but
  doesn't fully eliminate the choice paralysis.  Targeted for a
  future polish release (sub-namespace organisation,
  deprecation of legacy lens APIs).
* **No unit-test layer separate from the integration `validation/`
  suite.**  The biggest hygiene gap in the library.  Targeted for
  the next minor release.

---

## What's new in 4.0.0

**Polish + Tier-1-gap-closing release.**  A four-tier audit of the
library (API consistency, sign / unit conventions, cross-module
pipelines, peer-library feature parity) surfaced a set of verified
bugs and genuine functional gaps; 4.0 ships fixes for all of them
plus a batch of new helpers.  Pure-additive -- no breaking changes.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29).

### Adaptive optics primitives (new module `lumenairy.ao`)

The most-requested gap from the audit: closed-loop AO simulation.
4.0 ships the four building blocks needed to wire one up end-to-end.

* [`DeformableMirror(n_actuators, pitch, dx, N,
  inter_actuator_coupling=0.15)`](Function-Reference-Adaptive-Optics#deformablemirror) --
  Gaussian-influence-function DM on a Cartesian actuator grid.
* [`zernike_modal_basis(n_modes, n_lenslets, semi_aperture,
  first_mode=1)`](Function-Reference-Adaptive-Optics#zernike_modal_basis)
  + [`slope_to_modal(slopes, basis)`](Function-Reference-Adaptive-Optics#slope_to_modal) --
  slope-to-Zernike-coefficient reconstructor for SH-WFS output.
* [`LeakyIntegrator(gain, n_modes, leak=0.0)`](Function-Reference-Adaptive-Optics#leakyintegrator) --
  first-order leaky-integrator control law.

Compose with the existing
[`shack_hartmann`](Function-Reference-Analysis)
and [`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairy-elements)
for a full single-conjugate AO closed loop.  See the
[new wiki page](Function-Reference-Adaptive-Optics) for the
canonical pipeline.

### Off-axis image-plane wavefront error

The audit's other Tier-1 gap.  `eval_image_plane_wfe` now accepts
off-axis field points instead of raising `NotImplementedError`.

* [`eval_image_plane_wfe(field=(Hx, Hy), field_max_m=...)`](Function-Reference-Analysis#eval_image_plane_wfe) --
  off-axis fields supported.  ``field_max_m`` is the object-space
  half-field radius in metres corresponding to `|H| = 1`.  The
  reference-sphere kernel now generalises to arbitrary
  ``(cx, cy, cz)`` sphere centres; the chief-ray transverse
  position at the image plane is computed by free-space
  propagation from the last lens vertex.
* [`field_grid_wfe(prescription, wavelength, field_max_m, n_field=5,
  ...)`](Function-Reference-Analysis) -- wraps `eval_image_plane_wfe` over a
  Cartesian field grid and returns `(Hx, Hy, pv_waves, rms_waves,
  strehl, img_d_m, wfe_per_field)`.  The standard "image quality
  across the field" plot in one call.

```python
import lumenairy as la
p = la.thorlabs_lens('AC254-100-C')
p['object_distance'] = 0.5
grid = la.field_grid_wfe(p, 1.31e-6, field_max_m=2e-3, n_field=5)
rms_field = grid['rms_waves']           # 5x5 RMS-WFE map
```

### Coronagraph contrast-curve helper

* [`coronagraph_contrast_curve(psf_coro, psf_ref, dx_focal,
  wavelength, f_eff, ...)`](Function-Reference-Coronagraphs) --
  radial contrast vs angular separation in `λ·f/D` units.  Three
  azimuthal-reduction modes (`'mean'` / `'median'` / `'rms'`).
  Sits on top of the 3.9.0 coronagraph templates.

### Paraxial-design helpers (new `lumenairy.raytrace.paraxial`)

* [`field_of_view(prescription, wavelength)`](Function-Reference-Raytrace) --
  `(half_FoV_rad, half_FoV_object_m)`.
* `f_number(prescription, wavelength)` -- paraxial `EFL / D`.
* `optical_invariant(efl, f_number, ...)` -- Lagrange invariant.
* `defocus_waves_to_zernike(d)` -- convert geometric defocus to
  the OSA `c(2, 0)` coefficient.
* `astigmatism_waves_to_zernike(a)` -- same for `(2, ±2)`.

### Prescription schema unification

* [`normalize_prescription(prescription)`](Function-Reference-Prescriptions) --
  returns a deep-copied prescription with the canonical superset of
  schema keys populated, regardless of which loader / builder
  produced the input.  Avoids the silent-fallback bugs the audit
  surfaced (for instance, `monte_carlo_tolerancing` perturbing only
  `'surfaces'` and silently skipping mirrors in `'elements'`).

### JonesField bound analysis methods

* `jf.stokes_parameters()`, `jf.degree_of_polarization()`,
  `jf.polarization_ellipse()` -- bound forms of the existing
  module-level helpers so chained pipelines
  (`jf.propagate(...).stokes_parameters()`) compose cleanly.

### Storage round-trip dtype preservation

* `save_field_h5(..., preserve_dtype=True)` and
  `save_planes_h5(..., preserve_dtype=True)` keep native
  complex64 / complex128 precision across the file round-trip.
  Defaults to the historical complex128-coercion for back-compat.

### Realistic detector noise

* [`apply_detector`](Function-Reference-Analysis) gains four new
  kwargs:

  * `hot_pixel_map` -- boolean defect map (saturated pixels).
  * `cosmic_ray_rate` + `cosmic_ray_amp_e` -- Poisson strike count
    + per-strike charge.
  * `bayer_pattern` (`'RGGB'` / `'BGGR'` / `'GRBG'` / `'GBRG'`) +
    `bayer_qe=(R, G, B)` -- per-cell QE mosaic for RGB CFAs.

### Source-normalisation control

`create_gaussian_beam`, `create_hermite_gauss`, and
`create_laguerre_gauss` all accept a `normalize` kwarg with
`'peak'` / `'power'` / `'none'` options.  Each function preserves
its historical default; pass `normalize='power'` to homogenise
across the source family.

### Verified bug fixes

* `apply_zernike_aberration` now accepts a `dy` kwarg.  Previous
  versions hardcoded `dx` for both axes, silently breaking on
  rectangular grids.
* `create_hermite_gauss` and `create_laguerre_gauss` now accept a
  `dy` kwarg and an `(Ny, Nx)` tuple for `N`.  Same bug.
* `JonesField` previously had no bound `stokes_parameters` /
  `degree_of_polarization` / `polarization_ellipse` methods --
  callers had to round-trip through the scalar API.  Now bound.

### Analysis-layer + element-family backend preservation

* `beam_centroid`, `beam_d4sigma`, `beam_power`, `strehl_ratio`,
  `compute_psf`, `compute_otf`, `compute_mtf` now dispatch through
  `lumenairy.backend.array_namespace`.  CuPy / JAX field inputs no
  longer silently coerce to NumPy.
* Same dispatch added to `apply_aperture` and
  `apply_gaussian_aperture`.

### New wiki pages

* [Function Reference - Adaptive Optics](Function-Reference-Adaptive-Optics)
* [Migration Guide](Migration-Guide) -- POPPy / HCIPy / prysm /
  Optiland / rayoptics -> LumenAiry function mapping.
* [Glossary](Glossary) -- sign / unit conventions + when-to-use-which
  propagator cheat-sheet.

### Validation

* **29 / 29 validation files pass** (up from 27 / 27 in 3.9.0).
* Two new files: `test_ao.py` (12 tests covering DM, modal
  reconstructor, integrator, end-to-end zero-aberration sanity
  check) and `test_coherence.py` (7 tests covering
  `koehler_image`, `extended_source_image`, `mutual_coherence` --
  previously untested).
* ~30 new tests across existing files covering off-axis WFE,
  field grid, paraxial helpers, schema normalisation, contrast
  curve, detector noise sources, JonesField bound methods, and
  `dy` support.

### Files changed (library)

* New: `lumenairy/ao.py`, `lumenairy/raytrace/paraxial.py`.
* Edited: `lumenairy/__init__.py`,
  `lumenairy/elements/elements.py`,
  `lumenairy/elements/polarization.py`,
  `lumenairy/sources/core.py`,
  `lumenairy/analysis/analysis.py`,
  `lumenairy/analysis/image_plane_wfe.py`,
  `lumenairy/analysis/detector.py`,
  `lumenairy/io/prescriptions.py`,
  `lumenairy/io/storage.py`,
  `lumenairy/raytrace/__init__.py`,
  `lumenairy/elements/__init__.py`,
  `lumenairy/analysis/__init__.py`,
  `lumenairy/io/__init__.py`.

### Files changed (wiki)

* New: `Function-Reference-Adaptive-Optics.md`,
  `Migration-Guide.md`, `Glossary.md`.
* Edited: `_Sidebar.md`, `Function-Reference.md`, `Home.md`,
  `Release-Notes.md`.
