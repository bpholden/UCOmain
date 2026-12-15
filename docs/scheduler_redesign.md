# APF scheduler and target storage redesign: planning notes and open questions

Status: started 2026-12-14. Working document; expect it to change over many sessions.

How to use this file:
- Questions have stable IDs (e.g. `TRT-3`). Answer inline under the question
  (`**Answer:** ...`), or in conversation, and the answer is recorded in section 5.
- Section 2 records what each existing system actually does, with sources, so the
  questions can be checked against facts.
- Section 4 (architecture) is a draft that changes as questions are answered.

Sources reviewed:
- TRT API: https://github.com/Manasanun-1545/API-for-Thai-Robotic-telescope
  (commit 891c12e, 2026-03-05)
- AstroQ: https://github.com/jluby127/AstroQ (commit a51b9c8, 2026-04-01)
- Current UCOmain scheduler (this repository, `Main/`)

## 1. Goals (as stated so far)

- Target entry and storage: the TRT API.
- Planning on time scales up to a night: AstroQ.
- Per-observation selection: the current scheduler.
- Separate *targets* from *observations*. A future APF instrument will share the
  target description but need a different observation description.

## 2. What each system does and requires

### 2.1 TRT API (NARIT, Thai Robotic Telescope network)

**What the repository is.** Nine files: a README and eight short Python scripts that
POST JSON to a hosted service at `https://trt.narit.or.th/hub/api/...`. It is a
*client example*, not a server. The repository contains no storage, no database
schema, no target model and no scheduler. Everything behind the endpoints is NARIT's
and is not visible here.

**Endpoints** (all POST, authenticated with a per-user token in a `TRT:` header; a
token requires a TRT account and an approved proposal):

| Endpoint | Purpose |
|---|---|
| `newobservation` | submit one or more observation requests |
| `neworbitsatobs` | same, for a satellite given by TLE |
| `cancelobservation` | cancel by observation ID |
| `checkobservation` | status of observation IDs |
| `queuemonitor` | all queued observations at a station |
| `checkdome` | dome status at a station |
| `checkbalance` | the user's credit balance |
| `getfilepath` | where an observation's data files are |

**Data model, inferred from the `newobservation` payload.** One flat record per
request, with target, instrument setup, and scheduling constraints mixed together:

| Kind | Fields |
|---|---|
| Target | `ObjectName`, `RA` (sexagesimal), `DEC` (sexagesimal). No epoch/equinox, proper motion, parallax, radial velocity or magnitude. For satellites: `TLE1`, `TLE2` |
| Site | `StationName` (SRO, SBO, GAO, CTO; KKN for satellites) |
| Instrument (imager) | `Filter[]`, `Exposure[]`, `Repeat[]`, `Suffix[]` (parallel arrays), `BinningXY`, `Subframe`, `Dither` (none, 3x3, 5x5), `ExposuresMode` (sequence/interlaced), `M3Port`, `PA`, `isQuicklook` |
| Constraints | `MaxAirmass`, `CadenceInterval`, `StartDate`, `EndDate`, `ExpiryDate` |

All values are strings. Submission returns observation IDs (e.g. `24ZKUG_1`) that the
client must keep in order to check or cancel. There is no endpoint to list or edit
targets, and no concept of a target separate from an observation request. The
instrument fields are for CCD imagers with filter wheels; nothing describes a
spectrograph (decker, iodine cell, S/N goal, exposure meter).

**Assessment.** As published, this is the client side of someone else's queue for
different telescopes. It cannot be the APF's target store unless (a) NARIT's server
software is available to us to run or adapt, or (b) the intent is to adopt the *style*
(a token-authenticated JSON request API) rather than this service. It also mixes
targets and observations in the same way the current system does.

### 2.2 AstroQ

Built for the KPF Community Cadence (KPF-CC) queue at Keck (Lubin et al. 2025,
arXiv:2506.08195). MIT licence, version 2.1.0, actively developed.

**Two planners, both on Gurobi.**
- *Semester planner* (`splan.py`): a mixed-integer program assigning requests to
  (night, slot) for the rest of the semester. Slots are `slot_size` minutes (5–10 in
  the examples). Its objective is to minimise the shortfall from each request's
  desired number of nights. Constraints: inter- and intra-night cadence, visits per
  night, and a per-program time "throttle" (awarded nights × hours per night ×
  grace). Its only output passed on is `request_selected.csv`, tonight's chosen
  targets.
- *Night planner* (`nplan.py`): has no model of its own. It calls the external TTP
  package (github.com/lukehandley/ttp, also Gurobi) to order tonight's targets to
  minimise slew within each target's observability window. The output,
  `ObserveOrder_<date>.txt`, is an ordered list of (id, target, planned start
  HH:MM). Targets that don't fit are appended as "extras" with time 24:00. It also
  writes a Keck "Magiq" script file.

**A Gurobi licence is required for both stages.** There is no open-source solver
fallback.

**What is asked of Gurobi** (checked 2026-12-14 in `astroq/splan.py` and TTP
`ttp/model.py` at commit 531412e). Both are plain mixed-integer *linear* programs:
- Variables: binary and continuous only.
- Objective and constraints: linear only. Every term is a constant times a variable.
- Gurobi features not used: quadratic terms, general constraints (max, min, abs,
  and/or, indicator), SOS, callbacks, lazy constraints, piecewise-linear terms.
- Features used: `TimeLimit`, `MIPGap` and `SolCount` (all common to MILP solvers),
  and `computeIIS`. That last one only diagnoses an infeasible semester model.
- Size:
  - Semester model: one binary per (request, night, slot) where the target is
    observable.
  - TTP: N×N×M binary routing variables, plus the same number of continuous time
    variables (N targets, M time windows).

So any MILP solver can solve these models. The open-source options are HiGHS (MIT),
SCIP (Apache 2.0) and CBC (EPL). What's uncertain is *speed*, not capability; see
ASTROQ-1.

**Inputs** (CSV files plus a `.ini` config):
- `request.csv`: one row per target *and* request, mixed together. Columns:
  - target: starname, ra/dec (degrees), gaia_id, teff, jmag, gmag, pmra, pmdec, epoch;
  - observation: exptime, n_exp;
  - scheduling: n_inter_max, n_intra_min/max, tau_inter (days), tau_intra (hours),
    minimum_elevation, minimum_moon_separation, weather_band_1/2/3, inactive;
  - program_code.
- `allocation.csv`: start/stop of the time available, in UT.
- `programs.csv`: hours and nights per program.
- `past.csv`: observing history.
- `custom.csv`: PI time windows.
- `fillers.csv`.
- `observatory_schedule.csv` (Keck format).

**Keck's "observing block" (OB) JSON already separates the concepts the APF needs to
separate** (`data/template_OB_annotated.json`):
- `target`: name, Gaia, 2MASS and TIC IDs, RA, Dec, equinox, proper motion, epoch,
  parallax, RV, Gmag, Jmag, Teff;
- `observation`: KPF-specific; nExp, ExpTime, exposure meter mode and threshold,
  simultaneous calibration, ND filters, guiding;
- `schedule`: visits per night, nights per semester, inter- and intra-night cadence,
  minimum elevation, moon separation, weather bands, custom time windows;
- `metadata`: program, PI, submitter, status;
- `calibration`: empty.

The parser in `queue/kpfcc.py` reads OBs from Keck's database API
(`www3.keck.hawaii.edu/api/kpfcc/...`) using snake_case keys that differ from the
published template. The schema is therefore defined by Keck's database, not by AstroQ.

**History feedback** (`history.py`): `past.csv` gives each target's last-observed date
and number of nights so far. That feeds the remaining-nights count, the
inter-night cadence blackout, and the program throttle.

**Keck/KPF assumptions that would need changing for the APF:**
- Site and limits:
  - site name hard-coded in places (`'Keck Observatory'`, `'mauna kea'`);
  - the Keck 1 pointing-limit cutout;
  - Maunakea weather-loss statistics;
  - a fixed UTC offset with no daylight saving time.
- Overheads and exposure times:
  - 45 s readout and 180 s per-visit overhead, hard-coded;
  - a KPF-only exposure-time model (an HDF5 fit, used only during preparation).
- Night planning:
  - TTP's `Keck1()` slew model, plus a hard-coded developer path;
  - the Magiq script output;
  - twilight is not masked; "night" means only what `allocation.csv` says.
- The base (non-Keck) access class has bugs:
  - per-target minimum elevation is computed but not applied;
  - turning on weather loss crashes.

So a non-Keck site is a supported path in principle (subclass `Access`, write a
"prep" module, supply a TTP telescope model), but it hasn't been exercised.

**No re-planning within a night.** It runs once a day (a Makefile chain: prep →
semester → night), producing one plan per weather band, and observers choose which
to follow. Its time resolution for "now" is whole days. Solve-time limits are
120–300 s per stage.

**Maturity:**
- Python 3.9 with older pinned dependencies (astropy 5.0, numpy 1.22, pandas 1.4).
  The APF host runs 3.12.
- `setup.py` declares no dependencies.
- Testing is end-to-end only: tests need Gurobi, and one needs Keck credentials.
- There are some hard-coded semester hacks.

### 2.3 Current UCOmain scheduler

**Data flow:**
- Humans maintain the inputs in Google Sheets:
  - a *rank table* sheet (`2026B_ranks`: `sheetn`, `rank`, `frac`, `too`);
  - one sheet per program (`sheetn`) listing that program's targets.
  - `RECUR_A100` (public) is always added, at rank 200 and frac 0.05.
- At sunset the `UCOTargets` thread downloads them to local files:
  - `rank_table`;
  - `hour_table` (hours per program tonight, capped by `time_left`);
  - `googledex.dat` (the star table, ECSV).
- On each `get_next` the scheduler reads `observed_targets` (written by scriptobs),
  updates `lastobs`, `nobs` and `night_obs` in `googledex.dat`, and recomputes hours
  used per program.
- At the end of the night `update_online_sheets` writes `lastobs`, `Nobs`,
  `night_obs` and `Template` back to the program sheets. The files are then rotated
  with `logpush`.

**One star-table row mixes four kinds of information** (from
`ParseUCOSched.parse_codex`):

| Kind | Fields |
|---|---|
| Target | name, RA/Dec (sexagesimal strings), pmRA, pmDEC, Vmag, B-V |
| Observation (Levy-specific) | texp, expcount (exposure-meter limit, capped at EXP_LIM), nexp (exposures per visit), I2, decker, binning |
| Scheduling / program | sheetn (program), pri, cad (days), night_cad + night_nexp (revisits in a night), DaysNew (moon constraint), Total Obs, need_cal, cal_star, too |
| State | lastobs (JD), Nobs, night_obs, Template (has a template been taken?) |
| Ambiguous | Bstar (a target property used as a calibration role); Close Companion (a target property that becomes the `do=` scriptobs flag); only_template (an observation request stored as a flag) |

Target positions carry no epoch, parallax or RV. Coordinates are assumed to be J2000
(hard-coded `2000` in the scriptobs line).

**Selection** (`UCOScheduler.get_next`, called live by `Observe.get_target`, with
the current time, seeing in guider pixels, slowdown, and whether a B star is wanted):
1. Filter targets:
   - moon distance and phase;
   - sun elevation for faint stars;
   - cadence, revisit windows and time before sunrise;
   - elevation 30–84° (with a preferred minimum when rising);
   - bright stars only when slowdown or seeing is bad;
   - template conditions.
2. Score them:
   - (1 − pri) × 20;
   - plus the program rank if the cadence is met, otherwise a small bonus;
   - programs over their hours for tonight are demoted, not excluded;
   - started revisit pairs and needed calibration stars are boosted.
3. Pick the highest score; ties go to elevation.
4. Templates: when one is needed it is bracketed by B stars, as three scriptobs lines.

The scheduler never computes exposure times; `texp` and `expcount` come straight
from the sheet. `ExposureCalculations.py` is used only to estimate *slowdown* (the
measured versus predicted exposure-meter rate).

**Interface** a replacement must satisfy (`Observe.py`, `Main.sin`):
- `get_next(...)` returns a `Target`. Observe uses `name`, `scriptobs` (the list of
  lines it writes to scriptobs's stdin), `template_conditions_met`, `vmag`, `bv`,
  `decker`, `is_temp`, `pri`, `counts`, `exp_time`, `nexp` and `is_too`.
- Observe also sets `scheduler.do_too` and `scheduler.start_time` and calls
  `zero_last_objs_attempted()`.
- Contract implied by files: the current working directory holds `observed_targets`,
  `googledex.dat` and the other files.

**The scriptobs line** is the de facto *observation description* sent to the
instrument:
```
name RA Dec 2000 pmra= pmdec= vmag= texp= I2= lamp=none uth= utm= expcount= decker= do= count= foc= owner= [coverid=] binning= # end|temp=Y
```

**Known problems** found during this review (code references are in the review
notes; the first two have been checked against the code):
- `parse_codex` puts the required-column list in as the header row, so every
  "is column present" test is always true and some fallbacks never run.
- `compute_priorities` raises `TypeError` when the hour table is missing
  (`sheetn not in False`).
- The hour constraint is never applied at parse time (`hour_constraints` is not
  passed through).
- `update_hour_table` crashes on float timestamps in `observed_targets`.
- The ToO download loop is disabled (`and False`).
- The obsblock/mode path is dead.
- The `count` column is unused.
- `SunPos.py:80` compares with `is False`.
- `seeing` and `transparency` cuts exist but never fire, because the parser doesn't
  produce those columns.

### 2.4 Candidate roles: who could do what

| Role | TRT API | AstroQ | Current UCOmain |
|---|---|---|---|
| Target entry (UI / API for PIs) | Hosted JSON API, imager-only, not ours | None. Reads Keck's OB database; the web app is view-only | Google Sheets (familiar, but no validation or IDs) |
| Target description | Name, RA, Dec only | Full: IDs, RA/Dec, equinox, proper motion, epoch, parallax, RV, magnitudes, Teff | Name, RA/Dec, proper motion, Vmag, B-V |
| Observation description | Imager: filters, exposures, repeats, dither | KPF-specific `observation` section, kept separate from target | Levy fields mixed into the target row; scriptobs line |
| Scheduling constraints | Airmass, cadence interval, date window | Rich cadence model, elevation, moon, weather bands, time windows | pri, cad, night_cad, moon, rank, hours |
| Program / allocation | Credits per user | programs.csv (hours, nights), Keck schedule | Rank table + `time_left` |
| Semester / night planning | Hidden on their server | Gurobi semester MILP + TTP night ordering | None (purely greedy, live) |
| Real-time selection | Hidden | None | `get_next`, using live seeing and slowdown |
| Execution history | `checkobservation` status | `past.csv` → `StarHistory` | `observed_targets` → googledex + sheets |

## 3. Open questions

### 3.1 Scope and goals

- **SCOPE-1.** What problem is most pressing: data entry by PIs (Google Sheets pain),
  scheduling quality (wrong targets, poor cadence, unused time), maintainability, or
  supporting the new instrument? The order changes what gets built first.
- **SCOPE-2.** When is the new instrument expected, and what is it (spectrograph?
  imager?)? Is there a draft of its observation parameters?
- **SCOPE-3.** Must the old and new systems run side by side for a period (e.g. one
  semester shadow-scheduling), or is a cut-over at a semester boundary acceptable?
- **SCOPE-4.** Who are the users of target entry: PIs directly, a support
  astronomer, or both? Roughly how many programs and targets per semester?
- **SCOPE-5.** Who will maintain this long term? That bounds how many external
  dependencies (web services, databases, commercial solvers) are acceptable.

### 3.2 TRT API

- **TRT-1.** Do you have, or can you get, NARIT's *server* code (the thing behind
  `trt.narit.or.th/hub/api`)? The repository is only client examples. Without the
  server, "rely on the TRT API for storage" means storing APF targets on NARIT's
  hosted service.
- **TRT-2.** If not the server: is the goal to adopt the *shape* of the TRT API
  (token-authenticated JSON endpoints for submit, check, cancel and queue status) for
  an APF service we write ourselves?
- **TRT-3.** Is there a collaboration with NARIT behind this, e.g. TRT users submitting
  to the APF, or a shared network? If so, compatibility with their payload format
  becomes a hard requirement rather than a design choice.
- **TRT-4.** TRT has no separate target object, and no proper motion, epoch, parallax,
  RV or magnitude. Those are essential for precise radial-velocity work. Is it
  acceptable to extend or depart from their schema?
- **TRT-5.** TRT charges *credits* per user (`checkbalance`). Should the APF have an
  equivalent: hours per program, debited as observed? Currently that's the
  `time_left` report plus the rank table.
- **TRT-6.** TRT returns observation IDs, and the client must keep them. Where should
  IDs live for the APF, and should PIs be able to list, edit and cancel their own
  requests?
- **TRT-7.** Data delivery: TRT has `getfilepath`. Should the new system also tell
  PIs where their reduced data is, replacing or adding to the observed-targets email
  added on 2026-12-07?

### 3.3 Target and observation separation

- **MODEL-1.** Definition of a *target*: is it purely astrometric and photometric
  (name, coordinates, epoch, proper motion, parallax, RV, magnitudes, spectral type)?
  Are aliases and catalogue cross-IDs (HD, HIP, Gaia DR3) required?
- **MODEL-2.** Is a target shared across programs (one HD 10700 record that several
  programs observe), or owned by a program? Sharing avoids duplicates but needs rules
  for who may edit it.
- **MODEL-3.** Definition of an *observation request*: what must be in it for the
  Levy spectrometer today (exposure time or S/N, count, I2 in/out, decker, binning,
  exposure meter threshold, cadence, priority, template requirement), and what do you
  expect for the new instrument?
- **MODEL-4.** Should *instrument configuration* be its own object (named setups
  such as "Levy, I2, decker W, 1x1") that observation requests refer to? This is what
  would let one target be observed by either instrument.
- **MODEL-5.** Templates (I2-free observations) are currently a flag on the target
  row. Is a template a separate observation request for the same target, with its
  own setup?
- **MODEL-6.** Is a *program* (owner, PI, allocation, rank, ToO flag) a first-class
  object separate from both targets and requests? Currently it's spread across the
  rank table sheet, the program sheets, and `time_left`.
- **MODEL-7.** Executed observations: should each attempt (success, failure, partial,
  weather abort) be stored as a record linked to the request, with the FITS file
  name? The `observed_targets` text file does part of this today.
- **MODEL-8.** Moving and non-sidereal targets (solar system, TLE): needed now, later,
  or never?

### 3.4 Planning layers

- **PLAN-1.** Proposed layers: semester allocation → night plan (AstroQ) → next
  observation (current scheduler). What exactly should the night plan hand to the
  real-time selector: an ordered list, time windows, a short-list of candidates, or
  per-target weights?
- **PLAN-2.** When the night goes off-plan (clouds, a failed acquisition, a ToO),
  should the real-time selector deviate freely, re-run the night planner, or both?
- **PLAN-3.** The APF has no fixed classical/queue split and shares nights between
  owners (UCO, public, and others). How do shared nights, or partial nights, enter
  the planning layer?

### 3.5 AstroQ

- **ASTROQ-1.** Gurobi: does UCO/Lick have, or can it get, a licence usable on the
  APF host or a planning machine? Academic named-user licences are tied to a person,
  which doesn't suit an unattended nightly job. *Update 2026-12-14:* both models are
  pure MILP (see 2.2). Porting means mechanically rewriting the `gurobipy`
  model-building code in `splan.py` and TTP `model.py` (roughly a dozen constraint
  groups each) in a solver-neutral layer such as PuLP or Pyomo, then running HiGHS.
  That keeps Gurobi as a drop-in option if a licence appears. The open question is
  whether HiGHS solves APF-sized problems within the time limits: this needs a
  benchmark. Alternative for the night ordering alone: the problem is routing with
  time windows and optional stops, which the OR-Tools routing solver (Apache 2.0)
  handles directly, without a MILP.
- **ASTROQ-2.** Which layer do you want from AstroQ: the *semester* planner (which
  targets tonight, balancing programs over the semester), the *night* planner (TTP
  ordering of tonight's targets), or both? Your goal says "up to a night", which
  could mean either.
- **ASTROQ-3.** AstroQ assumes "night" comes from a list of allocated time blocks.
  APF time is currently shared by program rank and hours left, not calendar blocks.
  How would APF allocation be expressed: whole nights per owner, fractions of nights,
  or a pooled queue with hour budgets per program?
- **ASTROQ-4.** AstroQ has no notion of "now" within a night and no re-planning. The
  APF currently picks each target live, using seeing and slowdown. Should the night
  plan be advisory (a ranked short-list the live selector draws from), or a sequence
  the live selector follows until conditions force a deviation? (Relates to PLAN-1
  and PLAN-2.)
- **ASTROQ-5.** Weather: AstroQ pre-computes a plan for each of three weather bands.
  The APF measures seeing and slowdown live. Is the weather-band idea useful for the
  APF, or should conditions only enter at the live-selection layer?
- **ASTROQ-6.** Cadence: AstroQ's cadence model is n_inter_max (nights per semester),
  tau_inter (minimum days apart), n_intra_min/max and tau_intra (visits within a
  night). Does that cover APF programs, or are there other kinds (e.g. "every night
  for 10 nights", phase-constrained transits, monitoring after a trigger)?
- **ASTROQ-7.** Fork or contribute? The site- and instrument-specific code (Keck
  pointing limits, Maunakea weather, the KPF exposure-time model, Keck1 slew, Magiq
  output, daylight saving, overheads) needs either an APF fork or upstream changes to
  make these pluggable. Is collaboration with the AstroQ authors possible?
- **ASTROQ-8.** AstroQ's environment is pinned to Python 3.9 and older
  astropy/numpy/pandas. Would AstroQ run as a separate service or process (its own
  environment, exchanging files or JSON) rather than inside the APF's Python 3.12
  process? That also decides the interface between it and `Main.sin`.
- **ASTROQ-9.** Where would AstroQ run: on the APF host at dusk, or on another
  machine during the day, with the plan copied to the APF? A 2–10 minute solve
  doesn't fit inside the live loop.
- **ASTROQ-10.** Keck's OB schema already separates target, observation, schedule and
  metadata. Should the APF adopt that schema, perhaps extended with an APF
  `observation` section per instrument, instead of TRT's flat format? It would make
  AstroQ integration much more direct.

### 3.6 Current scheduler

- **CUR-1.** Which parts of the current selection logic are *essential* behaviour to
  keep? In particular:
  - the B-star bracketing of templates;
  - calibration stars (`need_cal`/`cal_star`);
  - revisit pairs (`night_cad`);
  - demoting over-budget programs (as opposed to excluding them);
  - bright-star fallback in bad seeing.

  And which parts are workarounds that a night plan would replace?
- **CUR-2.** Is `pri` (a number per target, set by the PI) meant to rank targets
  *within* a program only, with `rank` ranking programs? The score adds them, so a
  high-priority target in a low-rank program can beat a low-priority target in a
  high-rank program.
- **CUR-3.** Should the known bugs listed in 2.3 be fixed in the current code now,
  since it will keep running during the transition, or left until the redesign?
- **CUR-4.** Who should calculate exposure times? Today the PI enters `texp` and
  `expcount`, and nothing checks them against Vmag. Should the new system calculate
  them from a S/N goal (as AstroQ's KPF exposure-time model does), per instrument?
- **CUR-5.** The scriptobs line is the observation description sent to the
  instrument. Will the new instrument have its own scriptobs equivalent? If so, the
  per-instrument "observation → command" translation is a key interface.
- **CUR-6.** Is it acceptable to change the `observed_targets` format, or do other
  tools (scriptobs itself, `update_googledex.py`, reduction pipelines, the time
  report) depend on it? Who writes it: scriptobs only?
- **CUR-7.** Several fields are ambiguous: `Bstar`, `Close Companion`/`do`,
  `Template`, `only_template`, `DaysNew`/`moon`. How should each be modelled: as a
  property of the target, the observation request, the program, or state?

### 3.7 Storage, entry and interfaces (cross-cutting)

- **STORE-1.** Where should the authoritative target and request store live: a
  database we run (e.g. PostgreSQL or SQLite on a UCO server), an external service,
  or files in version control? Who hosts it, and what happens to observing if it is
  unreachable at night? (Today a local `.1` backup covers that.)
- **STORE-2.** Google Sheets: phase out, keep as an entry front-end that syncs into
  the new store, or keep as is? PIs are used to it.
- **STORE-3.** Do PIs need a web form or API to enter and edit targets themselves,
  and to see their status? Authentication: UCO accounts, tokens (like TRT), or
  Google accounts?
- **STORE-4.** Validation at entry: reject bad coordinates or missing fields with a
  message to the PI (AstroQ drafts such emails), or accept and skip at night as now?
- **STORE-5.** Versioning: when a PI edits a target mid-semester, must the history
  (what the request was when it was observed) be preserved?
- **API-1.** Between the layers (store → night planner → live selector → instrument):
  do you prefer files (as now and as AstroQ), a local service with an HTTP/JSON API,
  or Python calls inside one process? This affects robustness when one part fails.
- **API-2.** Is there a required data format for interoperability, e.g. Keck OB
  JSON, TRT JSON, or an IVOA standard? Or is the APF free to define its own?
- **API-3.** Should the night plan be inspectable and overridable by a human before
  and during the night, e.g. through AstroQ's web viewer?

## 4. Draft architecture

A first sketch to react to, not a decision. Every box depends on questions above.

```
 PI entry (sheet / web form / API)            [STORE-2, STORE-3, TRT-1/2]
        |
        v
 Target store:  Program --< Request >-- Target          [MODEL-1..8, STORE-1]
                             |
                             +-- InstrumentSetup (Levy | new instrument)  [MODEL-4]
        |
        v  (daily, before the night)
 Night planner (AstroQ semester + TTP, or simpler)  [ASTROQ-1..10, PLAN-1]
        |  plan: ordered / ranked candidates with time windows
        v
 Live selector (current get_next, plan-aware)       [PLAN-2, CUR-1]
        |  request + setup
        v
 Instrument adapter: request -> scriptobs line (Levy) | new-instrument command  [CUR-5]
        |
        v
 Execution records (each attempt, files) -> back to store and to PI emails  [MODEL-7]
```

Principles proposed so far:
- **A target is instrument-independent.** It holds astrometry, photometry and IDs
  only.
- **An observation request** links a target, a program, an instrument setup and
  scheduling constraints. The new instrument adds a new kind of setup, not a new
  kind of target.
- **Instrument-specific code lives in one adapter per instrument.** That adapter
  translates a request into commands, and holds the exposure-time model and the
  overheads.
- **The live selector keeps working without the night plan.** A missing plan, a
  solver failure, or an unreachable store must not stop observing. This is the
  current behaviour and the main operational risk of adding layers.

## 4a. Experiment 1: MILP night planner with HiGHS (branch `scheduler_redesign_lp_exp`)

`utils/NightPlan.py`, run on the 2026-12-14 tables in `~/test_scheduler`.

**Data:** 839 targets, 15 programs. No targets request multiple visits in a night.

**The model:**
- Slots: the night (sun at −9° to −9°) divided into slots.
- Variables: one binary per (target, feasible start slot). Feasibility comes from
  the live scheduler's own `Visible`, `Observability` and `SunPos` cuts.
- Score: the live `compute_priorities` score.
- Constraints: each target at most once; one exposure at a time; a soft hour budget
  per program, with a penalty per hour over.
- Solver: `scipy.optimize.milp`, which is HiGHS bundled with SciPy 1.17.1.

**Results (night of 12.83 h):**

| Slot | Score weighting | Variables | Build | Solve | Obs | Hours planned | Median obs | Over budget |
|---|---|---|---|---|---|---|---|---|
| 10 min | per observation | 14,716 | 1.1 s | 0.5 s | 76 | 6.5 | 6 min | A005 +0.6 h, A009 +1.5 h |
| 10 min | per hour | 14,716 | 1.1 s | 3.1 s | 26 | 12.0 | 29 min | none |
| 5 min | per observation | 29,336 | 2.1 s | 3.8 s | 96 | 8.6 | 6 min | A005 +0.7 h, A009 +3.3 h |
| 5 min | per hour | 29,336 | 2.2 s | 8.2 s | 25 | 12.3 | 29 min | none |
| 2 min | per observation | 73,359 | 5.4 s | 32 s | 114 | 10.3 | 6 min | A005 +0.7 h, A009 +5.5 h |
| 2 min | per hour | 73,359 | 5.5 s | 63 s | 32 | 12.5 | 25 min | none |

All runs reached proven optimality.

**Findings:**
1. **HiGHS is fast enough.** Even 2-minute slots solve in about a minute. Gurobi is
   not needed for this model size.
2. **The objective is the real design question.**
   - Scoring *per observation* fills the night with the shortest targets. It also
     overruns budgets, because a 6-minute target earns about 200 points but costs
     only about 20 in penalty.
   - Scoring *per hour* fills the night with long targets: 25–32 observations
     instead of 76–114.
   - Neither matches the live scheduler, whose implicit objective is "best target
     now" regardless of length. See PLAN-4.
3. **Slot size costs time.** Whole-slot rounding wastes up to half the night with
   10-minute slots when exposures are short.
4. **Planned durations are upper bounds.** They use `texp` (the maximum exposure);
   the exposure meter usually ends exposures earlier. Plans are therefore
   conservative, and the live layer will run ahead of the plan.
5. **The same star in two programs is planned twice.** HD78366 and HD102870 are in
   both A005 and A017 (MODEL-2).

**Questions raised:**
- **PLAN-4.** What should a night plan maximise? Options:
  - (a) number of targets observed (cadence completion);
  - (b) priority-weighted observing time;
  - (c) AstroQ's measure: shortfall against requested numbers of observations,
    weighted by time;
  - (d) a blend, e.g. score per observation with a duration penalty tuned so short
    and long targets compete as they do live.

  This is a science-policy choice, not a solver one.
- **PLAN-5.** Should program budgets be hard caps in the plan? Or soft, with a
  penalty in the same units as the objective so it actually binds?
- **PLAN-6.** Should the planned duration be `texp`, or an expected duration (e.g.
  from the exposure-meter target, Vmag and typical slowdown)?

## 5. Decisions log

| Date | ID | Decision |
|---|---|---|
