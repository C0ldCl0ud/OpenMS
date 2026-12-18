# CLAUDE.md

Guidance for Claude Code in the OpenMS submodule. **Scope: the FLASH real-time IDA engine only.**
This is a C++20 fork of OpenMS serving FLASHIda; upstream subsystems (FORMAT, CHEMISTRY, TOPP tools,
pyOpenMS) are a vendored library. The parent `../CLAUDE.md` owns the working rules, the bridge/ABI
contract, CI and landing, build and test commands and the config flow, and wins on any conflict;
`../FlashIDA/CLAUDE.md` owns the C# side. Each rule below is one line; the mechanism, measurements
and history are in `doc/FLASHIda-engine-reference.md`, under the same heading.

**Nothing builds this locally.** Push the branch: the `build` job compiles it on MSVC, Release, on
the self-hosted runners (ADR-0050). This repo is a **public** fork.

## Where the code lives

Headers in `src/openms/include/OpenMS/ANALYSIS/TOPDOWN/`, sources in
`src/openms/source/ANALYSIS/TOPDOWN/` (**no** `OpenMS/` segment). `FLASHIda.cpp` and
`FLASHIdaBridgeFunctions.cpp` sit in `TOPDOWN/`; the runtime helpers in `TOPDOWN/FLASHIda/`:
`AnnotatorMetrics`, `Config`, `Deconvolution`, `Exploration`, `FAIMS`, `FragmentAnalysis`, `IdaLogger`, `KineticModel`,
`MS3FragmentMatcher`, `Ms2Params`, `PrecursorSelection`, `ProteoformTracker`, `ProteomeSearch`, `Quantification`,
`Refine`, `ScanCommand`, `ScanCommandQueue`, `ScanRole`, `SearchPool`, plus the offline `ScanCommandJoin`.
`sources.cmake` is not a reliable header inventory; glob the directory.

### Where each subsystem lives

| | Files | Status |
|---|---|---|
| FLASHDeconv (flat `TOPDOWN/`) | `DeconvolvedSpectrum`, `SpectralDeconvolution`, `FLASHDeconvAlgorithm`, `FLASHHelperClasses`, `MassFeatureTrace`, `PeakGroup`, `PeakGroupScoring`, `Qvalue`, `TopDownIsobaricQuantification` | **OFF-LIMITS** |
| FLASHTnT (flat `TOPDOWN/`) | `FLASHTnTAlgorithm`, `FLASHTaggerAlgorithm`, `FLASHGappedTaggerAlgorithm`, `FLASHExtenderAlgorithm` | **OFF-LIMITS** |
| FLASHIda engine | `FLASHIda.{h,cpp}`, `FLASHIdaBridgeFunctions.{h,cpp}`, all of `TOPDOWN/FLASHIda/` | Fair game to propose |

Every change under `src/` (engine, bridge, tests, `.cmake`) needs the owner's approval before it is
written; an approved plan that names the files and describes the change **is** that approval. A
departure from the plan goes back to the owner. Ambiguous cases count as source changes.

- **Eight owner-approved edits sit inside the boundary**: `PeakGroup::updateSNR_` (`9721595ca4`, a
  charge with no signal has SNR 0; FDmerge has since taken it), `FLASHTnTAlgorithm`'s **prepared database** (ADR-0061 d.3):
  `prepareDatabase()` holds `run()`'s database side moved as it was (since the OpenMS 3.6 merge, a `PreparedDatabase` owns the
  `FLASHTaggerAlgorithm` whose gapped tags, mass ladders and reversed-sequence ladders FDmerge builds), and `setPreparedDatabase()`
  makes `run()` reuse it read-only; `FLASHTaggerAlgorithm`'s **const getters** of those indexes, so the shared ones are only read;
  `run()`'s `if (! prepared_) setLogType(CMD);` (d.3 as amended for push 4c: a prepared `run()` keeps its caller's log type);
  **ADR-0067's fixed modifications**: every residue mass
  in FLASHTnT and FLASHAnnotator (Tagger, GappedTagger, Extender, `FLASHTnTAlgorithm`, Annotator, MassLadder, `ProteoformDatabase`,
  `FLASHTnTFile`) is read from a `FixedModifications` table (`fixed_mod`), never from `ResidueDB` directly; an empty table reads
  `ResidueDB` live. Two readers are left as FDmerge has them: `FLASHAnnotatorAlgorithm`'s average residue masses (the
  `-oligomer` stoichiometry; the table holds no average masses) and `FLASHTnTAlgorithm`'s `scoringResidueMass` (the learned
  scoring model's features); **ADR-0074's `FLASHAnnotatorAlgorithm::Result::explained_intensity`**: one appended field, the
  peaks of accepted terminal envelopes summed once in `annotateOne_`; and **ADR-0075's `FLASHTnTAlgorithm::shiftedCandidateCount`**,
  a public static taking the fixed modifications, with `blindModCount_` public; and `(void)thermo_profile;` in the
  non-`WITH_THERMO_RAW` branch of `FLASHHelperClasses::loadExperiment` and `FLASHAnnotatorAlgorithm::loadSpectra` (OpenMS 3.6
  builds the library with MSVC `/we4100`, and FLASHIda builds without Thermo RAW; for Kyowon to take). Everything else in
  FLASHDeconv/FLASHTnT is exactly as Kyowon's FDmerge has it; FDmerge's own TOPP references (`TOPP_FLASHDeconv_9`,
  `TOPP_FLASHTnT_1/2`, run by `cpp-tests`) show that these edits leave its results unchanged.
- **OpenMS is 3.6.0 (FDmerge `4435ac2148`, merged 2026-12-16)**: no `OpenMS::String` (`std::string` and `StringUtils::`),
  enums such as `SpectrumSettings::SpectrumType` are `enum class`, logging goes through thread-local streams that copy the
  global stream's targets when a thread first logs (`getGlobalLogInfo()`; there is no `OpenMS_Log_info`), the library builds
  with `/we4100 /we4189`, and the core links no Qt (`FLASHIda/Sha256.h` replaces `QCryptographicHash`).
- **A prepared database is built for one ion-type set**: `prepareDatabase()` refuses `ion_type auto` (FDmerge resolves it from
  the spectra in `run()`), and a prepared `run()` refuses other resolved ion types or other fixed modifications. FLASHIda
  prepares one search per ion-type set with `ion_type` given.
- **A prepared `run()` must never write the shared state**: it binds the mass ladders `const` and skips
  `preparePrecursorWindows`/`clearPrecursorWindows` (an unlisted precursor mass is swept: the same
  windows). `run()` keeps its results until `releaseResults()`, and FLASHTnTAlgorithm's copy
  constructor copies only its `Param`: construct each instance and call `setParameters`.
- `OptimizationMetadata` is IDA code in FLASHDeconv territory (a sanctioned hook with its own test).
- `FragmentAnalysis.cpp` and `PrecursorSelection.cpp` reach into FLASHTnT, driving Tagger and Extender
  directly (every Param built in `buildTaggerParam`/`buildExtenderParam`); `ProteomeSearch.cpp` drives
  `FLASHTnTAlgorithm::run` itself, one MS2 at a time on the prepared database. Nothing calls it yet
  (ADR-0061 push 4b wires it into the search pool); `FLASHIda_ProteomeSearch_test` pins it to FLASHTnT.
- `TopDownIsobaricQuantification` (off-limits) and `FLASHIda/Quantification` are unrelated.
  `channel_normalization` is applied in `Quantification::evaluate()` only, after the empty check,
  and never written into the logged channels (ADR-0057).

### Ownership and enqueueing

- **`FLASHIda` owns ten subsystems by value, and declaration order is load-bearing**: several bind
  references to earlier siblings, so reordering members is undefined behaviour.
- **`FLASHIda.cpp` is the sole enqueuer.** Builders (`buildMS2`/`buildMS3`/`buildFollowUp`) return
  a `ScanCommand`; they never push or register pending. Every push site is in the table
  `FLASHIda_Replan_test::push_site_inventory` pins: a new site fails it until named.
- **A survey's MS2s are a plan until the drain commits them** (ADR-0060). Selection journals stamps
  and rolls memory back; `replacePlan` swaps the plan per species; `dequeue_` commits under
  `queue_mutex_` and hands stamps to the next survey's fold. A committed species is never dropped.
  `wouldBar` must mirror `admitCandidate` (a drift-guard test pins them). Depth-1 harnesses never
  re-plan; `FLASHIda_Replan_test` forces the race through a seam.
- **With `characterization.per_proteoform` on, a proteoform's MS3s are one live plan** (ADR-0066). A
  governed MS3 is pushed only by `pushGovernedMs3_` through `replaceMs3Plan`; never `stampAndPush_` a
  governed command. `dequeue_` commits it under `queue_mutex_`; what a withdrawn, reconciled or expired
  item took is given back by `undoMs3Items_`, outside the queue lock. Off, the registry stays empty.
- **Planners walk by intensity**; `characterization.order: random` permutes only the returned plan, in
  `dispatchFromModel`; `interleaved` (ADR-0073) reorders it inside `planNextScans` into turns between the two termini
  or the ambiguous modifications, and is refused at load under `exhaustive` and `discriminating`. Neither changes
  which MS3 the plan holds.
- **A `yield_gate` block decides an MS3 when the drain sends it** (ADR-0082; the bond yield of ADR-0069 and package 17
  of ADR-0079 are gone). At planning `dispatchFromModel` registers every characterization MS3 with the queue's side map
  (`registerMs3Gate`: the 30 plan inputs from `witnessPlanRaw` through `LogFormat.h`, the survey kind, plan time, unit,
  sweep group); `dequeue_` calls `gateMs3_` for a registered MS3 head, under `queue_mutex_`: `Ms3SendGate::evaluate`
  (its own leaf mutex: the MS1 buffer, the last MS1, the MS1 counter, d, the pending outcomes) computes the 12 send-time
  inputs, W (`Ms3WitnessModel.h`, SHA-256 checked) and W_live, `decide` applies the unit's threshold list. A refused
  MS3 is removed like an expired one (governed: the expiry inbox, `undoMs3Items_`; ungoverned: `takeMs3Refused`,
  `undoRefusedMs3_`) and the drain takes the next head; records are written outside the lock (`writeMs3GateRecords_`).
  A sent MS3 waits in the gate with its static W (`onSent`); its outcome feeds d on the analysis thread (`onOutcome` in
  the regular MS3 branch, `onSweepComplete` at a sweep's completion, in arrival order), q at the current d. A value the
  gate reads must go through `LogFormat.h`, as the logger writes it (`FLASHIda_LogFormat_test`); `FLASHIda::writeRows_`
  feeds the MS1 buffer and the last MS1. Never take `analysis_mutex_` for the gate.
- **An MS2's MS3s are pushed by a search worker's apply**, not by `processScan` (ADR-0062): the
  "MS3 targeting" and "exploration MS2 return" push sites live in `finishRegularMS2_` and
  `finishVariantMS2_`. The pool exists only with an `identification` section, and `~FLASHIda` stops
  it before any member an apply touches is destroyed.

## `processScan`

- **Five admission gates** before any branching (description < 3 chars; AGC echo; id never
  emitted; resolve race; unsupported context). Only an id the engine minted and sent is analysed.
  Gate 3 also refuses a result older than `MAX_IN_FLIGHT` (10 000) sent commands (`[TRACK-LOST]`).
- **Retention time is SECONDS here** (ADR-0051): the export converts the host's minutes; C++ tests
  pass seconds. `scan_results` `rt` and `ida.log` `RT` write minutes back.
- **Scan description**: `{3-char base-94 id}{marker}{payload}`, at most 15 chars. The marker is
  decoded only in `FLASHIda/ScanRole.h` (`S A M R Q E W`; `C` retired with tag targeting, ADR-0061); its table is the source of the golden
  `scan_type` strings, and a new enumerator without a row fails to compile. **An undecodable
  description resolves as a survey**: do not "fail closed" there.
- **The decision gates read the engine's own command (`parent_ctx`)**; only the observe gate reads
  the echo (ADR-0042).
- **A matched MS2 is searched beside the analysis thread** (ADR-0062). `processScan` copies what
  the match needs (regular MS2, or an MS2 exploration variant) and returns; a `SearchPool` worker
  (`identification.search_threads`) runs `Exploration::searchNextLevel`/`searchVariant` with no
  lock, then `applyRegularSearch_`/`applyVariantSearch_` under `analysis_mutex_`. MS3 variants,
  trap variants and `Q` scans stay inline. A sweep completes when its searches return; searched
  rows are written in completion order. A full backlog (4 per worker, provisional) drops the oldest
  waiting search (`[SEARCH-DROPPED]`): its scan identifies nothing.
- **A shortfall buys a rescue set, one scan per `ms2_rescue` entry, once per precursor id** (ADR-0070,
  amending ADR-0068's per-detection cap): under `separate` each charge buys its own. Every scan of the
  set is registered with the queue before its push, so a close-out withdraws the ones still waiting.
- **An SPS quantification MS3** (ADR-0080): `quantification.sps_windows` > 1 fills a `'Q'` MS3's stage 1 behind
  ADR-0064's anchor with `ProteoformTracker::labelledPeaks` (every observed charge of every labelled fragment),
  through `buildMS3`'s `stage1_notches`; `dispatchQuant`'s `used` set makes the anchor walk skip a peak an earlier MS3
  of the dispatch took. The pool is scored without event lines, and `windows=` is on `[QUANT-MS3]` only above 1, so
  `events.log` is ADR-0064's at 1. `quant_ms3.tsv` gets its rows after the commands are pushed (ids minted).
- **Quantification** (ADR-0038/0039/0056): `Q` is the scan measured; a verdict buys an ordinary `R`.
  `quantification.identify` decides which verdicts buy; `enriched_in` is evaluated on
  `condition_means`, **never on `fold_change`** (−1 is a sentinel for an absent condition).

## `getNextScanCommand` — never returns 0

Steps: (1) scheduled AGC prescan → (2) cycle-time MS1 → (2b) monitor scan → (3) cleanup →
(4) priority dequeue → (5) idle survey. Every path returns 1.

- **Step 5 emits no prescan** and re-enters `dequeue()` (ADR-0031). Prescans come only from Step 1.
- **Step 2b is not an `else` of Step 2**: `takeMonitorDue()` must run on every drain to re-arm.
- **`recordMS1Time()` carries a `roleDecides` conjunct**, or a monitor scan starves `cycle_time`.
- **No `analysis_mutex_` in the drain** (ADR-0025). It has two acquisition sites, `processScan` and
  a search worker's apply (ADR-0062). Lock order: `analysis_mutex_` → { `queue_mutex_`,
  `precursor_map_mutex_`, the `IdaLogger` stream mutexes, the `SearchPool` mutex }, all leaves.
  The steps are not atomic; the drain and `processScan` run on different threads.
- **Priorities**: 0 = CV-transition/cycle-time MS1, bought `R`, monitor `M`;
  1 = MS3; 2 = MS2; **3 = the idle survey and nothing else** (C# drain loops stop on it). Strict
  FIFO within a priority.

## Deconvolution: four call sites, three engines

MS1 inside `PrecursorSelection::filterAndRank`; regular MSn in `processScan`; exploration variants
through `Exploration`'s own `Deconvolution` (exploration tolerances); monitor scans through the
private `monitor_deconv_` (ADR-0042). **Do not merge the monitor engine into `deconv_`.**

## Characterization / MS3

- **One mass offset per run and MS level** (ADR-0081): `FLASHIda::mass_offsets_` (`MassOffset.h`) holds the MS2 and MS3
  states and the MS3 vote, under `analysis_mutex_`. `calibrateAndScore` takes the caller's MS3 estimate (no loose pass, no
  per-ion offsets) and returns each variant's `OffsetEvidence`; the regular MS3 path and every MS3 sweep variant feed it
  (`MassOffsets::onMs3`). The MS2 estimate is copied into a search job at submit (`SearchedPrSM::ms2_offset_ppm`) and
  corrects only `matchFromPrSM`; the apply feeds it. A tracker lookup uses `raw_mass`, never the corrected mass. An MS3 is
  deconvolved at level 3 (`deconvolveMSn(..., 3)`; `Deconvolution` gives min_cos / min_snr three entries).

- **`ProteoformTracker::planNextScans` is the only producer of MS3 targets.** No identified model
  (or `exhaustive`, ADR-0055) ⇒ zero MS3, by design.
- **`identification` gates matching; its `characterization` block gates MS3** (ADR-0061).
  `Config::identification()` (`IdentificationConfig`: `sequence`, `method`, `refine`,
  `has_refine_block`, `flashtnt`, `fixed_mods`, `enabled()` = non-empty sequence) replaces
  `characterization().protein_sequence`/`.method`/`.refine` and `targeting()`'s seven FLASHTnT
  fields; the three MS2-matching gates in `FLASHIda.cpp` read `identification().enabled()`. Root
  `characterization`/`flashtnt` and the moved keys throw with a migration message.
- **`identification.characterization.mode`** is the objective (`ambiguity | coverage | fragments |
  exhaustive | discriminating`), required when the block is present; `"off"` and unknown values
  throw. `CharacterizationMode::Off` survives only as the internal no-block state. No mode is a set cover (ADR-0052);
  full-length ions are dropped where the pools are built. The engine branches on `.objective`, so a
  new mode without an objective ships as `ambiguity`.
- **`Config::applyCharacterizationMode_` must assign level 1 too**, or every MS1 is skipped. Budget
  and fragment-charge floor are read off level 2.
- **`fragmentContains` targets; `fragmentBrackets` narrows.** Never swap them (ADR-0005).
- **An empty MS3 clears the stored deconvolution** (`else deconv_.clearStoredMS2()`); no unit test
  pins it. Do not remove it as dead code.
- **Any activation feeds an MS3; only a b/y precursor's MS3 is annotated** (ADR-0054):
  `isKnownIonClass` (has a frame) and `isAnnotatableMs3Precursor` (b/y) answer different questions;
  do not merge them.
- **`identification.method`**: `getTopFragmentMatches` is the one switch between FLASHTnT and
  Refine (ADR-0049). `Refine` is pure static functions; `RefineSettings.h` exists to break an include
  cycle. The tracker owns the discriminating round; the MS3 return closes it; `Config::validate`
  refuses `refine`/`discriminating` under `flashtnt` and `discriminating` with level-3 exploration.
  Markers are events (`events.log`, ADR-0065). The console's board is `PrecursorBoard` + `ConsoleView` (ADR-0065
  push 2): feed the board only with values the logs carry.
- **A sweep is exactly its grid** (index arithmetic, top edge appended) and every pre-scan carries
  its **precursor share** (ADR-0048). The reaction-time floor (0.03 ms) still applies to swept ETD.
  It is acquired in grid order unless `exploration.order` is `random` (one reproducible permutation per
  sweep); a tie always breaks on `grid_position`, never on `variant_index` (the acquisition position).
- **`kinetic_model`**: no variant wins; the follow-up is the fitted modeled maximum at every level
  (ADR-0047). The fit is the study's **lattice search**, not Levenberg-Marquardt. `k2` is never
  defaulted; one CE-swept activation per kinetic sweep; a failed fit aborts with no fallback.
- **`fragment_count` and the three annotator metrics are reading metrics** (ADR-0020, ADR-0074): their MS3
  pre-scans are identified and the winner is its own evidence; a measuring metric at MS3 always emits a
  production scan. Use `isMeasuringMetric()` / `isAnnotatorMetric()`, never `== FragmentCount`.
- **`raw_score`, `bond_coverage`, `explained_signal` are read from the annotator** (ADR-0074, `AnnotatorMetrics`),
  terminal fragments only. MS2: the search's `RawScore` / `RawCoverage` of the variant's own PrSM, and under
  `explained_signal` the search worker's own annotation (no lock). MS3: every variant annotated at group
  completion against the target fragment as a chain (a b target carries −18.010565 Da on its last residue; ion
  types from the variant's activation). No PrSM (dropped search, nothing identified, a non-b/y target) is
  `-1.0`, never 0. A new enumerator needs its own `case` in `computeExplorationScore_`: the `default` is `MassCount`.
- **A trap pre-scan is measured, never identified** (ADR-0045): decided from the command's own
  `analyzer`; only a share-based metric (`remaining_precursor`, `kinetic_model`) may decide a trap sweep.

## Config (`FLASHIda/Config.cpp`)

- Unknown keys throw via `rejectUnknownKeys` (~18 hand-written allowed-sets).
- **`scheduling.target_depth` is allowed and never read, correctly**: only the host sizes the
  instrument queue. Do not wire it up.
- **`.value(key, default)` fallbacks are dead in production**; don't trust a C++ default.
- **`kScanKeys` (17 keys) both validates and parses every scan object**; the binding constraint is
  the C# emit set (ADR-0011).
- `ScanConfig.analyzer` is a closed set (`Orbitrap | IonTrap | ""`), checked on the raw JSON.
- `applyOverrides` ignores unknown keys and needs string values. `deconvolution.tol` needs ≥ 3.

## Logging (`FLASHIda/IdaLogger.cpp`)

Seven streams in `runtime.log_dir` (empty = nothing opens; the host creates the directory):
`ida.log` (free text, decision record), `scan_commands.tsv` (46 columns, one row per dequeued
command; what FLASHDeconv reads), `scan_results.tsv` (56), `identification.tsv` (52),
`pooled_identification.tsv` (20), `ms3_gate.tsv` (95, ADR-0082) and `quant_ms3.tsv` (13, ADR-0080).
`IdaLogger` serialises each stream itself.

- **Every value written must set its own precision**: the ostream is sticky. `Mass=` and `AllMass=`
  are asserted identical (ADR-0035); `scan_commands` `mono_mass` has four decimals, and no golden can
  see either (the comparer's `RelTol 1e-3`).
- `ida.log`'s `MS1 Scan#` is the instrument scan number; `Access ID` is the tracking id. Every
  `Mass=` line ends in `ID=`; a re-plan writes `Superseded=` (ADR-0060). Readers anchor on
  `" 0 targets"` with the leading space.
- Every TSV id cell goes through `quoteLogCell` (ids starting with `"` are RFC 4180-quoted).
- An `ida.log` target is a mass active within `rt_window` of a reference acquisition, with the old
  behaviour behind `log_target_rt_window` / `log_target_charges`.
- Rows are written at dequeue. Two-stage MS3 scalars are `"stage0;stage1"`; stage-less rows write
  `"0"`. Notches add `','` inside the per-stage columns. **Id lists join with a space**, because the
  id alphabet contains `';'`.
- A column reorder needs no recapture (goldens compare by name) but does need
  `FLASHIda_LoggingFields_test`'s hard-coded indices updated.

## Offline coupling (ADR-0046)

`FLASHIda/ScanCommandJoin.h` runs offline inside FLASHDeconv: a spectrum's tracking id finds its
`scan_commands.tsv` row, `decision_survey_id` (else the parent chain) finds the survey, and
FLASHDeconv takes its **own** PeakGroup for that mass from that survey. The join fails closed
(foreign file, duplicate id, nothing joined). MS2 only. `parse` resolves columns by name and must
keep reading pre-2026-09 run folders. The FLASHDeconv side is inside the boundary.

## Co-isolation notches (ADR-0016, ADR-0019)

- **The charge check sits between `evaluate` and the first write** (ADR-0078,
  `PrecursorSelection::filterPeakGroupsUsingMassExclusion_`): only an admitted candidate is measured
  (`ChargeCheck.h`); a swap or remeasure is evaluated again and a refused one writes nothing. A
  remeasured trigger keeps its geometry charge in `triggerCharges()` and is relabelled after
  `buildMS2` (`relabelMS2`); key plan units on `triggerNominal(i)`, never on the PeakGroup's mass.
- **`num_stages` counts cascade stages, never notches.**
- Notches live in `Notch notches[18]`, stage k owning a fixed block of 9; use `notchesForStage()`.
  `MAX_ISOLATION_STAGES` and `MAX_NOTCHES_PER_STAGE + 1` are **different tens**.
- `NotchSelection.h` holds the policy (SNR gate, charge floor, authored `charge_selection`, clamp). Under
  `snr` and `qscore` the anchor must be a **resolved** charge (`463d2ba1a4`).
- **The charge floor is a required argument of `selectNotches`** (`min_charge`, after `snr_threshold`):
  level 1's `min_precursor_charge` for an MS2 set, level 2's `min_fragment_charge` for an MS3 set.
  `rechooseCharges` applies the same floor. `admissibleNotches` is the gate alone, with no clamp and no report.
- `snr_threshold`, `max_charge_states` and `min_charge_states` (exempts a sibling) are authored and inert
  by default (ADR-0040). **Every site reads the set cap from `maxAcquisitionSetSize`** (at most 10; the
  notch count is that minus one). `min_charge_states` counts the acquired set under `separate` and
  `multiplexed`, and under `single` the charges the species resolves (`resolvedChargeCount`).
- `separate` and `multiplexed` read **one** `selectNotches` call and differ only in scan count
  (ADR-0021). **Fan out at the emit loop, never in the candidate loop.**
- **A command's `max_it` is its scan config's divided by `windowsAtStage(cmd, 0)`** (`sharedMaxIt_` in
  `ScanCommandQueue.cpp`, ADR-0072): the instrument applies `MaxIT` to each fill. Assign it after the
  stage-0 notches are written, from the scan config, never from another command; a builder that rewrites a
  copied command's notches reassigns it (`reisolate`). Stage-1 notches never divide.
- **An MS2 window's width is `ms2IsolationWidth`** (`NotchSelection.h`, ADR-0077): the span plus
  `optimal_window_margin_` per side, at most `precursor_selection.max_isolation_width` (0 = no cap), centre kept.
  The anchor, `peakGroupNotchCandidates` (via the admission contexts' `max_isolation_width`), the trigger windows
  and an exploration MS2 read it; an MS3's stage 0 is capped through the copy `buildMS3` takes. Stage 1 is not.
- An inclusion row's authored charge set restricts, never extends, and re-keys exclusion to
  `(nominal mass, charge)` for those species only (ADR-0028).
- MS3 needs the fragment's whole envelope (`PeakRecord::by_charge`).

## Tests

- A C++ test runs only if it is in **both** the yml's `--target` list and its `ctest -R`
  alternation; `executables.cmake` alone gets you nothing.
- Fixtures load from `../../FlashIDA/test-data` relative to the build dir; test exes land in
  `<build>/src/tests/class_tests/bin/` and need `OpenMS.dll`, `OpenSwathAlgo.dll`, `zlib.dll` and `zip.dll` beside them on Windows (no Qt since OpenMS 3.6; libzip is a DLL in the contrib).
- **Drive acquisitions only through `FLASHIda_TestHelpers.h::runInterleaved`**, the mirror of C#
  `PushScanAndDrainFull`; a hand-rolled drive loop is a defect even if correct.
- **Every drive calls `waitForSearchIdle()` after every `processScan`** (ADR-0062), so it sees the
  order a synchronous `processScan` produced; the bridge's sixth export `WaitForSearchIdle` exists
  for that and production never calls it. Never call it holding `analysis_mutex_`. Only the
  sections that pin the pool skip the wait (`waitUntil`, `SearchGate`, the `FLASHIda_TestAccess.h`
  search seams).
- C++ ctests assert **plausibility ranges**; C# NUnit asserts exact goldens.
- Release only: `OPENMS_PRECONDITION` and asserts are compiled out, and the TOPDOWN tree has none
  anyway.
