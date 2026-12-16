// --------------------------------------------------------------------------
//                   OpenMS -- Open-Source Mass Spectrometry
// --------------------------------------------------------------------------
// Copyright The OpenMS Team -- Eberhard Karls University Tuebingen,
// ETH Zurich, and Freie Universitaet Berlin 2002-2022.
//
// This software is released under a three-clause BSD license:
//  * Redistributions of source code must retain the above copyright
//    notice, this list of conditions and the following disclaimer.
//  * Redistributions in binary form must reproduce the above copyright
//    notice, this list of conditions and the following disclaimer in the
//    documentation and/or other materials provided with the distribution.
//  * Neither the name of any author or any participating institution
//    may be used to endorse or promote products derived from this software
//    without specific prior written permission.
// For a full list of authors, refer to the file AUTHORS.
// --------------------------------------------------------------------------
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL ANY OF THE AUTHORS OR THE CONTRIBUTING
// INSTITUTIONS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
// EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
// PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
// OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
// WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
// OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF
// ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/RefineSettings.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FixedModifications.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/YieldGateSettings.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMS
{

  /// Objective driving characterization scan planning for a proteoform
  enum class CharacterizationObjective
  {
    Ambiguity, ///< Resolve PTM site ambiguity: containers of each ambiguous modification
    Coverage,  ///< Every fragment whose interior holds a bond MS2 never witnessed (ADR-0052)
    Exhaustive, ///< Fragment every deconvolved mass of the winner MS2 scan, mapped or not (ADR-0023)
    Discriminating, ///< Fragment what tells Refine's candidate paths apart (ADR-0049; requires method refine)
    Fragments  ///< Every mapped fragment with a bond inside it (ADR-0052)
  };

  /// Which annotation method interprets the MS2 fragments against identification.reference
  /// (ADR-0049). FLASHTnT is the default and the pre-ADR-0049 behaviour; Refine detects a mass shift
  /// before it builds a path.
  enum class AnnotationMethod
  {
    FlashTnT,
    Refine
  };

  /// Selection metric: how targets are ranked for MSn+1
  enum class SelectionMetric
  {
    None = 0,              ///< No selection at this level -- don't select targets for MSn+1
    Intensity,             ///< Rank by raw intensity
    QScore,                ///< Rank by deconvolution quality score
    TerminalFragments,     ///< Innermost b/y ions, interleaved
    AmbiguityResolution    ///< PTM-site bracketing ions
  };

  /// How many charge states of one species a scan acquires, and how (ADR-0016).
  ///
  /// The unit of acquisition is a Precursor's *acquisition charge set*, not a single charge.
  /// Membership is SNR-gated: a charge joins only if its own envelope rises above noise, because a
  /// charge contributing no signal still consumes part of the scan's ion budget.
  ///
  /// This is the SOLE source of acquisition geometry (ADR-0021). It used to share the question with
  /// `charge_based_exclusion`, an exclusion-KEYING developer flag: the list `Separate` walked was
  /// built multi-charge only when that flag was on, so `Separate` silently equalled `Single` in every
  /// config that left it at its default. The flag is gone; geometry has one owner.
  enum class ChargeAcquisitionMode
  {
    Single = 0,   ///< One charge per detection -- the representative / best-qscore charge. Default.
    Separate,     ///< One scan PER charge state; each is its own Precursor with its own model.
    Multiplexed   ///< ONE scan co-isolating the whole set as notches; one Precursor, one model.
  };

  /// The ONE ranking of a selected species' charge states (ADR-0059), from
  /// precursor_selection.charge_selection. Its first member is the ANCHOR (the window a single-charge
  /// scan isolates) and its first max_charge_states members are the acquisition charge set. It only
  /// orders: the SNR gate still decides which charges are eligible at all.
  ///
  /// Snr and Qscore resolve the anchor through PeakGroup::getRepAbsCharge / getBestQScoreCharge, the
  /// accessors used before ADR-0059, so a single-charge anchor is unchanged by the key's introduction.
  /// Purity is the species' share of the raw MS1 signal inside the window that would be commanded
  /// (windowPurity); it is refused under Multiplexed, whose notches share one fill.
  enum class ChargeSelection
  {
    Snr = 0,     ///< highest charge SNR. Default.
    Qscore,      ///< highest per-charge qscore
    Intensity,   ///< most intense charge -- the set's ranking before ADR-0059
    Purity       ///< highest isolation purity
  };

  /// exploration.order: when a sweep acquires its grid points. Ascending (the default): in grid order -- activations as
  /// listed, then collision energy, then reaction time, ascending. Random: each triggered sweep acquires its whole grid
  /// in its own reproducible random order, so no energy is always acquired first. Either way a tie in the sweep's
  /// decision goes to the earlier grid position.
  enum class SweepOrder
  {
    Ascending = 0,
    Random
  };

  /// identification.characterization.order: the order the MS3 of one plan are sent in. Ranked: the planner's own
  /// order. Random: one reproducible permutation per dispatch. Interleaved (ADR-0073): the plan's fragments take turns
  /// between groups (the two termini; under ambiguity the ambiguous modifications), each turn going to the group served
  /// least so far; refused at load under exhaustive and discriminating. It never changes which MS3 a plan holds.
  enum class Ms3SendOrder
  {
    Ranked = 0,
    Random,
    Interleaved
  };

  /// Exploration metric: what to optimize during CE sweep (MS2+ only)
  enum class ExplorationMetric
  {
    None = 0,            ///< No exploration at this level (default)
    MassCount,           ///< Optimize for most deconvolved masses
    RemainingPrecursor,  ///< Score each pre-scan's precursor SHARE against remaining_precursor_target (ADR-0048)
    FragmentCount,       ///< Optimize for most fragment ions
    KineticModel,        ///< ADR-0047: fit the Kinetic Model to the pre-scans' precursor shares and acquire the
                         ///< follow-up at the MODELED MAXIMUM -- no pre-scan wins; logged as 4
    // ADR-0074, APPENDED (the number is logged as exploration_metric): read from FLASHAnnotatorAlgorithm's terminal
    // fragments of one PrSM in the pre-scan's raw spectrum. At MS2 the PrSM is the pre-scan's own best match; at MS3
    // it is the target fragment as a chain of its own (AnnotatorMetrics).
    RawScore,            ///< the annotator's score; logged as 5
    BondCoverage,        ///< bonds covered by an accepted terminal envelope over L - 1, a fraction; logged as 6
    ExplainedSignal      ///< raw intensity of the peaks of accepted terminal envelopes over the scan's; logged as 7
  };

  /**
    @brief True for a metric that weighs bulk signal without matching fragments (ADR-0020).

    A **measuring** metric (MassCount, RemainingPrecursor, KineticModel) scores a variant from peak
    or intensity counts alone, so it never produces a ProteoformMatch and its pre-scans leave no
    identification behind. FragmentCount and the three annotator metrics (RawScore, BondCoverage,
    ExplainedSignal, ADR-0074) are **reading** metrics: every variant is matched against the
    proteoform in order to score it, so identification is a side effect of scoring.

    At MS3 the distinction decides whether an exploration group produces any evidence at all,
    which is why a measuring MS3 sweep must always be closed by a production scan
    (`Exploration.cpp`, the post-winner dispatch). At MS2 it does not apply — every variant is
    matched there regardless of metric. KineticModel is closed by a follow-up at BOTH levels
    regardless (ADR-0047 d.5): its chosen energy is computed, so there is no variant to cascade from.

    `None` is not a sweep, so it is not measuring.
  */
  inline bool isMeasuringMetric(ExplorationMetric metric)
  {
    return metric == ExplorationMetric::MassCount || metric == ExplorationMetric::RemainingPrecursor
        || metric == ExplorationMetric::KineticModel;
  }

  /// True for the metrics read from FLASHAnnotatorAlgorithm (ADR-0074). Reading metrics: a pre-scan with nothing
  /// identified, or whose search was dropped, is unscored (-1.0) and cannot win.
  inline bool isAnnotatorMetric(ExplorationMetric metric)
  {
    return metric == ExplorationMetric::RawScore || metric == ExplorationMetric::BondCoverage
        || metric == ExplorationMetric::ExplainedSignal;
  }

  /**
    @brief Activation-coupled parameter predicates: does @p act give this parameter meaning?

    Definitions live in Config.cpp; declared here because Exploration asks the same question when
    it decides which axis of a sweep to vary and which one its baseline zeroes. It used to
    re-inline the activation literals instead, so the answer had two definitions that could
    disagree silently.

    Mirrored in C# by @c ScanFactory.NeedsReactionTime, which decides whether the ReactionTime key
    is emitted at all. Both sides are pinned by a drift-guard pair — @c Config_SchemaProjection_test
    (C++) and @c ScanFactoryTests (C#) — so change one and you must change the other.
  */
  OPENMS_DLLAPI bool needsCollisionEnergy(const std::string& act);
  OPENMS_DLLAPI bool needsReactionTime(const std::string& act);

  /**
    @brief The analyzer names a scan config may carry (ADR-0045). "" = the instrument method default.
    Closed on purpose: Exploration branches on it (a trap pre-scan is measured, never identified) and
    Config::validate does too (a trap sweep must use remaining_precursor). A name outside the set
    would miss both gates and reach the instrument verbatim, so it fails at load instead.
    Pinned as an exact set by Config_SchemaProjection_test::analyzer_is_a_closed_set.
  */
  OPENMS_DLLAPI bool isKnownAnalyzer(const std::string& analyzer);
  OPENMS_DLLAPI bool isTrapAnalyzer(const std::string& analyzer);

  /**
    @brief The smallest ion-ion reaction time the instrument will accept (ms).

    THE TWO COUPLED AXES DO NOT SHARE A "FRAGMENTATION OFF" VALUE, and that asymmetry is the
    instrument's, not ours. A collision energy of 0 is commandable — it simply does not fragment —
    but a reaction time of 0 is **rejected outright**, so 0.03 is what "no reaction" has to mean on
    that axis. 0.03 ms is ~300x shorter than a working ETD time, so it is still an un-fragmented
    reference.

    Two consumers, both of which would otherwise command a value that cannot be acquired:
    Exploration's synthesized ETD/EThcD baseline (ADR-0029 decision 2), and Config::validate's
    rejection of an authored @c reaction_time_min below it.

    Owner-confirmed against the hardware. It is not derivable from anything in this repository —
    the iAPI headers are not distributed and no test can exercise the instrument — so treat it as
    an external fact rather than something to re-derive.
  */
  constexpr double MIN_REACTION_TIME_MS = 0.03;

  /// Configuration for a single scan type (MS1 survey or one MS2 config slot)
  struct OPENMS_DLLAPI ScanConfig
  {
    std::string analyzer = "Orbitrap";
    std::string activation;       ///< empty for MS1
    int collision_energy = 0;
    int resolution = 0;
    int agc_target = 0;
    double first_mass = 0;
    double last_mass = 0;
    double max_it = 0;
    int microscans = 0;
    double rf_lens = 0;
    double source_cid = 0;
    double source_cid_scaling = 0;
    std::string data_type;
    std::string scan_rate;
    double reaction_time = 0;          ///< Ion/ion reaction time (ms), 0 = not used (ETD)
    double reagent_max_it = 0;         ///< Reagent max injection time (ms), 0 = not used (ETD)
    int reagent_agc_target = 0;        ///< Reagent AGC target, 0 = not used (ETD)

    /// Apply string-keyed overrides to matching fields (exploration overrides)
    void applyOverrides(const std::unordered_map<std::string, std::string>& overrides);
  };

  /// Per-MSn-level configuration: selection + optional exploration
  struct OPENMS_DLLAPI MSLevelConfig
  {
    /// The DISPATCH ROSTER for this level, in dispatch order -- NOT every scan config defined for
    /// it. Config materialises this from ms_settings.msN plus the names listed in
    /// precursor_selection.additional_scans, so a block nobody lists there is absent here and never
    /// fires.
    /// (The old comment claimed "[1]=conditional follow-up". That was never true: FLASHIda.cpp:211
    /// range-fors the whole vector, so entry [1] was a second UNCONDITIONAL MS2.)
    std::vector<ScanConfig> scans;

    /// Defaults to None, not Intensity. This is load-bearing: ms_settings.msN materialises
    /// levels_[N] BEFORE any selection is parsed (Config.cpp), so an in-class default of Intensity
    /// meant that merely DEFINING a scan config switched that level on. Failing closed here is what
    /// makes characterization.mode the single MS3 switch. Every level is assigned explicitly by
    /// applyCharacterizationMode_() regardless, so this default is a safety net, not the mechanism.
    SelectionMetric selection = SelectionMetric::None;
    int max_targets = 10;
    int min_charge = 0;  ///< Minimum charge for target selection (0 = no filter)

    ExplorationMetric exploration = ExplorationMetric::None;
    SweepOrder sweep_order = SweepOrder::Ascending;   ///< exploration.order
    double ce_min = 20.0;
    double ce_max = 40.0;
    double ce_step = 5.0;
    /// Ion-ion REACTION time (ms), not retention time. Wire keys are reaction_time_{min,max,step};
    /// "rt" elsewhere in this codebase means retention time (TargetingConfig::rt_window, seconds).
    double rt_min = 0;                 ///< Reaction time sweep min (ms), 0 = no RT sweep
    double rt_max = 0;                 ///< Reaction time sweep max (ms)
    double rt_step = 1.0;              ///< Reaction time sweep step (ms)
    std::vector<std::string> activations;  ///< Activation types to sweep (e.g. {"HCD","ETD"})
    std::unordered_map<std::string, std::string> overrides;
    double tolerance_ppm = 10.0;
    double exploration_tolerance_ppm = 10.0;  ///< Resolved exploration tolerance (from overrides or base tol)
    /// Target PRECURSOR SHARE for ExplorationMetric::RemainingPrecursor (ADR-0048 d.2): the key kept its
    /// name when the quantity changed from a ratio to the CE-0 baseline to the share of the scan's own
    /// signal. 0.1 = one tenth of the scan's signal is still precursor.
    double remaining_precursor_target = 0.1;
    /// ADR-0047 d.6: the overfragmentation rate k2 (per NCE) of the Kinetic Model, by activation name.
    /// AUTHORED and never defaulted -- k2 differs by an order of magnitude between activations and is
    /// unmeasured at MS3 and on the ion trap, so a swept activation without an entry is a load error.
    std::unordered_map<std::string, double> kinetic_k2;

    /// MONITOR SCAN (ADR-0042): a periodic MS1 acquired WHILE THIS LEVEL IS SWEEPING, so the
    /// operator can watch the source. Deconvolved and logged; it selects nothing, excludes nothing,
    /// and no later acquisition decision reads anything it wrote.
    ///
    /// Per level because the two exploration blocks are authored separately and their sweeps differ
    /// in length by an order of magnitude: an MS3 sweep is targets x (points + 2) scans and is the
    /// one that leaves the operator blind, while an MS2 sweep is often over in seconds. Enabling it
    /// on characterization.exploration alone is the intended production shape.
    ///
    /// Off by default, so no committed config emits a monitor scan and no golden moves.
    bool monitor_ms1_enabled = false;
    /// Wall-clock spacing. Config::validate THROWS on <= 0 when enabled: at 0 every drain would mint
    /// another priority-0 MS1 ahead of the sweep and the sweep would never progress.
    double monitor_ms1_interval_ms = 30000.0;
  };

  /// Deconvolution engine parameters
  struct OPENMS_DLLAPI DeconvolutionConfig
  {
    int min_charge = 4;
    int max_charge = 50;
    double min_mass = 500.0;
    double max_mass = 50000.0;
    /// deconvolution.ms3_min_cos: the isotope cosine an MS3 is deconvolved with, at MS level 3 (order 1 of task v20).
    /// MS1 and MS2 keep SpectralDeconvolution's 0.85. In [0.5, 1.0], the range SpectralDeconvolution accepts.
    double ms3_min_cos = 0.5;
    /// deconvolution.mass_offset_start_ppm (ADR-0081): the run mass offset each level starts from. Absent = 0. An
    /// authored MS3 value (0 included) also arms the MS3 fallback vote.
    double mass_offset_start_ms2_ppm = 0.0;
    double mass_offset_start_ms3_ppm = 0.0;
    bool mass_offset_start_ms3_authored = false;
  };

  /// FAIMS configuration values (runtime state lives on FLASHIda)
  struct OPENMS_DLLAPI FAIMSConfig
  {
    std::vector<double> cv_values;
    int max_cv_skip = 0;
    int precursor_threshold = 15;
    bool enabled = false;
  };

  /// Scheduling and timing configuration
  struct OPENMS_DLLAPI SchedulingConfig
  {
    bool cycle_time_enabled = false;
    bool timeout_enabled = false;
    double cycle_time_ms = 60000.0;
    double timeout_ms = 30000.0;
    /// Interval between scheduled AGC prescans. This is the ONLY thing that emits one (ADR-0031):
    /// the drained-queue path used to fabricate a prescan as filler AND reset this timer, so the
    /// authored value only ever bound a run whose queue stayed busy for a whole interval. 1 s is
    /// close to the cadence that filler was actually delivering; it is a domain choice, not a
    /// measured one, and no test run lasts long enough for CI to observe it.
    uint64_t agc_interval_ms = 1000;
  };

  /// Targeting and precursor selection configuration
  struct OPENMS_DLLAPI TargetingConfig
  {
    /// 0=none, 1=inclusion, 2=in_depth, 3=exclusion_masses -- from precursor_selection.targeting.
    /// This comment said "2=exclusive, 3=deep" for a long time, and it was BACKWARDS. Mode 2 loads
    /// `Mass` lines into target_mass_rt_map_ and de-prioritizes them via the tqscore product map;
    /// mode 3 loads `AllMass` lines and hard-skips matches. Two committed configs were named for the
    /// mode they did not set because of this. Trust the parse in Config.cpp and the branches in
    /// PrecursorSelection.cpp, not prose.
    int mode = 0;
    bool strict_inclusion = false;
    double tie_threshold = 0.1;
    double rt_window = 180.0;          ///< retention-time window, SECONDS (ADR-0051)
    /// Orders SPECIES only (Deconvolution.cpp's sortByLevelMetric). Before ADR-0059 it also chose the
    /// anchor charge (best qscore); that is charge_selection's job now.
    /// precursor_selection.log_target_rt_window -- the ida.log targets of inclusion mode (files.target_logs) are targets only
    /// within rt_window of a reference acquisition of their mass (true, the default), or at every retention time (false: the
    /// behaviour from 2025-07-07, "disable rt based exclusion for inclusion", to 2026-10-21; e.g. for references whose gradient
    /// does not match the run).
    bool log_target_rt_window = true;
    /// precursor_selection.log_target_charges -- "any" (the default): an ida.log target is a mass, matched at any charge;
    /// "reference": matched only at a charge the reference acquired it at, and each acquisition uses that charge up for the rest
    /// of the run (charge-state targeting, the behaviour from 2025-07-04 to 2026-10-21).
    bool log_target_reference_charges = false;
    bool consider_all_charges = false;
    /// precursor_selection.charge_selection -- ranks a species' charges (ADR-0059).
    ChargeSelection charge_selection = ChargeSelection::Snr;
    /// How many charge states of a selected precursor one MS2 acquires -- from
    /// precursor_selection.precursor_charges. Decides the isolation GEOMETRY of a single scan
    /// (ADR-0016), and since ADR-0021 it is the only thing that does. Exclusion is mass-keyed.
    ChargeAcquisitionMode precursor_charges = ChargeAcquisitionMode::Single;
    /// precursor_selection.max_charge_states -- an upper bound on the ACQUISITION CHARGE SET
    /// (anchor + notches), 0 = no bound (ADR-0040). It can only LOWER the cap; the hard ceiling
    /// stays MAX_NOTCHES_PER_STAGE + 1, so the 2048-byte ABI is never at risk.
    ///
    /// It exists because `separate` had no bound of its own: it never writes a notch
    /// (ScanCommandQueue.cpp:316 gates that on Multiplexed) yet was clamped by the notch array's
    /// capacity, so a SCAN COUNT was limited by a geometry constant. Measured on the
    /// separate_charges golden: 10 of 18 species sat at exactly 10 charges, 100 of its 135 MS2.
    int max_charge_states = 0;
    /// precursor_selection.min_charge_states -- the minimum number of charges a species must show
    /// to be selected at all (ADR-0040). 1 = no floor, and 1 is the default, so this is inert
    /// unless authored. Under `separate` and `multiplexed` it counts the ACQUISITION CHARGE SET.
    /// Under `single` that set is always one charge, so it counts the charges the species RESOLVES
    /// on the survey (isolatable, at or above snr_threshold and min_precursor_charge, named by the
    /// row when the row names charges), and one charge is still acquired (amended 2026-11-12).
    ///
    /// Refused in admitCandidate, so a species below the floor costs no max_precursors slot.
    /// A SIBLING is exempt: its set is REDUCED by what the species already isolated (ADR-0036),
    /// so the last charge of a split envelope presents size 1 and the floor would refuse exactly
    /// the charge that ADR needed to recover.
    int min_charge_states = 1;
    /// precursor_selection.max_isolation_width -- the widest MS2 isolation window, in Th, for every charge
    /// (ADR-0077). 0 = no cap, the default. A window wider than this (the measured span plus
    /// optimal_window_margin_ per side) is narrowed to it around the span's centre: the anchor, every notch, the
    /// purity a charge is ranked by, an exploration MS2's window and, through the copy buildMS3 takes, an MS3's
    /// stage 0. Negative is refused at load.
    double max_isolation_width = 0.0;
    /// precursor_selection.charge_check (ADR-0078): true, false or a block {min_score, max_dz, min_resolvability}; absent and
    /// false are off, today's behaviour. On, a candidate admitted at its anchor charge has that charge measured from the
    /// isotope spacing of its isolation window on the survey (ChargeCheck.h); a confident change 1..max_dz away swaps it to the
    /// survey's PeakGroup at the measured charge or, under single / separate with no such PeakGroup, remeasures its mass there.
    bool charge_check = false;
    double charge_check_min_score = 0.30;        ///< comb score below which a measurement changes nothing
    int charge_check_max_dz = 3;                 ///< the largest charge change acted on; beyond it, inconsistent
    double charge_check_min_resolvability = 2.5; ///< isotope spacing / FWHM at the anchor charge below which nothing is checked
    // NOTE: there is no hcd_energy here any more. The precursor_selection.HCDEnergy key was deleted
    // (ADR-0014) because its only export, PrecursorSelection::getIsolationWindows(), had zero callers
    // repo-wide. Do not confuse it with ScanCommand::hcd_energy, which is alive and unrelated: that
    // one mirrors stages[0].collision_energy into the log schema and is part of the 2048-byte ABI.
    double qscore_threshold = 0.0;
    double tqscore_threshold = 0.9;
    double snr_threshold = 1.0;
    std::vector<std::string> target_log_files;
    std::string inclusion_list_file;
  };

  /// FLASHTnT tuning, from identification.flashtnt (ADR-0061 d.13). Every default is FLASHTnT's own
  /// (FLASHTnTAlgorithm().getDefaults(), under the name ProteomeSearch::knobNames() gives), except
  /// skip_precursor_inference, which is ADR-0061's choice: an unauthored key behaves as FLASHTnT does.
  /// FLASHIda_LegacyConfig_test pins every default to FLASHTnT and to docs/site/method.schema.json.
  struct OPENMS_DLLAPI FlashTnTSettings
  {
    int min_length = 3;                      ///< tag:min_length
    int max_length = 8;                      ///< tag:max_length
    /// fixed_mod: the authored names (ADR-0067) -- plus "iodoTMT6plex (C)" under quantification.scan ms3/both (ADR-0064,
    /// ADR-0067 d.7) -- passed verbatim to FLASHTnT and to the single-protein
    /// matcher's Tagger and Extender (an empty list as the empty Param list, NOT their declared {""}).
    /// IdentificationConfig::fixed_mods is their table.
    std::vector<std::string> fixed_mod;
    int max_blind_mod_count = 1;             ///< max_blind_mod_count
    double max_mod_mass = 500.0;             ///< max_mod_mass, Da
    std::vector<std::string> var_mod = {"Acetyl (Protein N-term)", "Gln->pyro-Glu (Protein N-term Q)"};  ///< var_mod (FLASHTnT's default since the OpenMS 3.6 FDmerge merge)
    int max_var_mod_count = 3;               ///< max_var_mod_count
    int max_protein_hits = 50;               ///< max_protein_hits
    std::string gapped_tags = "fallback";    ///< gapped_tags: "off" | "fallback" (FLASHTnT's both/only are refused)
    bool terminal_ladders = true;            ///< terminal_ladders
    bool precursor_ladders = true;           ///< precursor_ladders
    bool skip_precursor_inference = true;    ///< ex:skip_precursor_inference. FLASHTnT's is false; true is ADR-0061's
  };

  /// The `identification` section (ADR-0061): which protein reference every MS2 is matched against,
  /// and how. Its PRESENCE is the matching switch: absent, no MS2 is matched and no MS3 is planned.
  /// The `characterization` block nested inside it is parsed into CharacterizationConfig.
  struct OPENMS_DLLAPI IdentificationConfig
  {
    /// identification.reference.sequence -- one inline protein every MS2 is matched against. The
    /// reference is exactly one of `sequence` and `fasta`, non-empty (a load error otherwise), so
    /// with a present section exactly one of the two is non-empty.
    std::string sequence;

    /// identification.reference.fasta -- the path of a FASTA reference, as authored (a relative path
    /// resolves against the process working directory). Empty when the reference is `sequence`.
    std::string fasta;

    /// identification.method (ADR-0049): "flashtnt" (default) | "refine". Case-sensitive; an
    /// unknown value throws.
    AnnotationMethod method = AnnotationMethod::FlashTnT;

    /// identification.refine.* -- the seven Refine knobs. tolerance_ppm is not authored here: it is
    /// filled from levels_[2].tolerance_ppm at parse end, so Refine matches at the MS2 tolerance.
    RefineSettings refine;

    /// Whether identification.refine was authored at all. Only for the load errors: a refine block
    /// under method "flashtnt" is an authored value nobody reads, which Config refuses.
    bool has_refine_block = false;

    /// identification.flashtnt -- the matcher's tagger/extender tuning.
    FlashTnTSettings flashtnt;

    /// The table of flashtnt.fixed_mod (ADR-0067; iodoTMT6plex on C included under quantification.scan ms3/both), built at
    /// load: the residue masses every FLASHIda ladder,
    /// MS3 match and logged ProForma reads. Empty when none is authored and quantification does not read at MS3.
    FixedModifications fixed_mods;

    /// identification.search_threads (ADR-0062 d.1) -- the size of the search pool that matches MS2s
    /// beside the analysis thread. Unauthored: the core count minus two (the acquisition PC also runs
    /// the instrument software), at least 1. Authored: an integer >= 1.
    int search_threads = 1;

    /// identification.threshold (ADR-0061 d.6/d.7) -- the Identification score, on FLASHTnT's scale whatever the
    /// method, at which an MS2 closes its species out of acquisition. Absent (nullopt): identify and log, never
    /// close out. Authored: a finite number > 0, calibrated offline (real time carries no FDR).
    std::optional<double> threshold;

    /// identification.window_scan (ADR-0071) -- every window of a searched 'R' whose search found a proteoform, and of a
    /// completed MS2 sweep one of whose pre-scans did, is read out in its own full MS1 whose scan range is that window
    /// (a Window scan, observed and never acted upon). `true`, or a block (its presence is the switch). Absent, null
    /// or `false`: off.
    bool window_scan = false;

    /// identification.window_scan.margin (ADR-0071 amendment) -- Th added to each side of the window's commanded
    /// bounds. 0 under `true` and when the block leaves it out. Authored: a finite number >= 0.
    double window_scan_margin = 0.0;

    /// ms_settings.window_scan (ADR-0071 amendment) -- the Window scan's own scan config. Absent: the scan takes
    /// ms_settings.ms1's parameters. Present: it is the whole config (ADR-0009, nothing inherited); its range is the
    /// window's, so first_mass / last_mass are refused. Held here because the identification decides the scan.
    std::optional<ScanConfig> window_scan_config;

    /// ms_settings.ms2_rescue (ADR-0068, ADR-0070) -- the rescue set an identification scan that fell short of
    /// `threshold` (no proteoform, or a score below it) buys: one rescue scan per entry, in this order, once per
    /// precursor id. A non-empty list whose presence is the switch; held here because the identification decides it.
    /// Refused without `threshold`, empty, or with two identical entries.
    std::vector<ScanConfig> rescue_scans;

    /// Whether an identification that falls short buys a rescue set.
    bool hasRescue() const { return !rescue_scans.empty(); }

    /// Whether MS2s are matched at all.
    bool enabled() const { return !sequence.empty() || !fasta.empty(); }

    /// The accession of the inline reference (identification.reference.sequence): the literal
    /// "sequence". A match against it carries this as ProteoformMatch::matched_protein (ADR-0061 push 4b).
    static constexpr const char* kSequenceAccession = "sequence";

    /// The protein a reader works in: the one its match, model or context chose (@p chosen), else the
    /// inline reference. A reader with no chosen protein (an unidentified model, ADR-0055; the matcher
    /// before it has identified anything) takes the fallback. While the inline reference is the only
    /// protein, every reader therefore reads exactly `sequence`.
    const std::string& proteinOr(const std::string& chosen) const { return chosen.empty() ? sequence : chosen; }

    /// The accession of that protein: @p chosen if non-empty; else kSequenceAccession when the inline
    /// reference is configured; else "".
    std::string accessionOr(const std::string& chosen) const
    {
      if (!chosen.empty()) return chosen;
      return sequence.empty() ? std::string() : std::string(kSequenceAccession);
    }
  };

  /// The MS3 objective. `Off` is the internal state for "identification.characterization is
  /// absent" (ADR-0061): it is not an authored value any more, and no MS3 is emitted. The on-values
  /// ARE the objectives, so there is no separate enable flag and no way to express "on but with no
  /// objective". Supersedes ADR-0004, which decided there would be no enable flag at all.
  enum class CharacterizationMode
  {
    Off,
    Ambiguity,
    Coverage,
    /// Target every deconvolved mass of the winner MS2 scan, not only the ones that matched a
    /// theoretical fragment (ADR-0023). An unmatched mass is acquired identically and logged
    /// rather than matched.
    Exhaustive,
    /// Target the fragments that discriminate between Refine's candidate paths (ADR-0049). Only
    /// meaningful under identification.method "refine" -- a load error otherwise.
    Discriminating,
    /// Target every mapped fragment that has a bond inside it, strongest first, up to the budget,
    /// with no coverage test (ADR-0052).
    Fragments
  };

  /// Which quantification verdicts buy the identification scan (ADR-0039).
  ///
  /// A CUT POINT on the verdict quality ladder, not a set:
  ///   Differential < NotDifferential < IncompleteChannels < ExtractionFailed
  /// IncompleteChannels and ExtractionFailed are deliberately not separate cut points -- both mean
  /// "no usable quant number" and differ only in why, which quant_verdict already reports.
  ///
  /// This replaces the hardcoded `verdict == Differential` that was the whole of the decision until
  /// ADR-0039. Note what it transitively governs: identification and MS3 targeting are suppressed on a
  /// 'Q' scan and ride the bought 'R', so this enum also decides which species are CHARACTERIZED.
  enum class QuantIdentify
  {
    /// Differential only, subject to `enriched_in`. THE DEFAULT, and exactly ADR-0038's behaviour.
    Differential,
    /// Differential | NotDifferential -- any cleanly measured species.
    Quantified,
    /// Every screened precursor, verdict irrelevant: quantification becomes pure annotation.
    All,
    /// Nothing is ever bought. The run measures and never identifies, which halves the per-precursor
    /// cost and is what a labelled survey wants when identification comes from elsewhere.
    None
  };

  /// Which test turns six reporter channels into differential / not_differential (ADR-0056).
  /// Every test computes the same two numbers -- the geometric fold change and the two-sided Welch
  /// p on the log2 channels -- and differs only in which of them the verdict reads.
  enum class QuantTest
  {
    /// The fold change clears fold_change_threshold in either direction. THE DEFAULT.
    FoldChange,
    /// p <= p_value_threshold.
    Welch,
    /// Both. The offline pipeline's volcano rule.
    WelchAndFoldChange
  };

  /// What a condition empty in every assigned channel, against one measured in every channel, means
  /// (ADR-0056 decision 4). Read BEFORE any test: a test has nothing to compute on one empty side.
  enum class EmptyCondition
  {
    /// The species is present on one side and absent on the other: the strongest result the
    /// experiment can produce (ADR-0038). THE DEFAULT.
    Differential,
    /// A measurement that cannot be tested: incomplete_channels, buys nothing but under identify: all.
    Incomplete
  };

  /// Where a labelled run reads its reporters (ADR-0064). Ms2 is ADR-0038: the 'Q' MS2 screens and buys the
  /// identification scan. Ms3: no screen; the identification scan fires on every selected precursor, and an
  /// identification that closes out a cysteine proteoform buys a quantification MS3 on one labelled fragment.
  /// Both: the Ms2 chain unchanged, and the bought 'R' also buys the quantification MS3.
  enum class QuantScan
  {
    Ms2,  ///< THE DEFAULT, ADR-0038-0057 unchanged
    Ms3,
    Both
  };

  /// How a quantification group's usable members are combined per channel (ADR-0056 decision 5).
  enum class QuantAggregate
  {
    Median,  ///< THE DEFAULT, and the offline pipeline's QUANT_AGG; an even count takes the mean of the middle two
    Mean,
    Sum
  };

  struct OPENMS_DLLAPI CharacterizationConfig
  {
    CharacterizationMode mode = CharacterizationMode::Off;

    /// Kept as a separate field so every existing objective read site (ProteoformTracker.cpp:353
    /// and friends) is untouched. It is derived from `mode` at parse time and is meaningless when
    /// mode == Off, because nothing downstream runs in that case.
    CharacterizationObjective objective = CharacterizationObjective::Ambiguity;

    /// The MS3 budget, and the fragment-charge floor for MS3 targeting. Moved here from
    /// selection_strategy.ms2.{max_targets,min_charge}, which named them one level off their
    /// effect. Projected into levels_[2] so the existing reads (ProteoformTracker.cpp:354,
    /// Exploration.cpp:733/:800) keep working unchanged.
    int max_targets = 3;
    int min_fragment_charge = 0;

    /// Pool floor for characterization.mode == Exhaustive: a deconvolved mass below this (Da) is
    /// not a target. 0 = off, and off is the default deliberately -- the mode does exactly what
    /// its name says until told otherwise.
    ///
    /// NOT inheritable from deconvolution.min_mass: that floor is not applied to MSn output. The
    /// reference config sets min_mass 500 / min_charge 4 and its MS2 spectra still contain 248 Da
    /// and charge-1 species, so this is a genuinely new floor rather than a duplicate of one that
    /// already reaches here.
    double min_target_mass = 0.0;

    /// How many charge states of a target FRAGMENT one MS3 acquires -- from
    /// characterization.fragment_charges. Replaces the bool `ms3_all_charges`, whose two states are
    /// now Single (the fragment's best-MS2 charge) and Separate (one MS3 per observed charge);
    /// Multiplexed co-isolates them into one MS3, which is the free direction because synchronous
    /// precursor selection is one simultaneous waveform rather than N sequential fills.
    ChargeAcquisitionMode fragment_charges = ChargeAcquisitionMode::Single;

    /// characterization.per_proteoform (ADR-0066). Off: every identification plans its own MS3s, as before. On: a
    /// proteoform (accession + region + commanded mass) has ONE live MS3 plan -- a newer identification replaces its
    /// unsent MS3s, a sent MS3 commits its fragment, a sent fragment is re-acquired only at >= 2x its sent intensity,
    /// at most max_targets distinct cleavages per proteoform per run, and only window SNR > 1 candidates.
    bool per_proteoform = false;

    /// characterization.yield_gate (ADR-0069). Unset: no yield gate, every plan exactly as before. Set: every
    /// characterization MS3 plan, governed or not, in every mode, admits a target only when its predicted bond yield
    /// reaches the threshold; a refused target hands its place on.
    std::optional<YieldGateConfig> yield_gate;

    /// characterization.order. Ranked (default): a plan's MS3 are sent in the planner's order. Random: in one
    /// reproducible permutation per dispatch; the plan itself is the same.
    Ms3SendOrder send_order = Ms3SendOrder::Ranked;

    /// characterization.proteins: the proteins a characterization MS3 may be planned for. Empty (the key absent or null):
    /// every protein. Only the plan reads it; MS2, identification, the close-out and the quantification MS3 do not.
    std::vector<std::string> proteins;

    /// Does @p entry of `proteins` name the reference identifier @p identifier? The whole identifier, or the accession
    /// of `db|ACC|NAME`, so `P0A7K2` and `sp|P0A7K2|RL7_ECOLI` both name that protein. Case-sensitive.
    static bool proteinEntryNames(const std::string& entry, const std::string& identifier)
    {
      if (entry == identifier) return true;
      const size_t first = identifier.find('|');
      if (first == std::string::npos) return false;
      const size_t second = identifier.find('|', first + 1);
      return second != std::string::npos && identifier.compare(first + 1, second - first - 1, entry) == 0;
    }

    /// May a characterization MS3 be planned for the protein @p identifier? Always, with no list.
    bool listsProtein(const std::string& identifier) const
    {
      if (proteins.empty()) return true;
      for (const std::string& entry : proteins)
        if (proteinEntryNames(entry, identifier)) return true;
      return false;
    }
  };

  /// Isobaric quantification configuration (ADR-0038).
  ///
  /// The QUANTIFICATION SCAN is `ms_settings.ms2_quant`: rostered once per selected precursor,
  /// labelled `'Q'`, and the only scan whose reporter ions are ever measured. A differential
  /// verdict then BUYS the IDENTIFICATION scan, `ms_settings.ms2`, labelled `'R'` -- which is why
  /// `ms2` leaves the unconditional roster whenever this is enabled.
  ///
  /// The reverse arrangement -- measure the base MS2, buy a "quant follow-up" -- is what shipped
  /// until ADR-0038 and could never work: it screened for reporter ions on a scan whose activation
  /// (ETD, in the only config that enabled the feature) cannot release them, then acquired the HCD
  /// scan that could and never looked at it.
  struct OPENMS_DLLAPI QuantConfig
  {
    /// One of the two experimental conditions the fold change is taken over. Channels are held as
    /// ORDINALS into the selected method's getChannelInformation(), resolved from the authored
    /// names once at load, so no consumer downstream needs the name->m/z table -- and so an
    /// unknown channel name fails at load rather than silently reading the wrong intensity.
    struct Condition
    {
      std::string name;
      std::vector<size_t> channels;
    };

    bool enabled = false;
    /// ADR-0064. Where the reporters are read; see QuantScan. Read only when enabled.
    QuantScan scan = QuantScan::Ms2;
    /// ADR-0064. How many quantification MS3s one identification buys (the most intense eligible labelled
    /// fragments). Read only under scan ms3 / both.
    int ms3_targets = 1;
    /// ADR-0080. Stage-1 windows of every quantification MS3, its anchor included (1-10): the anchor is ADR-0064/0069's
    /// target, the rest the strongest unused labelled (fragment, charge) peaks. 1 = one window, ADR-0064 exactly. Read only
    /// under scan ms3 / both.
    int sps_windows = 1;
    /// ADR-0069. The quantification MS3's own yield gate (its scans use ms_settings.ms3_quant, so its own coefficients).
    /// Unset: no gate. Read only under scan ms3 / both.
    std::optional<YieldGateConfig> ms3_yield_gate;
    /// Enabled and screening at MS2 ('Q' rostered, verdict buys 'R'): scan ms2 or both.
    bool screensAtMs2() const { return enabled && scan != QuantScan::Ms3; }
    /// Enabled and reading reporters at MS3 on a labelled fragment: scan ms3 or both.
    bool readsAtMs3() const { return enabled && scan != QuantScan::Ms2; }
    /// One of the seven isobaric methods OpenMS ships, spelled as
    /// TopDownIsobaricQuantification's own valid strings. `"none"` is deliberately NOT among them:
    /// `enabled` is the switch, so `enabled: true, labelling: "none"` is unwritable.
    std::string labelling = "tmt6plex";
    double reporter_mz_tol = 0.002;
    double fold_change_threshold = 1.4;
    /// ADR-0039. Which verdicts buy `identification_scan`. The default reproduces ADR-0038 exactly.
    QuantIdentify identify = QuantIdentify::Differential;
    /// ADR-0056. Which test decides; both numbers are computed and logged under every test.
    QuantTest test = QuantTest::FoldChange;
    /// ADR-0056. Two-sided Welch p at or below this is a hit (`p <= threshold`, the pipeline's rule).
    double p_value_threshold = 0.05;
    /// ADR-0056. What a wholly empty condition against a fully measured one means.
    EmptyCondition empty_condition = EmptyCondition::Differential;
    /// ADR-0056. Scale each group member to its share of its own assigned reporter signal before
    /// combining, so a bright charge state does not dominate the aggregate.
    bool scan_normalize = true;
    /// ADR-0056. How the usable members of a group are combined per channel.
    QuantAggregate aggregate = QuantAggregate::Median;
    /// ADR-0056. A group decides only when at least this many members are usable (or, when none is,
    /// at least this many are wholly-absent-against-full). Replaces ADR-0040's decision-time read of
    /// precursor_selection.min_charge_states.
    int min_usable_scans = 1;
    /// ADR-0039. Ordinal into `conditions` that a species must be ENRICHED IN for a Differential
    /// verdict to buy the identification scan. `-1` = either direction (the default, and the
    /// symmetric test ADR-0038 shipped). Resolved from the authored CONDITION NAME at load, so no
    /// consumer downstream needs the name table -- the same treatment channel names get.
    ///
    /// Named by condition, NEVER as up/down. fold_change = gmean(conditions[0]) / gmean(conditions[1]),
    /// so "up" would mean *enriched in conditions[0]* -- on method_quant.json, enriched in CONTROL,
    /// the opposite of what anyone writing "up" intends -- and would silently invert the experiment
    /// the moment someone reordered the array.
    ///
    /// ⚠ Consumers must read `Result::condition_means`, NEVER `fold_change`: a wholly-absent
    /// condition is Differential with fold_change == -1.0, a SENTINEL rather than a ratio, so a
    /// `fold_change > threshold` direction test silently drops every species present in one
    /// condition and absent in the other -- the strongest result the experiment can produce.
    int enriched_in = -1;
    /// EXACTLY TWO, and the ARRAY ORDER IS THE RATIO DIRECTION:
    ///   fold_change = gmean(conditions[0]) / gmean(conditions[1])   (geometric means, ADR-0056)
    /// Authored as a JSON array rather than an object because nlohmann's object_t is a std::map,
    /// so an object would sort the two conditions alphabetically and silently decide which is the
    /// numerator -- the same trap Config.cpp already documents for additional_ms2 dispatch order.
    std::vector<Condition> conditions;
    /// Isotope-impurity correction matrix, one entry per channel, Thermo data-sheet spelling.
    /// EMPTY = use the selected method's stock matrix (IsobaricQuantifier's own default, which
    /// corrects impurity and does nothing else because `normalization` defaults false). An
    /// all-zero matrix yields the identity, i.e. correction off.
    std::vector<std::string> correction_matrix;
    /// ADR-0057. Channel normalisation factors, one divisor per channel of `labelling` in
    /// getChannelInformation() order; EMPTY = off. Authored by name as
    /// `quantification.channel_normalization` from a previous run (the offline pipeline's
    /// run-wide channel medians, which a live run cannot compute). Unassigned channels the author
    /// left out hold 1.0. Applied ONLY to what the test reads (log2 values, condition means, fold
    /// change, p) -- emptiness is judged and channels are logged RAW. Not `correction_matrix`,
    /// which is the label lot's isotope impurity.
    std::vector<double> channel_normalization;
    /// `ms_settings.ms2`: the scan a differential verdict buys. In a quant config it is
    /// deliberately NOT on levels_[2].scans -- the quantification scan holds that slot, and that
    /// swap is the whole of ADR-0038.
    ///
    /// Both scan configs below are copied here UNCONDITIONALLY, whatever `enabled` says. Only the
    /// ROSTER decision is conditional. That split is what lets the generated schema reference --
    /// which has every key populated but quantification off -- still assert that ms2_quant's keys
    /// round-trip; tying the copy to `enabled` would have made the only new scan slot in this
    /// schema unreachable from the one fixture whose job is to prove keys reachable.
    ScanConfig identification_scan;
    /// `ms_settings.ms2_quant`: the quantification scan, rostered and measured when enabled.
    ScanConfig quantification_scan;
    /// Whether `ms_settings.ms2_quant` was authored. Distinct from "levels_[2].scans is non-empty",
    /// which stays true when ms2_quant is absent but ms2 is present -- the exact state validate()
    /// has to reject, since it is plain DDA that silently quantifies nothing.
    bool has_quant_scan = false;
    /// Whether `ms_settings.ms2` was authored (ADR-0039). Same reason `has_quant_scan` exists:
    /// `identification_scan` is copied unconditionally and is DEFAULT-CONSTRUCTED when absent, so
    /// its contents cannot answer "was one authored". validate() has to reject that state -- a
    /// quant config with no ms2 builds the bought scan from defaults, which is latent while only a
    /// Differential verdict reaches it and fires on every precursor under `identify: "all"`.
    bool has_identification_scan = false;
    /// ADR-0064. `ms_settings.ms3_quant`: stage 1 of the quantification MS3 (copied unconditionally, as above).
    ScanConfig ms3_quant_scan;
    /// Whether `ms_settings.ms3_quant` was authored.
    bool has_ms3_quant_scan = false;
  };

  /// Where IdaLogger writes its five streams.
  ///
  /// This is the FULLY RESOLVED run folder, not a base directory: the host composes it (base
  /// directory + per-run timestamp) and creates it before constructing the engine. IdaLogger
  /// joins its own fixed basenames onto it and never creates a directory itself.
  ///
  /// EMPTY MEANS OPEN NOTHING, and that is load-bearing -- a config with no "runtime" section
  /// or with "runtime": {} opens no streams at all, which several tests rely on. Note the
  /// authored method.json layer gives "" the OPPOSITE meaning ("." = the working directory);
  /// C# resolves that before emitting, so an empty value never reaches here while logging is
  /// on. See ADR-0015 before collapsing the two meanings into one.
  struct OPENMS_DLLAPI RuntimeConfig
  {
    std::string log_dir;
  };

  /// global.* the engine reads: the method's duration (minutes), for the operator view's identification timeline
  /// (ADR-0065 push 2). 0 = not given; the timeline then spans the retention time so far.
  struct OPENMS_DLLAPI GlobalConfig
  {
    double duration = 0.0;
  };

  /**
   * @brief Owns all configuration parsing and storage for FLASHIda.
   *
   * Constructed from a JSON string (the same format produced by C# Parameter.ToJSON()).
   * Throws std::invalid_argument if the input is not JSON.
   * File-loading code (log file parsing, TSV parsing) stays in FLASHIda.
   */
  class OPENMS_DLLAPI Config
  {
  public:
    /// Construct from JSON configuration string. Throws std::invalid_argument for non-JSON input.
    explicit Config(const std::string& json_str);

    /// Access per-level config; returns default if level is not configured
    const MSLevelConfig& level(int msn_level) const;

    /// Returns true if exploration is enabled at the given MSn level
    bool hasExploration(int msn_level) const;

    /// Returns true if any level has exploration enabled
    bool explorationEnabled() const { return exploration_enabled_; }

    /// Tolerance-ppm list across configured MS levels (ascending level order), for Deconvolution construction
    DoubleList toleranceList() const;

    /// Exploration-tolerance-ppm list across configured MS levels (ascending level order)
    DoubleList explorationToleranceList() const;

    /// Accessors for config sub-sections
    const DeconvolutionConfig& deconvolution() const { return deconv_; }
    const FAIMSConfig& faims() const { return faims_; }
    const SchedulingConfig& scheduling() const { return scheduling_; }
    const TargetingConfig& targeting() const { return targeting_; }
    const QuantConfig& quantification() const { return quant_; }
    const RuntimeConfig& runtime() const { return runtime_; }
    const GlobalConfig& global() const { return global_; }
    const CharacterizationConfig& characterization() const { return characterization_; }
    const IdentificationConfig& identification() const { return identification_; }

    /**
     * @brief The complete set of keys any scan object may carry (ms1, ms2, ms3, additional_ms2 entries).
     *
     * This is schema, not an implementation detail: it is what rejectUnknownKeys validates against
     * and what parseScanConfig reads, and the loader's error message already points users at the
     * generated FlashIDA/test-data/config_schema_reference.json. Exposed so the parity test can
     * assert that the C#-generated reference carries every one of them -- the C# emit set and this
     * list drifting apart is precisely how rf_lens/source_cid/source_cid_scaling/scan_rate became
     * unreachable from method.json while C++ went on parsing them (ADR-0011).
     */
    static const std::set<std::string>& scanKeys();

    /// Validate configuration consistency; throws std::invalid_argument on conflict
    void validate() const;

    /// Access the full levels map (for iteration)
    const std::map<int, MSLevelConfig>& levels() const { return levels_; }

  private:
    /**
     * @brief Derive every level's selection state from characterization.mode, after the whole
     *        document has been parsed.
     *
     * This is the mechanism that makes `mode` the single MS3 switch. It replaces the old
     * selection_strategy block, which let each level's on/off state be set independently and so
     * allowed states the engine cannot actually express (MS3 on with MS2 off, for instance).
     *
     * MUST run after the characterization and precursor_selection parses and BEFORE the
     * deconvolution.tol loop, because that loop sizes itself from levels_.
     *
     * MUST assign all THREE levels. Level 1 is the easy one to forget and the expensive one: with
     * MSLevelConfig::selection now defaulting to None, omitting level 1 leaves it None, and
     * FLASHIda.cpp:168 then short-circuits every MS1 before selection -- the instrument acquires
     * nothing at all, silently.
     */
    void applyCharacterizationMode_(const std::string& rank_by, int max_precursors,
                                    int min_precursor_charge);

    // Scan-name resolution (validating a user-authored name as an identifier, listing what is
    // defined for an error message) lives in
    // Config.cpp's anonymous namespace, NOT here. Those helpers need nlohmann::json in their
    // signatures, and this header deliberately does not know that type exists -- the public
    // constructor takes a `const std::string&` of raw JSON precisely so the JSON library stays an
    // implementation detail. None of them touches member state, so none needs to be a member.

    std::map<int, MSLevelConfig> levels_;
    DeconvolutionConfig deconv_;
    FAIMSConfig faims_;
    SchedulingConfig scheduling_;
    TargetingConfig targeting_;
    IdentificationConfig identification_;
    CharacterizationConfig characterization_;
    QuantConfig quant_;
    RuntimeConfig runtime_;
    GlobalConfig global_;
    bool exploration_enabled_ = false;

    /// Names listed in precursor_selection.additional_scans, kept only so the unreferenced-block
    /// warning can tell a dispatched definition from an orphaned one.
    std::set<std::string> additional_scan_names_;

    static const MSLevelConfig default_level_;
  };

} // namespace OpenMS
