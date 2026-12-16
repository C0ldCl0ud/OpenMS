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

#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/FragmentAnalysis.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MS3FragmentMatcher.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms2Params.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3Registry.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessGate.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/NotchSelection.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Refine.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommand.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/config.h>

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace OpenMS
{

  // Forward declaration: ProteoformTracker uses IdaLogger only by reference (ctor param + logger_ member).
  // Including IdaLogger.h here would form a cycle
  // (IdaLogger.h -> Exploration.h -> ProteoformTracker.h); the full definition is included in
  // ProteoformTracker.cpp instead.
  class IdaLogger;

  /// A single fragment observation, either from MS2 or MS3
  struct FragmentObservation
  {
    uint8_t ms_level = 2;       ///< 2 | 3
    double observed_mass = 0;   ///< MS2 frame (MS3 already converted via equiv/adjusted)
    double measured_mass = 0;    ///< Raw own-scan-frame mass (MS3 = subsequence-frame observed; MS2 == observed == adjusted). observed_mass STAYS the adjusted value.
    double theoretical_mass = 0; ///< MS3: per-scan mod-inclusive equivalent-ion theoretical carried from FragmentMatch. MS2: 0 (no carried theoretical).
    double intensity = 0;
    int source_scan_id = 0;
    Ms2Params params;           ///< For an MS3 obs: the parent MS2's params
    double frag_mz = 0;         ///< Isolation m/z for targeting this fragment in MS3
    int frag_charge = 0;        ///< Charge state for targeting this fragment in MS3
    double iso_width = 0;       ///< PeakGroup m/z span (mz2 - mz1 from getMzRange) for MS3 targeting; floored at 2.0 Th at emission (ScanCommandQueue.cpp)
    FragmentAnalysis::FragmentScores stage1_scores;  ///< Stage-1 scores of the matched peak (for MS3 stage[1] score columns)
    bool includes_ptm = false;   ///< MS3: the matched sub-ion's HONEST PTM verdict (from the FragmentMatch); false for MS2
    bool is_complement_flip = false;  ///< MS3: the equiv ion is the complement of the sub-ion — narrowModifications_ Pass B applies FragmentAnalysis::equivalentCarriesShift to this + includes_ptm
  };

  /// A single MS3 acquisition target the model selected. The executor (Exploration) builds the
  /// MS3 command (single scan or CE sweep) from these descriptors; the tracker only selects.
  struct Ms3Target
  {
    std::string ion_type;       ///< Fragment ion type string (e.g. "b", "y"); first char drives the command
    int ion_index = 0;          ///< Fragment ion index (winner-region frame)
    double frag_mz = 0;         ///< Isolation m/z of the fragment precursor
    int frag_charge = 0;        ///< Charge state of the fragment precursor
    double frag_mass = 0;       ///< Monoisotopic mass of the fragment (MS2 frame) for PeakGroup reconstruction
    double iso_width = 0;       ///< PeakGroup m/z span for the MS3 isolation; floored at 2.0 Th at emission (ScanCommandQueue.cpp)
    Ms2Params stage0_params;    ///< Per-ion best MS2 params -> MS3 stage[0] (ADR-0003)
    FragmentAnalysis::FragmentScores stage1_scores;  ///< Stage-1 fragment scores -> buildMS3 (so MS3 *_s1 columns are real, not 0)
    /// EXTRA co-isolated charge states of THIS SAME fragment, for characterization.fragment_charges
    /// == Multiplexed. Empty in every other mode. The tracker selects them because buildMS3 receives
    /// only scalars and has no access to the model's per-charge observations (ADR-0016).
    std::vector<NotchCandidate> notches;
    /// ADR-0079: the target's W (its largest over its CE variants) when a `model: w` yield gate scored it; -1 otherwise.
    /// Carried to the command (ScanCommand::witness_probability).
    double witness_w = -1.0;
  };

  /// ADR-0080: one (fragment, charge) peak of the SPS pool -- a labelled fragment's single charge state, as
  /// labelledFragmentCharges builds it, with the MS2 intensity it is ranked by and the labelled residues it carries.
  struct SpsPeak
  {
    Ms3Target target;                ///< single-charge target (ion, index, m/z, charge, width, stage-1 scores)
    double intensity = 0;            ///< this charge's MS2 intensity (FragmentObservation::intensity)
    std::vector<int> cys_positions;  ///< 1-based positions of the labelled residue in proteoform_sequence it spans
  };

  /// Key identifying a fragment ion: (ion_type, ion_index)
  using FragmentKey = std::pair<std::string, int>;

  /// Hash for FragmentKey so it can be used as an unordered_map key
  struct FragmentKeyHash
  {
    std::size_t operator()(const FragmentKey& k) const noexcept
    {
      std::size_t h1 = std::hash<std::string>{}(k.first);
      std::size_t h2 = std::hash<int>{}(k.second);
      return h1 ^ (h2 * 2654435761ULL + 0x9e3779b9ULL + (h1 << 6) + (h1 >> 2));
    }
  };

  /// Accumulated observations and coverage for a single fragment ion across all scans
  struct MappedFragment
  {
    std::string ion_type;
    int ion_index = 0;
    bool is_prefix = false;
    int cover_start = 0, cover_end = 0;    ///< 1-based inclusive, proteoform frame
    double theoretical_mass = 0;
    std::optional<FragmentObservation> best_ms2, best_ms3;
    std::unordered_map<int, FragmentObservation> ms2_by_charge;  ///< Best (highest-intensity) MS2 obs per charge state (drives characterization.fragment_charges: separate/multiplexed)
    int n_ms2 = 0, n_ms3 = 0;
  };

  /// A detected or candidate modification with localization support bounds
  struct ModificationState
  {
    double mass_shift = 0;
    int candidate_start = 0, candidate_end = 0;   ///< start==end => localized
    double support_lower = 0, support_upper = 0;
  };

  /// One deconvolved charge state of a fragment PeakGroup: exactly what a per-charge
  /// FragmentObservation or a co-isolation notch needs, computed the same way the representative
  /// charge's fields are.
  struct ChargeRecord
  {
    int charge = 0;
    double mz = 0;         ///< Isolation centre m/z: (mz1+mz2)/2 from PeakGroup::getMzRange(charge)
    double iso_width = 0;  ///< mz2 - mz1
    double intensity = 0;  ///< PeakGroup::getChargeIntensity(charge)
    FragmentAnalysis::FragmentScores stage1_scores;  ///< FragmentScores::fromPeakGroup(pg, charge)
  };

  /// Richer per-peak record so mapScanOntoModel_ can recover mz and charge for MS3 targeting
  struct PeakRecord
  {
    double mono_mass = 0;
    double mz = 0;         ///< Isolation centre m/z: (mz1+mz2)/2 from PeakGroup::getMzRange(charge)
    int charge = 0;        ///< getMaxIntensityAbsCharge() — same charge used for mz derivation
    double intensity = 0;
    double iso_width = 0;  ///< Isolation-window span (mz2 - mz1) — matches the direct MS3 path's wend-wstart
    FragmentAnalysis::FragmentScores stage1_scores;  ///< Stage-1 (fragment) deconvolution scores for MS3 (FragmentScores::fromPeakGroup)

    /// The fragment's FULL charge envelope, not just the representative charge above.
    ///
    /// Without this, characterization.fragment_charges was inert in both its on-values: a fragment
    /// matched exactly one PeakRecord, so ms2_by_charge could only ever hold one entry, so
    /// "separate" emitted one target and "multiplexed" selected zero notches — while the parent MS2
    /// spectrum genuinely resolved ~38% of its fragment PeakGroups at two or more charges. Ungated
    /// and unranked here on purpose: selectNotches owns the SNR gate and the intensity order.
    std::vector<ChargeRecord> by_charge;

    /// PeakGroup::getIntensity() -- the group's summed intensity, which is what runRefineMatching_ hands Refine's
    /// Assemble. Refine::discriminating ranks its masses by it, so the tracker rebuilds that list with the SAME numbers
    /// (intensity above is the representative charge's, a different quantity). APPEND-ONLY position.
    double group_intensity = 0;
  };

  /// A deconvolved scan awaiting integration into a ProteoformModel
  struct PendingScan
  {
    int scan_id = 0;
    uint8_t ms_level = 2;
    Ms2Params params;
    std::vector<PeakRecord> peaks;   ///< One entry per deconvolved PeakGroup
    FragmentAnalysis::ProteoformMatch match;
    double id_score = -1;
    /// identification.method refine only: the scan's deconvolved spectrum, so finalizeMS2 can hand the winner's to
    /// the model for the MS3 re-dispatch after the discriminating round (ADR-0049). Null under flashtnt -- no copy.
    std::shared_ptr<const DeconvolvedSpectrum> spectrum;
    /// identification.method refine only: the command that acquired this scan, so finalizeMS2 can hand the winner's
    /// to the model for that re-dispatch -- its isolation and stage-0 energy, not the first fed scan's. Null under flashtnt.
    std::shared_ptr<const ScanCommand> cmd;
  };

  /// One discriminating mass of characterization.mode discriminating (ADR-0049): a mass Refine's two best candidate
  /// paths explain differently, and what its MS3 scans said about it.
  struct DiscriminatingRecord
  {
    Refine::Discriminating target;         ///< mass, intensity, ion_a, ion_b
    int peak_index = -1;                   ///< into m.winner_peaks (matched by mono mass at finalize); -1 = no peak
    bool dispatched = false, returned = false;
    bool fits_a = false, fits_b = false;   ///< pooled: true once ANY scan's pieces fit
    int scans = 0;                         ///< MS3 scans returned for this mass
  };

  /// Refine's candidate record on the model (identification.method refine), and the discriminating round.
  struct RefineState
  {
    std::shared_ptr<const RefineCandidates> candidates;   ///< from the winner match
    std::vector<DiscriminatingRecord> records;            ///< intensity-desc, built at finalize; empty with one total
    bool decided = false;                                 ///< the round's decision has fired
    int winner_candidate = 0;                             ///< 0 = best total, 1 = second (after a flip)
  };

  /// Per-precursor accumulated state: fragments, modifications, pending scans
  struct ProteoformModel
  {
    /// Model key = the per-MS1-selection precursor_id (one MS1 selection -> one charge state).
    /// Replaces the former nominal-mass key so a fragment can never out-charge its precursor.
    int precursor_id = 0;
    bool finalized = false;
    std::string proteoform_sequence;
    /// The accession of the protein the winner MS2 match chose (ADR-0061 push 4b), copied with
    /// proteoform_sequence at finalize. Empty while unidentified.
    std::string matched_protein;
    int region_start = -1, region_end = -1;
    double identification_score = -1;
    int winner_scan_id = 0;

    /// The winner MS2 scan's RAW deconvolved peaks, and the parameters it was acquired under, copied
    /// at finalize (ADR-0023). The target pool for characterization.mode == Exhaustive.
    ///
    /// `fragments` cannot serve: it is keyed by theoretical ion, so it holds nothing at all about the
    /// masses that matched no ion -- which are the majority of a real MS2 (117 deconvolved, 44 mapped
    /// in the reference cytC scan) and precisely what this mode fragments.
    ///
    /// A COPY, owned by the model, so the pool's lifetime is the model's. Reading the winner back out
    /// of a scan container at plan time would instead make this mode's correctness depend on another
    /// feature's retention policy, and plan nothing the moment that policy changed.
    ///
    /// Empty until finalizeMS2 picks a winner. An unidentified Precursor gets one only when the caller
    /// names its winner scan (ADR-0055: exhaustive plans from the scan the MS2 decision chose); the model
    /// then carries these two fields and nothing else -- no sequence, no fragments, no pooled row.
    std::vector<PeakRecord> winner_peaks;
    Ms2Params winner_params;
    /// identification.method refine only: the winner MS2 scan's deconvolved spectrum (from its PendingScan), which the
    /// MS3 return path re-dispatches from once the discriminating round has decided (ADR-0049). Null under flashtnt.
    std::shared_ptr<const DeconvolvedSpectrum> winner_spectrum;
    /// identification.method refine only: the winner MS2 scan's own command (from its PendingScan). The re-dispatch
    /// replays it as stage 0; ms2_ctx cannot serve, being the FIRST fed scan's context, which under MS2 exploration,
    /// additional_scans or separate charges is another scan's isolation and energy. Null under flashtnt.
    std::shared_ptr<const ScanCommand> winner_cmd;
    int update_index = 0;
    std::vector<PendingScan> pending;
    std::vector<ModificationState> modifications;
    std::unordered_map<FragmentKey, MappedFragment, FragmentKeyHash> fragments;
    ScanCommand ms2_ctx;        ///< MS2 command context for buildMS3 (captured once from the first feedScan)
    bool has_ms2_ctx = false;   ///< True once ms2_ctx has been set

    /// C: per-non-winner-scan re-matched identification, keyed by scan_id. Populated in mapNonWinnerMs2_ ONLY
    /// for a non-winner scan whose OWN FLASHTnT match was empty but whose masses matched the WINNER ladder
    /// (so it folds into the pool yet has no self-ID row). Holds the winner proteoform + those re-matched
    /// fragments. Rebuilt each finalize. Consumed by Exploration to emit that contributor's identification row.
    std::unordered_map<int, FragmentAnalysis::ProteoformMatch> rematched_nonwinner_;

    /// Cumulative set of every scan fed to this model (MS2 variants + each MS3 fold). Never drops a
    /// scan when its observation is later superseded -> the emitted contributing_scan_ids is monotone.
    std::set<int> contributing_scan_ids;

    /// Nominal masses already dispatched as exhaustive MS3 targets for this Precursor (ADR-0023 d7).
    ///
    /// Per-Precursor and monotone. Nominal-mass keyed -- the same key exclusion and Precursor identity
    /// already use -- so "we have fragmented this species" means one thing engine-wide.
    ///
    /// Dispatched-but-never-returned counts as DONE, deliberately: a target with no record that it was
    /// tried is re-dispatched forever.
    ///
    /// Unused by ambiguity/coverage, whose pools shrink as evidence arrives (a localized mod leaves
    /// the ambiguous list; a witnessed bond leaves the uncovered set), and by fragments, whose pool
    /// does not -- a re-plan of the same model returns the same fragments (ADR-0052). Exhaustive has
    /// no such feedback either, and there this set IS its termination condition.
    std::set<int> dispatched_nominal_masses;

    /// identification.method refine only: the winner match's candidate record and the discriminating round
    /// (ADR-0049). Set at finalize from the winner's ProteoformMatch::refine; empty under flashtnt.
    std::optional<RefineState> refine;

    /// Fraction of proteoform residues covered by at least one fragment observation [0,1]
    double coveragePct() const;

    /// Union of all MS2-frame observed masses across MS2 and MS3 observations
    std::vector<double> combinedMs2FrameMasses() const;
  };

  /// What a governed MS3 plan is admitted against (ADR-0066, identification.characterization.per_proteoform): the
  /// proteoform's sent fragments, the dispatching MS2's spectrum and the per-run cleavage cap. planNextScans applies it
  /// per charge where the pools are built -- an isolatable charge (m/z > 0, |z| >= charge_floor), a window SNR above
  /// snr_min over the dispatching MS2 in the window buildMS3 commands (max(iso_width, 2.0) Th, so the planning number
  /// IS the later ScanCommand::window_snr), and ms3Admits -- and a fragment with no such charge never enters a pool.
  /// Null: no gate, today's plan exactly.
  ///
  /// ADR-0069 adds the yield gate: with `yield` set, a target walks its admitted charges strongest first and is admitted
  /// on the first whose predicted bond yield (from `ms_ctx`, the charge's stage-1 scores and the ion index) reaches the
  /// threshold -- after every test above, and before the target takes a budget place or a cleavage slot, so a refused
  /// target hands its place on. An ungoverned plan with the yield gate on is handed a gate with no snapshot and no
  /// spectrum: it gains the isolatable and charge-floor tests in the walk, and nothing else.
  struct Ms3PlanGate
  {
    const Ms3RegistrySnapshot* snapshot = nullptr;   ///< the proteoform's sent fragments (null: nothing sent)
    const MSSpectrum* spectrum = nullptr;            ///< the dispatching MS2's original spectrum (null: no SNR test)
    int charge_floor = 0;                            ///< characterization.min_fragment_charge (0: none)
    double snr_min = 1.0;                            ///< a charge's window SNR must be strictly above this
    int max_targets = 0;                             ///< distinct cleavages per proteoform per run
    const YieldGateConfig* yield = nullptr;          ///< ADR-0069 characterization.yield_gate (null: no yield test)
    const ScanCommand* ms_ctx = nullptr;             ///< ADR-0069 the dispatching MS2 command: stage 0 of every MS3
    /// ADR-0076: with `yield->model == W`, the plan's W gate. The walk scores each charge at the plan's running rank
    /// (MS3 admitted so far + 1), records every verdict, and advances the rank only for a target that takes its place.
    WitnessGate* witness = nullptr;
  };

  /**
   * @brief Per-precursor proteoform tracking model for the FLASHIda characterization feature.
   *
   * Accumulates fragment observations from MS2 and MS3 scans belonging to the same
   * precursor_id (one MS1 selection), maps them onto a ProteoformModel, narrows modification
   * localization, and plans the next acquisition scans per characterization.mode -- resolve
   * ambiguity, extend coverage, every mapped fragment, every deconvolved mass, or Refine's
   * discriminating masses.
   *
   * Key design principle: ProteoformTracker returns commands, never pushes them.
   * The caller (orchestrator) enqueues.
   */
  class OPENMS_DLLAPI ProteoformTracker
  {
  public:
    /// What one pooled_identification.tsv row carries for the operator view (ADR-0065: the board shows what the logs
    /// carry). Copied from the row just written; a plain struct because IdaLogger is only forward-declared here.
    struct PooledUpdate
    {
      int precursor_id = 0;
      int nominal_mass = 0;
      std::string trigger;           ///< "MS2", "MS3-DECIDE", or the folded MS3 ion (e.g. "b39")
      std::string trigger_scan_id;
      double coverage = 0.0;         ///< coverage_pct: Pooled coverage, a fraction
    };

    /// Construct with references to the shared Config and IdaLogger
    ProteoformTracker(const Config& cfg, IdaLogger& logger);

    /// Called with every pooled row right after it is written; null (the default) calls nothing. Runs on the thread
    /// that wrote the row, under analysis_mutex_ in the engine.
    void setPooledObserver(std::function<void(const PooledUpdate&)> observer) { pooled_observer_ = std::move(observer); }

    /**
     * @brief Integrate a new deconvolved scan into the model for @p precursor_id.
     *
     * @p precursor_id is the per-MS1-selection identity (assigned at MS1, carried by all of the
     * precursor's MS2/exploration/MS3 scans). Creates the model entry on first call. Appends a
     * PendingScan to pending, then triggers mapScanOntoModel_ + narrowModifications_ (skeleton: no-ops).
     */
    void feedScan(int precursor_id, uint8_t ms_level, const Ms2Params& params, int scan_id,
                  const DeconvolvedSpectrum& deconv,
                  const FragmentAnalysis::ProteoformMatch& match, double id_score,
                  const ScanCommand& ms2_ctx);

    /// Mark the model for @p precursor_id as finalized (no further scans expected).
    /// @p unidentified_winner_scan_id is read ONLY when no staged scan identified: the staged scan with that
    /// id becomes the winner scan (winner_peaks/winner_params) of a model that stays unidentified (ADR-0055).
    void finalizeMS2(int precursor_id, std::optional<int> unidentified_winner_scan_id = std::nullopt);

    /// Additively fold one already-staged MS3 scan into the EXISTING finalized model (no winner re-pick,
    /// no fragments reset), re-narrow, and emit one pooled trajectory row tagged with the driving fragment
    /// ion and scan. Caller stages the MS3 scan via feedScan(ms_level=3, ...) first.
    void foldMs3(int precursor_id, const std::string& trigger_ion, const std::string& trigger_scan_id);

    /**
     * @brief Plan the next MS3 acquisition targets for @p precursor_id.
     *
     * Inspects the current ProteoformModel and returns a list of MS3 targets (descriptors,
     * not commands) the executor (Exploration) builds and dispatches. The model is the
     * dispatch authority (ADR-0002); it selects WHICH fragments to characterize, ordered by
     * the configured CharacterizationObjective (Ambiguity | Coverage | Fragments), bounded by the
     * MS3 budget, deduped, and skipping any fragment with no best-MS2 observation and any
     * full-length ion (b_L / y_L -- the precursor, not a fragment; ADR-0052). Returns empty
     * if there is no identified model, no MS2 context, or no MS3 config.
     */
    /// Exhaustive forks to planExhaustive_ instead: its pool is the winner MS2 scan's raw deconvolved
    /// masses rather than the mapped-fragment table (ADR-0023).
    ///
    /// @p gate (ADR-0066): a governed plan. Each pool keeps only the fragments with an admitted charge, the strongest
    /// admitted charge anchors a target and the notches come from the admitted charges only; a cleavage the proteoform
    /// never sent takes one of gate->max_targets - |sent| slots, and once they are used a new cleavage is skipped (its
    /// slot passes to the next candidate). A skipped or refused exhaustive / discriminating mass is not stamped and its
    /// record not dispatched. nullptr: byte-identical to the plan without the argument.
    std::vector<Ms3Target> planNextScans(int precursor_id, const Ms3PlanGate* gate = nullptr);

    /// ADR-0073. The interleaved send order of one plan. Targets are indexed in ranked order (0 = sent first under
    /// "ranked"). @p groups_of[i]: the groups target i belongs to, as indices into @p served. @p served[g]: the
    /// fragments already sent for group g. @p counted[i]: target i is already among them, so sending it again serves
    /// nobody (empty = none). Returns the ranked indices in send order.
    ///
    /// Each turn takes the target whose least-served group has the lowest count, the higher-ranked on a tie: the next
    /// target of the group served least so far, and of the group whose next target ranks higher when groups are tied.
    /// A target counts for every one of its groups. A target in no group goes after every grouped one.
    static std::vector<size_t> interleavedOrder(const std::vector<std::vector<int>>& groups_of, std::vector<int> served,
                                                const std::vector<bool>& counted = {});

    /// What withdrawMs3 left the model with.
    enum class Ms3Withdrawal
    {
      Nothing,        ///< nothing to decide
      RoundComplete   ///< the discriminating round is complete: every dispatched record has returned
    };

    /// Give back what @p items -- unsent MS3s of @p precursor_id's governed plans, withdrawn, reconciled away or
    /// expired (ADR-0066) -- took at plan time: an exhaustive / discriminating nominal leaves dispatched_nominal_masses,
    /// and an undecided discriminating round's record (the nearest within the level-2 tolerance of the item's
    /// fragment_mass, as recordDiscriminatingScan finds it) is no longer dispatched, so either can be planned again.
    /// An item whose (precursor_id, nominal) is in @p committed_owner_nominals keeps both: a sibling of it went out.
    /// RoundComplete when a record was un-dispatched and every record still dispatched has returned.
    Ms3Withdrawal withdrawMs3(int precursor_id, const std::vector<Ms3PlanItem>& items,
                              const std::set<std::pair<int, int>>& committed_owner_nominals);

    /// The cleavage an MS3 target acquires (ADR-0066), the key of the registry's sent fragments and of the cleavage
    /// cap: (ion type, ion index), or ("u", its nominal mass) for an unassigned raw mass (exhaustive 'u', a
    /// discriminating mass with no ion of the best path).
    static Ms3Cleavage ms3CleavageOf(const Ms3Target& target);

    /// ADR-0064: the labelled fragments of the model for @p precursor_id -- every mapped fragment, of any ion type, with
    /// a best-MS2 observation, shorter than the region (never the full-length ion: it is the precursor) and spanning at
    /// least one @p residue -- as single-charge Ms3Targets from best_ms2, most intense first. Empty with no identified
    /// model. @p has_residue (optional) receives whether the model's region contains @p residue at all.
    std::vector<Ms3Target> labelledFragments(int precursor_id, char residue, bool* has_residue = nullptr) const;

    /// ADR-0069: every isolatable charge of the mapped fragment (@p ion_type, @p ion_index) of @p precursor_id's model,
    /// strongest MS2 intensity first, each as a single-charge Ms3Target built as labelledFragments builds best_ms2's
    /// (best_ms2 first on a tie). The quantification MS3's yield walk. Empty if the model or the fragment is unknown.
    std::vector<Ms3Target> labelledFragmentCharges(int precursor_id, const std::string& ion_type, int ion_index) const;

    /// ADR-0080: the SPS pool before its per-charge tests -- every isolatable charge of every labelled fragment
    /// (labelledFragments' rule, labelledFragmentCharges' targets), one SpsPeak each, ranked by MS2 intensity, then
    /// ion type, ion index and charge (never hash order). Empty with no identified model.
    std::vector<SpsPeak> labelledPeaks(int precursor_id, char residue) const;

    /// MS3 return under refine: pool pieces for the record whose mass matches @p fragment_mass; returns true when the
    /// round is complete (every dispatched record returned) and the decision has not fired yet.
    bool recordDiscriminatingScan(int precursor_id, double fragment_mass, const DeconvolvedSpectrum& ms3,
                                  double run_offset_ppm, double tight_ppm);

    /// Recount, decide, re-seed on a flip, emit the pooled row, log [MS3-DECIDE]. Returns whether the model flipped.
    bool decideRefine(int precursor_id);

    /// Return a pointer to the model for @p precursor_id, or nullptr if absent.
    const ProteoformModel* getModel(int precursor_id) const;

    /// Engine build 1: the ambiguous modification states (indices into the model's modifications) that the mapped
    /// fragment (@p ion_type, @p ion_index) contains -- the ranges an MS3 of it can narrow. Empty when the model, the
    /// fragment or an ambiguous state is missing. The containment test is the ambiguity plan's own (fragmentContains).
    std::vector<size_t> ambiguousModsContainedBy(int precursor_id, const std::string& ion_type, int ion_index) const;

    /// C: the winner-re-matched identification for a NON-WINNER scan (empty own match) whose masses matched
    /// the winner ladder — winner proteoform + the re-matched fragments. nullptr if the model/scan is absent,
    /// the scan self-identified, or no mass re-matched. Populated by finalizeMS2 (mapNonWinnerMs2_); read by
    /// Exploration to emit that contributor's identification.tsv row (flash_extender_score = -1).
    const FragmentAnalysis::ProteoformMatch* getRematchedNonWinnerMatch(int precursor_id, int scan_id) const;

    /// Build an MS3FragmentMatcher::ProteoformContext from the LIVE winner model for @p precursor_id
    /// (winner region + ALL current modifications, localized and ambiguous). Returns an empty
    /// context (region -1/-1, no PTMs) if there is no finalized, non-empty winner -> MS3 then matches
    /// nothing. Lets MS3 scoring run against the winner proteoform instead of the triggering scan's
    /// context (ADR-0002: the tracker is the identification authority).
    MS3FragmentMatcher::ProteoformContext buildWinnerProteoformContext(int precursor_id) const;

    // --- Identification entry points (#46) ---------------------------------------------------------------
    // The tracker is the single place identification calls are made. These are thin STATIC forwarders (they
    // take the caller's FragmentAnalysis& because they also run in const helpers and with a null tracker);
    // they change nothing about the matching itself, so results are byte-identical to the direct calls.

    /// MS2 exploration scoring: forward to FragmentAnalysis::getTopFragmentMatches (see computeFragmentMatch_).
    /// @p searched: the proteome search's answer for a searched MS2 (ADR-0061 push 4c), forwarded to the matcher.
    static int identifyExplorationFragments(FragmentAnalysis& frag, const std::string& protein_sequence, int n,
                                            double* masses, double* qscores, int* charges,
                                            double* window_starts, double* window_ends,
                                            char* ion_types, int* fragment_indices,
                                            DeconvolvedSpectrum& stored_ms2,
                                            FragmentAnalysis::ProteoformMatch& result,
                                            const std::string& fragmentation_method,
                                            double tolerance_ppm,
                                            FragmentAnalysis::FragmentScores* frag_scores = nullptr,
                                            const FragmentAnalysis::SearchedPrSM* searched = nullptr);

    /// Next-level target selection: the metric->matcher switch, moved verbatim from initiateNextLevel.
    /// @p searched: as identifyExplorationFragments', forwarded to whichever matcher the metric selects.
    static int selectNextLevelTargets(FragmentAnalysis& frag, SelectionMetric selection,
                                      const std::string& protein_sequence, int n,
                                      double* masses, double* qscores, int* charges,
                                      double* window_starts, double* window_ends,
                                      char* ion_types, int* fragment_indices,
                                      DeconvolvedSpectrum& stored_ms2,
                                      FragmentAnalysis::ProteoformMatch& result,
                                      const std::string& fragmentation_method,
                                      double tolerance_ppm,
                                      FragmentAnalysis::FragmentScores* frag_scores,
                                      const FragmentAnalysis::SearchedPrSM* searched = nullptr);

    /// MS3 calibrated batch/single scoring: forward to MS3FragmentMatcher::calibrateAndScore.
    static std::vector<double> scoreCalibratedVariants(
        const std::vector<const DeconvolvedSpectrum*>& variant_spectra, const std::string& protein_sequence,
        const MS3FragmentMatcher::ProteoformContext& ctx, char fragment_ion_type, int fragment_ion_index,
        double run_offset_ppm, double tight_tolerance_ppm,
        std::vector<FragmentAnalysis::ProteoformMatch>* detailed_results = nullptr,
        const FixedModifications& fixed_mods = FixedModifications::none(),
        std::vector<MS3FragmentMatcher::OffsetEvidence>* evidence = nullptr);

  private:
    /// Map all observations in @p scan onto @p mdl's fragments map (skeleton: no-op).
    void mapScanOntoModel_(ProteoformModel& mdl, const PendingScan& scan);

    /// Re-match a NON-winner MS2 scan's raw deconvolved masses (@p scan.peaks) against the winner
    /// theoretical ladder and deposit the winner-consistent matches as best_ms2 observations. A mass
    /// maps only if it uniquely lands on one winner ion (base, or base+shift for a bracketed
    /// ambiguous mod) within per-level tolerance; ambiguous double-matches are dropped, ties across
    /// distinct ions resolve by closest ppm. Winner region resolved to [ws, we), L = we - ws.
    void mapNonWinnerMs2_(ProteoformModel& mdl, const PendingScan& scan, int ws, int L);

    /// Upsert one FragmentObservation into @p mdl.fragments at (@p ion_type, @p winner_idx): create
    /// the MappedFragment if needed, set coverage in the winner frame (L = winner-region residues),
    /// and update the per-level best (max-intensity) observation. Shared by the winner/MS3 pool path
    /// and the non-winner re-match path.
    ///
    /// @p envelope, when given, is the matched PeakGroup's full charge envelope: ms2_by_charge is then
    /// filled from every charge rather than from @p obs's representative one, which is what makes
    /// characterization.fragment_charges functional. nullptr keeps the single-charge behaviour, which
    /// is correct for MS3-sourced observations (no MS1-style envelope to speak of).
    void upsertMappedObservation_(ProteoformModel& mdl, const std::string& ion_type, bool is_prefix,
                                  int winner_idx, int L, const FragmentObservation& obs,
                                  const std::vector<ChargeRecord>* envelope = nullptr);

    /// Update ModificationState entries in @p mdl based on current fragment coverage (skeleton: no-op).
    void narrowModifications_(ProteoformModel& mdl);

    /// Emit a log/TSV row for the current state of @p mdl (skeleton: no-op).
    void emitPooledIDRow(const ProteoformModel& m, const std::string& trigger, const std::string& trigger_scan_id);

    /// Produce ALIGNED per-fragment lists in stable FragmentKey order (no mass-sort). For each present
    /// observation (best_ms2 then best_ms3 per key), pushes one entry into each output vector in lockstep:
    /// ions (ion_type+index label, e.g. "b22"), measured (raw own-scan-frame mass), adjusted
    /// (MS2-frame, == observed_mass), theoretical, diff_da, diff_ppm. diff_da/ppm guarded to 0 when
    /// theoretical==0 (a fragment with no matched theoretical).
    void alignedCombinedLists_(const ProteoformModel& m,
                               std::vector<std::string>& ions,
                               std::vector<double>& measured, std::vector<double>& adjusted,
                               std::vector<double>& theoretical, std::vector<double>& diff_da,
                               std::vector<double>& diff_ppm) const;

    /**
     * @brief The CharacterizationObjective::Exhaustive branch of planNextScans (ADR-0023).
     *
     * Pool = the winner MS2 scan's raw PeakRecords, not @p m.fragments: a mass that also matched a
     * theoretical fragment keeps that fragment's ion_type/ion_index and is acquired and matched
     * exactly as today; a mass that did not is labelled 'u'/0, acquired identically, and logged
     * rather than matched.
     *
     * MUTATES @p m: every emitted target's nominal mass is stamped into dispatched_nominal_masses,
     * which is what terminates the mode (the pool itself never shrinks). The stamp happens strictly
     * AFTER every pool filter, because min_fragment_charge and the unisolatable test are re-applied
     * downstream in Exploration once this has already returned (ADR-0023 D-d).
     *
     * @p budget is the same level(2).max_targets the other objectives use, and counts SPECIES, not
     * emitted targets -- characterization.fragment_charges may fan one species out into several
     * scans (ADR-0016).
     *
     * @p gate: planNextScans' (ADR-0066), applied per charge at the pool and as the cleavage cap at the emit.
     */
    std::vector<Ms3Target> planExhaustive_(ProteoformModel& m, int precursor_id, int budget, const Ms3PlanGate* gate);

    /**
     * @brief The CharacterizationObjective::Discriminating branch of planNextScans (ADR-0049).
     *
     * Pool = the RefineState records not yet dispatched whose nominal mass is not in dispatched_nominal_masses; up to
     * @p budget of them (species, as in planExhaustive_), intensity-desc. MUTATES @p m: marks each emitted record
     * dispatched and stamps its nominal mass. @p gate: as planExhaustive_'s.
     */
    std::vector<Ms3Target> planDiscriminating_(ProteoformModel& m, int precursor_id, int budget, const Ms3PlanGate* gate);

    /// ADR-0073. Reorders the ranked plan @p targets into the interleaved send order (interleavedOrder). The groups are
    /// the two termini (a/b/c, x/y/z), or under @p obj Ambiguity the ambiguous modifications of @p m, a fragment
    /// belonging to every one it contains. @p ws, @p L: the region frame of planNextScans. @p snap (a governed plan,
    /// else null): the counts start from the proteoform's sent cleavages, each tested against the same groups from its
    /// key alone (it need not be a fragment of this identification), and a target among them does not count again.
    void interleaveTargets_(std::vector<const MappedFragment*>& targets, const ProteoformModel& m,
                            CharacterizationObjective obj, int ws, int L, const Ms3RegistrySnapshot* snap) const;

    /// The emit step planExhaustive_ and planDiscriminating_ share: the MS3 target(s) of ONE raw winner-scan mass @p pr
    /// labelled (@p ion_type, @p ion_index), with characterization.fragment_charges' handling (single: one target;
    /// separate: one per SNR-positive charge; multiplexed: one target carrying the rest as notches) and stage[0] =
    /// m.winner_params. Appends to @p out. @p mode_name only labels selectNotches' diagnostics.
    /// @p charges (a governed plan, ADR-0066): the mass's admitted charges, strongest first -- the first anchors and the
    /// notches come from these only. nullptr: the peak's representative charge and its whole envelope, as before.
    /// @p acquire (ADR-0069, the yield gate on): the admitted charges the yield gate also admitted, strongest first --
    /// the first anchors and separate acquires only these, while multiplexed notches still come from @p charges.
    /// nullptr: @p charges anchors and separate acquires from it, as before.
    void emitRawMassTarget_(const ProteoformModel& m, const PeakRecord& pr, const std::string& ion_type, int ion_index,
                            const char* mode_name, std::vector<Ms3Target>& out,
                            const std::vector<ChargeRecord>* charges = nullptr,
                            const std::vector<ChargeRecord>* acquire = nullptr) const;

    const Config& config_;
    IdaLogger& logger_;
    std::function<void(const PooledUpdate&)> pooled_observer_;   ///< setPooledObserver; null = none

    /// Active models keyed by precursor_id (per-MS1-selection identity; one selection -> one charge)
    std::unordered_map<int, ProteoformModel> models_;
  };

} // namespace OpenMS
