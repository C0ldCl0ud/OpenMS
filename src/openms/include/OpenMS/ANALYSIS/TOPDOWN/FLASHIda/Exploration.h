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
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Deconvolution.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/FragmentAnalysis.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/KineticModel.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MassOffset.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MS3FragmentMatcher.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessGate.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/NotchSelection.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ProteoformTracker.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommand.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>

#include <cstdint>
#include <map>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMS
{

  /**
   * @brief Manages exploration CE sweep groups, variant scoring, winner selection,
   * and next-level triggering for FLASHIda.
   *
   * Key design principle: Exploration returns commands, never pushes them.
   * The caller (orchestrator) enqueues.
   */
  class OPENMS_DLLAPI Exploration
  {
  public:
    /// Single variant in an exploration CE sweep
    struct ExplorationVariant
    {
      int variant_index = -1;   ///< the ACQUISITION position in its sweep (0-based); the logged variant_index
      /// The GRID position: where this pre-scan sits in the authored grid (activations as listed, then CE, then reaction
      /// time, ascending). Equal to variant_index under exploration.order "ascending"; under "random" the sweep's
      /// decision breaks a score tie on this, never on when the scan was acquired.
      int grid_position = -1;
      double collision_energy = 0.0;
      double reaction_time = 0.0;
      std::string activation_type;
      std::string tracking_id;
      /// ADR-0048: the precursor SHARE this pre-scan read -- raw signal in the anchor isolation window over
      /// the raw signal of the whole scan. -1.0 = no measurement (no arrays, or an empty scan). Read for
      /// every variant under every metric; it is what the share-based metrics score and what the
      /// Kinetic Model fits (ADR-0047).
      double precursor_share = -1.0;
      double score = -1.0;
      float tic_coverage = 0.0f;
      int fragment_count = 0;
      bool received = false;
      bool measured_only = false;         ///< ADR-0045: read out by the ion trap -- window sum only; never
                                          ///< deconvolved, matched or pooled. Decided on `cmd.analyzer`.
      bool found_proteoform = false;      ///< MS2 variant: its own match has a sequence and fragments (the test its
                                          ///< identification row is written on). ADR-0071: such a sweep buys Window scans.
      DeconvolvedSpectrum result{0};
      ScanCommand cmd;
      FragmentAnalysis::ProteoformMatch identification_result;  ///< Per-fragment match details (populated at batch eval)
      /// An MS2 variant's proteome search (ADR-0061 push 4c), kept for the cascade: a completed group's next level is
      /// planned from the winner's PrSM, so no search runs under the analysis lock. Empty: no search ran (the inline
      /// matcher's path); engaged but not found: the search identified nothing, or the backlog dropped it.
      std::optional<FragmentAnalysis::SearchedPrSM> prsm;
    };

    /// Cached MS2 context for identification.tsv output from MS3 results
    struct MS2Context
    {
      std::string proteoform_sequence;
      int start_pos = 0;
      int end_pos = 0;
      std::vector<FragmentAnalysis::PTMSite> ptm_sites;
      double ms1_precursor_mass = 0.0;
      double ms1_precursor_mz = 0.0;
      int ms1_precursor_charge = 0;
      char fragment_ion_type = '\0';
      int fragment_ion_index = 0;
      double fragment_mass = 0.0;
      double fragment_mz = 0.0;
      int fragment_charge = 0;
      // I2: isolation-window reporting for identification.tsv. MS2 triplet = the parent MS2 precursor;
      // MS3 triplet = the MS3 fragment precursor (0 on MS2 rows). width/charge_intensity are the engine's
      // commanded values copied from the ScanCommand; window_snr is computed over the ACTUAL commanded
      // window (signal/noise incl. co-isolation, FragmentAnalysis::windowSnr), carried via the queue map.
      double ms2_isolation_width = 0.0;
      double ms2_window_snr = 0.0;
      double ms2_charge_intensity = 0.0;
      double ms3_isolation_width = 0.0;
      double ms3_window_snr = 0.0;
      double ms3_charge_intensity = 0.0;
      /// ADR-0061 push 4b: the WHOLE protein of the MS2 match or model this context describes, and its
      /// accession (an MS3 row's render protein and its identification.tsv `protein`). Empty = none chosen;
      /// readers fall back through IdentificationConfig::proteinOr / accessionOr.
      std::string protein_sequence;
      std::string protein_accession;
    };

    /// Group of CE variants for one precursor at one MSn level
    struct ExplorationGroup
    {
      int group_id = 0;
      int msn_level = 2;
      ExplorationMetric exploration_metric = ExplorationMetric::MassCount;
      std::string parent_tracking_id;
      double precursor_mz = 0.0;
      double precursor_mass = 0.0;
      int precursor_charge = 0;
      PeakGroup precursor_pg;
      /// The precursor's ACQUISITION CHARGE SET (ADR-0028); empty = unrestricted. Stored so every
      /// variant, and the post-sweep production scan, isolate the same charges the MS1 selection
      /// resolved -- otherwise a CE sweep would co-isolate the whole envelope while the production
      /// scan of the same species co-isolated three of it.
      std::vector<int> allowed_charges;
      double isolation_width = 0.0;
      double faims_cv = 0.0;
      /// ADR-0047: the Kinetic Model's decision for this group, filled at completion under
      /// ExplorationMetric::KineticModel and left at the defaults under every other metric. No
      /// reference scan exists any more (ADR-0048 superseded ADR-0029's per-activation baseline).
      KineticModel::GompertzFit kinetic_fit;
      KineticModel::ModeledMaximum kinetic_max;
      double kinetic_k2 = -1.0;            ///< the authored k2 used for this group's activation
      uint64_t start_ms = 0;
      std::vector<ExplorationVariant> variants;
      int winner_index = -1;
      bool complete = false;
      ScanCommand originating_cmd{};  ///< MS2 context for buildMS3 (stage 0)
      char fragment_ion_type = '\0';   ///< Fragment ion type (e.g. 'b', 'y') for MS3 scan description
      int fragment_ion_index = 0;      ///< Fragment ion index for MS3 scan description
      /// The MS3 fragment stage's co-isolation notches (fragment_charges == Multiplexed), captured at
      /// initiate. The post-sweep production scan rebuilds from the winning variant rather than from
      /// the Ms3Target, so without this the sweep would multiplex and its production scan would not.
      std::vector<NotchCandidate> stage1_notches;
      MS3FragmentMatcher::ProteoformContext proteoform_ctx; ///< Cached MS2 proteoform for MS3 scoring
    };

    /// Lookup reference from tracking ID to exploration group + variant
    struct VariantRef
    {
      int group_id;
      int variant_index;
    };

    /// A governed MS3 plan (ADR-0066, characterization.per_proteoform): the proteoform's new live plan, which the caller
    /// swaps in through ScanCommandQueue::replaceMs3Plan instead of pushing commands. Its commands are NOT in the
    /// result's `commands`.
    struct GovernedMs3
    {
      Ms3ProteoformKey key;                              ///< accession + normalised region + the commanded mass
      std::vector<Ms3PlanItem> items;                    ///< one per command (fixed CE, separate) or per sweep group
      uint64_t snapshot_generation = 0;                  ///< the registry generation the plan was made against
      std::vector<std::pair<int, MS2Context>> contexts;  ///< (scan id, its parent-MS2 context) for every item command
      int ms2_scan_id = 0;                               ///< the dispatching MS2: the operator line's '#' (ADR-0065)
    };

    /// Result of initiateNextLevel: commands plus fragment matching metadata
    struct NextLevelResult
    {
      std::vector<ScanCommand> commands;
      std::vector<MS2Context> ms3_contexts;  ///< Parallel to commands: one MS2Context per MS3 command
      std::string matched_protein;
      std::string proteoform_sequence;
      float tic_coverage = 0.0f;
      int fragment_count = 0;
      FragmentAnalysis::ProteoformMatch proteoform_match;  ///< Full fragment detail for identification
      /// ADR-0066: the governed MS3 plan, when characterization.per_proteoform governs this dispatch (an identified
      /// model and an MS2 context). Engaged even when it holds no item: the empty plan still replaces the unsent one.
      std::optional<GovernedMs3> governed;
    };

    /// Result of feedResult: commands plus exploration per-variant metadata

    /// Result of feedResult: the commands to enqueue plus this variant's exploration metadata, grouped into
    /// named sub-structs (group identity / fragmentation params / decision metrics / identification) with the
    /// command-output fields kept at top level because the caller iterates them.
    struct FeedResultInfo
    {
      struct IdentificationRowInfo
      {
        std::string tracking_id;
        FragmentAnalysis::ProteoformMatch identification_result;
        MS2Context ms2_context;
        float tic_coverage = 0.0f;   ///< this variant's OWN tic (per-scan), not the group-completing scan's
        double flash_extender_score = -1.0;   ///< C: own-match FLASHExtender score; -1 = winner-re-matched row (no own ID)
      };

      /// Which exploration group / variant this row belongs to.
      struct GroupInfo
      {
        int group_id = -1;
        int variant_index = -1;
        int total_variants = 0;
        /// F5: encoded tracking id of the winning variant; set ONLY on the group-completing feedResult,
        /// empty ("") on every other (per-variant / non-exploration / no-winner) row. Logged as the trailing
        /// scan_results column so each variant row keeps its OWN metrics while the winner stays identifiable.
        std::string winner_tracking_id;
        /// True on the feedResult that completed the group (every variant received), winner or not: its variants'
        /// identification rows are known (ADR-0082 d.9, the send gate's live offset).
        bool completed = false;
      } group;

      /// The scan's fragmentation parameters. stage0_* are the MS2 isolation stage (MS3 groups only).
      struct FragmentationInfo
      {
        double collision_energy = 0.0;
        std::string activation_type;
        double reaction_time = 0.0;
        double stage0_collision_energy = 0.0;  ///< MS2 isolation stage CE; 0.0 for non-MS3 groups
        std::string stage0_activation_type;    ///< MS2 isolation stage activation; "" for non-MS3 groups
        double stage0_reaction_time = 0.0;     ///< MS2 isolation stage reaction_time; 0.0 for non-MS3 groups
      } fragmentation;

      /// The exploration decision values logged for this variant.
      struct MetricInfo
      {
        double score = -1.0;
        float tic_coverage = 0.0f;
        int fragment_count = 0;
        int exploration_metric = 0;
        double precursor_share = -1.0;  ///< ADR-0048: anchor-window signal over the whole scan's (-1.0 = N/A)
      } metric;

      /// ADR-0047 decision 9: the Kinetic Model's live fit and decision. Filled ONLY on the row that
      /// completes a kinetic_model group; `energy_source` alone is also set on the completing row of any
      /// other metric. Sentinels everywhere else, so scan_results carries them as -1 / 0 / "".
      struct KineticInfo
      {
        bool   fitted = false;
        double p0 = -1.0, ce_max_s = -1.0, width = -1.0, rss = -1.0, k2 = -1.0, modeled_b = -1.0;
        int    modeled_ce = 0, fit_points = 0;
        bool   at_lower_edge = false, at_upper_edge = false;
        /// On the completing row: "modeled" | "modeled_edge_lower" | "modeled_edge_upper" (kinetic_model,
        /// decided), "measured" (another metric, a winner), "none" (no fit / no winner). "" otherwise.
        std::string energy_source;
      } kinetic;

      /// The proteoform match + context written to identification.tsv.
      struct IdentificationInfo
      {
        std::string matched_protein;
        std::string proteoform_sequence;
        FragmentAnalysis::ProteoformMatch result;  ///< Per-fragment match details for identification.tsv
        MS2Context ms2_context;  ///< Cached MS2 context for this variant's group
        std::vector<IdentificationRowInfo> additional_rows;  ///< Extra calibrated rows for other variants in same completed exploration group
      } identification;

      // Command output: what the caller enqueues + tracking (top-level; iterated by the caller).
      std::vector<ScanCommand> commands;
      char parent_scan_id[4]{};  ///< Parent's encoded tracking ID (from group's originating_cmd)
      std::vector<std::string> child_ids;  ///< Encoded tracking ids of the pushed children, in commands order (pre-encoded by feedResultImpl_; replaces processScan's inline encode loop)
      /// (MS3 scan_id -> its parent MS2's context) for MS3 commands in `commands` that return on the
      /// REGULAR MS3 path and need ms2_context_cache_ seeded by the caller. Mirrors the regular
      /// MS2->MS3 caching. Filled from BOTH command-producing branches of a completed group: the
      /// production MS3 re-acquisition (overrides set, OR a measuring metric at MS3 — ADR-0020) and
      /// the next-level dispatch an MS2 group makes when it has no production scan. Leaving the second
      /// one out meant those MS3s were acquired and then silently unidentified — the cache miss skips
      /// the whole identification block.
      ///
      /// Named for the CONTENT (an MS2 context), not the consumer level, matching the engine member it
      /// feeds. It was `ms3_context_cache`, which read as "a cache of MS3 contexts".
      std::vector<std::pair<int, MS2Context>> ms2_context_cache;
      /// ADR-0066: the governed MS3 plan an MS2 group's next-level dispatch made (the sweep-winner cascade forwards
      /// NextLevelResult::governed). Its commands are in neither `commands` nor `child_ids`: the caller swaps it in.
      std::optional<GovernedMs3> governed;
      /// ADR-0071 amendment: set only on the row that completes an MS2 group which sends no production scan and one of
      /// whose pre-scans found a proteoform -- the command of the first such pre-scan (every pre-scan of a sweep
      /// isolates the same windows). The caller buys the sweep's Window scans from it, if they are on.
      std::optional<ScanCommand> window_ctx;
    };

    /// The MEASURING half of initiateNextLevel (ADR-0062): the match and the report it shapes, computed
    /// from the spectrum and the immutable Config alone, so a search worker can run it with no lock held.
    /// applyNextLevel takes it from there.
    struct NextLevelSearch
    {
      bool ran = false;                              ///< false: no identification reference, nothing was matched
      FragmentAnalysis::ProteoformMatch frag_result;
      MS3FragmentMatcher::ProteoformContext proto_ctx;
      std::string matched_protein;
      std::string proteoform_sequence;
      float tic_coverage = 0.0f;
      int fragment_count = 0;
    };

    /// What a returning exploration variant hands its match (ADR-0062): everything feedResult read off the
    /// scan and the group under the analysis lock, copied, so the search and the apply need neither the
    /// raw arrays nor exploration_deconv_ (which the next variant overwrites).
    struct VariantInput
    {
      int tracking_id = 0;
      bool known = false;            ///< the tracking id routes to a live group and variant slot
      int msn_level = 0;
      bool measured_only = false;    ///< a trap pre-scan (ADR-0045): never deconvolved, never matched
      bool deconvolved = false;      ///< deconvolution ran on this scan (non-empty arrays, not trap)
      double precursor_share = -1.0;
      std::string activation_type;   ///< the variant's own activation, as computeExplorationScore_ reads it
      DeconvolvedSpectrum deconv;
      /// The proteome search's answer (ADR-0061 push 4c), set by the search worker before searchVariant; empty when
      /// no search ran (the inline matcher's path).
      std::optional<FragmentAnalysis::SearchedPrSM> prsm;
    };

    /// Construct with a reference to the shared Config and FragmentAnalysis
    explicit Exploration(const Config& config, FragmentAnalysis& fragments);

    /// Create exploration group with CE variants. Returns commands for the caller to push.
    /// The FAIMS CV is sourced from ms_ctx->faims_cv (Item 1: CV travels via the context, not a param).
    /// When source_spectrum != nullptr, each command's window_snr is computed over it (the survey MS1 for
    /// MS2 variants, the MS2 result for MS3 variants) and stamped on the command (Item 2: SNR travels with
    /// the command). nullptr leaves window_snr at its -1.0 default (used by direct-initiate unit tests).
    /// @param ms_ctx  Optional originating ScanCommand (carries faims_cv; needed for MS3 buildMS3 stage 0)
    std::vector<ScanCommand> initiate(int msn_level, const PeakGroup& pg, int charge,
                                      ScanCommandQueue& queue, const MSSpectrum* source_spectrum = nullptr,
                                      const ScanCommand* ms_ctx = nullptr,
                                      char ion_type = '\0', int frag_index = 0,
                                      const MS3FragmentMatcher::ProteoformContext& proto_ctx = {},
                                      // F2: stage-1 scores of the selected fragment, forwarded to buildMS3
                                      // so MS3 exploration variants carry real *_s1 scalars (default = empty).
                                      const FragmentAnalysis::FragmentScores& frag_scores = {},
                                      // 9b: per-ion best-MS2 params for MS3 stage[0] (ADR-0003). Defaulted so the
                                      // MS2-exploration caller and direct-initiate tests compile unchanged. Only
                                      // consulted on the MS3 (msn_level>=3) buildMS3 branch.
                                      const Ms2Params* stage0_params = nullptr,
                                      // Co-isolation notches for the MS3 fragment stage, when
                                      // characterization.fragment_charges == Multiplexed (ADR-0016). MS2 variants
                                      // need no equivalent SET: they go through buildMS2, which derives its own
                                      // notches from the PeakGroup it is handed. Stored on the group so the
                                      // post-sweep production scan can rebuild with the same set.
                                      const std::vector<NotchCandidate>* stage1_notches = nullptr,
                                      // The MS1 selection's authored charge set (ADR-0028), which BOUNDS what
                                      // buildMS2 may derive above. Empty/null = unrestricted.
                                      const std::vector<int>* allowed_charges = nullptr);

    /// Process returning exploration variant: deconvolve with correct precursor context,
    /// score, select winner, trigger next level. Returns FeedResultInfo with commands and metadata.
    /// @param precursor_id The returning variant's per-MS1-selection identity (engine-side map lookup);
    ///        used as the ProteoformTracker model key so each model holds one MS1 selection (one charge).
    FeedResultInfo feedResult(int tracking_id,
                              const double* mzs, const double* ints, int length,
                              double rt, ScanCommandQueue& queue, ProteoformTracker* tracker = nullptr,
                              int precursor_id = 0);

    /// feedResult, split for the search pool (ADR-0062). feedResult == applyVariant(prepareVariant(...)).
    /// prepareVariant: route the tracking id, deconvolve (unless trap) and read the precursor share. Changes
    /// nothing but exploration_deconv_ and the accessors' flag; the variant is still waiting afterwards.
    VariantInput prepareVariant(int tracking_id, const double* mzs, const double* ints, int length, double rt);

    /// Whether the variant is searched: a deconvolved, non-empty MS2 variant with an identification reference
    /// (ADR-0061 push 4c: a sequence or a FASTA).
    bool variantNeedsSearch(const VariantInput& in) const;

    /// The variant's match, from the copied input alone (no lock needed): computeFragmentMatch_ on @p in's PrSM
    /// (in.prsm, set by the search worker), or the inline matcher when no search ran.
    FragmentAnalysis::ProteoformMatch searchVariant(const VariantInput& in) const;

    /// Score, pool, complete. @p searched: the worker's match (nullptr = match inline, today's path).
    /// @p dropped: the backlog dropped the search (ADR-0062 d.5) -- the variant is received unscored under
    /// fragment_count, scored as usual under the other metrics, and never pooled, so its group still
    /// completes and it cannot win on a count it never took.
    FeedResultInfo applyVariant(const VariantInput& in, const FragmentAnalysis::ProteoformMatch* searched, bool dropped,
                                ScanCommandQueue& queue, ProteoformTracker* tracker, int precursor_id);

    /// Test-only access (the feedResultImpl_ deconvolution-bypass + getGroup) lives in
    /// FLASHIda_TestAccess.h via this friend, so test scaffolding stays out of the production API.
    friend struct ExplorationTestAccess;

    /// Check whether a tracking_id belongs to an exploration variant
    bool isExplorationVariant(int tracking_id) const;

    /// Generic MSn+1 follow-up after MSn processing. Returns commands plus fragment matching metadata.
    /// @param ms_ctx  Optional originating MS2 ScanCommand (needed for buildMS3 when next_level >= 3)
    /// @param tracker Optional ProteoformTracker: when non-null and next_level >= 3 the model is the
    ///        dispatch authority — it selects the MS3 targets (planNextScans) and Exploration builds
    ///        them (single MS3, or the CE sweep when MS3 exploration is configured). nullptr keeps the
    ///        legacy getTopFragmentMatches direct path (used by tests).
    /// @param precursor_id The originating MS2's per-MS1-selection identity; used as the
    ///        ProteoformTracker model key for the regular MS2->MS3 one-shot model + planNextScans.
    /// @param searched The proteome search's answer for @p result (ADR-0061 push 4c): the match converts its PrSM.
    ///        nullptr: the single-protein matcher against the inline reference, as before (tests; no search ran).
    NextLevelResult initiateNextLevel(int msn_level, const DeconvolvedSpectrum& result,
                                      double faims_cv, ScanCommandQueue& queue,
                                      const ScanCommand* ms_ctx = nullptr,
                                      ProteoformTracker* tracker = nullptr,
                                      int precursor_id = 0,
                                      const FragmentAnalysis::SearchedPrSM* searched = nullptr,
                                      WitnessPlanContext* witness_ctx = nullptr);

    /// initiateNextLevel, split at its seam for the search pool (ADR-0062):
    /// initiateNextLevel == applyNextLevel(searchNextLevel(...), ...). searchNextLevel is everything above
    /// the dispatch gate -- the match and the report -- and reads only its arguments and the Config.
    /// @p searched: as initiateNextLevel's. With one, the match never early-returns on an empty configured sequence.
    NextLevelSearch searchNextLevel(int msn_level, const DeconvolvedSpectrum& result, const ScanCommand* ms_ctx,
                                    const FragmentAnalysis::SearchedPrSM* searched = nullptr) const;

    /// Everything from the dispatch gate on: tracker seeding, planNextScans, the MS3 builds.
    /// @p witness_ctx (ADR-0082): the plan-level inputs of the send gate the caller filled; completed here from @p search
    /// (the parent's identification) and handed to dispatchFromModel, which registers every MS3 it builds with the
    /// queue's gate. Null: no send gate, nothing registered.
    NextLevelResult applyNextLevel(const NextLevelSearch& search, int msn_level, const DeconvolvedSpectrum& result,
                                   double faims_cv, ScanCommandQueue& queue, const ScanCommand* ms_ctx = nullptr,
                                   ProteoformTracker* tracker = nullptr, int precursor_id = 0,
                                   WitnessPlanContext* witness_ctx = nullptr);

    /// The parent-level W inputs the parent's identification gives (id_score, x_ms2_ions, the search's
    /// fragment, tag and coverage counts), as the parent's identification.tsv and scan_results.tsv rows print them. A
    /// sweep winner's context is left as its provider filled it (from the winner's own logged rows).
    static void completeWitnessContext(WitnessPlanContext& ctx, const NextLevelSearch& search);

    /// ADR-0081: the run's mass offsets, owned by FLASHIda. An MS3 sweep scores its variants at the MS3 estimate and feeds
    /// it. Read and written only under analysis_mutex_. Null (unit tests): offset 0, nothing fed.
    void setMassOffsets(MassOffsets* offsets) { mass_offsets_ = offsets; }
    /// ADR-0082: the plan-level send-gate context of an MS3 plan whose parent is @p parent_ms2 (the gate's state, the clock
    /// and the parent's logged rows); used where the MS3 of an MS2-sweep winner is planned. Null: no send gate.
    using WitnessContextProvider = std::function<std::unique_ptr<WitnessPlanContext>(const ScanCommand& parent_ms2)>;
    void setWitnessContextProvider(WitnessContextProvider p) { witness_ctx_provider_ = std::move(p); }

    /// The acquiring tail of initiateNextLevel: plan the next-level targets from the precursor's FINALIZED
    /// ProteoformTracker model (planNextScans), build one MS3 command per target (or one per CE variant when
    /// the next level explores), and print the [MS3-DISPATCH] marker. Returns nothing (no commands, no
    /// marker) when there is no tracker, no context, next_level < 3 or the model carries no sequence.
    /// Only commands and ms3_contexts of the result are filled; proteoform_sequence is the value stamped
    /// onto every MS2Context. Called by initiateNextLevel and by the refine MS3 return path, which
    /// re-dispatches after a decision.
    /// Governed (ADR-0066: characterization.per_proteoform, an identified model, @p ms_ctx): the plan is made against
    /// the proteoform's registry snapshot through the tracker's Ms3PlanGate and returned in `governed` -- items, their
    /// contexts, the key and the snapshot generation -- with `commands` and `ms3_contexts` left empty.
    /// With @p witness_ctx (ADR-0082: a send gate), every MS3 built here is registered with the queue's gate before the
    /// caller pushes it (ScanCommandQueue::registerMs3Gate): its 30 plan inputs, the survey kind, the plan time.
    NextLevelResult dispatchFromModel(int precursor_id, const DeconvolvedSpectrum& result, double faims_cv,
                                      ScanCommandQueue& queue, const ScanCommand* ms_ctx, ProteoformTracker* tracker,
                                      MS3FragmentMatcher::ProteoformContext proto_ctx,
                                      const ScanConfig& next_scan_config, int charge_floor, int next_level,
                                      const std::string& proteoform_sequence,
                                      const WitnessPlanContext* witness_ctx = nullptr);

    /// ADR-0064: what one identification bought at MS3 for quantification.
    /// ADR-0080: one SPS pool peak of a quantification dispatch, as quant_ms3.tsv writes it.
    struct QuantPoolRow
    {
      int ms3_scan_id = 0;          ///< tracking id of the MS3 it is a window of; 0 = not isolated
      int window = 0;               ///< 1 = the anchor, 2.. = a fill window, 0 = not isolated
      std::string ion_type;
      int ion_index = 0;
      int charge = 0;               ///< |frag_charge|
      double mz = 0;
      double width = 0;             ///< the window's width: max(iso_width, 2.0), as buildMS3 floors it
      double ms2_intensity = 0;
      double window_snr = 0;        ///< on the identification scan, the value the SNR test read
      std::vector<int> cys_positions;
      std::string status;           ///< anchor | window | overlap | snr | no_room
    };

    struct QuantDispatch
    {
      std::vector<ScanCommand> commands;   ///< the quantification MS3s, most intense labelled fragment first
      std::string outcome = "none";        ///< bought | no_cysteine | no_labelled_fragment (identification.tsv quant_ms3)
      std::vector<QuantPoolRow> pool_rows; ///< ADR-0080: every pool peak in pool order (quant_ms3.tsv)
    };

    /// ADR-0064: the quantification MS3s an identification that closes out its species buys. Seeds the tracker model
    /// from @p frag_result when none exists yet (as the MS3 dispatch does, so it needs no characterization block),
    /// takes the model's labelled fragments (ProteoformTracker::labelledFragments, 'C'), keeps those whose window SNR
    /// in this MS2 (@p result's raw spectrum, the width the command will carry) is above 1, and builds up to @p n
    /// two-stage MS3s marked 'Q': stage 0 the MS2's own isolation and activation, stage 1 the fragment with
    /// @p quant_scan's parameters, priority 1. Nothing is pushed.
    /// ADR-0080: each MS3's stage 1 has up to @p sps_windows windows: that target as the anchor, then the strongest
    /// unused SPS pool peaks (ProteoformTracker::labelledPeaks with window SNR > 1; ADR-0082: no yield test) whose
    /// windows overlap none already chosen for it. A peak taken as a window is never an anchor. At 1 it is ADR-0064.
    QuantDispatch dispatchQuant(int precursor_id, const FragmentAnalysis::ProteoformMatch& frag_result,
                                const DeconvolvedSpectrum& result, double faims_cv, ScanCommandQueue& queue,
                                const ScanCommand& ms_ctx, ProteoformTracker& tracker, const ScanConfig& quant_scan, int n,
                                int sps_windows);

    /// Number of currently active exploration groups
    int activeGroupCount() const;

    /// The seed every random sweep order is derived from, with the sweep's group id (exploration.order "random").
    static constexpr uint64_t kSweepSeed = 0x5EEDF1A5D0C0FFEEULL;

    /// A permutation of 0..n-1, a pure function of (@p n, @p seed): Fisher-Yates driven by splitmix64, written out rather
    /// than std::shuffle so the order does not depend on the standard library. Element k is the GRID position acquired
    /// k-th. Empty for n <= 0.
    static std::vector<int> sweepPermutation(int n, uint64_t seed);

    /// Number of currently active exploration groups AT ONE MSn LEVEL (ADR-0042).
    ///
    /// The monitor scan is configured per level -- precursor_selection.exploration governs MS2
    /// sweeps, characterization.exploration governs MS3 sweeps -- so "is this level sweeping?" has
    /// to be answerable separately. Each group already records its msn_level; this only filters.
    int activeGroupCount(int msn_level) const;

    /// Forget an exploration group none of whose variants was received (a re-planned survey dropped it):
    /// the group and its variants' routing entries are erased. Returns false if the group is unknown or any
    /// variant was already received. The caller republishes the exploration atomics.
    bool dropGroup(int group_id);

    /// Id of the group the last initiate() created (0 before the first).
    int lastGroupId() const;

    /// Mass count of the stored exploration-deconv MS2 spectrum (0 if none). Encapsulates the
    /// exploration_deconv_ access that processScan used to perform inline.
    /// Both accessors report NOTHING after a measured-only feed (ADR-0045): the stored spectrum is then
    /// the PREVIOUS variant's, and FLASHIda.cpp reads these for the scan_results row.
    int explorationDeconvMassCount() const
    {
      return (last_result_deconvolved_ && exploration_deconv_ != nullptr && exploration_deconv_->hasStoredMS2())
                 ? static_cast<int>(exploration_deconv_->storedMS2().size()) : 0;
    }

    /// Pointer to the stored exploration-deconv MS2 spectrum, or nullptr if none. Targets an
    /// engine-owned member (valid until the next exploration deconvolution).
    const DeconvolvedSpectrum* explorationDeconvSpectrum() const
    {
      return (last_result_deconvolved_ && exploration_deconv_ != nullptr && exploration_deconv_->hasStoredMS2())
                 ? &exploration_deconv_->storedMS2() : nullptr;
    }

  private:
    /// The one-shot baseline feed of the precursor's tracker model from an identified MS2 (feedScan + finalizeMS2),
    /// when no model with a sequence exists yet. Shared by the MS3 dispatch and the quantification MS3 (ADR-0064).
    void ensureModel_(int precursor_id, const DeconvolvedSpectrum& result, const FragmentAnalysis::ProteoformMatch& frag_result,
                      bool identified, const ScanCommand& ms_ctx, ProteoformTracker& tracker);

    /// Internal deconvolution engine for exploration-variant MS2 spectra. Was public; now reached
    /// only via the accessors above plus Exploration's own internals.
    std::unique_ptr<Deconvolution> exploration_deconv_;
    /// false after a measured-only feed (a trap pre-scan, ADR-0045), so the accessors above never hand
    /// FLASHIda.cpp the previous variant's spectrum.
    bool last_result_deconvolved_ = true;

    /// Get exploration group by ID (caller must ensure group exists). Test-only; reached via
    /// ExplorationTestAccess (was public).
    ExplorationGroup getGroup(int group_id) const;

    const Config& config_;
    FragmentAnalysis& fragments_;

    /// Active exploration groups (group_id -> ExplorationGroup)
    std::unordered_map<int, ExplorationGroup> active_groups_;

    /// Maps tracking_id (int) -> {group_id, variant_index} for variant result routing
    std::unordered_map<int, VariantRef> variant_tracking_map_;
    MassOffsets* mass_offsets_ = nullptr;           ///< ADR-0081: setMassOffsets
    WitnessContextProvider witness_ctx_provider_;   ///< ADR-0082: setWitnessContextProvider

    /// Next group ID (monotonically increasing)
    int next_group_id_ = 1;

    /// Shared implementation: process a deconvolved spectrum for a tracked variant.
    /// @p tracker may be nullptr (test-only bypass via ExplorationTestAccess); production always passes a
    /// real tracker.
    /// @p measured_only: the variant was read out by the ion trap (ADR-0045) -- score from the raw window
    /// sum only; no matcher runs and nothing is fed to the tracker.
    FeedResultInfo feedResultImpl_(int tracking_id, const DeconvolvedSpectrum& msn_deconv,
                                   const double* mzs, const double* ints, int length,
                                   ScanCommandQueue& queue, ProteoformTracker* tracker = nullptr,
                                   int precursor_id = 0, bool measured_only = false);

    /// Parameters for one variant in a multi-activation sweep. A sweep is exactly its grid points: no
    /// reference scan is synthesized under any metric (ADR-0048 superseded ADR-0029).
    struct VariantParams
    {
      std::string activation;
      double collision_energy = 0.0;
      double reaction_time = 0.0;
    };

    /// Generate variants across activation types with CE and/or RT sweep, one contiguous block per
    /// activation, both edges of every range acquired (ADR-0047 d.8).
    std::vector<VariantParams> buildVariants_(const MSLevelConfig& cfg, const ScanConfig& base_config) const;

    /// Dispatch to metric-specific scorer. @p share is the variant's precursor share (-1 = no measurement).
    /// @p searched: the variant's match when a search worker already produced it (ADR-0062); nullptr
    /// matches inline, as before.
    double computeExplorationScore_(ExplorationMetric metric, const DeconvolvedSpectrum& spec,
                                    const ExplorationGroup& group, double share,
                                    FragmentAnalysis::ProteoformMatch* out_frag,
                                    const std::string& activation_type,
                                    const FragmentAnalysis::ProteoformMatch* searched = nullptr) const;

    /// Score: number of deconvolved masses
    double computeMassCount_(const DeconvolvedSpectrum& spec) const;

    /// The variant's precursor SHARE (ADR-0048): raw signal inside [precursor_mz +/- isolation_width/2]
    /// over the raw signal of the whole scan, via KineticModel::precursorShare. -1.0 when no arrays were
    /// handed in or the scan carried no signal. Single source of truth for the share-based metrics, the
    /// Kinetic Model's fit and the logged precursor_share column.
    double precursorShare_(const ExplorationGroup& group,
                           const double* mzs, const double* ints, int length) const;

    /// Score: closeness of the precursor share to remaining_precursor_target (ADR-0048 d.2):
    /// max(0, 1 - |share - target|). A share of -1 (no measurement) returns -1.0, "not scored", which
    /// bars the variant from winning since winner selection seeds best_score at -1.0 and compares
    /// strictly greater.
    double computeRemainingPrecursorScore_(const ExplorationGroup& group, double share) const;

    /// Score: number of matched fragment ions + protein info. @p searched (an MS2 the proteome search ran on,
    /// ADR-0061 push 4c): its PrSM is converted. nullptr: the single-protein matcher against @p protein_sequence
    /// (accession @p protein_accession), which matches nothing when it is empty: an MS3 variant passes its group's
    /// chosen protein, so with none chosen nothing is assumed.
    FragmentAnalysis::ProteoformMatch computeFragmentMatch_(const DeconvolvedSpectrum& spec, int msn_level,
                                                           const std::string& activation_type,
                                                           const std::string& protein_sequence,
                                                           const std::string& protein_accession,
                                                           const FragmentAnalysis::SearchedPrSM* searched = nullptr) const;

    /// Compute TIC coverage for metadata
    float computeTICCoverage_(const DeconvolvedSpectrum& spec) const;
  };

} // namespace OpenMS
