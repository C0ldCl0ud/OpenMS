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
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ChargeCheck.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Deconvolution.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/PlanUnit.h>
#include <OpenMS/ANALYSIS/TOPDOWN/SpectralDeconvolution.h>

#include <algorithm>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace OpenMS
{

  /**
   * @brief Precursor selection, targeting, and mass exclusion for FLASHIda.
   *
   * Responsible for:
   * - Filtering and ranking deconvolved MS1 peak groups
   * - Mass exclusion (mz-based and mass-based)
   * - Inclusion/exclusion targeting (TSV-based, log-file-based)
   * - Loading targeting data (TSV, log files) from config paths
   */
  class OPENMS_DLLAPI PrecursorSelection
  {
  public:
    /**
     * @brief Structure for TSV-based inclusion target
     *
     * Represents a single target from a TSV inclusion list with mass, charge,
     * RT range, and priority for tie-breaking during precursor selection.
     */
    struct InclusionTarget
    {
      double mass;        ///< Target monoisotopic mass
      /// The row's AUTHORED CHARGE SET (ADR-0028), written as `10;13;16`. EMPTY means the row
      /// names no charge -- the old `-1` -- and leaves acquisition unrestricted. A named set is a
      /// RESTRICTION on the acquisition charge set and never an addition to it: a charge is
      /// acquired only if it also clears the gates every candidate faces, and naming a charge the
      /// survey never resolved acquires nothing, because an isolation window must be measured.
      std::vector<int> charges;
      double rt_start;    ///< RT window start (seconds)
      double rt_end;      ///< RT window end (seconds)
      int priority;       ///< Tie-breaking priority (higher = preferred)

      /// Check if current RT is within the target's active window
      bool isActiveAt(double rt) const { return rt >= rt_start && rt <= rt_end; }

      /// Check if charge matches (true if the row names no charge, or names this one)
      bool matchesCharge(int c) const
      {
        return charges.empty() || std::find(charges.begin(), charges.end(), c) != charges.end();
      }
    };

    /// Constructor: loads targeting data (TSV, log files) from config
    PrecursorSelection(const Config& config, Deconvolution& deconv);

    /**
     * @brief Filter and rank deconvolved MS1 spectrum. Returns number of selected precursors.
     *
     * Populates trigger_charges, trigger_hcds, trigger_scores internally.
     * Requires deconv_.deconvolveMS1() to have been called first.
     *
     * @param mzs m/z values of the input spectrum
     * @param ints intensities of the input spectrum
     * @param length number of peaks
     * @param rt retention time in seconds
     * @param ms_level MS level
     * @param faims_cv FAIMS CV value (0.0 if FAIMS not enabled)
     * @param survey_resolution the survey's resolving power at m/z 200, as its command set it (ADR-0078's charge check
     *        reads it); 0 = ms_settings.ms1's
     * @return number of selected peak groups
     */
    int filterAndRank(const double* mzs, const double* ints, int length,
                      double rt, int ms_level, double faims_cv, double survey_resolution = 0.0);

    /// Access selected peak groups after filterAndRank (const)
    const DeconvolvedSpectrum& selectedPeakGroups() const { return selected_peak_groups_; }

    /// Access selected peak groups after filterAndRank (mutable)
    DeconvolvedSpectrum& selectedPeakGroups() { return selected_peak_groups_; }

    /// Access full deconvolved MS1 spectrum (all peak groups, not just selected)
    const DeconvolvedSpectrum& deconvolvedMS1() const { return deconv_.deconvolvedMS1(); }

    /// Access trigger charges populated by filterAndRank
    const std::vector<int>& triggerCharges() const { return trigger_charges_; }

    /// Access trigger scores populated by filterAndRank
    const std::vector<float>& triggerScores() const { return trigger_scores_; }

    /// Access trigger isolation window left m/z values
    const std::vector<double>& triggerLeftIsolationMzs() const { return trigger_left_isolation_mzs_; }

    /// Access trigger isolation window right m/z values
    const std::vector<double>& triggerRightIsolationMzs() const { return trigger_right_isolation_mzs_; }

    /// Access trigger IDs
    const std::vector<int>& triggerIds() const { return trigger_ids_; }

    /// Per trigger, the ACQUISITION CHARGE SET resolved here, anchor first: carried for every row
    /// under Multiplexed and for authored rows otherwise. EMPTY means unrestricted.
    ///
    /// ScanCommandQueue::buildMS2 writes exactly this set as the notches, so "recorded as acquired"
    /// and "actually isolated" are one set by construction -- including the max_charge_states cap
    /// and the charge_selection order, which a re-derivation there lost (ADR-0059; the same
    /// divergence ADR-0028 hit for one CI run when only this side was filtered).
    const std::vector<std::vector<int>>& triggerAcquisitionSets() const { return trigger_acquisition_sets_; }

    /// A remeasured trigger's acquired charge and mass (ADR-0078), index-parallel to triggerCharges(); empty otherwise.
    /// triggerCharges() stays the GEOMETRY charge -- the window is the one the PeakGroup resolved at it -- and the command is
    /// relabelled after it is built (ScanCommandQueue::relabelMS2).
    struct Relabel
    {
      int charge = 0;
      double mass = 0.0;
    };
    const std::vector<std::optional<Relabel>>& triggerRelabels() const { return trigger_relabels_; }

    /// Per trigger, what the charge check decided (ADR-0078); empty when precursor_selection.charge_check is off.
    const std::vector<std::optional<ChargeCheck::Record>>& triggerChargeChecks() const { return trigger_charge_checks_; }

    /// The species key of trigger @p i: the nominal mass of its relabelled mass, else of its PeakGroup's.
    int triggerNominal(size_t i) const;

    /// Every acquisition-memory write the last filterAndRank made, as stamps: per admitted species, plus
    /// the survey-level ones no species owns (a candidate that cleared exclusion and was then refused).
    ///
    /// The writes are STILL made in place, exactly as before -- intra-survey read-after-write is
    /// load-bearing (see SurveyMemory). The journal is the same sequence recorded beside them, so survey
    /// re-planning can roll a survey back (rollbackAcquisitionMemory) and apply a species' stamps only
    /// when it commits (applyStamps). Each stamp carries its write order in `seq`.
    const SelectionJournal& journal() const { return journal_; }

    /// Restore the ACQUISITION containers to their state at the end of the last survey's expiry pass,
    /// i.e. undo that survey's in-place writes. Restores exactly all_mass_rt_map_, mass_qscore_map_,
    /// both tqscore_exceeding_* maps, authored_acquired_rt_map_ and target_mass_charge_map_.
    ///
    /// It does NOT touch window_id_ or the id_*_map_ window bookkeeping: they are never a decision
    /// input, and window ids must keep advancing. A no-op unless the last filterAndRank was an MS1 that
    /// reached its snapshot, so it can never restore an older survey's entry state.
    void rollbackAcquisitionMemory();

    /// Replay @p stamps into acquisition memory, in vector order, with the operations the in-place
    /// writes use (an overwrite per map entry; an erase for a legacy target charge).
    void applyStamps(const std::vector<MemoryStamp>& stamps);

    /// Whether an RT-active inclusion row matching @p mass names charges (ADR-0028), with the same mode and
    /// tolerance the selection uses. Such a species is never closed out (ADR-0061 d.10, owner 2026-11-08).
    bool hasAuthoredCharges(double mass) const;

    /// All of a species' stamps, species-level first then per charge. NOT sorted: callers that need the
    /// original write order sort by `seq`.
    static std::vector<MemoryStamp> flatten(const SpeciesStamps& species);

    /// The PeakGroups of the last deconvolved survey (deconvolvedMS1(), ALL of them, not only the selected)
    /// whose nominal mass is within ±1 of @p nominal: one species, its ADR-0036 siblings included. Pointers
    /// into that spectrum, valid until the next MS1 deconvolution.
    std::vector<const PeakGroup*> findSpecies(int nominal) const;

    /// Survey re-planning: re-choose a waiting species' charges on the last deconvolved survey. Every charge
    /// of findSpecies(@p nominal) that is isolatable and clears targeting().snr_threshold, ranked by
    /// targeting().charge_selection (chargeRanksBefore), each measured on the PeakGroup that resolved it --
    /// a charge two siblings both resolve is taken from the one that ranks it higher. Drops @p exclude, keeps
    /// only @p allowed when it is non-empty, and returns at most @p count (none when @p count <= 0), best first.
    std::vector<std::pair<int, const PeakGroup*>> rechooseCharges(int nominal, const std::vector<int>& exclude,
                                                                  const std::vector<int>& allowed, int count) const;

    /**
     * @brief Remove a given precursor from the exclusion list by id (needed for FAIMS)
     *
     * Undoes what acquisition @p id wrote to acquisition memory: both dynamic-exclusion bars of its
     * nominal mass and integer m/z, its authored (mass, charge) entry, and its qscore-ledger entry if
     * this acquisition is the one that set it. An id never recorded (or already removed) is a no-op.
     *
     * @note No production caller: its C export (RemoveFromExclusionList) went with the legacy bridge
     * exports in fdc795f297, and nothing in the engine calls it.
     * @param id id of precursor (a trigger id, PrecursorSelection::triggerIds())
     */
    void removeFromExclusionList(int id);

  private:
    const Config& config_;
    Deconvolution& deconv_;

    /// Selected peak groups out of MS1 deconvolution (filtered subset for triggering)
    DeconvolvedSpectrum selected_peak_groups_{0};

    /// Trigger arrays populated by filterAndRank
    std::vector<int> trigger_charges_;
    std::vector<float> trigger_scores_;
    std::vector<double> trigger_left_isolation_mzs_;
    std::vector<double> trigger_right_isolation_mzs_;
    std::vector<int> trigger_ids_;
    std::vector<std::vector<int>> trigger_acquisition_sets_;
    std::vector<std::optional<Relabel>> trigger_relabels_;
    std::vector<std::optional<ChargeCheck::Record>> trigger_charge_checks_;
    /// The resolving power the current filterAndRank's charge check reads (ADR-0078).
    double survey_r200_ = 0.0;

    /**
     * @brief ACQUISITION MEMORY: everything this class remembers ACROSS surveys.
     *
     * Grouped, not invented (ADR-0042). These ten members already existed and are unchanged in type,
     * order and meaning; the trailing underscores are kept so the grouping is a pure `memory_.`
     * prefix and the diff is verifiable by `sed 's/memory_\.//'`.
     *
     * WHY A STRUCT, and why the defaulted `operator==`: a monitor scan is defined by what it does
     * NOT write here, and asserting that means comparing this state before and after. Hand-listing
     * the containers in the test would mean the eleventh one, added years from now, is silently not
     * checked. The compiler-generated `==` covers every member, so a container added INSIDE this
     * struct joins the neutrality drift-guard the moment it is declared -- no test edit, no
     * checklist step. Add cross-survey state HERE, not as a bare PrecursorSelection member.
     *
     * std::unordered_map::operator== compares as an unordered multiset, so this is bucket-order
     * independent and cannot flake.
     *
     * NOT a transaction. Intra-survey read-after-write is load-bearing -- authored_acquired_rt_map_
     * is read back within one survey by ADR-0036 siblings, and mass_qscore_map_ /
     * tqscore_exceeding_mass_rt_map_ by the iteration re-walks below -- so these are written in
     * place exactly as before. The struct buys the FINGERPRINT, not deferred writes.
     */
    struct SurveyMemory
    {
      /// Mass exclusion maps
      std::unordered_map<int, double> tqscore_exceeding_mz_rt_map_;
      std::unordered_map<int, double> tqscore_exceeding_mass_rt_map_;
      std::unordered_map<int, double> all_mass_rt_map_;
      std::unordered_map<int, double> mass_qscore_map_;

      // NOTE: the three per-(nominal_mass, charge) containers that used to sit here --
      // tqscore_exceeding_mass_charge_set_, mass_charge_qscore_map_, mass_charge_rt_map_ -- were the
      // state behind charge_based_exclusion and went with it (ADR-0021). Exclusion is mass-keyed;
      // acquiring several charge states is precursor_charges: "separate" / "multiplexed".
      //
      // ADR-0028 reinstates ONE of them, and only for Precursors carrying an authored charge set.
      // That is not a reversal of ADR-0021: what 0021 removed was acquisition GEOMETRY being sourced
      // from an exclusion-KEYING flag. Geometry still comes only from precursor_charges plus the
      // authored restriction; this map decides nothing about what a scan isolates, only about when a
      // mass stops being selectable. Every species without an authored set stays mass-keyed.

      /// (nominal mass, charge) -> rt at which that charge was acquired. Written ONLY for Precursors
      /// carrying an authored charge set. It is what lets `single` walk such a set across successive
      /// surveys: the mass survives its own acquisition and is re-selected at the next named charge,
      /// until every one is spent and the species is skipped for good.
      std::map<std::pair<int, int>, double> authored_acquired_rt_map_;

      /// Maps for selectively disabling mass exclusion (needed for FAIMS support)
      std::unordered_map<int, int> id_mass_map_;
      std::unordered_map<int, int> id_mz_map_;
      std::unordered_map<int, double> id_qscore_map_;
      std::unordered_map<int, int> id_charge_map_;

      /// Window ID counter for FAIMS exclusion list removal
      int window_id_ = 0;

      /// Compiler-generated over EVERY member -- that totality is the whole point. See the class
      /// comment above before replacing it with a hand-written comparison.
      bool operator==(const SurveyMemory&) const = default;
    };

    SurveyMemory memory_;

    /// Test scaffolding reaches memory_ through this friend rather than through a public getter, so
    /// nothing in the production API exposes acquisition memory (ADR-0042). Same idiom the engine
    /// already uses for FLASHIda and Exploration; see FLASHIda_TestAccess.h.
    friend struct FLASHIdaTestAccess;

    /// Test seam between a survey's deconvolution and its selection, so a test can hand the whole survey path a
    /// set of PeakGroups the deconvolution would not produce (an ADR-0036 split envelope, since FDmerge's
    /// deconvolution keeps one group per mass within tolerance). Empty in production; only FLASHIda_TestAccess.h
    /// sets it.
    std::function<void(DeconvolvedSpectrum&)> after_deconvolve_;

    /// Maps for global inclusion targeting
    std::map<double, std::vector<double>> target_mass_rt_map_;
    std::map<double, std::vector<double>> target_mass_qscore_map_;
    /// with log_target_charges "reference": per ida.log target mass, the charges (Z=) still to be acquired
    std::map<double, std::vector<int>> target_mass_charge_map_;
    std::vector<double> target_masses_;

    /// Maps for global exclusion
    std::map<double, std::vector<double>> exclusion_rt_masses_map_;
    std::vector<double> excluded_masses_;

    /// The ACQUISITION containers as the current survey's expiry pass left them -- the state
    /// rollbackAcquisitionMemory() restores. Per survey, not cross-survey state, so it is deliberately
    /// NOT part of SurveyMemory (whose == is the monitor scan's neutrality fingerprint).
    struct AcquisitionSnapshot
    {
      std::unordered_map<int, double> tqscore_exceeding_mz_rt_map_;
      std::unordered_map<int, double> tqscore_exceeding_mass_rt_map_;
      std::unordered_map<int, double> all_mass_rt_map_;
      std::unordered_map<int, double> mass_qscore_map_;
      std::map<std::pair<int, int>, double> authored_acquired_rt_map_;
      std::map<double, std::vector<int>> target_mass_charge_map_;
    };

    AcquisitionSnapshot acq_entry_;

    /// acq_entry_ belongs to the CURRENT journal: set where the MS1 path takes it, cleared where the journal is
    /// reset. A rollback without it (no survey since, or a non-MS1 call) is a no-op, never a restore of an older one.
    bool acq_entry_valid_ = false;

    /// The last survey's journal, and the write counter its stamps' `seq` is drawn from.
    SelectionJournal journal_;
    int journal_seq_ = 0;

    /// A stamp of one in-place write, numbered in write order.
    MemoryStamp stamp_(MemoryStamp::Kind kind, int key, double value, int charge = 0, double legacy_mass = 0.0);

    /// TSV-based inclusion targets
    std::vector<InclusionTarget> inclusion_targets_;
    std::vector<const InclusionTarget*> active_targets_;
    std::map<int, int> target_priority_map_;

    /// Rebuild target_masses_, active_targets_ and target_priority_map_ for inclusion mode at @p rt:
    /// the reference targets (the TSV inclusion list if one was loaded, otherwise the ida.log
    /// targets) active at @p rt. target_masses_ comes back sorted.
    void collectInclusionTargets_(double rt);

    /// Filter peak groups using mass exclusion logic
    void filterPeakGroupsUsingMassExclusion_(int ms_level, double rt);

    /// The AUTHORED CHARGE SET in force for @p mass at the current retention time (ADR-0028):
    /// the union of the charge sets named by every RT-active inclusion row whose mass matches
    /// within @p delta. An empty result means unrestricted, which covers three distinct cases --
    /// no row matches this mass, the matching rows name no charge, or targeting is not inclusion.
    ///
    /// Unioning is what makes one row `12351.3  10;13;16` and three rows `10` / `13` / `16`
    /// identical, while rows whose RT windows differ stay independent because active_targets_ is
    /// already RT-filtered. It also replaces a matcher that walked EVERY active row and took the
    /// first whose charge fell inside the envelope without checking that row's mass, so the charge
    /// could be supplied by an unrelated target.
    std::vector<int> authoredChargesFor_(double mass, double delta) const;

    /// The charges of @p nominal_mass already acquired inside the retention-time window, read out of
    /// the per-charge acquisition record. Gathering them once per candidate is what lets the
    /// admission decision be a function of plain data rather than of this class's maps.
    std::vector<int> spentAuthoredCharges_(int nominal_mass) const;

    /// Parse TSV inclusion list file
    void parseInclusionListTSV_(const std::string& filename);
  };

} // namespace OpenMS
