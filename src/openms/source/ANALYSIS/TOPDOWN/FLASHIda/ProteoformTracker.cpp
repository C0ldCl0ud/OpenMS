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

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ProteoformTracker.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ChanceMatch.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/IdaLogger.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3YieldModel.h>
#include <OpenMS/ANALYSIS/TOPDOWN/SpectralDeconvolution.h>  // getNominalMass (read-only) for the pooled nominal_mass column

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <cstdlib>   // std::abs(int) -- the exhaustive pool's charge floor compares absolute charges
#include <set>
#include <sstream>
#include <string>
#include <vector>
// Identification entry points already live here as statics -- identifyExplorationFragments,
// selectNextLevelTargets, scoreCalibratedVariants -- and Exploration calls into them rather than
// driving FLASHTagger/FLASHExtender itself (Exploration::computeFragmentMatch_ is a marshalling
// wrapper around the first). So the responsibility split is largely in place.
//
// What is NOT in place, recorded here so it is not rediscovered from scratch: an MS3 FragmentCount
// exploration group of N variants identifies each variant's spectrum TWICE. Once per variant on the
// feed path (computeExplorationScore_ -> computeFragmentMatch_, every metric branch calls it), then all
// N again in scoreCalibratedVariants once all_received flips -- which re-matches from scratch by
// design, two-pass calibration plus a tight-tolerance rematch, and deliberately reuses nothing from
// the feed path. MS2 groups pay this once; only MS3 FragmentCount doubles.
//
// Whether the two passes are interchangeable is the open question: they run at different tolerances
// (exploration_tolerance_ppm vs LOOSE_TOLERANCE_PPM then level tolerance) and, since ADR-0002, against
// different contexts (the triggering scan's render context vs the tracker's live winner). So this is a
// caching problem with a correctness precondition, not a code-motion problem, and it is not addressed.
namespace OpenMS
{

  // Anonymous namespace for ProteoformTracker helper functions
  namespace
  {
    // Tighten the UPPER boundary of an ambiguous range [rs, re] (region 1-based) down to
    // new_upper, justified by intensity I. support_lower / support_upper carry the intensities
    // behind each boundary. A move is a CONFLICT iff it would push the upper past the lower
    // (new_upper < rs, inverting the range): on conflict it only wins if I beats the opposing
    // support (support_lower), in which case it overrides and collapses the range, re-justifying
    // BOTH boundaries with I. A non-conflicting move applies whenever it is strictly inward.
    inline void tightenUpper(int& rs, int& re, double& support_lower, double& support_upper, int new_upper, double I)
    {
      if (new_upper >= re) return;  // not inward -> nothing to do
      if (new_upper >= rs)
      {
        // No conflict: stays at or above the lower boundary.
        re = new_upper;
        support_upper = I;
      }
      else if (I > support_lower)
      {
        // Conflict: would cross the lower boundary; new evidence wins -> collapse & re-justify.
        rs = new_upper;
        re = new_upper;
        support_lower = I;
        support_upper = I;
      }
      // else: conflicting, weaker evidence -> keep the higher-support boundary (no move).
    }

    // Symmetric counterpart: tighten the LOWER boundary up to new_lower; opposing = support_upper.
    inline void tightenLower(int& rs, int& re, double& support_lower, double& support_upper, int new_lower, double I)
    {
      if (new_lower <= rs) return;  // not inward
      if (new_lower <= re)
      {
        // No conflict: stays at or below the upper boundary.
        rs = new_lower;
        support_lower = I;
      }
      else if (I > support_upper)
      {
        rs = new_lower;
        re = new_lower;
        support_lower = I;
        support_upper = I;
      }
    }

    // Does fragment @p f bracket the (region-frame, 1-based inclusive) range [rs, re]? A fragment
    // brackets the range iff its backbone cleavage falls strictly inside it (it covers SOME but not
    // ALL of the ambiguous residues). Identical predicate used by narrowModifications_:
    //   prefix b_k covers [1, k]      (k = f.cover_end):   brackets iff rs <= k < re
    //   suffix y_k covers [L-k+1, L]  (c = f.cover_start):  brackets iff rs < c <= re
    inline bool fragmentBrackets(const MappedFragment& f, int rs, int re)
    {
      if (f.ion_type.empty() || f.ion_index <= 0) return false;
      if (f.is_prefix) return (rs <= f.cover_end && f.cover_end < re);
      return (rs < f.cover_start && f.cover_start <= re);
    }

    // Does fragment @p f fully CONTAIN the (region-frame, 1-based inclusive) range [rs, re]? A
    // fragment contains the range iff its coverage spans all of it: cover_start <= rs && cover_end >= re.
    // (This is the dispatch predicate for MS3 targeting -- the whole ambiguous range must lie inside the
    // fragment's coverage so an MS3 re-feed of that fragment carries internal cleavages able to narrow it.)
    //   prefix b_k covers [1, k]      (k = f.cover_end):   contains iff k >= re   (cover_start == 1 <= rs)
    //   suffix y_k covers [L-k+1, L]  (c = f.cover_start): contains iff c <= rs   (cover_end  == L >= re)
    inline bool fragmentContains(const MappedFragment& f, int rs, int re)
    {
      if (f.ion_type.empty() || f.ion_index <= 0) return false;
      return (f.cover_start <= rs && f.cover_end >= re);
    }
    // ADR-0073: the terminus an ion type's fragments keep. 0 = N-terminal (a, b, c), 1 = C-terminal (x, y, z), -1 = neither
    // (an unassigned raw mass). The letter test mapScanOntoModel_ sets is_prefix by.
    inline int terminusOf(const std::string& ion_type)
    {
      if (ion_type.empty()) return -1;
      const char ic = ion_type[0];
      if (ic == 'a' || ic == 'b' || ic == 'c') return 0;
      if (ic == 'x' || ic == 'y' || ic == 'z') return 1;
      return -1;
    }
    // The label an exhaustive-mode target carries when no mapped fragment claims its mass (ADR-0023
    // decision 5). An IN-ENGINE SENTINEL ONLY: paired with ion_index 0 it takes buildMS3's no-ion
    // branch, so it never reaches the wire and logs as an empty ion_type (D-f). Its whole job is to
    // fail MS3FragmentMatcher::isKnownIonClass, so no projection site can cut a subsequence for it.
    constexpr char kUnassignedIonType[] = "u";

    // The authored spelling of an objective, for the [MS3-PLAN] marker. A switch with no `default:`
    // so the next objective is a compiler warning rather than a silently wrong label.
    inline const char* objectiveName(CharacterizationObjective o)
    {
      switch (o)
      {
        case CharacterizationObjective::Ambiguity: return "ambiguity";
        case CharacterizationObjective::Coverage: return "coverage";
        case CharacterizationObjective::Exhaustive: return "exhaustive";
        case CharacterizationObjective::Discriminating: return "discriminating";
        case CharacterizationObjective::Fragments: return "fragments";
      }
      return "ambiguity";
    }

    // The winner scan's masses in the order runRefineMatching_ handed them to Refine (ascending mono mass, stable), and the
    // intensities it used (PeakGroup::getIntensity). A Refine::Path's mass_idx indexes THIS list; order[i] is the
    // winner_peaks index of its i-th entry.
    inline void refineMassList(const std::vector<PeakRecord>& peaks, std::vector<double>& masses, std::vector<double>& intensities,
                               std::vector<size_t>& order)
    {
      order.resize(peaks.size());
      for (size_t i = 0; i < order.size(); ++i) order[i] = i;
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return peaks[a].mono_mass < peaks[b].mono_mass; });
      masses.clear();
      intensities.clear();
      masses.reserve(order.size());
      intensities.reserve(order.size());
      for (size_t idx : order)
      {
        masses.push_back(peaks[idx].mono_mass);
        intensities.push_back(peaks[idx].group_intensity);
      }
    }

    // "b12" / "-" for the [DISCRIMINATING] marker.
    inline std::string ionLabel(const std::optional<Refine::Path::Ion>& ion)
    {
      return ion ? std::string(1, ion->type) + std::to_string(ion->index) : std::string("-");
    }

    // The exhaustive pool's admission test, factored out because it answers "is this peak a target?"
    // and that question gets asked in more than one place as soon as the escalation ladder (ADR-0022)
    // lands: its stopping condition is "would planExhaustive_ return anything?", which is this test
    // plus the dispatch memory. One definition, so the two can never drift.
    //
    // The dispatch-memory test is deliberately NOT part of this: that is per-mass state each caller
    // checks against the same set, not a property of the peak.
    inline bool exhaustivePoolAdmits(const PeakRecord& pr, double min_target_mass, int charge_floor)
    {
      if (min_target_mass > 0.0 && pr.mono_mass < min_target_mass) return false;
      if (charge_floor > 0 && std::abs(pr.charge) < charge_floor) return false;
      // Unisolatable: no isolation centre, or no charge to isolate it at. Exploration.cpp:950/:957
      // drops both anyway -- but only AFTER planNextScans has returned, so admitting one here would
      // stamp its nominal mass into a monotone dispatch memory and burn that mass for the rest of the
      // Precursor's life without ever acquiring it (ADR-0023 D-d).
      if (pr.mz <= 0.0 || pr.charge == 0) return false;
      return true;
    }

    // Does @p observed lie within the level-2 tolerance of a record's @p mass? The one test both finalizeMS2 (record ->
    // winner peak) and recordDiscriminatingScan (returned MS3 -> record) use.
    inline bool withinPpm(double mass, double observed, double tol_ppm)
    {
      return std::abs(mass - observed) <= std::max(mass, observed) * tol_ppm * 1e-6;
    }

    // ADR-0066: the cleavage of a raw winner-scan mass labelled (ion_type, ion_index): the ion when it has one, else
    // ("u", the nominal mass the dispatch memory stamps). The one rule ms3CleavageOf exposes to the executor.
    inline Ms3Cleavage rawMassCleavage(const std::string& ion_type, int ion_index, int nominal)
    {
      if (ion_index > 0 && !ion_type.empty() && ion_type != kUnassignedIonType) return {ion_type, ion_index};
      return {std::string(kUnassignedIonType), nominal};
    }

    // ADR-0066: the per-charge test of a governed plan. Isolatable (an m/z and a charge, the charge at or above the
    // floor -- the two dispatch-time skips Exploration applies, moved here so they no longer burn a slot), a window SNR
    // above the gate's over the dispatching MS2 in the window buildMS3 will command (max(iso_width, 2.0) Th, signal =
    // the charge's intensity, which buildMS3 carries as precursor_intensity_s1), and ms3Admits at the charge's
    // intensity -- the quantity the plan ranks by.
    inline bool gateAdmitsCharge(const Ms3PlanGate& gate, const Ms3Cleavage& cleavage, double mz, int charge, double iso_width,
                                 double intensity, double signal)
    {
      const int z = std::abs(charge);
      if (mz <= 0.0 || z <= 0) return false;
      if (gate.charge_floor > 0 && z < gate.charge_floor) return false;
      if (gate.spectrum != nullptr)
      {
        const double half = std::max(iso_width, 2.0) / 2.0;
        if (!(FragmentAnalysis::windowSnr(*gate.spectrum, mz - half, mz + half, signal) > gate.snr_min)) return false;
      }
      if (gate.snapshot != nullptr && !ms3Admits(*gate.snapshot, cleavage, z, intensity)) return false;
      return true;
    }

    // ADR-0066: a raw winner-scan mass's admitted charges, strongest first: the representative charge and the rest of
    // its envelope, each put through gateAdmitsCharge. A stable sort, so a tie keeps the representative first.
    inline std::vector<ChargeRecord> gatedRawCharges(const Ms3PlanGate& gate, const PeakRecord& pr, const Ms3Cleavage& cleavage)
    {
      std::vector<ChargeRecord> cands;
      ChargeRecord rep;
      rep.charge = pr.charge;
      rep.mz = pr.mz;
      rep.iso_width = pr.iso_width;
      rep.intensity = pr.intensity;
      rep.stage1_scores = pr.stage1_scores;
      cands.push_back(rep);
      for (const ChargeRecord& cr : pr.by_charge)
        if (cr.charge != pr.charge) cands.push_back(cr);
      std::stable_sort(cands.begin(), cands.end(), [](const ChargeRecord& a, const ChargeRecord& b) { return a.intensity > b.intensity; });
      std::vector<ChargeRecord> admitted;
      for (const ChargeRecord& cr : cands)
        if (gateAdmitsCharge(gate, cleavage, cr.mz, cr.charge, cr.iso_width, cr.intensity, cr.stage1_scores.precursor_intensity))
          admitted.push_back(cr);
      return admitted;
    }

    // ADR-0066: the per-run cleavage cap of a governed plan. A cleavage the proteoform already sent is a re-acquisition
    // and never takes room; a new one takes one of max_targets - |sent| slots the first time it is planned.
    struct CleavageRoom
    {
      const Ms3RegistrySnapshot* snap = nullptr;
      int room = 0;
      std::set<Ms3Cleavage> taken;

      explicit CleavageRoom(const Ms3PlanGate& gate) : snap(gate.snapshot)
      {
        room = (snap != nullptr) ? ms3NewCleavageRoom(*snap, gate.max_targets) : std::max(0, gate.max_targets);
      }

      bool admit(const Ms3Cleavage& c)
      {
        if (snap != nullptr && snap->sent.count(c) > 0) return true;
        if (taken.count(c) > 0) return true;
        if (room <= 0) return false;
        --room;
        taken.insert(c);
        return true;
      }
    };

    // ADR-0069: the yield walk. @p charges are a target's admitted charges, strongest first; each is tested at its own
    // stage-1 scores against the dispatching MS2 (gate.ms_ctx) and the ion index. Returns the charges the yield gate
    // admits, in order: under `separate` every charge is tested (each is its own scan), otherwise the walk stops at the
    // first admitted one, which anchors the MS3. Every refused charge writes an [MS3-YIELD] refused line. A target with
    // no ion index is not tested: one untested line, and every charge comes back. @p anchor_e receives the predicted
    // bond yield of the first admitted charge (0 when none, or untested) and @p tested whether the yield test ran:
    // what rank_by yield orders a plan's candidates by.
    inline const FragmentAnalysis::FragmentScores& scoresOf(const FragmentObservation* o) { return o->stage1_scores; }
    inline const FragmentAnalysis::FragmentScores& scoresOf(const ChargeRecord& c) { return c.stage1_scores; }
    inline int chargeOf(const FragmentObservation* o) { return o->frag_charge; }
    inline int chargeOf(const ChargeRecord& c) { return c.charge; }
    template <typename Obs>
    std::vector<Obs> yieldWalk(const Ms3PlanGate& gate, int precursor_id, const std::string& ion_type, int ion_index,
                               const std::vector<Obs>& charges, bool test_every_charge, double* anchor_e = nullptr,
                               bool* tested = nullptr)
    {
      if (anchor_e != nullptr) *anchor_e = 0.0;
      if (tested != nullptr) *tested = false;
      if (gate.yield == nullptr || gate.ms_ctx == nullptr || charges.empty()) return charges;
      const YieldGateConfig& yg = *gate.yield;
      // ADR-0079: under model w the plan's W ranking decides (planNextScans); this walk tests nothing.
      if (yg.model == YieldModel::W) return charges;
      if (ion_index <= 0)
      {
        const YieldInputs in = yieldInputsOf(*gate.ms_ctx, scoresOf(charges.front()), ion_index);
        logYieldVerdict("characterization", precursor_id, ion_type, ion_index, chargeOf(charges.front()), "untested", yg,
                        in, predictBondYield(yg.coefficients, in));
        return charges;
      }
      if (tested != nullptr) *tested = true;
      std::vector<Obs> admitted;
      for (const Obs& o : charges)
      {
        const YieldInputs in = yieldInputsOf(*gate.ms_ctx, scoresOf(o), ion_index);
        const YieldPrediction pred = predictBondYield(yg.coefficients, in);
        if (yieldAdmits(yg, pred))
        {
          if (admitted.empty() && anchor_e != nullptr) *anchor_e = pred.e;
          admitted.push_back(o);
          if (!test_every_charge) break;
        }
        else
          logYieldVerdict("characterization", precursor_id, ion_type, ion_index, chargeOf(o), "refused", yg, in, pred);
      }
      return admitted;
    }

    /// ADR-0069 (amended), rank_by yield, for a raw-mass pool already in its own order: the tested entries first, by
    /// predicted bond yield descending, then the untested ones (no ion index), then the refused ones, which are never
    /// emitted. Stable, so equal yields and the untested entries keep the pool's order.
    template <typename Entry>
    void rankPoolByYield(std::vector<Entry>& pool)
    {
      auto cls = [](const Entry& e) { return e.yield_refused ? 2 : (e.yield_tested ? 0 : 1); };
      std::stable_sort(pool.begin(), pool.end(), [&cls](const Entry& a, const Entry& b) {
        if (cls(a) != cls(b)) return cls(a) < cls(b);
        return cls(a) == 0 && a.yield_e > b.yield_e;
      });
    }

  } // anonymous namespace

  // ---------------------------------------------------------------------------
  // ProteoformModel free methods
  // ---------------------------------------------------------------------------

  double ProteoformModel::coveragePct() const
  {
    // Backbone-cleavage sequence coverage: fraction of the L-1 inter-residue bonds witnessed by >=1
    // fragment (NOT a residue-span union, which saturates to 1.0 from one long prefix + one long suffix).
    // Each mapped fragment reduces to exactly one cleavage in the winner-region frame: a prefix ion
    // covering [1,k] witnesses the bond after residue k (= cover_end); a suffix ion covering [c,L]
    // witnesses the bond before residue c (= cover_start-1).
    const int L = (region_start < 0) ? static_cast<int>(proteoform_sequence.size()) : (region_end - region_start);
    if (L < 2 || fragments.empty()) return 0.0;
    std::set<int> sites;   // distinct backbone-bond indices observed, in [1, L-1]
    for (const auto& kv : fragments)
    {
      const MappedFragment& f = kv.second;
      const int site = f.is_prefix ? f.cover_end : (f.cover_start - 1);
      if (site >= 1 && site <= L - 1) sites.insert(site);   // whole-protein prefix (site==L) / suffix (site==0) excluded
    }
    return static_cast<double>(sites.size()) / static_cast<double>(L - 1);
  }

  std::vector<double> ProteoformModel::combinedMs2FrameMasses() const
  {
    std::vector<double> masses;
    masses.reserve(fragments.size() * 2);
    for (const auto& kv : fragments)
    {
      const MappedFragment& f = kv.second;
      if (f.best_ms2.has_value()) masses.push_back(f.best_ms2->observed_mass);
      if (f.best_ms3.has_value()) masses.push_back(f.best_ms3->observed_mass);
    }
    std::sort(masses.begin(), masses.end());
    return masses;
  }

  // ---------------------------------------------------------------------------
  // ProteoformTracker
  // ---------------------------------------------------------------------------

  ProteoformTracker::ProteoformTracker(const Config& cfg, IdaLogger& logger) :
    config_(cfg), logger_(logger)
  {
  }

  // --- Identification entry points (#46): thin static forwarders; results are byte-identical to the
  //     former direct matcher calls. They take the caller's FragmentAnalysis& because they also run in
  //     const helpers (computeFragmentMatch_) and where no tracker instance exists (initiateNextLevel).

  int ProteoformTracker::identifyExplorationFragments(FragmentAnalysis& frag, const std::string& protein_sequence, int n,
                                                      double* masses, double* qscores, int* charges,
                                                      double* window_starts, double* window_ends,
                                                      char* ion_types, int* fragment_indices,
                                                      DeconvolvedSpectrum& stored_ms2,
                                                      FragmentAnalysis::ProteoformMatch& result,
                                                      const std::string& fragmentation_method,
                                                      double tolerance_ppm,
                                                      FragmentAnalysis::FragmentScores* frag_scores,
                                                      const FragmentAnalysis::SearchedPrSM* searched)
  {
    return frag.getTopFragmentMatches(protein_sequence, n, masses, qscores, charges,
                                      window_starts, window_ends, ion_types, fragment_indices,
                                      stored_ms2, result, fragmentation_method, tolerance_ppm, frag_scores, searched);
  }

  int ProteoformTracker::selectNextLevelTargets(FragmentAnalysis& frag, SelectionMetric selection,
                                                const std::string& protein_sequence, int n,
                                                double* masses, double* qscores, int* charges,
                                                double* window_starts, double* window_ends,
                                                char* ion_types, int* fragment_indices,
                                                DeconvolvedSpectrum& stored_ms2,
                                                FragmentAnalysis::ProteoformMatch& result,
                                                const std::string& fragmentation_method,
                                                double tolerance_ppm,
                                                FragmentAnalysis::FragmentScores* frag_scores,
                                                const FragmentAnalysis::SearchedPrSM* searched)
  {
    switch (selection)
    {
      case SelectionMetric::Intensity:
      case SelectionMetric::QScore:
        return frag.getTopFragmentMatches(protein_sequence, n, masses, qscores, charges,
                                          window_starts, window_ends, ion_types, fragment_indices,
                                          stored_ms2, result, fragmentation_method, tolerance_ppm, frag_scores, searched);
      case SelectionMetric::TerminalFragments:
        return frag.getTerminalFragmentIons(protein_sequence, n, masses, qscores, charges,
                                            window_starts, window_ends, ion_types, fragment_indices,
                                            stored_ms2, result, fragmentation_method, tolerance_ppm, frag_scores, searched);
      case SelectionMetric::AmbiguityResolution:
        return frag.getAmbiguityEnclosingIons(protein_sequence, n, masses, qscores, charges,
                                              window_starts, window_ends, ion_types, fragment_indices,
                                              stored_ms2, result, fragmentation_method, tolerance_ppm, frag_scores, searched);
      default:
        return 0;
    }
  }

  std::vector<double> ProteoformTracker::scoreCalibratedVariants(
      const std::vector<const DeconvolvedSpectrum*>& variant_spectra, const std::string& protein_sequence,
      const MS3FragmentMatcher::ProteoformContext& ctx, char fragment_ion_type, int fragment_ion_index,
      double run_offset_ppm, double tight_tolerance_ppm,
      std::vector<FragmentAnalysis::ProteoformMatch>* detailed_results, const FixedModifications& fixed_mods,
      std::vector<MS3FragmentMatcher::OffsetEvidence>* evidence)
  {
    return MS3FragmentMatcher::calibrateAndScore(variant_spectra, protein_sequence, ctx, fragment_ion_type,
                                                 fragment_ion_index, run_offset_ppm, tight_tolerance_ppm,
                                                 detailed_results, fixed_mods, evidence);
  }

  void ProteoformTracker::feedScan(int precursor_id, uint8_t ms_level, const Ms2Params& params, int scan_id,
                                   const DeconvolvedSpectrum& deconv,
                                   const FragmentAnalysis::ProteoformMatch& match, double id_score,
                                   const ScanCommand& ms2_ctx)
  {
    ProteoformModel& m = models_[precursor_id];
    m.precursor_id = precursor_id;
    m.contributing_scan_ids.insert(scan_id);

    // Capture the MS2 command context
    if (!m.has_ms2_ctx)
    {
      m.ms2_ctx = ms2_ctx;
      m.has_ms2_ctx = true;
    }

    PendingScan ps;
    ps.scan_id = scan_id;
    ps.ms_level = ms_level;
    ps.params = params;
    ps.match = match;
    ps.id_score = id_score;
    // Refine only: keep the spectrum and the acquiring command for the post-decision MS3 re-dispatch
    // (finalizeMS2 -> winner_spectrum, winner_cmd).
    if (config_.identification().method == AnnotationMethod::Refine)
    {
      ps.spectrum = std::make_shared<const DeconvolvedSpectrum>(deconv);
      ps.cmd = std::make_shared<const ScanCommand>(ms2_ctx);
    }
    for (size_t i = 0; i < deconv.size(); ++i)
    {
      const PeakGroup& pg = deconv[i];
      const int charge = pg.getMaxIntensityAbsCharge();
      auto [mz1, mz2] = pg.getMzRange(charge);
      PeakRecord pr;
      pr.mono_mass = pg.getMonoMass();
      pr.mz = (mz1 + mz2) / 2.0;
      pr.charge = charge;
      pr.intensity = static_cast<double>(pg.getChargeIntensity(charge));
      pr.iso_width = mz2 - mz1;
      pr.stage1_scores = FragmentAnalysis::FragmentScores::fromPeakGroup(pg, charge);
      pr.group_intensity = static_cast<double>(pg.getIntensity());
      // The FULL envelope alongside the representative charge, so fragment_charges has real
      // candidates. Same arithmetic as the four lines above, once per present charge. No SNR gate and
      // no ordering here: selectNotches owns both, in one place (ADR-0016).
      auto [z_lo, z_hi] = pg.getAbsChargeRange();
      for (int z = z_lo; z <= z_hi; ++z)
      {
        auto [zmz1, zmz2] = pg.getMzRange(z);
        if (zmz2 <= zmz1) { continue; }   // charge not present in this envelope
        ChargeRecord cr;
        cr.charge = z;
        cr.mz = (zmz1 + zmz2) / 2.0;
        cr.iso_width = zmz2 - zmz1;
        cr.intensity = static_cast<double>(pg.getChargeIntensity(z));
        cr.stage1_scores = FragmentAnalysis::FragmentScores::fromPeakGroup(pg, z);
        pr.by_charge.push_back(cr);
      }
      ps.peaks.push_back(pr);
    }
    m.pending.push_back(std::move(ps));
  }

  void ProteoformTracker::finalizeMS2(int precursor_id, std::optional<int> unidentified_winner_scan_id)
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return;
    ProteoformModel& m = it->second;
    if (m.pending.empty()) return;

    // 1) Pick the winner among the staged scans that actually identified a proteoform (score >= 0 and a non-empty
    //    sequence): the highest Identification score (ADR-0061 d.5, the method's score + the search's raw term), then
    //    the higher total_match_count, then the lower collision energy; a full tie keeps the first-seen.
    const auto better = [](const PendingScan& a, const PendingScan& b) {
      if (a.match.identification_score != b.match.identification_score) return a.match.identification_score > b.match.identification_score;
      if (a.match.total_match_count != b.match.total_match_count) return a.match.total_match_count > b.match.total_match_count;
      return a.params.collision_energy < b.params.collision_energy;
    };
    const PendingScan* win = nullptr;
    for (const PendingScan& ps : m.pending)
    {
      if (ps.match.score < 0 || ps.match.proteoform_sequence.empty()) continue;
      if (win == nullptr || better(ps, *win)) win = &ps;
    }

    if (win == nullptr)
    {
      // No scan identified anything -> no proteoform, no fragments, no pooled row. With a named winner scan
      // (exhaustive, ADR-0055) the model still takes that scan's masses and parameters, which is all
      // planExhaustive_ reads; it stays unidentified, so foldMs3 and every other objective still refuse it.
      if (unidentified_winner_scan_id)
      {
        for (const PendingScan& ps : m.pending)
        {
          if (ps.scan_id != *unidentified_winner_scan_id) continue;
          m.winner_scan_id = ps.scan_id;
          m.winner_peaks = ps.peaks;
          m.winner_params = ps.params;
        }
      }
      m.pending.clear();
      m.finalized = true;
      return;
    }

    // 2) Seed the model header from the winner.
    m.proteoform_sequence = win->match.proteoform_sequence;
    m.matched_protein = win->match.matched_protein;   // the chosen protein's accession travels with the model (ADR-0061 push 4b)
    m.region_start = win->match.region_start;
    m.region_end = win->match.region_end;
    m.identification_score = win->match.score;
    m.winner_scan_id = win->scan_id;

    // Retain the winner scan's RAW deconvolved peaks and the parameters it was acquired under, for
    // characterization.mode == Exhaustive (ADR-0023). Every other objective targets out of
    // `fragments`, a table of theoretical ions, which by construction keeps nothing about the masses
    // that matched no ion -- exactly the masses this mode exists to fragment.
    //
    // Captured HERE, where the winner is chosen, because that is the one point at which the winning
    // scan's peak list is both identified and still in hand. A copy, not a pointer: a pointer into a
    // scan container would tie this mode's correctness to that container's retention policy.
    m.winner_peaks = win->peaks;
    m.winner_params = win->params;
    // Refine only: the winner's spectrum, which the MS3 return path re-dispatches from after the round (ADR-0049).
    if (config_.identification().method == AnnotationMethod::Refine)
    {
      m.winner_spectrum = win->spectrum;
      m.winner_cmd = win->cmd;
    }

    // 3) Seed modifications from the winner's PTM sites (full-protein 1-based ranges).
    m.modifications.clear();
    for (const FragmentAnalysis::PTMSite& s : win->match.ptm_sites)
    {
      m.modifications.push_back(ModificationState{s.mass_shift, s.start_position, s.end_position, 0.0, 0.0});
    }

    // 3b) identification.method refine (ADR-0049): keep the winner's candidate record on the model, and with two or
    //     more totals the masses the two best paths explain differently -- the discriminating targets, intensity-desc.
    //     The paths index the winner scan's masses in Refine's own order, so that list is rebuilt from winner_peaks.
    m.refine.reset();
    if (win->match.refine)
    {
      RefineState st;
      st.candidates = win->match.refine;
      const std::vector<Refine::Path>& c = st.candidates->assemble.candidates;
      if (c.size() >= 2)
      {
        std::vector<double> masses, intensities;
        std::vector<size_t> order;
        refineMassList(m.winner_peaks, masses, intensities, order);
        const double tol_ppm = config_.level(2).tolerance_ppm;
        for (const Refine::Discriminating& d : Refine::discriminating(c[0], c[1], masses, intensities))
        {
          DiscriminatingRecord rec;
          rec.target = d;
          double best = std::numeric_limits<double>::max();
          for (size_t i = 0; i < m.winner_peaks.size(); ++i)
          {
            const double diff = std::abs(m.winner_peaks[i].mono_mass - d.mass);
            if (withinPpm(d.mass, m.winner_peaks[i].mono_mass, tol_ppm) && diff < best)
            {
              best = diff;
              rec.peak_index = static_cast<int>(i);
            }
          }
          st.records.push_back(rec);
        }
      }
      m.refine = std::move(st);
    }

    // 4) Map EVERY staged scan's already-matched fragments onto the model
    m.fragments.clear();
    m.rematched_nonwinner_.clear();   // C: rebuilt below by mapNonWinnerMs2_ for empty-own-match contributors
    for (const PendingScan& ps : m.pending)
    {
      mapScanOntoModel_(m, ps);
    }

    // 5) Narrow modifications
    narrowModifications_(m);
    ++m.update_index;
    emitPooledIDRow(m, "MS2", ScanCommandQueue::encode(m.winner_scan_id));

    // 6) Done.
    m.pending.clear();
    m.finalized = true;
  }

  void ProteoformTracker::foldMs3(int precursor_id, const std::string& trigger_ion,
                                  const std::string& trigger_scan_id)
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return;
    ProteoformModel& m = it->second;
    // Fold onto an already-identified MS2 baseline ONLY. No baseline -> nothing to refine; never reset.
    if (!m.finalized || m.proteoform_sequence.empty()) { m.pending.clear(); return; }
    if (m.pending.empty()) return;
    // Additive: map the new MS3 scan(s) onto the EXISTING fragments/winner. Do NOT clear, do NOT re-pick.
    for (const PendingScan& ps : m.pending) mapScanOntoModel_(m, ps);
    narrowModifications_(m);
    ++m.update_index;
    emitPooledIDRow(m, trigger_ion, trigger_scan_id);
    m.pending.clear();
  }

  std::vector<Ms3Target> ProteoformTracker::labelledFragments(int precursor_id, char residue, bool* has_residue) const
  {
    if (has_residue != nullptr) *has_residue = false;
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return {};
    const ProteoformModel& m = it->second;
    const int P = static_cast<int>(m.proteoform_sequence.size());
    if (P <= 0) return {};
    const int ws = (m.region_start < 0) ? 0 : m.region_start;
    const int we = (m.region_end < 0) ? P : std::min(m.region_end, P);
    const int L = we - ws;
    if (L <= 0) return {};
    if (has_residue != nullptr)
      *has_residue = m.proteoform_sequence.find(residue, ws) < static_cast<size_t>(we);

    std::vector<const MappedFragment*> pool;
    for (const auto& [key, f] : m.fragments)
    {
      // The full-length rule every targeting pool applies (ADR-0052), for any ion type (ADR-0064 D-C).
      if (!f.best_ms2.has_value() || f.ion_index >= L) continue;
      if (f.best_ms2->frag_mz <= 0.0 || f.best_ms2->frag_charge == 0) continue;   // no backing peak to isolate
      const int a = ws + f.cover_start - 1, n = f.cover_end - f.cover_start + 1;   // cover is 1-based, region frame
      if (a < 0 || n <= 0 || a + n > P) continue;
      if (m.proteoform_sequence.find(residue, a) >= static_cast<size_t>(a + n)) continue;
      pool.push_back(&f);
    }
    // Most intense first; the key breaks ties so the order never depends on the hash map's.
    std::sort(pool.begin(), pool.end(), [](const MappedFragment* x, const MappedFragment* y) {
      if (x->best_ms2->intensity != y->best_ms2->intensity) return x->best_ms2->intensity > y->best_ms2->intensity;
      if (x->ion_type != y->ion_type) return x->ion_type < y->ion_type;
      return x->ion_index < y->ion_index;
    });
    std::vector<Ms3Target> out;
    out.reserve(pool.size());
    for (const MappedFragment* f : pool)
    {
      const FragmentObservation& o = *f->best_ms2;
      Ms3Target t;
      t.ion_type = f->ion_type;
      t.ion_index = f->ion_index;
      t.frag_mz = o.frag_mz;
      t.frag_charge = o.frag_charge;
      t.frag_mass = o.observed_mass;
      t.iso_width = o.iso_width;
      t.stage0_params = o.params;
      t.stage1_scores = o.stage1_scores;
      out.push_back(std::move(t));
    }
    return out;
  }

  std::vector<Ms3Target> ProteoformTracker::labelledFragmentCharges(int precursor_id, const std::string& ion_type,
                                                                   int ion_index) const
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return {};
    auto fit = it->second.fragments.find(FragmentKey{ion_type, ion_index});
    if (fit == it->second.fragments.end()) return {};
    const MappedFragment& f = fit->second;
    // best_ms2 first, then the other charges in charge order; a stable intensity sort keeps that order on a tie
    // (the order planNextScans' chargesOf walks a fragment's charges in).
    std::vector<const FragmentObservation*> cands;
    if (f.best_ms2.has_value()) cands.push_back(&(*f.best_ms2));
    std::vector<const FragmentObservation*> others;
    for (const auto& kv : f.ms2_by_charge)
      if (!f.best_ms2.has_value() || kv.first != f.best_ms2->frag_charge) others.push_back(&kv.second);
    std::sort(others.begin(), others.end(),
              [](const FragmentObservation* a, const FragmentObservation* b) { return a->frag_charge < b->frag_charge; });
    cands.insert(cands.end(), others.begin(), others.end());
    std::stable_sort(cands.begin(), cands.end(),
                     [](const FragmentObservation* a, const FragmentObservation* b) { return a->intensity > b->intensity; });
    std::vector<Ms3Target> out;
    for (const FragmentObservation* o : cands)
    {
      if (o->frag_mz <= 0.0 || o->frag_charge == 0) continue;   // no backing peak to isolate
      Ms3Target t;
      t.ion_type = f.ion_type;
      t.ion_index = f.ion_index;
      t.frag_mz = o->frag_mz;
      t.frag_charge = o->frag_charge;
      t.frag_mass = o->observed_mass;
      t.iso_width = o->iso_width;
      t.stage0_params = o->params;
      t.stage1_scores = o->stage1_scores;
      out.push_back(std::move(t));
    }
    return out;
  }

  std::vector<SpsPeak> ProteoformTracker::labelledPeaks(int precursor_id, char residue) const
  {
    std::vector<SpsPeak> out;
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return out;
    const ProteoformModel& m = it->second;
    const int P = static_cast<int>(m.proteoform_sequence.size());
    const int ws = (m.region_start < 0) ? 0 : m.region_start;
    for (const Ms3Target& frag : labelledFragments(precursor_id, residue))
    {
      const MappedFragment& f = m.fragments.at(FragmentKey{frag.ion_type, frag.ion_index});
      // The labelled residues it spans, in labelledFragments' frame (cover is 1-based, region frame).
      std::vector<int> cys;
      const int a = ws + f.cover_start - 1, n = f.cover_end - f.cover_start + 1;
      for (int i = std::max(a, 0); i < std::min(a + n, P); ++i)
        if (m.proteoform_sequence[static_cast<size_t>(i)] == residue) cys.push_back(i + 1);
      for (Ms3Target& t : labelledFragmentCharges(precursor_id, frag.ion_type, frag.ion_index))
      {
        // The observation this charge's target was built from: best_ms2, or its charge's entry of ms2_by_charge.
        double intensity = 0.0;
        if (f.best_ms2.has_value() && f.best_ms2->frag_charge == t.frag_charge && f.best_ms2->frag_mz == t.frag_mz)
          intensity = f.best_ms2->intensity;
        else
          for (const auto& kv : f.ms2_by_charge)
            if (kv.second.frag_charge == t.frag_charge && kv.second.frag_mz == t.frag_mz) intensity = kv.second.intensity;
        SpsPeak p;
        p.target = std::move(t);
        p.intensity = intensity;
        p.cys_positions = cys;
        out.push_back(std::move(p));
      }
    }
    std::stable_sort(out.begin(), out.end(), [](const SpsPeak& x, const SpsPeak& y) {
      if (x.intensity != y.intensity) return x.intensity > y.intensity;
      if (x.target.ion_type != y.target.ion_type) return x.target.ion_type < y.target.ion_type;
      if (x.target.ion_index != y.target.ion_index) return x.target.ion_index < y.target.ion_index;
      return std::abs(x.target.frag_charge) < std::abs(y.target.frag_charge);
    });
    return out;
  }

  std::vector<Ms3Target> ProteoformTracker::planNextScans(int precursor_id, const Ms3PlanGate* gate)
  {
    // "This run fired no MS3" resolves to one of TEN causes below (seven return sites; the last one
    // splits four ways by objective). Every one of them used to return an empty plan silently,
    // leaving the reason to be inferred from empty columns in pooled_identification.tsv. Name it
    // instead (ADR-0020). The zero-target outcome is frequently CORRECT -- ambiguity mode with every
    // modification already localized has nothing an MS3 could narrow -- so this is an explanation,
    // not a warning, and there is deliberately no severity attached to it.
    //
    // stdout by design, and stdout ONLY: the engine has no file stream for decisions, and adding one
    // to ida.log would move all 17 log goldens. Accepted consequence -- an instrument acquisition
    // discards the engine's stdout, so this is visible in offline Flash.exe runs and in CI (which
    // greps regression-stdout.txt) but NOT in an instrument run folder. Every other engine marker
    // ([TRACK-CREATE], [EXPL-WINNER], [EXPL-ABORT]) already has exactly this limitation.
    auto no_plan = [precursor_id](const char* reason) -> std::vector<Ms3Target> {
      EventLine() << "[MS3-PLAN] precursor_id=" << precursor_id
                << " targets=0 reason=" << reason;
      return {};
    };

    auto it = models_.find(precursor_id);
    if (it == models_.end()) return no_plan("no_model");
    ProteoformModel& m = it->second;
    CharacterizationObjective obj = config_.characterization().objective;
    // No identified model / no captured MS2 context -> no plan (ADR-0002). Exhaustive alone plans for an
    // unidentified Precursor: its targets are the winner scan's masses, not ions of a proteoform (ADR-0055).
    if (m.proteoform_sequence.empty() && obj != CharacterizationObjective::Exhaustive)
      return no_plan("unidentified_precursor");
    // The protein-level inclusion list: no MS3 for a live winner not on it (an unidentified exhaustive model has no protein).
    if (!config_.characterization().listsProtein(m.matched_protein)) return no_plan("protein_not_listed");
    if (!m.has_ms2_ctx) return no_plan("no_ms2_context");

    const int budget = config_.level(2).max_targets;  // reuse the MS2 max_targets as the MS3 budget
    if (budget <= 0) return no_plan("zero_budget");

    // The fork sits HERE deliberately: after every context/budget guard, so those report through the SAME
    // reason strings in every mode, and before the objective-keyed pool build below, which exhaustive
    // replaces wholesale (ADR-0023). An unidentified model without a winner scan reports no_winner_scan.
    if (obj == CharacterizationObjective::Exhaustive) return planExhaustive_(m, precursor_id, budget, gate);

    // Discriminating (ADR-0049): until the round's decision fires, the targets are the masses that tell Refine's two best
    // paths apart. Once it has fired (or with no candidate record), the decided model's windows are localized exactly as
    // under ambiguity -- the branch below.
    if (obj == CharacterizationObjective::Discriminating)
    {
      if (m.refine && !m.refine->decided)
      {
        std::vector<Ms3Target> plan = planDiscriminating_(m, precursor_id, budget, gate);
        // Still undecided: the round's plan (possibly empty while dispatched records await their return). Decided here
        // means planDiscriminating_ found the round could never complete through MS3 and fell through: plan the same
        // model as ambiguity in this same call rather than leave the precursor with no MS3 of any kind.
        if (!m.refine->decided) return plan;
      }
      obj = CharacterizationObjective::Ambiguity;
    }

    const int P = static_cast<int>(m.proteoform_sequence.size());
    if (P <= 0) return no_plan("empty_sequence");
    const int ws = (m.region_start < 0) ? 0 : m.region_start;
    const int we = (m.region_end < 0) ? P : m.region_end;
    const int L = we - ws;  // winner-region residue count (fragment frame)
    if (L <= 0) return no_plan("empty_region");

    // --- 1) Choose ordered target fragments by objective ----------------------------------------
    // Each chosen fragment MUST carry a best-MS2 observation (the MS3 isolation descriptors come
    // from it). Dedup by FragmentKey. Bounded by budget.
    std::vector<const MappedFragment*> targets;
    std::set<FragmentKey> chosen;

    // The one admission test every ion-labelled pool below applies (ADR-0052). A full-length ion
    // (b_L, y_L: ion_index == L, so it spans the whole region) is the precursor itself, not a
    // fragment -- re-fragmenting it yields nothing the MS2 could not -- yet it contains every
    // ambiguous range and its interior is every bond, so without this test it wins under both
    // ambiguity and coverage. Applied where the pools are BUILT, not inside add_target: add_target's
    // `false` means "budget full" to its callers, which `break` on it. Exhaustive does not come here.
    //
    // A governed plan (ADR-0066) adds the gate's per-charge test here too: a fragment with no admitted charge never
    // enters a pool, so the next one takes its slot in the same intensity order. Its admitted charges, strongest
    // first, are computed once per fragment (chargesOf) and anchor and notch the emitted target below.
    std::map<FragmentKey, std::vector<const FragmentObservation*>> gated_charges;
    auto chargesOf = [&](const MappedFragment& f) -> const std::vector<const FragmentObservation*>& {
      const FragmentKey key{f.ion_type, f.ion_index};
      auto cached = gated_charges.find(key);
      if (cached != gated_charges.end()) return cached->second;
      // best_ms2 first, then the other charges in charge order; a stable intensity sort keeps that order on a tie.
      std::vector<const FragmentObservation*> cands;
      if (f.best_ms2.has_value()) cands.push_back(&(*f.best_ms2));
      std::vector<const FragmentObservation*> others;
      for (const auto& kv : f.ms2_by_charge)
        if (!f.best_ms2.has_value() || kv.first != f.best_ms2->frag_charge) others.push_back(&kv.second);
      std::sort(others.begin(), others.end(),
                [](const FragmentObservation* a, const FragmentObservation* b) { return a->frag_charge < b->frag_charge; });
      cands.insert(cands.end(), others.begin(), others.end());
      std::stable_sort(cands.begin(), cands.end(),
                       [](const FragmentObservation* a, const FragmentObservation* b) { return a->intensity > b->intensity; });
      std::vector<const FragmentObservation*> admitted;
      for (const FragmentObservation* o : cands)
        if (gate != nullptr
            && gateAdmitsCharge(*gate, key, o->frag_mz, o->frag_charge, o->iso_width, o->intensity, o->stage1_scores.precursor_intensity))
          admitted.push_back(o);
      return gated_charges.emplace(key, std::move(admitted)).first->second;
    };
    auto eligible = [L, gate, &chargesOf](const MappedFragment& f) {
      return f.best_ms2.has_value() && f.ion_index < L && (gate == nullptr || !chargesOf(f).empty());
    };
    // Bonds an MS3 re-feed of this parent could witness: prefix [1..k] -> bonds 1..k-1; suffix
    // [c..L] -> bonds c..L-1. Empty for a one-residue ion (b1, y1), whose MS3 cleaves nothing.
    auto interior = [L](const MappedFragment& f) -> std::pair<int, int> {
      return {f.is_prefix ? 1 : f.cover_start, f.is_prefix ? (f.cover_end - 1) : (L - 1)};
    };
    auto by_intensity = [](const MappedFragment* a, const MappedFragment* b) {
      return a->best_ms2->intensity > b->best_ms2->intensity;  // strongest first
    };

    // A governed plan's cleavage cap (ADR-0066): a cleavage the proteoform never sent takes a slot of
    // max_targets - |sent|; once they are used a new one is SKIPPED -- `true`, not "budget full", so the callers go on
    // to the next candidate (a re-acquisition of a sent cleavage still fits).
    CleavageRoom room(gate != nullptr ? *gate : Ms3PlanGate{});
    // ADR-0069: the yield gate's verdict per fragment, made once (a fragment can be offered by several ambiguity lists):
    // the charges it admits, strongest first; empty = refused. Tested after the gate's other per-charge tests and
    // BEFORE room.admit, so a refused fragment takes no budget place and no cleavage slot.
    const bool yield_on = gate != nullptr && gate->yield != nullptr;
    const bool separate_charges = config_.characterization().fragment_charges == ChargeAcquisitionMode::Separate;
    // ADR-0079: under model w the plan is decided by W, once, here: every candidate the objective's walk offers is
    // collected in the planner's order (add_target only collects), scored, ranked by W and taken from the top (below,
    // after the walk). The ADR-0069 yield walk does not run.
    const bool w_on = yield_on && gate->yield->model == YieldModel::W && gate->witness != nullptr;
    const bool yield_walk_on = yield_on && !w_on;
    std::vector<const MappedFragment*> w_pool;   // w_on: the candidates in the planner's order
    if (w_on)
    {
      // A target's bonds against the coverage model of this selection: bond j (1..k-1, between residues j and j+1 of the
      // fragment) is covered when a mapped fragment (MS2 or MS3) witnesses it. The coverage objective's test.
      gate->witness->bonds = [&m, L](const std::string& ion_type, int ion_index) -> WitnessBonds {
        WitnessBonds b;
        if (ion_index <= 0 || ion_index > L) return b;
        const char t = ion_type.empty() ? '\0' : ion_type[0];
        const bool prefix = (t == 'a' || t == 'b' || t == 'c');
        const int lo = prefix ? 1 : (L - ion_index + 1);   // region frame
        const int hi = prefix ? (ion_index - 1) : (L - 1);
        std::set<int> witnessed;
        for (const auto& kv : m.fragments)
          witnessed.insert(kv.second.is_prefix ? kv.second.cover_end : (kv.second.cover_start - 1));
        for (int r = lo; r <= hi; ++r)
        {
          const int j = prefix ? r : r - (L - ion_index);   // the fragment's own frame
          (witnessed.count(r) == 0 ? b.uncovered : b.covered).push_back(j);
        }
        b.n_uncovered = static_cast<int>(b.uncovered.size());
        return b;
      };
    }
    struct YieldPass
    {
      std::vector<const FragmentObservation*> admitted;
      double e = 0.0;   ///< the anchor's predicted bond yield
    };
    std::map<FragmentKey, YieldPass> yield_pass;
    auto yieldPassOf = [&](const MappedFragment& f) -> const YieldPass& {
      const FragmentKey key{f.ion_type, f.ion_index};
      auto cached = yield_pass.find(key);
      if (cached != yield_pass.end()) return cached->second;
      YieldPass pass;
      pass.admitted = yieldWalk(*gate, precursor_id, f.ion_type, f.ion_index, chargesOf(f), separate_charges, &pass.e);
      return yield_pass.emplace(key, std::move(pass)).first->second;
    };
    // ADR-0069 (amended): the order a plan walks its candidates in, and sends its targets in. Strongest best-MS2 first;
    // under rank_by yield then by predicted bond yield, highest first (stable, so equal yields stay strongest first),
    // a refused fragment last. Every verdict is made before the sort, so the refusals are written in intensity order.
    const bool rank_by_yield = yield_walk_on && gate->yield->rank_by == YieldRank::Yield;
    auto rankCandidates = [&](std::vector<const MappedFragment*>& v) {
      std::sort(v.begin(), v.end(), by_intensity);
      if (!rank_by_yield) return;
      for (const MappedFragment* f : v) yieldPassOf(*f);
      std::stable_sort(v.begin(), v.end(), [&](const MappedFragment* a, const MappedFragment* b) {
        const YieldPass& pa = yieldPassOf(*a);
        const YieldPass& pb = yieldPassOf(*b);
        if (pa.admitted.empty() != pb.admitted.empty()) return pb.admitted.empty();
        return pa.e > pb.e;
      });
    };
    // Engine build 1: why an ambiguity plan that had containers ended empty -- the containers refused by the gate's
    // per-charge tests (charge floor, window SNR, the 2x rule), by the yield gate, or by the cleavage cap.
    std::set<FragmentKey> containers_seen, refused_charge, refused_yield, refused_cap;
    auto add_target = [&](const MappedFragment* f) -> bool {
      if (f == nullptr || !f->best_ms2.has_value()) return false;
      const FragmentKey key{f->ion_type, f->ion_index};
      if (chosen.count(key)) return false;
      if (w_on)
      {
        // ADR-0079: collect the whole pool in the planner's order; the W ranking below takes the places.
        if (std::find(w_pool.begin(), w_pool.end(), f) == w_pool.end()) w_pool.push_back(f);
        return true;
      }
      if (yield_walk_on && yieldPassOf(*f).admitted.empty())
      {
        refused_yield.insert(key);
        return true;   // yield-refused: the next candidate takes the place
      }
      if (gate != nullptr && !room.admit(key))
      {
        refused_cap.insert(key);
        return true;   // capped: no place, the next candidate is tried
      }
      chosen.insert(key);
      targets.push_back(f);
      return static_cast<int>(targets.size()) < budget;  // false once the budget is full
    };

    // Distinguishes the two ambiguity dead-ends in the reason line below: "nothing left to resolve"
    // (every mod localized -- the expected end state of a successful run) versus "something to resolve
    // but no fragment spans it" (a real coverage gap). Both yield zero targets; only the second is a
    // reason to change the method.
    bool had_ambiguous_mod = false;

    if (obj == CharacterizationObjective::Ambiguity)
    {
      // For each still-ambiguous modification (widest range first), build the list of best-MS2
      // fragments that fully CONTAIN that range (region frame), strongest intensity first. A
      // containing fragment is the only useful MS3 target: re-fragmenting it produces internal
      // cleavages that can narrow the range. (A merely-bracketing fragment would already have
      // narrowed it, so for a genuinely ambiguous range none exists -> we must use containers.)
      // modifications are full-protein 1-based ranges; convert to the region frame via -ws to match
      // the fragment keys, exactly as narrowModifications_ does.
      std::vector<const ModificationState*> ambiguous;
      for (const ModificationState& mod : m.modifications)
        if (mod.candidate_start < mod.candidate_end) ambiguous.push_back(&mod);
      had_ambiguous_mod = !ambiguous.empty();
      std::sort(ambiguous.begin(), ambiguous.end(),
                [](const ModificationState* a, const ModificationState* b) {
                  return (a->candidate_end - a->candidate_start) > (b->candidate_end - b->candidate_start);
                });

      // Per-mod candidate container lists, each sorted by best-MS2 intensity descending.
      std::vector<std::vector<const MappedFragment*>> per_mod_candidates;
      per_mod_candidates.reserve(ambiguous.size());
      for (const ModificationState* mod : ambiguous)
      {
        const int rs_region = mod->candidate_start - ws;
        const int re_region = mod->candidate_end - ws;
        std::vector<const MappedFragment*> cands;
        for (const auto& kv : m.fragments)
        {
          const MappedFragment& f = kv.second;
          if (f.best_ms2.has_value() && f.ion_index < L && fragmentContains(f, rs_region, re_region))
          {
            containers_seen.insert(kv.first);
            if (!eligible(f)) refused_charge.insert(kv.first);   // a container no charge of which the gate admits
          }
          if (!eligible(f)) continue;
          if (!fragmentContains(f, rs_region, re_region)) continue;
          cands.push_back(&f);
        }
        rankCandidates(cands);
        per_mod_candidates.push_back(std::move(cands));
      }

      // Round-robin: pass 1 gives every mod its strongest container, then continue round-robin with
      // each mod's next-best, until the budget fills. add_target dedups by FragmentKey across mods and
      // returns false once the budget is full. A mod with no container contributes nothing.
      bool budget_full = false;
      for (size_t rank = 0; !budget_full; ++rank)
      {
        bool any_at_rank = false;
        for (const auto& cands : per_mod_candidates)
        {
          if (rank >= cands.size()) continue;
          any_at_rank = true;
          const FragmentKey key{cands[rank]->ion_type, cands[rank]->ion_index};
          if (chosen.count(key)) continue;  // already added for an earlier mod
          if (!add_target(cands[rank])) { budget_full = true; break; }
        }
        if (!any_at_rank) break;  // exhausted every mod's candidate list
      }
    }
    else if (obj == CharacterizationObjective::Coverage)
    {
      // Backbone-cleavage-site coverage (same model as ProteoformModel::coveragePct, NOT a residue-span
      // union). Each observed fragment witnesses exactly ONE bond in MS2 (prefix b_k -> bond cover_end;
      // suffix -> bond cover_start-1). "Uncovered" = the L-1 inter-residue bonds not yet witnessed.
      // MS3-ing a parent re-fragments its span, so it can witness the bonds INTERIOR to that span.
      // Target EVERY observed fragment whose interior holds >= 1 uncovered bond, strongest best-MS2
      // first, until the budget (ADR-0052). The uncovered set is computed once and never shrinks as
      // targets are chosen: one target does not excuse another because their interiors overlap. (It
      // used to -- a set cover on the assumption that an MS3 witnesses every bond inside its parent,
      // which no MS3 does; on ubiquitin it planned 2 targets of 67 against a budget of 1000.)
      //
      // NB: a residue-SPAN union (an earlier implementation) is unusable here: every fragment's span
      // is a terminal slab [1,k] or [c,L], so the complement is always an INTERNAL gap that no terminal
      // fragment can fully contain (fragmentContains) -> it selected 0 targets for all real data.
      std::set<int> uncovered;
      for (int b = 1; b <= L - 1; ++b) uncovered.insert(b);
      for (const auto& kv : m.fragments)
      {
        const MappedFragment& f = kv.second;
        const int site = f.is_prefix ? f.cover_end : (f.cover_start - 1);
        if (site >= 1 && site <= L - 1) uncovered.erase(site);  // bond already witnessed in MS2
      }

      std::vector<const MappedFragment*> cands;
      for (const auto& kv : m.fragments)
        if (eligible(kv.second)) cands.push_back(&kv.second);
      rankCandidates(cands);

      for (const MappedFragment* f : cands)
      {
        const auto [lo, hi] = interior(*f);
        if (hi < lo) continue;  // no interior bonds (e.g. b1)
        bool adds = false;
        for (int b = lo; b <= hi && !adds; ++b) adds = (uncovered.count(b) > 0);
        if (!adds) continue;  // interior already fully witnessed in MS2: an MS3 could add nothing
        if (!add_target(f)) break;  // dedup + budget bound (existing lambda; false => budget full)
      }
    }
    else  // CharacterizationObjective::Fragments
    {
      // Every mapped fragment that has a bond inside it, strongest best-MS2 first, until the budget
      // (ADR-0052): coverage without the uncovered-bond test. A one-residue ion is skipped -- its MS3
      // cleaves nothing -- and a full-length one never reaches here (eligible).
      std::vector<const MappedFragment*> cands;
      for (const auto& kv : m.fragments)
      {
        const auto [lo, hi] = interior(kv.second);
        if (eligible(kv.second) && hi >= lo) cands.push_back(&kv.second);
      }
      rankCandidates(cands);
      for (const MappedFragment* f : cands)
        if (!add_target(f)) break;  // dedup + budget bound (false => budget full)
    }

    // ADR-0079: the W decision of the plan. Every collected candidate is scored once (its commands composed, W per CE
    // variant, the target's largest W); ranked by W (rank_by yield; ties keep the planner's order) or kept in the
    // planner's order (rank_by intensity); then, as the package's rank_plan.choose: a target with no computable W is
    // failed, one with no uncovered bond no_uncovered_bond, one below the threshold below_threshold; the others take the
    // places in rank order -- the cleavage cap consulted only while a place is free (capped: no place) -- and once
    // max_targets are taken the rest are not_chosen. Under apply false (shadow) the decision is logged and the plan is
    // the planner's own: its order, the cap, the budget.
    std::map<FragmentKey, double> w_of_target;
    if (w_on)
    {
      WitnessGate& wg = *gate->witness;
      std::vector<size_t> first_rec(w_pool.size());
      for (size_t i = 0; i < w_pool.size(); ++i)
      {
        const MappedFragment& f = *w_pool[i];
        const FragmentObservation* o = chargesOf(f).front();   // the anchor: a fragment in a pool has an admitted charge
        WitnessCandidate c;
        c.ion_type = f.ion_type;
        c.ion_index = f.ion_index;
        c.charge = o->frag_charge;
        c.frag_mz = o->frag_mz;
        c.iso_width = o->iso_width;
        c.stage1_scores = o->stage1_scores;
        c.stage0_params = o->params;
        first_rec[i] = wg.scoreTarget(c, static_cast<int>(i) + 1);
      }
      auto endRec = [&](size_t i) { return i + 1 < first_rec.size() ? first_rec[i + 1] : wg.records.size(); };
      auto targetW = [&](size_t i) { return wg.records[first_rec[i]].target_w; };
      std::vector<size_t> order(w_pool.size());
      for (size_t i = 0; i < order.size(); ++i) order[i] = i;
      // Ranked: the targets with a W and an uncovered bond, by W (rank_by yield) or in the planner's order; the others after.
      auto ranked = [&](size_t i) { return !std::isnan(targetW(i)) && wg.records[first_rec[i]].bonds.n_uncovered >= 1; };
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (ranked(a) != ranked(b)) return ranked(a);
        return wg.rank_by_w && ranked(a) && targetW(a) > targetW(b);
      });
      CleavageRoom decision_room = room;   // the decision's own cap: in shadow mode the plan below uses `room`
      std::vector<size_t> gated;
      int rank = 0;
      for (const size_t i : order)
      {
        const MappedFragment& f = *w_pool[i];
        const FragmentKey key{f.ion_type, f.ion_index};
        const double tw = targetW(i);
        const int n_unc = wg.records[first_rec[i]].bonds.n_uncovered;
        w_of_target[key] = std::isnan(tw) ? -1.0 : tw;
        std::string reason;
        int room_before = -1;
        if (n_unc < 1) reason = "no_uncovered_bond";   // the package's order (rank_plan.choose): bonds, then inputs
        else if (std::isnan(tw)) reason = "failed";
        else if (!witnessAdmits(tw, wg.threshold)) reason = "below_threshold";
        else if (static_cast<int>(gated.size()) >= budget) reason = "not_chosen";
        else
        {
          room_before = decision_room.room;
          if (decision_room.admit(key))
          {
            reason = "sent";
            gated.push_back(i);
          }
          else
            reason = "capped";
        }
        const int in_sent = (gate->snapshot != nullptr && gate->snapshot->sent.count(key) > 0) ? 1 : 0;
        const int w_rank = (std::isnan(tw) || n_unc < 1) ? 0 : ++rank;   // ranked: the targets with a W and an uncovered bond
        for (size_t k = first_rec[i]; k < endRec(i); ++k)
        {
          WitnessRecord& r = wg.records[k];
          r.reason = reason;
          r.decision = reason == "sent" ? "send" : "discard";
          r.room_before = room_before;
          r.in_sent = in_sent;
          r.w_rank = w_rank;
        }
      }
      if (wg.apply)
      {
        for (const size_t i : gated)
        {
          targets.push_back(w_pool[i]);
          chosen.insert(FragmentKey{w_pool[i]->ion_type, w_pool[i]->ion_index});
        }
      }
      else
      {
        for (const MappedFragment* f : w_pool)
        {
          if (static_cast<int>(targets.size()) >= budget) break;
          const FragmentKey key{f->ion_type, f->ion_index};
          if (!room.admit(key)) continue;
          chosen.insert(key);
          targets.push_back(f);
        }
      }
      wg.eval_us = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now() - wg.ctx.eval_start).count();
      if (targets.empty() && !w_pool.empty()) return no_plan("w_gate_refused_every_candidate");
    }

    if (targets.empty())
    {
      if (obj == CharacterizationObjective::Coverage) return no_plan("no_fragment_adds_coverage");
      if (obj == CharacterizationObjective::Fragments) return no_plan("no_mapped_fragment");
      // The run-B case: MS2 alone localized every modification, so there is no range left for an MS3
      // to narrow and zero targets is the correct answer, not a failure.
      if (!had_ambiguous_mod) return no_plan("all_mods_localized");
      // Engine build 1: "no container" (nothing spans the range) is told from "containers, all refused".
      if (containers_seen.empty()) return no_plan("no_containing_fragment");
      const std::string refused = "containers_refused containers=" + std::to_string(containers_seen.size())
                                  + " refused_charge=" + std::to_string(refused_charge.size())
                                  + " refused_yield=" + std::to_string(refused_yield.size())
                                  + " refused_cap=" + std::to_string(refused_cap.size());
      return no_plan(refused.c_str());
    }

    // The plan's ranking within the chosen set (the executor dispatches in this order): strongest best-MS2 first, or
    // highest predicted bond yield first under rank_by yield. ADR-0079: under model w the plan is sent in the order the
    // W decision took it (by W), or, in shadow mode, in the planner's order -- the order a plan without the gate has.
    if (!w_on) rankCandidates(targets);
    // ADR-0073: the same targets, sent in turns between groups. The emit loop below sends `targets` in this order and
    // keeps a fragment's charges together, so under separate a fragment takes one turn.
    if (config_.characterization().send_order == Ms3SendOrder::Interleaved)
      interleaveTargets_(targets, m, obj, ws, L, gate != nullptr ? gate->snapshot : nullptr);

    // --- 2) Emit Ms3Targets, budget-bounded ---------------------------------------------------------
    // Single (default): one target per fragment from best_ms2 — byte-identical to the pre-mode build.
    // Separate: one target per observed charge state of the fragment, strongest first — N scans.
    // Multiplexed: ONE target carrying the other SNR-positive charges as notches — 1 scan.
    //
    // THE BUDGET COUNTS FRAGMENTS IN ALL THREE. Separate and Multiplexed both acquire one fragment's
    // whole envelope and both cost one slot for it; they differ only in scan count. Counting emitted
    // targets instead would make max_targets: 3 spend everything on the first fragment that happened to
    // be seen at three charges, characterising ONE cleavage site — which is the pathology the modes
    // exist to avoid, not to reproduce (ADR-0016).
    const ChargeAcquisitionMode charge_mode = config_.characterization().fragment_charges;
    const double snr_threshold = config_.targeting().snr_threshold;
    std::vector<Ms3Target> out;
    int fragments_selected = 0;
    for (const MappedFragment* f : targets)
    {
      if (fragments_selected >= budget) break;
      const size_t emitted_before_fragment = out.size();

      // A governed plan (ADR-0066) anchors on the strongest ADMITTED charge and notches from the admitted charges
      // only; ungoverned, the anchor is best_ms2 and the candidates are every charge the fragment was seen at.
      const std::vector<const FragmentObservation*>* gated = (gate != nullptr) ? &chargesOf(*f) : nullptr;
      if (gated != nullptr && gated->empty()) continue;   // unreachable: such a fragment never enters a pool
      // ADR-0069: with the yield gate on, the anchor is the first charge it admitted, and separate acquires only the
      // charges it admitted; multiplexed notches still come from `gated` and are not yield-tested.
      const std::vector<const FragmentObservation*>* acquire = yield_walk_on ? &yieldPassOf(*f).admitted : gated;
      if (acquire != nullptr && acquire->empty()) continue;   // unreachable: add_target refused it
      const FragmentObservation* anchor = (acquire != nullptr) ? acquire->front() : &(*f->best_ms2);

      // The acquisition charge set, chosen ONCE for both on-modes: anchor (best_ms2, i.e. the most
      // intense charge) plus the SNR-positive rest, most intense first, capped at a 10-plex.
      // Separate and Multiplexed then acquire exactly this set and differ only in how many scans it
      // takes -- N versus 1. Deriving both from one selectNotches call is what makes that identity
      // structural instead of a comment: they cannot drift into gating or ranking differently.
      std::vector<NotchCandidate> extra_charges;
      const bool have_charges = (gated != nullptr) ? !gated->empty() : !f->ms2_by_charge.empty();
      if (charge_mode != ChargeAcquisitionMode::Single && have_charges)
      {
        std::vector<NotchCandidate> cands;
        if (gated != nullptr)
        {
          cands.reserve(gated->size());
          for (const FragmentObservation* o : *gated)
            cands.push_back({o->frag_charge, o->frag_mz, o->iso_width, o->stage1_scores.charge_snr, o->intensity});
        }
        else
        {
          cands.reserve(f->ms2_by_charge.size());
          for (const auto& kv : f->ms2_by_charge)
            cands.push_back({kv.second.frag_charge, kv.second.frag_mz, kv.second.iso_width,
                             kv.second.stage1_scores.charge_snr, kv.second.intensity});
        }
        // The fragment-charge floor bounds the notches as it bounds the anchor: an ungoverned plan's candidates are
        // every charge the fragment was seen at, floored nowhere else.
        extra_charges = selectNotches(cands, anchor->frag_charge, snr_threshold, config_.level(2).min_charge,
                                      MAX_NOTCHES_PER_STAGE, ChargeSelection::Intensity,  // MS3 keeps intensity (ADR-0059)
                                      "MS3 " + f->ion_type + std::to_string(f->ion_index));
      }

      // Build the per-charge observation list to emit for this fragment.
      std::vector<const FragmentObservation*> obs_list;
      obs_list.push_back(anchor);   // the anchor, in every mode
      if (charge_mode == ChargeAcquisitionMode::Separate)
      {
        for (const NotchCandidate& n : extra_charges)
        {
          if (acquire != nullptr)
          {
            for (const FragmentObservation* o : *acquire)
              if (o->frag_charge == n.charge) { obs_list.push_back(o); break; }
            continue;
          }
          auto zit = f->ms2_by_charge.find(n.charge);
          if (zit != f->ms2_by_charge.end()) obs_list.push_back(&zit->second);
        }
      }

      // Multiplexed: the same set arrives as notches on ONE target, so the fragment stage isolates the
      // whole envelope in a single scan. The fragment stage owns its own MAX_NOTCHES_PER_STAGE block,
      // so this is not shared with the stage-0 precursor set the MS3 inherits from its parent.
      const std::vector<NotchCandidate> frag_notches =
          (charge_mode == ChargeAcquisitionMode::Multiplexed) ? extra_charges
                                                             : std::vector<NotchCandidate>{};

      for (const FragmentObservation* o : obs_list)
      {
        // No budget check on the additional charges of THIS fragment under "separate": the slot was
        // paid for by the per-fragment guard above, and the mode's contract is the whole envelope. In
        // the other two modes obs_list holds exactly one entry, so this is unchanged for them.
        if (charge_mode != ChargeAcquisitionMode::Separate
            && static_cast<int>(out.size()) >= budget) break;
        Ms3Target t;
        t.ion_type = f->ion_type;
        t.ion_index = f->ion_index;
        t.frag_mz = o->frag_mz;
        t.frag_charge = o->frag_charge;
        t.frag_mass = o->observed_mass;
        t.iso_width = o->iso_width;
        t.stage0_params = o->params;
        t.stage1_scores = o->stage1_scores;
        t.notches = frag_notches;  // empty unless fragment_charges == Multiplexed
        if (w_on)
        {
          // ADR-0079: the target's W (its largest over the CE variants) -- the value that sent it, or in shadow mode the
          // value the gate computed for it.
          const auto w = w_of_target.find(FragmentKey{f->ion_type, f->ion_index});
          if (w != w_of_target.end()) t.witness_w = w->second;
        }
        out.push_back(std::move(t));
      }
      // One fragment consumed, however many targets it produced.
      if (out.size() > emitted_before_fragment) ++fragments_selected;
    }
    // Counterpart to the no_plan lines: the same marker on the success path, so grepping [MS3-PLAN]
    // yields every MS3 planning decision rather than only the negative ones. fragments and targets
    // differ under separate/multiplexed charge modes -- fragments is what the budget counts (ADR-0016).
    EventLine() << "[MS3-PLAN] precursor_id=" << precursor_id
              << " targets=" << out.size()
              << " fragments=" << fragments_selected
              << " budget=" << budget
              << " objective=" << objectiveName(obj);
    return out;
  }

  std::vector<size_t> ProteoformTracker::interleavedOrder(const std::vector<std::vector<int>>& groups_of, std::vector<int> served,
                                                          const std::vector<bool>& counted)
  {
    const size_t n = groups_of.size();
    const int n_groups = static_cast<int>(served.size());
    // A target's key: the count of its least-served group. A target in no group sorts after every grouped one.
    auto keyOf = [&](size_t i) {
      int key = std::numeric_limits<int>::max();
      for (int g : groups_of[i])
        if (g >= 0 && g < n_groups) key = std::min(key, served[g]);
      return key;
    };
    std::vector<size_t> order;
    order.reserve(n);
    std::vector<bool> placed(n, false);
    for (size_t turn = 0; turn < n; ++turn)
    {
      size_t next = n;
      int next_key = 0;
      for (size_t i = 0; i < n; ++i)
      {
        if (placed[i]) continue;
        const int key = keyOf(i);
        if (next == n || key < next_key)   // strictly lower: a tie stays with the higher-ranked target
        {
          next = i;
          next_key = key;
        }
      }
      placed[next] = true;
      order.push_back(next);
      if (next < counted.size() && counted[next]) continue;   // already among the sent: it serves nobody again
      for (int g : groups_of[next])
        if (g >= 0 && g < n_groups) ++served[g];
    }
    return order;
  }

  void ProteoformTracker::interleaveTargets_(std::vector<const MappedFragment*>& targets, const ProteoformModel& m,
                                             CharacterizationObjective obj, int ws, int L,
                                             const Ms3RegistrySnapshot* snap) const
  {
    if (targets.size() < 2) return;

    // The groups. Ambiguity: one per ambiguous modification, as its region-frame range (the conversion planNextScans
    // chose the containers by). Coverage and fragments: the two termini.
    const bool by_modification = (obj == CharacterizationObjective::Ambiguity);
    std::vector<std::pair<int, int>> ranges;
    if (by_modification)
      for (const ModificationState& mod : m.modifications)
        if (mod.candidate_start < mod.candidate_end) ranges.emplace_back(mod.candidate_start - ws, mod.candidate_end - ws);
    std::vector<int> served(by_modification ? ranges.size() : 2, 0);

    // The groups of a sent cleavage, from its key alone: the proteoform may have sent it under an earlier
    // identification, so it need not be in m.fragments. Its cover is the one upsertMappedObservation_ gives the ion.
    auto groupsOfCleavage = [&](const Ms3Cleavage& c) {
      std::vector<int> groups;
      const int terminus = terminusOf(c.first);
      if (terminus < 0 || c.second <= 0) return groups;   // an unassigned raw mass belongs to no group
      if (!by_modification)
      {
        groups.push_back(terminus);
        return groups;
      }
      const int cover_start = (terminus == 0) ? 1 : (L - c.second + 1);
      const int cover_end = (terminus == 0) ? c.second : L;
      for (size_t g = 0; g < ranges.size(); ++g)
        if (cover_start <= ranges[g].first && cover_end >= ranges[g].second) groups.push_back(static_cast<int>(g));
      return groups;
    };
    if (snap != nullptr)
      for (const auto& kv : snap->sent)
        for (int g : groupsOfCleavage(kv.first)) ++served[g];

    std::vector<std::vector<int>> groups_of;
    std::vector<bool> counted;
    groups_of.reserve(targets.size());
    counted.reserve(targets.size());
    for (const MappedFragment* f : targets)
    {
      std::vector<int> groups;
      if (by_modification)
      {
        for (size_t g = 0; g < ranges.size(); ++g)
          if (fragmentContains(*f, ranges[g].first, ranges[g].second)) groups.push_back(static_cast<int>(g));
      }
      else if (const int terminus = terminusOf(f->ion_type); terminus >= 0)
        groups.push_back(terminus);
      groups_of.push_back(std::move(groups));
      counted.push_back(snap != nullptr && snap->sent.count(Ms3Cleavage{f->ion_type, f->ion_index}) > 0);
    }

    std::vector<const MappedFragment*> in_send_order;
    in_send_order.reserve(targets.size());
    for (size_t i : interleavedOrder(groups_of, std::move(served), counted)) in_send_order.push_back(targets[i]);
    targets.swap(in_send_order);
  }

  std::vector<Ms3Target> ProteoformTracker::planExhaustive_(ProteoformModel& m, int precursor_id, int budget,
                                                           const Ms3PlanGate* gate)
  {
    // Same marker and the same zero-target vocabulary as planNextScans' guards, so one grep still
    // yields every MS3 planning decision in every mode.
    auto no_plan = [precursor_id](const char* reason) -> std::vector<Ms3Target> {
      EventLine() << "[MS3-PLAN] precursor_id=" << precursor_id
                << " objective=exhaustive targets=0 reason=" << reason;
      return {};
    };

    // The winner scan's own peak list, captured at finalize (ADR-0023). Deliberately NOT a lookup into
    // a scan archive: the pool is a property of the model, so the feature does not depend on any other
    // feature's retention policy for its raw material to still exist at plan time.
    if (m.winner_peaks.empty()) return no_plan("no_winner_scan");
    // No activation test: an MS3's stage 0 replays the winner MS2 whatever its activation, ETD-family included
    // (ADR-0054 d.1, amending ADR-0023 d.3). What an unannotatable target's MS3 yields is the matcher's business.

    const double min_target_mass = config_.characterization().min_target_mass;
    const int charge_floor = config_.level(2).min_charge;
    const double tol_ppm = config_.level(2).tolerance_ppm;

    // --- 0) The mapped/unassigned label (read by the emit, and by the pool under a governed plan) ---
    // IN-TOLERANCE ONLY, and deliberately unlike mapScanOntoModel_, which falls back to the closest
    // peak OVERALL so that "a matched fragment is never dropped for lack of a peak". That is the right
    // rule for its question (does this KNOWN FRAGMENT have intensity here?) and the wrong rule for this
    // one (does this PEAK deserve a known fragment's name?): replaying the fallback would stamp a real
    // b61 onto an arbitrarily distant peak -- a confident wrong label, which is exactly what decision
    // 5's class guard exists to make impossible. ADR-0023 D-c.
    //
    // Bound against the fragment's own observed MS2-frame mass, i.e. the binding mapScanOntoModel_
    // made, read backwards. NOT against MappedFragment::theoretical_mass: that member is declared and
    // never assigned (upsertMappedObservation_ says so in as many words), so keying on it would label
    // every pool mass 'u' and the mode would never match anything.
    auto labelFor = [&](const PeakRecord& pr) -> std::pair<std::string, int> {
      const std::pair<std::string, int> unassigned{std::string(kUnassignedIonType), 0};
      const double tol_abs = pr.mono_mass * tol_ppm * 1e-6;
      const MappedFragment* best = nullptr;
      double best_diff = 0.0;
      for (const auto& kv : m.fragments)
      {
        const MappedFragment& f = kv.second;
        double mapped_mass = 0.0;
        if (f.best_ms2.has_value()) mapped_mass = f.best_ms2->observed_mass;
        else if (f.best_ms3.has_value()) mapped_mass = f.best_ms3->observed_mass;   // adjusted: also the proteoform frame
        else continue;
        if (mapped_mass <= 0.0) continue;
        const double diff = std::abs(mapped_mass - pr.mono_mass);
        if (diff > tol_abs) continue;
        // Closest wins, FragmentKey breaks an exact tie. `fragments` is an unordered_map, so a
        // first-match-wins rule would make the label depend on hash order -- reproducible within a
        // build and not across them.
        if (best == nullptr || diff < best_diff
            || (diff == best_diff && FragmentKey{f.ion_type, f.ion_index} < FragmentKey{best->ion_type, best->ion_index}))
        {
          best = &f;
          best_diff = diff;
        }
      }
      if (best == nullptr) return unassigned;
      // A label is only usable if the matcher can project through it. mapScanOntoModel_ already admits
      // a/b/c/x/y/z only, so this cannot fire today; it keeps "every target is either a KNOWN class
      // with a positive index, or the 'u'/0 sentinel" a local invariant of this function rather than
      // one inherited from a caller three files away.
      if (best->ion_type.empty() || best->ion_index <= 0
          || !MS3FragmentMatcher::isKnownIonClass(best->ion_type[0]))
        return unassigned;
      return {best->ion_type, best->ion_index};
    };

    // --- 1) The pool: this ONE scan's deconvolved masses, mapped or not ----------------------------
    // A governed plan (ADR-0066) also needs each mass's cleavage at the pool (its label, above): the gate's
    // per-charge test runs HERE, with every other filter, so a refused mass is never stamped.
    struct PoolEntry
    {
      const PeakRecord* peak = nullptr;
      int nominal = 0;
      std::vector<ChargeRecord> charges;   ///< governed: the admitted charges, strongest first
      Ms3Cleavage cleavage;                ///< governed: what the mass acquires
      std::vector<ChargeRecord> yield_admitted;   ///< rank_by yield: the charges the yield gate admits
      double yield_e = 0.0;                       ///< rank_by yield: the anchor's predicted bond yield
      bool yield_tested = false;                  ///< rank_by yield: the mass has an ion index, so the test ran
      bool yield_refused = false;                 ///< rank_by yield: every charge refused
    };
    std::vector<PoolEntry> pool;
    pool.reserve(m.winner_peaks.size());
    for (const PeakRecord& pr : m.winner_peaks)
    {
      // ORDER IS LOAD-BEARING: every filter runs HERE, and the dispatch memory is stamped only in the
      // emit loop below. See exhaustivePoolAdmits for what a premature stamp costs (ADR-0023 D-d).
      if (!exhaustivePoolAdmits(pr, min_target_mass, charge_floor)) continue;
      const int nominal = SpectralDeconvolution::getNominalMass(pr.mono_mass);
      if (m.dispatched_nominal_masses.count(nominal) > 0) continue;   // already fragmented this species
      PoolEntry entry{&pr, nominal};
      if (gate != nullptr)
      {
        const std::pair<std::string, int> label = labelFor(pr);
        entry.cleavage = rawMassCleavage(label.first, label.second, nominal);
        entry.charges = gatedRawCharges(*gate, pr, entry.cleavage);
        if (entry.charges.empty()) continue;   // no admitted charge: not a target, not stamped
      }
      pool.push_back(std::move(entry));
    }
    if (pool.empty()) return no_plan("pool_exhausted");

    // Decision 4: intensity, descending, no tiebreak -- the same rule as every other target-ranking
    // site, for ADR-0003's reason (more fragment ion means more MS3 precursor). Mapped and unassigned
    // masses rank on the identical number, so the two halves interleave rather than segregating.
    //
    // stable_sort, not sort: PeakGroup::getChargeIntensity() is 0 for any group that never went through
    // a scoring pass, so an all-ties pool is a real state (every hand-built fixture is one), and an
    // unstable sort would make WHICH masses survive a budget truncation implementation-defined.
    std::stable_sort(pool.begin(), pool.end(),
                     [](const PoolEntry& a, const PoolEntry& b) {
                       return a.peak->intensity > b.peak->intensity;
                     });
    // ADR-0069 (amended): under rank_by yield every mass gets its verdict here, before the walk, and the pool is
    // re-ranked: tested masses by predicted bond yield, then the untested ones (no ion index) in intensity order.
    const bool rank_by_yield = gate != nullptr && gate->yield != nullptr && gate->yield->rank_by == YieldRank::Yield;
    // ADR-0079: model w is refused at load under exhaustive (its raw masses cannot fill W's inputs).
    if (rank_by_yield)
    {
      const bool separate = config_.characterization().fragment_charges == ChargeAcquisitionMode::Separate;
      for (PoolEntry& e : pool)
      {
        const std::pair<std::string, int> label = labelFor(*e.peak);
        e.yield_admitted = yieldWalk(*gate, precursor_id, label.first, label.second, e.charges, separate, &e.yield_e,
                                     &e.yield_tested);
        e.yield_refused = e.yield_admitted.empty();
      }
      rankPoolByYield(pool);
    }

    // --- 3) Emit, budget-bounded -------------------------------------------------------------------
    // THE BUDGET COUNTS SPECIES, not emitted targets, exactly as it counts fragments on the mapped
    // path: separate and multiplexed acquire one species' whole charge envelope for ONE slot and differ
    // only in scan count (ADR-0016). Counting acquisitions instead is the pathology the modes exist to
    // avoid -- max_targets: 3 spent entirely on the first mass that happened to resolve at 3 charges.
    std::vector<Ms3Target> out;
    int species_selected = 0;
    CleavageRoom room(gate != nullptr ? *gate : Ms3PlanGate{});   // a governed plan's cleavage cap (ADR-0066)
    for (const PoolEntry& e : pool)
    {
      if (species_selected >= budget) break;
      const PeakRecord& pr = *e.peak;
      const std::pair<std::string, int> label = labelFor(pr);
      // ADR-0069: yield-refused -- before the cap, so it takes no slot; not emitted, not stamped. A mass that matches no
      // ion (label index 0) is admitted untested.
      std::vector<ChargeRecord> yield_admitted;
      const bool separate = config_.characterization().fragment_charges == ChargeAcquisitionMode::Separate;
      if (rank_by_yield)
      {
        if (e.yield_refused) continue;
        yield_admitted = e.yield_admitted;
      }
      else if (gate != nullptr && gate->yield != nullptr)
      {
        yield_admitted = yieldWalk(*gate, precursor_id, label.first, label.second, e.charges, separate);
        if (yield_admitted.empty()) continue;
      }
      // Capped (ADR-0066): a new cleavage with no room left is skipped -- not emitted, not stamped.
      if (gate != nullptr && !room.admit(e.cleavage))
      {
        continue;
      }

      emitRawMassTarget_(m, pr, label.first, label.second, "exhaustive", out, gate != nullptr ? &e.charges : nullptr,
                         (gate != nullptr && gate->yield != nullptr) ? &yield_admitted : nullptr);

      // Stamped only now: after every filter, and after the mass has actually become a target. The set
      // is monotone and dispatched-but-never-returned counts as done, so a stamp made any earlier is a
      // species this Precursor can never revisit (ADR-0023 D-d, d7).
      m.dispatched_nominal_masses.insert(e.nominal);
      ++species_selected;
    }

    EventLine() << "[MS3-PLAN] precursor_id=" << precursor_id
              << " objective=" << objectiveName(CharacterizationObjective::Exhaustive)
              << " identified=" << (m.proteoform_sequence.empty() ? 0 : 1)
              << " pool=" << pool.size()
              << " targets=" << out.size()
              << " species=" << species_selected
              << " truncated=" << (static_cast<int>(pool.size()) - species_selected)
              << " budget=" << budget;
    return out;
  }

  void ProteoformTracker::emitRawMassTarget_(const ProteoformModel& m, const PeakRecord& pr, const std::string& ion_type,
                                             int ion_index, const char* mode_name, std::vector<Ms3Target>& out,
                                             const std::vector<ChargeRecord>* charges,
                                             const std::vector<ChargeRecord>* acquire) const
  {
    const ChargeAcquisitionMode charge_mode = config_.characterization().fragment_charges;
    const double snr_threshold = config_.targeting().snr_threshold;

    // A governed plan (ADR-0066) hands the mass's admitted charges, strongest first: the first anchors and the notches
    // come from these only. Otherwise the representative charge anchors and the whole envelope is the candidate set.
    const bool gated = (charges != nullptr && !charges->empty());
    const std::vector<ChargeRecord>& envelope = gated ? *charges : pr.by_charge;
    // ADR-0069: the yield gate's admitted charges anchor and are what separate acquires; the notches stay `envelope`.
    const std::vector<ChargeRecord>* anchors = (acquire != nullptr && !acquire->empty()) ? acquire : (gated ? charges : nullptr);
    const int anchor_charge = (anchors != nullptr) ? anchors->front().charge : pr.charge;

    // The acquisition charge set, chosen ONCE for both on-modes from the peak's own envelope: anchor
    // plus the SNR-positive rest, most intense first, capped at a 10-plex. One selectNotches call for
    // both is what keeps "they differ only in scan count" structural rather than aspirational.
    std::vector<NotchCandidate> extra_charges;
    if (charge_mode != ChargeAcquisitionMode::Single && !envelope.empty())
    {
      std::vector<NotchCandidate> cands;
      cands.reserve(envelope.size());
      for (const ChargeRecord& cr : envelope)
        cands.push_back({cr.charge, cr.mz, cr.iso_width, cr.stage1_scores.charge_snr, cr.intensity});
      extra_charges = selectNotches(cands, anchor_charge, snr_threshold, config_.level(2).min_charge,  // the fragment-charge floor
                                    MAX_NOTCHES_PER_STAGE,
                                    ChargeSelection::Intensity,  // MS3 keeps intensity (ADR-0059)
                                    std::string("MS3 ") + mode_name + " m=" + std::to_string(pr.mono_mass));
    }
    // Multiplexed puts that set on ONE command as notches; separate spends one command per member.
    const std::vector<NotchCandidate> frag_notches =
        (charge_mode == ChargeAcquisitionMode::Multiplexed) ? extra_charges : std::vector<NotchCandidate>{};

    // NOT named `emit`: Qt's qobjectdefs.h defines `emit` as an EMPTY macro, and OpenMS links
    // Qt6Core, so `auto emit = ...` preprocesses to `auto = ...` -- MSVC then reports
    // "no variable declared before '='" on a line that looks perfectly valid.
    auto emitTarget = [&](double mz, int charge, double iso_width, const FragmentAnalysis::FragmentScores& s) {
      Ms3Target t;
      t.ion_type = ion_type;
      t.ion_index = ion_index;
      t.frag_mz = mz;
      t.frag_charge = charge;
      t.frag_mass = pr.mono_mass;
      t.iso_width = iso_width;
      // stage[0] REPLAYS the MS2 that produced this mass (ADR-0003), and for an unassigned mass there
      // is no per-ion best observation to source it from -- the winner scan's own params ARE the
      // acquisition that produced it, for mapped and unassigned masses alike.
      t.stage0_params = m.winner_params;
      t.stage1_scores = s;
      t.notches = frag_notches;   // empty unless fragment_charges == Multiplexed
      out.push_back(std::move(t));
    };

    if (anchors != nullptr)
      emitTarget(anchors->front().mz, anchors->front().charge, anchors->front().iso_width, anchors->front().stage1_scores);
    else
      emitTarget(pr.mz, pr.charge, pr.iso_width, pr.stage1_scores);
    if (charge_mode == ChargeAcquisitionMode::Separate)
    {
      const std::vector<ChargeRecord>& members = (acquire != nullptr && !acquire->empty()) ? *acquire : envelope;
      for (const NotchCandidate& n : extra_charges)
      {
        for (const ChargeRecord& cr : members)
          if (cr.charge == n.charge) { emitTarget(cr.mz, cr.charge, cr.iso_width, cr.stage1_scores); break; }
      }
    }
  }

  std::vector<Ms3Target> ProteoformTracker::planDiscriminating_(ProteoformModel& m, int precursor_id, int budget,
                                                               const Ms3PlanGate* gate)
  {
    // The same marker and zero-target vocabulary as the other planners.
    auto no_plan = [precursor_id](const char* reason) -> std::vector<Ms3Target> {
      EventLine() << "[MS3-PLAN] precursor_id=" << precursor_id
                << " objective=" << objectiveName(CharacterizationObjective::Discriminating)
                << " targets=0 reason=" << reason;
      return {};
    };

    RefineState& st = *m.refine;
    // One total (Detect found no level): nothing tells two paths apart, so there is nothing to acquire.
    if (st.records.empty() || !st.candidates || st.candidates->assemble.candidates.size() < 2) return no_plan("single_candidate");

    // Nothing left to dispatch AND nothing awaiting a return: the round can never complete through the MS3 path, so the
    // decision would never fire and the precursor would get no MS3 of any kind. Decide now (candidate 0 stands, no
    // recount, no pooled row) and let planNextScans plan the model as ambiguity in the same call. A round with a
    // dispatched record still awaiting its return keeps waiting: the decision never fires on a partial round.
    auto awaiting_return = [&st]() {
      for (const DiscriminatingRecord& r : st.records)
        if (r.dispatched && !r.returned) return true;
      return false;
    };
    auto dead_end = [&](const char* reason) -> std::vector<Ms3Target> {
      if (awaiting_return()) return no_plan(reason);
      st.decided = true;
      EventLine() << "[DISCRIMINATING] precursor_id=" << precursor_id << " decided=fallthrough reason=" << reason;
      return {};
    };

    // --- 1) The pool: records not dispatched, isolatable, of a species this Precursor has not fragmented ------------
    // The isolatability/charge-floor test is planExhaustive_'s (exhaustivePoolAdmits, no mass floor: min_target_mass is
    // exhaustive's knob) and for its reason: a mass Exploration drops downstream must not be stamped into the monotone
    // dispatch memory first (ADR-0023 D-d). A record with no winner peak (peak_index -1) has nothing to isolate.
    // A governed plan (ADR-0066) applies its per-charge test here too, so a refused record is never dispatched.
    const int charge_floor = config_.level(2).min_charge;
    struct PoolEntry
    {
      DiscriminatingRecord* rec = nullptr;
      int nominal = 0;
      std::vector<ChargeRecord> charges;   ///< governed: the admitted charges, strongest first
      Ms3Cleavage cleavage;                ///< governed: what the mass acquires (the best path's ion, else 'u')
      std::vector<ChargeRecord> yield_admitted;   ///< rank_by yield: the charges the yield gate admits
      double yield_e = 0.0;                       ///< rank_by yield: the anchor's predicted bond yield
      bool yield_tested = false;                  ///< rank_by yield: the record has a winner-path ion, so the test ran
      bool yield_refused = false;                 ///< rank_by yield: every charge refused
    };
    std::vector<PoolEntry> pool;
    for (DiscriminatingRecord& rec : st.records)
    {
      if (rec.dispatched) continue;
      if (rec.peak_index < 0 || rec.peak_index >= static_cast<int>(m.winner_peaks.size())) continue;
      const PeakRecord& pr = m.winner_peaks[rec.peak_index];
      if (!exhaustivePoolAdmits(pr, 0.0, charge_floor)) continue;
      const int nominal = SpectralDeconvolution::getNominalMass(pr.mono_mass);
      if (m.dispatched_nominal_masses.count(nominal) > 0) continue;
      PoolEntry entry{&rec, nominal};
      if (gate != nullptr)
      {
        const std::optional<Refine::Path::Ion>& ion_a = rec.target.ion_a;
        entry.cleavage = rawMassCleavage(ion_a ? std::string(1, ion_a->type) : std::string(kUnassignedIonType),
                                         ion_a ? ion_a->index : 0, nominal);
        entry.charges = gatedRawCharges(*gate, pr, entry.cleavage);
        if (entry.charges.empty()) continue;   // no admitted charge: not dispatched, not stamped
      }
      pool.push_back(std::move(entry));
    }
    if (pool.empty()) return dead_end("pool_exhausted");
    // ADR-0069 (amended): under rank_by yield every record gets its verdict here, at the winner path's ion, and the
    // pool is re-ranked: tested records by predicted bond yield, then the untested ones in the records' order.
    const bool rank_by_yield = gate != nullptr && gate->yield != nullptr && gate->yield->rank_by == YieldRank::Yield;
    // ADR-0079: model w is refused at load under discriminating (its raw masses cannot fill W's inputs).
    if (rank_by_yield)
    {
      const bool separate = config_.characterization().fragment_charges == ChargeAcquisitionMode::Separate;
      for (PoolEntry& e : pool)
      {
        const std::optional<Refine::Path::Ion>& yion = e.rec->target.ion_a;
        e.yield_admitted = yieldWalk(*gate, precursor_id, yion ? std::string(1, yion->type) : std::string(kUnassignedIonType),
                                     yion ? yion->index : 0, e.charges, separate, &e.yield_e, &e.yield_tested);
        e.yield_refused = e.yield_admitted.empty();
      }
      rankPoolByYield(pool);
    }

    // --- 2) Emit, budget-bounded, in the records' order (intensity-desc, Refine::discriminating) --------------------
    // The budget counts SPECIES, as in planExhaustive_ (ADR-0016).
    const std::vector<Refine::Path>& c = st.candidates->assemble.candidates;
    std::vector<Ms3Target> out;
    int species_selected = 0;
    std::ostringstream masses;
    masses << std::fixed << std::setprecision(4);
    CleavageRoom room(gate != nullptr ? *gate : Ms3PlanGate{});   // a governed plan's cleavage cap (ADR-0066)
    for (const PoolEntry& e : pool)
    {
      if (species_selected >= budget) break;
      if (m.dispatched_nominal_masses.count(e.nominal) > 0) continue; // a second record of a species stamped above
      DiscriminatingRecord& rec = *e.rec;
      const PeakRecord& pr = m.winner_peaks[rec.peak_index];
      // ADR-0069: yield-refused -- before the cap, so it takes no slot; not dispatched, not stamped. Tested at the winner
      // path's ion; a mass only the second path explains has no ion index and is admitted untested.
      std::vector<ChargeRecord> yield_admitted;
      const bool separate = config_.characterization().fragment_charges == ChargeAcquisitionMode::Separate;
      if (rank_by_yield)
      {
        if (e.yield_refused) continue;
        yield_admitted = e.yield_admitted;
      }
      else if (gate != nullptr && gate->yield != nullptr)
      {
        const std::optional<Refine::Path::Ion>& yion = rec.target.ion_a;
        yield_admitted = yieldWalk(*gate, precursor_id, yion ? std::string(1, yion->type) : std::string(kUnassignedIonType),
                                   yion ? yion->index : 0, e.charges, separate);
        if (yield_admitted.empty()) continue;
      }
      // Capped (ADR-0066): a new cleavage with no room left is skipped -- not dispatched, not stamped.
      if (gate != nullptr && !room.admit(e.cleavage))
      {
        continue;
      }
      // Labelled with the winner path's ion only. A mass only the second path explains goes out unassigned ('u'/0, as
      // planExhaustive_ labels a mass with no ion identity), so the generic MS3 return path does not match and fold
      // path b's claim against the winner's (path a's) context; recordDiscriminatingScan still finds the record by mass
      // and tests both paths' ions.
      const std::optional<Refine::Path::Ion>& ion = rec.target.ion_a;
      const std::string ion_type = ion ? std::string(1, ion->type) : std::string(kUnassignedIonType);
      const int ion_index = ion ? ion->index : 0;

      emitRawMassTarget_(m, pr, ion_type, ion_index, "discriminating", out, gate != nullptr ? &e.charges : nullptr,
                         (gate != nullptr && gate->yield != nullptr) ? &yield_admitted : nullptr);

      rec.dispatched = true;
      m.dispatched_nominal_masses.insert(e.nominal);
      if (species_selected > 0) masses << ';';
      masses << pr.mono_mass << ':' << ionLabel(rec.target.ion_a) << '|' << ionLabel(rec.target.ion_b);
      ++species_selected;
    }

    {
      std::ostringstream line;
      line << std::fixed << std::setprecision(2);
      line << "[DISCRIMINATING] precursor_id=" << precursor_id << " pair=" << c[0].total << '/' << c[1].total << " S=" << c[0].score << '/'
           << c[1].score << " candidates=" << st.records.size() << " dispatched=" << species_selected
           << " masses=" << (species_selected > 0 ? masses.str() : std::string("-"));
      EventLine() << line.str();
    }
    EventLine() << "[MS3-PLAN] precursor_id=" << precursor_id
              << " objective=" << objectiveName(CharacterizationObjective::Discriminating)
              << " pool=" << pool.size()
              << " targets=" << out.size()
              << " species=" << species_selected
              << " truncated=" << (static_cast<int>(pool.size()) - species_selected)
              << " budget=" << budget;
    return out;
  }

  std::vector<size_t> ProteoformTracker::ambiguousModsContainedBy(int precursor_id, const std::string& ion_type,
                                                                 int ion_index) const
  {
    std::vector<size_t> out;
    const auto it = models_.find(precursor_id);
    if (it == models_.end()) return out;
    const ProteoformModel& m = it->second;
    const auto f = m.fragments.find(FragmentKey {ion_type, ion_index});
    if (f == m.fragments.end()) return out;
    const int ws = (m.region_start < 0) ? 0 : m.region_start;
    for (size_t i = 0; i < m.modifications.size(); ++i)
    {
      const ModificationState& mod = m.modifications[i];
      if (mod.candidate_start >= mod.candidate_end) continue;   // localized
      if (fragmentContains(f->second, mod.candidate_start - ws, mod.candidate_end - ws)) out.push_back(i);
    }
    return out;
  }

  bool ProteoformTracker::recordDiscriminatingScan(int precursor_id, double fragment_mass, const DeconvolvedSpectrum& ms3,
                                                   double run_offset_ppm, double tight_ppm)
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return false;
    ProteoformModel& m = it->second;
    if (!m.refine || !m.refine->candidates || m.refine->candidates->assemble.candidates.size() < 2) return false;
    RefineState& st = *m.refine;
    // Records are frozen once the round has decided: nothing reads them afterwards, so skip the pieces test.
    if (st.decided) return false;

    // The record of this mass: the nearest within the level-2 tolerance (the MS3 was commanded at the winner peak's mass).
    const double tol_ppm = config_.level(2).tolerance_ppm;
    DiscriminatingRecord* rec = nullptr;
    double best = std::numeric_limits<double>::max();
    for (DiscriminatingRecord& r : st.records)
    {
      const double diff = std::abs(r.target.mass - fragment_mass);
      if (withinPpm(r.target.mass, fragment_mass, tol_ppm) && diff < best)
      {
        best = diff;
        rec = &r;
      }
    }
    if (rec == nullptr) return false;

    // Pool: a path is supported by this mass once ANY of its scans' pieces fit (decision 8).
    const std::vector<Refine::Path>& c = st.candidates->assemble.candidates;
    const Refine::PieceVerdict v = Refine::pieceTest(ms3, std::string(m.proteoform_sequence), c[0], c[1], rec->target, run_offset_ppm, tight_ppm,
                                                       config_.identification().fixed_mods);
    rec->fits_a = rec->fits_a || v.fits_a;
    rec->fits_b = rec->fits_b || v.fits_b;
    rec->returned = true;
    ++rec->scans;

    // The round is complete when every dispatched record has returned at least once.
    bool any_dispatched = false, all_returned = true;
    for (const DiscriminatingRecord& r : st.records)
    {
      if (!r.dispatched) continue;
      any_dispatched = true;
      all_returned = all_returned && r.returned;
    }
    return !st.decided && any_dispatched && all_returned;
  }

  bool ProteoformTracker::decideRefine(int precursor_id)
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return false;
    ProteoformModel& m = it->second;
    if (!m.refine || m.refine->decided || !m.refine->candidates || m.refine->candidates->assemble.candidates.size() < 2) return false;
    RefineState& st = *m.refine;
    const std::vector<Refine::Path>& c = st.candidates->assemble.candidates;
    const Refine::Path& a = c[0];
    const Refine::Path& b = c[1];

    // No dispatched record had a side the matcher can annotate (ADR-0054 d.4: an ETD winner's c/z records): the round
    // ran, but no MS3 could confirm anything. The recount would then reduce to the MS2-only shared counts minus the jump
    // penalties -- a second MS2 ranking that can flip the winner away from the higher-S path on no MS3 evidence at all.
    // Keep path a instead, exactly as the dead_end fall-through does: no recount, no [MS3-DECIDE], no pooled row.
    auto annotatable = [](const std::optional<Refine::Path::Ion>& ion) {
      return ion && MS3FragmentMatcher::isAnnotatableMs3Precursor(ion->type);
    };
    bool any_annotatable = false;
    for (const DiscriminatingRecord& r : st.records)
      any_annotatable = any_annotatable || (r.dispatched && (annotatable(r.target.ion_a) || annotatable(r.target.ion_b)));
    if (!any_annotatable)
    {
      st.decided = true;
      EventLine() << "[DISCRIMINATING] precursor_id=" << precursor_id << " decided=kept reason=no_annotatable_pieces";
      return false;
    }

    // EVERY record goes to the recount, not only the dispatched ones: shared = a path's explained masses minus the
    // targets it explains, so a partial target list would make the two shared counts disagree (Refine::recount throws).
    // A record not dispatched, or dispatched and never returned, confirms nothing.
    std::vector<Refine::Discriminating> targets;
    std::vector<std::pair<bool, bool>> confirmed;
    targets.reserve(st.records.size());
    confirmed.reserve(st.records.size());
    for (const DiscriminatingRecord& r : st.records)
    {
      targets.push_back(r.target);
      const bool seen = r.dispatched && r.returned;
      confirmed.emplace_back(seen && r.fits_a, seen && r.fits_b);
    }
    const int penalty = config_.identification().refine.jump_penalty;
    const Refine::Recount rc = Refine::recount(a, b, targets, confirmed, penalty);
    const bool flipped = !rc.a_wins;

    if (flipped)
    {
      // The second path wins: re-seed the modifications from its windows and rebuild the fragments from the winner scan
      // as path b explains it (the same construction runRefineMatching_ uses for the best path). Fragments folded from
      // MS3 scans during the round are not re-mapped -- their staged scans are gone (pending was cleared at finalize).
      st.winner_candidate = 1;
      m.identification_score = b.score;
      m.modifications.clear();
      const std::vector<FragmentAnalysis::PTMSite> sites = Refine::ptmSites(b);
      for (const FragmentAnalysis::PTMSite& s : sites)
        m.modifications.push_back(ModificationState{s.mass_shift, s.start_position, s.end_position, 0.0, 0.0});

      std::vector<double> masses, intensities;
      std::vector<size_t> order;
      refineMassList(m.winner_peaks, masses, intensities, order);
      PendingScan ps;
      ps.scan_id = m.winner_scan_id;
      ps.ms_level = 2;
      ps.params = m.winner_params;
      ps.peaks = m.winner_peaks;
      ps.id_score = b.score;
      ps.match.score = b.score;
      ps.match.tag_count = -1;
      ps.match.region_start = 0;
      ps.match.region_end = static_cast<int>(m.proteoform_sequence.size());
      ps.match.proteoform_sequence = m.proteoform_sequence;
      ps.match.matched_protein = m.matched_protein;
      ps.match.ptm_sites = sites;
      ps.match.refine = st.candidates;
      for (const Refine::Path::Ion& ion : b.ions_explained)
      {
        if (ion.mass_idx < 0 || static_cast<size_t>(ion.mass_idx) >= masses.size()) continue;
        FragmentAnalysis::ProteoformMatch::FragmentMatch fm;
        fm.ion_type = std::string(1, ion.type);
        fm.ion_index = ion.index;
        fm.observed_mass = masses[ion.mass_idx];
        fm.theoretical_mass = ion.theoretical;
        fm.diff_da = fm.observed_mass - ion.theoretical;
        fm.diff_ppm = (ion.theoretical != 0.0) ? (fm.diff_da / ion.theoretical * 1e6) : 0.0;
        fm.qscore = m.winner_peaks[order[ion.mass_idx]].stage1_scores.qscore;
        ps.match.fragments.push_back(fm);
      }
      ps.match.total_match_count = static_cast<int>(ps.match.fragments.size());
      m.fragments.clear();
      mapScanOntoModel_(m, ps);
    }

    {
      std::ostringstream line;
      line << std::fixed << std::setprecision(2);
      line << "[MS3-DECIDE] precursor_id=" << precursor_id << " S=" << rc.score_a << '/' << rc.score_b << " confirmed=" << rc.confirmed_a
           << '/' << rc.confirmed_b << " penalty=" << penalty << " winner=" << c[st.winner_candidate].total << " flipped=" << (flipped ? 1 : 0);
      EventLine() << line.str();
    }

    st.decided = true;
    ++m.update_index;
    emitPooledIDRow(m, "MS3-DECIDE", ScanCommandQueue::encode(m.winner_scan_id));
    return flipped;
  }

  ProteoformTracker::Ms3Withdrawal ProteoformTracker::withdrawMs3(int precursor_id, const std::vector<Ms3PlanItem>& items,
                                                                   const std::set<std::pair<int, int>>& committed_owner_nominals)
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return Ms3Withdrawal::Nothing;
    ProteoformModel& m = it->second;
    // Only an UNDECIDED round's records are given back: a decided round's records are frozen (recordDiscriminatingScan
    // skips them), and a decided model's plan is ambiguity's, which dispatched no record.
    RefineState* st = (m.refine && !m.refine->decided) ? &*m.refine : nullptr;
    const double tol_ppm = config_.level(2).tolerance_ppm;
    bool record_changed = false;
    for (const Ms3PlanItem& item : items)
    {
      // A committed sibling (another charge of the same mass, under separate) went out: the mass stays dispatched and
      // stamped, so its return still counts and it is never planned twice.
      if (item.nominal > 0 && committed_owner_nominals.count({precursor_id, item.nominal}) > 0) continue;
      if (st != nullptr && item.fragment_mass > 0.0)
      {
        // The record of this mass, found as recordDiscriminatingScan finds it: the nearest within the level-2 tolerance.
        DiscriminatingRecord* rec = nullptr;
        double best = std::numeric_limits<double>::max();
        for (DiscriminatingRecord& r : st->records)
        {
          const double diff = std::abs(r.target.mass - item.fragment_mass);
          if (withinPpm(r.target.mass, item.fragment_mass, tol_ppm) && diff < best)
          {
            best = diff;
            rec = &r;
          }
        }
        // Not marked returned-empty: decideRefine's any_annotatable reads `dispatched`, and the record may be planned again.
        if (rec != nullptr && rec->dispatched)
        {
          rec->dispatched = false;
          record_changed = true;
        }
      }
      if (item.nominal > 0) m.dispatched_nominal_masses.erase(item.nominal);
    }
    if (st == nullptr || !record_changed) return Ms3Withdrawal::Nothing;

    // The completion test recordDiscriminatingScan applies: complete when every record still dispatched has returned.
    // Nothing dispatched any more leaves the round undecided -- and unblocked: its next plan dispatches again.
    bool any_dispatched = false, all_returned = true;
    for (const DiscriminatingRecord& r : st->records)
    {
      if (!r.dispatched) continue;
      any_dispatched = true;
      all_returned = all_returned && r.returned;
    }
    return (any_dispatched && all_returned) ? Ms3Withdrawal::RoundComplete : Ms3Withdrawal::Nothing;
  }

  Ms3Cleavage ProteoformTracker::ms3CleavageOf(const Ms3Target& target)
  {
    return rawMassCleavage(target.ion_type, target.ion_index, SpectralDeconvolution::getNominalMass(target.frag_mass));
  }

  const FragmentAnalysis::ProteoformMatch* ProteoformTracker::getRematchedNonWinnerMatch(int precursor_id, int scan_id) const
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end()) return nullptr;
    const auto& map = it->second.rematched_nonwinner_;
    auto mit = map.find(scan_id);
    if (mit == map.end() || mit->second.fragments.empty()) return nullptr;
    return &mit->second;
  }

  const ProteoformModel* ProteoformTracker::getModel(int precursor_id) const
  {
    auto it = models_.find(precursor_id);
    if (it == models_.end())
    {
      return nullptr;
    }
    return &it->second;
  }

  MS3FragmentMatcher::ProteoformContext ProteoformTracker::buildWinnerProteoformContext(int precursor_id) const
  {
    // Default context = region -1/-1, no PTMs. If there is no finalized, non-empty winner, MS3 then
    // matches nothing ("no winner -> nothing to characterize"). This replaces the triggering-scan
    // context at the MS3 build sites so MS3 is scored against the LIVE winner proteoform.
    MS3FragmentMatcher::ProteoformContext ctx;
    const ProteoformModel* m = getModel(precursor_id);
    if (m == nullptr || !m->finalized || m->proteoform_sequence.empty()) return ctx;

    const int P = static_cast<int>(m->proteoform_sequence.size());
    const int ws = (m->region_start < 0) ? 0 : m->region_start;
    const int we = (m->region_end < 0) ? P : m->region_end;
    ctx.region_start = ws;   // 0-based inclusive (frame expected by MS3FragmentMatcher)
    ctx.region_end = we;     // 0-based exclusive
    // The winner's whole protein and its accession (ADR-0061 push 4b): the region lies in this protein.
    ctx.protein_sequence = m->proteoform_sequence;
    ctx.protein_accession = m->matched_protein;

    // EVERY winner mod as a region-1-based PTMSite (same conversion as narrowModifications_ :782-789).
    // Include LOCALIZED mods (candidate_start == candidate_end): a localized point PTM's mass must
    // enter the MS3 theoretical (e.g. localized heme/acetyl) or fragments spanning it stop matching.
    // Ambiguous mods (start < end) drive the matcher's dual with/without.
    for (const ModificationState& mod : m->modifications)
    {
      FragmentAnalysis::PTMSite site;
      site.start_position = mod.candidate_start - ws;   // region 1-based
      site.end_position = mod.candidate_end - ws;
      site.position = (site.start_position + site.end_position) / 2;
      site.mass_shift = mod.mass_shift;
      ctx.ptm_sites.push_back(site);
    }
    return ctx;
  }

  void ProteoformTracker::mapScanOntoModel_(ProteoformModel& m, const PendingScan& ps)
  {
    // --- Strategy A ----------------------------------------------------------------------------
    // Pool the scan's ALREADY-matched fragments (ps.match.fragments) onto the winner proteoform.
    // No theoretical masses are recomputed here. The hard part is the coordinate-frame conversion:
    // every MS2/MS3 fragment, regardless of which (possibly truncated) region its own scan matched
    // against, is reduced to ONE backbone-cleavage position expressed in the WINNER region frame so
    // the same cleavage from any scan/level collides into the same MappedFragment.
    //
    // Frame definitions (all derived from the verified source semantics):
    //   region_start (rs/ws): 0-based inclusive start, -1 => full sequence (=> 0).
    //   region_end   (re/we): 0-based EXCLUSIVE end,   -1 => full sequence (=> P).
    //   P = full-protein length = winner proteoform_sequence length.
    //
    //   MS2 ion_index `idx` is 1-based in THAT SCAN's matched region:
    //     prefix b_idx covers region residues 1..idx  -> full-protein prefix cut = rs + idx
    //     suffix y_idx covers the last idx region res. -> full-protein suffix cut = (P - re) + idx
    //   (These match MS3FragmentMatcher::computeEquivalentIon exactly: prefix `start + i`,
    //    suffix `P - end + i`. MS3 equiv_index is therefore ALREADY in the full-protein frame.)
    //
    //   Winner-region frame index (the map key index):
    //     prefix:  winner_idx = full_prefix_cut - ws
    //     suffix:  winner_idx = full_suffix_cut - (P - we)
    //   Identity reduction: scan-region == winner-region == full => rs=ws=0, re=we=P =>
    //     prefix winner_idx = (0 + idx) - 0 = idx; suffix winner_idx = ((P-P) + idx) - 0 = idx. OK.
    // -------------------------------------------------------------------------------------------

    const int P = static_cast<int>(m.proteoform_sequence.size());
    if (P <= 0) return;

    // Winner region resolved to [ws, we) (0-based, exclusive end).
    const int ws = (m.region_start < 0) ? 0 : m.region_start;
    const int we = (m.region_end < 0) ? P : m.region_end;
    const int L = we - ws; // winner-region residue count
    if (L <= 0) return;

    // A NON-winner MS2 scan matched against ITS OWN proteoform hypothesis, so trusting its already-
    // matched fragments would pool foreign theoreticals. Instead re-match its RAW deconvolved masses
    // against the WINNER ladder so every pooled MS2 fragment is winner-consistent by construction.
    // The winner MS2 scan (FLASHTnT already did the heavy lifting) and all MS3 scans (winner-matched
    // upstream via buildWinnerProteoformContext) keep the existing already-matched pooling below.
    if (ps.ms_level == 2 && ps.scan_id != m.winner_scan_id)
    {
      mapNonWinnerMs2_(m, ps, ws, L);
      return;
    }

    // This scan's matched region resolved to [rs, re) (0-based, exclusive end).
    const int rs = (ps.match.region_start < 0) ? 0 : ps.match.region_start;
    const int re = (ps.match.region_end < 0) ? P : ps.match.region_end;

    const double tol_ppm = config_.level(ps.ms_level).tolerance_ppm;

    for (const FragmentAnalysis::ProteoformMatch::FragmentMatch& fm : ps.match.fragments)
    {
      // 1) Pick the ion identity by level.
      std::string type;
      int idx = 0;
      double obs_mass = 0.0;
      // The mass this fragment has IN ITS OWN SCAN, which is what ps.peaks holds: for an MS3 the measured
      // sub-fragment mass, not the adjusted (proteoform-frame) one the model pools. Searching the scan for the
      // adjusted mass finds a flipped ion's peak never, and took the nearest unrelated peak's intensity.
      double lookup_mass = 0.0;
      if (ps.ms_level == 3)
      {
        type = fm.equiv_type;       // already full-protein b/y
        idx = fm.equiv_index;       // already full-protein index
        obs_mass = fm.adjusted_mass;
        // ADR-0081: the raw peak records hold measured masses, so the lookup takes the measured one; the offset-corrected
        // mass sits one isotope spacing away from its own peak at an MS3 offset of -185 ppm on a 5.4 kDa ion.
        lookup_mass = fm.raw_mass > 0.0 ? fm.raw_mass : fm.observed_mass;
      }
      else
      {
        type = fm.ion_type;         // region-relative
        idx = fm.ion_index;         // region-relative 1-based
        obs_mass = fm.observed_mass;
        lookup_mass = fm.observed_mass;
      }
      if (type.empty() || idx <= 0) continue;

      const char ic = type[0];
      const bool is_prefix = (ic == 'a' || ic == 'b' || ic == 'c');
      const bool is_suffix = (ic == 'x' || ic == 'y' || ic == 'z');
      if (!is_prefix && !is_suffix) continue;

      // 2) Convert to the full-protein cleavage, then to the winner-region frame.
      int winner_idx;
      if (ps.ms_level == 3)
      {
        // MS3 equiv_index is full-protein; map straight into the winner region.
        winner_idx = is_prefix ? (idx - ws) : (idx - (P - we));
      }
      else
      {
        // MS2 idx is relative to this scan's region -> full-protein -> winner region.
        const int full_cut = is_prefix ? (rs + idx) : ((P - re) + idx);
        winner_idx = is_prefix ? (full_cut - ws) : (full_cut - (P - we));
      }

      // DROP fragments whose cleavage falls outside the winner region.
      if (winner_idx < 1 || winner_idx > L) continue;

      // 3) Recover intensity (and mz/charge for MS3 targeting): closest mass within per-level
      //    tolerance; fall back to the overall closest mass (never drop a matched fragment for lack
      //    of a peak — the fragment was already validated as a match upstream).
      double intensity = 0.0;
      double matched_mz = 0.0;
      int matched_charge = 0;
      double matched_iso_width = 0.0;
      FragmentAnalysis::FragmentScores matched_stage1;
      const std::vector<ChargeRecord>* matched_env = nullptr;  ///< the matched group's charge envelope
      {
        double best_diff = std::numeric_limits<double>::max();
        bool within_tol = false;
        for (const PeakRecord& pr : ps.peaks)
        {
          const double diff = std::abs(pr.mono_mass - lookup_mass);
          const double tol_abs = lookup_mass * tol_ppm * 1e-6;
          const bool in_tol = (diff <= tol_abs);
          // Prefer the closest in-tolerance entry; fall back to the closest overall.
          if (in_tol && !within_tol)
          {
            within_tol = true;
            best_diff = diff;
            intensity = pr.intensity;
            matched_mz = pr.mz;
            matched_charge = pr.charge;
            matched_iso_width = pr.iso_width;
            matched_stage1 = pr.stage1_scores;
            matched_env = &pr.by_charge;
          }
          else if (in_tol == within_tol && diff < best_diff)
          {
            best_diff = diff;
            intensity = pr.intensity;
            matched_mz = pr.mz;
            matched_charge = pr.charge;
            matched_iso_width = pr.iso_width;
            matched_stage1 = pr.stage1_scores;
            matched_env = &pr.by_charge;
          }
        }
      }

      // 4) Build the observation and upsert it (shared helper: coverage + per-level max-intensity best).
      FragmentObservation obs;
      obs.ms_level = ps.ms_level;
      obs.observed_mass = obs_mass;
      obs.measured_mass = fm.observed_mass;                                    // raw own-scan-frame mass (MS3 subsequence; MS2 == observed)
      obs.theoretical_mass = fm.theoretical_mass;                              // proteoform theoretical: MS3 equiv (calibrateAndScore) or MS2 matcher best_theo
      obs.intensity = intensity;
      obs.source_scan_id = ps.scan_id;
      obs.params = ps.params;
      obs.frag_mz = matched_mz;
      obs.frag_charge = matched_charge;
      obs.iso_width = matched_iso_width;
      obs.stage1_scores = matched_stage1;
      // Deposit the HONEST sub-frame verdict + the complement-flip flag. The mod-aware complement verdict
      // (flip iff a complement map, with the N-terminal-net-loss exception) is applied per-(mod,fragment) in
      // narrowModifications_ Pass B, which alone can see the mod's sign + N-terminal anchor. (A pre-flipped
      // uniform verdict here regressed the N-terminal -89 from M1 to (2-8) while fixing the additive heme.)
      obs.includes_ptm = fm.includes_ptm;
      obs.is_complement_flip = (ps.ms_level == 3) && fm.is_complement_flip;

      upsertMappedObservation_(m, type, is_prefix, winner_idx, L, obs, matched_env);
    }
  }

  void ProteoformTracker::upsertMappedObservation_(ProteoformModel& m, const std::string& ion_type,
      bool is_prefix, int winner_idx, int L, const FragmentObservation& obs,
      const std::vector<ChargeRecord>* envelope)
  {
    const FragmentKey key{ion_type, winner_idx};
    MappedFragment& mfrag = m.fragments[key];
    mfrag.ion_type = ion_type;
    mfrag.ion_index = winner_idx;
    mfrag.is_prefix = is_prefix;
    // Coverage = the winner-region residue span this ion covers (1-based inclusive, winner frame).
    if (is_prefix)
    {
      mfrag.cover_start = 1;
      mfrag.cover_end = winner_idx;
    }
    else
    {
      mfrag.cover_start = L - winner_idx + 1;
      mfrag.cover_end = L;
    }
    // theoretical_mass is left 0 at the key level; alignedCombinedLists_ reports obs.theoretical_mass.

    if (obs.ms_level == 3)
    {
      if (!mfrag.best_ms3.has_value() || obs.intensity > mfrag.best_ms3->intensity)
        mfrag.best_ms3 = obs;
      ++mfrag.n_ms3;
    }
    else
    {
      if (!mfrag.best_ms2.has_value() || obs.intensity > mfrag.best_ms2->intensity)
        mfrag.best_ms2 = obs;
      // Track the best MS2 observation per charge state for config-gated multi-charge MS3.
      //
      // From the matched PeakGroup's WHOLE envelope when we have it, so fragment_charges sees every
      // charge the fragment was resolved at rather than only the representative one. best_ms2 above
      // is untouched by this: the representative charge is getMaxIntensityAbsCharge(), i.e. already
      // the envelope's most intense, so "single" stays byte-identical.
      if (envelope != nullptr && !envelope->empty())
      {
        for (const ChargeRecord& cr : *envelope)
        {
          FragmentObservation zo = obs;
          zo.frag_charge = cr.charge;
          zo.frag_mz = cr.mz;
          zo.iso_width = cr.iso_width;
          zo.intensity = cr.intensity;
          zo.stage1_scores = cr.stage1_scores;
          auto cit = mfrag.ms2_by_charge.find(cr.charge);
          if (cit == mfrag.ms2_by_charge.end() || zo.intensity > cit->second.intensity)
            mfrag.ms2_by_charge[cr.charge] = zo;
        }
      }
      else   // MS3-sourced observations and any match with no envelope: exactly the former behaviour
      {
        auto cit = mfrag.ms2_by_charge.find(obs.frag_charge);
        if (cit == mfrag.ms2_by_charge.end() || obs.intensity > cit->second.intensity)
          mfrag.ms2_by_charge[obs.frag_charge] = obs;
      }
      ++mfrag.n_ms2;   // one per contributing scan, not per charge
    }
  }

  void ProteoformTracker::mapNonWinnerMs2_(ProteoformModel& m, const PendingScan& ps, int ws, int L)
  {
    // Build the WINNER theoretical ladder ONCE (winner-region frame) from the CURRENT (pre-narrow)
    // winner mods -- the same region_seq + computePTMAdjustedFragmentMasses that narrowModifications_
    // uses (:751-792). Ambiguous mods enter at their range boundary, so a BRACKETING ion carries the
    // "mod OUT" value in `base`; "mod IN" = base + shift, tested per bracketed mod below.
    const std::string region_seq =
      (m.region_start < 0) ? std::string(m.proteoform_sequence) : StringUtils::substr(std::string(m.proteoform_sequence), ws, L);

    // Ion types produced by THIS scan's fragmentation. A CE-sweep variant shares the winner's
    // activation string (only collision energy differs); getIonTypesForFragmentationMethod lower-cases
    // it. We match this scan's peaks against the winner ladder for exactly the ion types it produces.
    const std::vector<std::string> ion_types =
      FragmentAnalysis::getIonTypesForFragmentationMethod(ps.params.activation_type);
    if (ion_types.empty()) return;

    // ALL winner mods (localized AND ambiguous) as region-1-based PTMSites (same conversion as
    // narrowModifications_ :782-789). Localized mods bake into the ladder; ambiguous ones are bracketed.
    std::vector<FragmentAnalysis::PTMSite> winner_ptms;
    for (const ModificationState& mod : m.modifications)
    {
      FragmentAnalysis::PTMSite site;
      site.start_position = mod.candidate_start - ws;   // region 1-based
      site.end_position = mod.candidate_end - ws;
      site.position = (site.start_position + site.end_position) / 2;
      site.mass_shift = mod.mass_shift;
      winner_ptms.push_back(site);
    }

    std::map<char, std::vector<double>> ladder;   // region-frame theoreticals (ambiguous mods at range boundary)
    FragmentAnalysis::computePTMAdjustedFragmentMasses(region_seq, winner_ptms, ion_types, ladder, config_.identification().fixed_mods);

    const double tol_ppm = config_.level(2).tolerance_ppm;

    // The candidate theoreticals of winner ion (prefix or suffix, index k) whose ladder mass is @p base, sorted. Ambiguous
    // mods this ion brackets are OUT of `base`; the candidates are base + any subset of their shifts (2^n, n tiny).
    // Duplicates are kept here; the matcher below skips exact-equal values, so equal-shift subsets (e.g. two identical
    // PTMs) count as ONE mass hypothesis, while a genuine base-vs-base+shift pair (distinct values) still counts as two.
    auto candidatesFor = [&m, ws, L](bool is_prefix, int k, double base) {
      // Winner-frame coverage of ion (ic, k): prefix b_k covers [1,k]; suffix y_k covers [L-k+1,L].
      const int cover_end = is_prefix ? k : L;
      const int cover_start = is_prefix ? 1 : (L - k + 1);

      // Shifts of the AMBIGUOUS winner mods this ion brackets (region frame; localized never bracket).
      std::vector<double> bracket_shifts;
      for (const ModificationState& mod : m.modifications)
      {
        const int s = mod.candidate_start - ws;
        const int e = mod.candidate_end - ws;
        if (s >= e) continue;   // localized -> baked into `base`, never bracketed
        const bool brackets = is_prefix ? (s <= cover_end && cover_end < e)
                                        : (s < cover_start && cover_start <= e);
        if (brackets) bracket_shifts.push_back(mod.mass_shift);
      }

      const int nb = static_cast<int>(bracket_shifts.size());
      std::vector<double> cand;
      cand.reserve(static_cast<size_t>(1) << nb);
      for (int mask = 0; mask < (1 << nb); ++mask)
      {
        double theo = base;
        for (int b = 0; b < nb; ++b)
          if (mask & (1 << b)) theo += bracket_shifts[b];
        if (theo > 0.0) cand.push_back(theo);
      }
      std::sort(cand.begin(), cand.end());
      return cand;
    };

    // C: if THIS non-winner scan did NOT self-identify (empty own match), seed a per-scan re-matched
    // identification (winner proteoform + full-protein winner mods, like a self-ID row). Fragments this
    // scan's masses match on the winner ladder are appended below; Exploration emits the row afterwards.
    FragmentAnalysis::ProteoformMatch* rematch = nullptr;
    if (ps.match.fragments.empty())
    {
      FragmentAnalysis::ProteoformMatch& rm = m.rematched_nonwinner_[ps.scan_id];
      rm.proteoform_sequence = m.proteoform_sequence;
      rm.matched_protein = m.matched_protein;   // the winner's protein, like the proteoform (ADR-0061 push 4b)
      rm.region_start = m.region_start;
      rm.region_end = m.region_end;
      rm.ptm_sites.clear();
      for (const ModificationState& mod : m.modifications)
      {
        FragmentAnalysis::PTMSite s;
        s.start_position = mod.candidate_start;   // FULL-PROTEIN 1-based (matches a self-ID row's frame)
        s.end_position = mod.candidate_end;
        s.position = (s.start_position + s.end_position) / 2;
        s.mass_shift = mod.mass_shift;
        rm.ptm_sites.push_back(s);
      }
      rematch = &rm;
    }

    for (const PeakRecord& pr : ps.peaks)
    {
      const double obs_mass = pr.mono_mass;

      // Assign this raw mass to the unique winner ion it lands on (Q7): keep only ions that match
      // EXACTLY ONE candidate theoretical (base, or base + a subset of the shifts of the ambiguous
      // mods it brackets); an ion matching >=2 candidates (base AND base+shift) is dropped as dodgy;
      // across distinct surviving ions the closest ppm wins.
      std::string best_type;
      int best_idx = 0;
      bool best_is_prefix = false;
      double best_theo = 0.0;
      double best_ppm = std::numeric_limits<double>::max();
      bool have_best = false;

      for (const std::string& ts : ion_types)
      {
        if (ts.empty()) continue;
        const char ic = ts[0];
        const bool is_prefix = (ic == 'a' || ic == 'b' || ic == 'c');
        auto lit = ladder.find(ic);
        if (lit == ladder.end()) continue;
        const std::vector<double>& masses = lit->second;

        for (int k = 1; k <= static_cast<int>(masses.size()); ++k)
        {
          const std::vector<double> cand = candidatesFor(is_prefix, k, masses[k - 1]);

          int n_match = 0;
          double theo_here = 0.0;
          double ppm_here = std::numeric_limits<double>::max();
          for (size_t i = 0; i < cand.size(); ++i)
          {
            if (i > 0 && !(cand[i] > cand[i - 1])) continue;   // dedup exact-equal (sorted: equal iff not greater)
            const double d = std::abs(obs_mass - cand[i]);
            if (d <= cand[i] * tol_ppm * 1e-6)
            {
              ++n_match;
              const double ppm = d / cand[i] * 1e6;
              if (ppm < ppm_here) { ppm_here = ppm; theo_here = cand[i]; }
            }
          }
          if (n_match != 1) continue;   // 0 -> no match; >=2 -> distinct base AND base+shift -> dodgy, drop

          if (!have_best || ppm_here < best_ppm)   // >=2 distinct ions -> closest-ppm wins
          {
            have_best = true;
            best_ppm = ppm_here;
            best_type = ts;
            best_idx = k;
            best_is_prefix = is_prefix;
            best_theo = theo_here;
          }
        }
      }

      if (!have_best) continue;   // no unique winner-ladder match -> drop this mass

      // Deposit as a best_ms2 observation; theoretical is the winner ladder value by construction.
      FragmentObservation obs;
      obs.ms_level = 2;
      obs.observed_mass = obs_mass;
      obs.measured_mass = obs_mass;                // MS2 fragment: measured == observed (protein frame)
      obs.theoretical_mass = best_theo;
      obs.intensity = pr.intensity;
      obs.source_scan_id = ps.scan_id;
      obs.params = ps.params;
      obs.frag_mz = pr.mz;
      obs.frag_charge = pr.charge;
      obs.iso_width = pr.iso_width;
      obs.stage1_scores = pr.stage1_scores;
      obs.includes_ptm = false;                    // MS2: Pass A re-derives base-vs-shift per mod at narrow time
      // Envelope carried here too: this path and the winner path upsert into the SAME MappedFragment,
      // so a fragment first seen via a non-winner re-match must not arrive charge-flattened.
      upsertMappedObservation_(m, best_type, best_is_prefix, best_idx, L, obs, &pr.by_charge);

      // C: also record this re-match as an identification fragment for the per-scan row (winner-region frame
      // ion index; == proteoform frame for a full-region winner, the only case in current data).
      if (rematch != nullptr)
      {
        FragmentAnalysis::ProteoformMatch::FragmentMatch fmr;
        fmr.ion_type = best_type;
        fmr.ion_index = best_idx;
        fmr.observed_mass = obs_mass;
        fmr.theoretical_mass = best_theo;
        fmr.diff_da = obs_mass - best_theo;
        fmr.diff_ppm = (best_theo > 0.0) ? (fmr.diff_da / best_theo * 1e6) : 0.0;
        // Third producer of fragment_qscores, and the one that is easy to forget: these re-matched
        // rows reach identification.tsv too (the non-winner 'E' rows), so leaving qscore at its
        // default would publish a column of zeros that reads as "terrible deconvolution" rather than
        // "never filled". stage1_scores is FragmentScores::fromPeakGroup, whose qscore IS
        // PeakGroup::getQscore() at the representative charge -- the same read point as the other two
        // producers. Caveat worth stating rather than hiding: FragmentScores default-initialises to 0,
        // so unlike a -1 sentinel this cannot fail loudly if the record were ever unpopulated.
        fmr.qscore = pr.stage1_scores.qscore;
        rematch->fragments.push_back(fmr);
      }
    }

    // ADR-0075: the confirmation p-value of the re-matched row. The winner was fixed before this scan was read, so it is
    // its own E-value: k of this scan's masses on the winner ladder, every distinct candidate theoretical the matcher
    // above tests, over the winner region's own mass.
    if (rematch != nullptr)
    {
      std::vector<double> theo_masses;
      for (const std::string& ts : ion_types)
      {
        if (ts.empty()) continue;
        const char ic = ts[0];
        const bool is_prefix = (ic == 'a' || ic == 'b' || ic == 'c');
        const auto lit = ladder.find(ic);
        if (lit == ladder.end()) continue;
        for (int k = 1; k <= static_cast<int>(lit->second.size()); ++k)
        {
          const std::vector<double> cand = candidatesFor(is_prefix, k, lit->second[k - 1]);
          for (size_t i = 0; i < cand.size(); ++i)
            if (i == 0 || cand[i] > cand[i - 1]) theo_masses.push_back(cand[i]);
        }
      }
      std::vector<double> shifts;
      for (const ModificationState& mod : m.modifications) shifts.push_back(mod.mass_shift);
      const double lambda = ChanceMatch::chanceLambda(ps.peaks.size(), theo_masses, tol_ppm,
                                                      ChanceMatch::chainMass(region_seq, shifts, config_.identification().fixed_mods));
      rematch->confirmation_log10_p = ChanceMatch::log10PoissonTail(static_cast<int>(rematch->fragments.size()), lambda);
    }
  }

  void ProteoformTracker::narrowModifications_(ProteoformModel& m)
  {
    // --- Faithful per-fragment bracketing -------------------------------------------------------
    // For each ambiguous modification (candidate_start < candidate_end), shrink the localization
    // range using bracketing MappedFragments. A fragment brackets the range iff its backbone
    // cleavage falls strictly inside it (it covers some, but not all, of the ambiguous residues).
    // We test "PTM shift INSIDE this fragment's coverage" (base + mass_shift) vs "OUTSIDE" (base)
    // against the fragment's observed mass at the per-level tolerance, then tighten the boundary the
    // fragment constrains. Bidirectional intensity support: each boundary records the intensity that
    // justified it; a later fragment that conflicts (would push a boundary past the opposing one)
    // only wins if its intensity beats the opposing support (conflict -> higher-intensity-wins).
    //
    // FRAME ALIGNMENT (verified against T5 mapScanOntoModel_ + MS3FragmentMatcher::computeEquivalentIon):
    //   m.modifications[i].candidate_start/end : FULL-PROTEIN 1-based residue range (seeded in T5).
    //   m.fragments keys / cover_start / cover_end / ion_index : WINNER-REGION 1-based frame (T5).
    //   Part-A theoreticals are computed on the WINNER-REGION substring, so baseline[type][k-1] is
    //   the region-frame theoretical of ion (type, region-index k) -- the same frame as the keys.
    //
    //   A full-protein 1-based residue position `p` maps to the region 1-based position `p - ws`
    //   (ws = max(region_start, 0)): residue p is at region 0-based (p-1)-ws, i.e. region 1-based
    //   (p-1)-ws+1 = p-ws. Identity reduction: region == full => ws = 0 => region_pos == full_pos.
    //   We tighten in the region frame, then convert the final boundaries back to full-protein
    //   (full_pos = region_pos + ws) before storing, so the model keeps full-protein coordinates
    //   consistent with how T5 seeded them and how the log/ProForma read them.
    // -------------------------------------------------------------------------------------------
    const int P = static_cast<int>(m.proteoform_sequence.size());
    if (P <= 0 || m.modifications.empty() || m.fragments.empty()) return;

    // Winner region resolved to [ws, we) (0-based, exclusive end); L = region residue count.
    const int ws = (m.region_start < 0) ? 0 : m.region_start;
    const int we = (m.region_end < 0) ? P : m.region_end;
    const int L = we - ws;
    if (L <= 0) return;

    // The winner-region substring all theoreticals are computed on.
    const std::string region_seq =
      (m.region_start < 0) ? std::string(m.proteoform_sequence) : StringUtils::substr(std::string(m.proteoform_sequence), ws, L);

    // Distinct ion-type chars actually observed in the mapped fragments (as strings), for Part A.
    std::vector<std::string> ion_types;
    {
      std::set<char> seen;
      for (const auto& kv : m.fragments)
      {
        const MappedFragment& f = kv.second;
        if (f.ion_type.empty()) continue;
        seen.insert(f.ion_type[0]);
      }
      for (char c : seen) ion_types.emplace_back(1, c);
    }
    if (ion_types.empty()) return;

    // identification.method refine (ADR-0049): only a fragment that CARRIES the shift moves a boundary. A fragment that
    // matches without it is what Refine's windows already account for (the window is every residue the jump may sit on
    // keeping the explained ions), so under refine it neither confirms nor narrows anything.
    const bool shift_only = config_.identification().method == AnnotationMethod::Refine;

    // Process each ambiguous modification independently.
    for (size_t mi = 0; mi < m.modifications.size(); ++mi)
    {
      ModificationState& mod = m.modifications[mi];
      if (mod.candidate_start >= mod.candidate_end) continue;  // already localized / invalid

      // Baseline = theoreticals of the proteoform with ALL OTHER mods applied, WITHOUT this mod.
      // PTM positions handed to Part A must be in region-1-based coordinates.
      std::vector<FragmentAnalysis::PTMSite> other_ptms;
      for (size_t oi = 0; oi < m.modifications.size(); ++oi)
      {
        if (oi == mi) continue;
        const ModificationState& om = m.modifications[oi];
        const int os_region = om.candidate_start - ws;
        const int oe_region = om.candidate_end - ws;
        FragmentAnalysis::PTMSite site;
        site.start_position = os_region;
        site.end_position = oe_region;
        site.position = (os_region + oe_region) / 2;
        site.mass_shift = om.mass_shift;
        other_ptms.push_back(site);
      }
      std::map<char, std::vector<double>> baseline;
      FragmentAnalysis::computePTMAdjustedFragmentMasses(region_seq, other_ptms, ion_types, baseline, config_.identification().fixed_mods);

      // Ambiguous range in the region frame (1-based inclusive).
      int rs_region = mod.candidate_start - ws;
      int re_region = mod.candidate_end - ws;

      // Localize the mod from bracketing fragments in TWO passes so MS2 is AUTHORITATIVE and the MS3
      // localization verdict can only refine WITHIN the MS2 result (never override it).
      //
      // Pass A -- MS2 mass-test (authoritative). This is the ORIGINAL logic, restricted to best_ms2
      // observations (whose region-frame observed mass matches the region-frame `baseline` here).
      for (const auto& kv : m.fragments)
      {
        const MappedFragment& f = kv.second;
        if (f.ion_type.empty() || f.ion_index <= 0) continue;
        if (!fragmentBrackets(f, rs_region, re_region)) continue;
        if (!f.best_ms2.has_value()) continue;                 // MS2 only in Pass A
        const FragmentObservation* obs = &(*f.best_ms2);

        auto bit = baseline.find(f.ion_type[0]);
        if (bit == baseline.end()) continue;
        const std::vector<double>& masses = bit->second;
        const int vi = f.ion_index - 1;
        if (vi < 0 || vi >= static_cast<int>(masses.size())) continue;
        const double base = masses[vi];
        const double with = base + mod.mass_shift;

        const double tol_abs = obs->observed_mass * config_.level(obs->ms_level).tolerance_ppm * 1e-6;
        const bool matches_with = std::abs(obs->observed_mass - with) <= tol_abs;
        const bool matches_without = std::abs(obs->observed_mass - base) <= tol_abs;
        if (matches_with == matches_without) continue;         // uninformative

        const double I = obs->intensity;
        if (matches_with)
        {
          if (f.is_prefix) tightenUpper(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_end, I);
          else             tightenLower(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_start, I);
        }
        else if (!shift_only)   // matches WITHOUT the shift: the mod lies outside this fragment (not under refine)
        {
          if (f.is_prefix) tightenLower(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_end + 1, I);
          else             tightenUpper(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_start - 1, I);
        }
      }

      // Pass B -- MS3 localization verdict (subordinate). MS3-ONLY fragments (best_ms3 present, no
      // best_ms2 -- MS2 already voted for shared keys in Pass A) that STILL bracket the MS2-narrowed
      // range. Uses the propagated includes_ptm (true = PTM inside this fragment's coverage; false =
      // outside) instead of re-deriving from the folded adjusted_mass. Because Pass A already narrowed
      // [rs,re] and we re-check fragmentBrackets against it (and tighten is inward-only), an MS3
      // fragment can only refine WITHIN the MS2 result -- it can never move an MS2-set boundary.
      for (const auto& kv : m.fragments)
      {
        const MappedFragment& f = kv.second;
        if (f.ion_type.empty() || f.ion_index <= 0) continue;
        if (!f.best_ms3.has_value() || f.best_ms2.has_value()) continue;   // MS3-only
        if (!fragmentBrackets(f, rs_region, re_region)) continue;          // re-check vs the narrowed range
        const FragmentObservation& o = *f.best_ms3;
        const double I = o.intensity;

        // Localization verdict: FragmentAnalysis::equivalentCarriesShift, the one rule the logged mass and the
        // row's localization apply too. o.includes_ptm = the matched sub-ion's honest verdict; on a complement
        // flip the equiv ion (deposited under the prefix key) is the COMPLEMENT, so it carries the mod iff the
        // sub does NOT, and an N-terminal net-loss composite (Met-excision + N-alpha-acetyl = -89, mass_shift<0
        // anchored at residue 1) stays on the prefix equivalent either way.
        const bool nterm_loss = (mod.mass_shift < 0.0) && (mod.candidate_start == 1);
        const bool includes = FragmentAnalysis::equivalentCarriesShift(o.includes_ptm, o.is_complement_flip, nterm_loss);
        // The net loss left to the prefix by a complement that matched WITHOUT it is carried by inference: no ion
        // measured it. Under refine only a fragment that itself carries the shift moves a boundary (ADR-0049).
        const bool inferred = o.is_complement_flip && nterm_loss && !o.includes_ptm;

        if (includes && !(shift_only && inferred))   // PTM IS inside this equiv ion's coverage
        {
          if (f.is_prefix) tightenUpper(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_end, I);
          else             tightenLower(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_start, I);
        }
        else if (!includes && !shift_only)   // PTM is OUTSIDE this equiv ion's coverage (not under refine)
        {
          if (f.is_prefix) tightenLower(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_end + 1, I);
          else             tightenUpper(rs_region, re_region, mod.support_lower, mod.support_upper, f.cover_start - 1, I);
        }
      }

      // Convert the narrowed boundaries back to FULL-PROTEIN before storing.
      mod.candidate_start = rs_region + ws;
      mod.candidate_end = re_region + ws;
    }
  }

  void ProteoformTracker::alignedCombinedLists_(const ProteoformModel& m,
      std::vector<std::string>& ions,
      std::vector<double>& measured, std::vector<double>& adjusted, std::vector<double>& theoretical,
      std::vector<double>& diff_da, std::vector<double>& diff_ppm) const
  {
    std::vector<FragmentKey> keys;
    keys.reserve(m.fragments.size());
    for (const auto& kv : m.fragments) keys.push_back(kv.first);
    std::sort(keys.begin(), keys.end());  // FragmentKey = pair<string,int> => (ion_type, ion_index) order
    auto push = [&](const std::string& label, const FragmentObservation& o) {
      const double adj = o.observed_mass;      // observed_mass holds the ADJUSTED (MS2-frame) value
      const double th  = o.theoretical_mass;
      ions.push_back(label);
      measured.push_back(o.measured_mass);
      adjusted.push_back(adj);
      theoretical.push_back(th);
      diff_da.push_back(th > 0.0 ? (adj - th) : 0.0);            // guard: no matched theoretical (th==0) => 0
      diff_ppm.push_back(th > 0.0 ? ((adj - th) / th * 1e6) : 0.0);
    };
    for (const FragmentKey& k : keys)
    {
      const std::string label = k.first + std::to_string(k.second);   // ion_type + ion_index, e.g. "b22"
      const MappedFragment& f = m.fragments.at(k);
      if (f.best_ms2.has_value()) push(label, *f.best_ms2);
      if (f.best_ms3.has_value()) push(label, *f.best_ms3);
    }
  }

  void ProteoformTracker::emitPooledIDRow(const ProteoformModel& m, const std::string& trigger, const std::string& trigger_scan_id)
  {
    // Guard: no identified model -> nothing to emit.
    if (m.proteoform_sequence.empty()) return;

    IdaLogger::PooledModelDescriptor r;

    // --- precursor_id: the model key (per-MS1-selection identity, logged as a plain decimal) ---
    r.precursor_id = m.precursor_id;

    // --- mono_mass: the MS2 context precursor mass (captured once at feedScan time) ---
    r.mono_mass = m.has_ms2_ctx ? m.ms2_ctx.mono_mass : 0.0;

    // --- nominal_mass: derived from the captured precursor mass (the model is now keyed by
    //     precursor_id, so nominal_mass is no longer the key — recompute the real nominal mass
    //     so the existing column keeps its meaning). getNominalMass is a read-only static. ---
    r.nominal_mass = m.has_ms2_ctx ? SpectralDeconvolution::getNominalMass(m.ms2_ctx.mono_mass) : 0;

    // --- proforma ---
    // m.proteoform_sequence is the FULL protein sequence (FragmentAnalysis sets it from protein_sequence).
    // m.modifications are FULL-PROTEIN 1-based ranges.
    // m.region_start/region_end are 0-based (exclusive end), -1 => full sequence.
    // We render the WINNER-REGION substring with region-relative 1-based PTM positions,
    // consistent with the narrowModifications_ frame convention (region_pos = full_pos - ws).
    {
      const int ws = (m.region_start < 0) ? 0 : m.region_start;
      const int P = static_cast<int>(m.proteoform_sequence.size());
      const int we = (m.region_end < 0) ? P : m.region_end;
      const int L = we - ws;
      const std::string region_seq =
        (ws == 0 && we == P) ? m.proteoform_sequence : m.proteoform_sequence.substr(ws, L);

      std::vector<FragmentAnalysis::PTMSite> ptm_sites;
      ptm_sites.reserve(m.modifications.size());
      for (const ModificationState& mod : m.modifications)
      {
        // Convert full-protein 1-based to region-relative 1-based (no-op when ws==0).
        const int s = mod.candidate_start - ws;
        const int e = mod.candidate_end - ws;
        FragmentAnalysis::PTMSite site;
        site.start_position = s;
        site.end_position = e;
        site.position = (s + e) / 2;
        site.mass_shift = mod.mass_shift;
        ptm_sites.push_back(site);
      }
      r.proforma = std::string(config_.identification().fixed_mods.proformaPrefix()) + FragmentAnalysis::toProForma(region_seq, ptm_sites); // ADR-0067
    }

    // --- protein: the accession the winner's MS2 match chose (ADR-0061 push 4b) ---
    r.protein = m.matched_protein;

    // --- score / coverage / fragment count ---
    r.score = m.identification_score;
    r.coverage_pct = m.coveragePct();
    r.n_fragments = static_cast<int>(m.fragments.size());

    // --- localized_mods and ambiguous_mods ---
    // Format localized (start==end): "<start>[+<mass>]"
    // Format ambiguous (start<end):  "(<start>-<end>)[+<mass>]"
    // Region-relative PTM positions: the proteoform ProForma above renders the winner-REGION substring with
    // positions numbered from 1 within that region (candidate_start - ws). Emit the localized/ambiguous mod
    // COLUMNS in the SAME frame so they agree with the ProForma string. When ws==0 (every current winner) this
    // is byte-identical; it only differs for a sub-region winner with region_start>0.
    const int mod_ws = (m.region_start < 0) ? 0 : m.region_start;
    for (const ModificationState& mod : m.modifications)
    {
      std::ostringstream ss;
      ss << std::fixed << std::setprecision(4);
      if (mod.candidate_start == mod.candidate_end)
      {
        ss << (mod.candidate_start - mod_ws);
        if (mod.mass_shift >= 0)
          ss << "[+" << mod.mass_shift << "]";
        else
          ss << "[" << mod.mass_shift << "]";
        r.localized_mods.push_back(ss.str());
      }
      else
      {
        ss << "(" << (mod.candidate_start - mod_ws) << "-" << (mod.candidate_end - mod_ws) << ")";
        if (mod.mass_shift >= 0)
          ss << "[+" << mod.mass_shift << "]";
        else
          ss << "[" << mod.mass_shift << "]";
        r.ambiguous_mods.push_back(ss.str());
      }
    }

    // contributing_scan_ids: the model's CUMULATIVE fed-scan set (monotone; a superseded scan never
    // drops). Was rebuilt here from current best_ms2/best_ms3 sources, which dropped superseded scans.
    r.contributing_scan_ids.assign(m.contributing_scan_ids.begin(), m.contributing_scan_ids.end());

    // --- aligned combined lists: parallel per-fragment vectors in stable FragmentKey order ---
    std::vector<std::string> _ions;
    std::vector<double> _measured, _adjusted, _theoretical, _diff_da, _diff_ppm;
    alignedCombinedLists_(m, _ions, _measured, _adjusted, _theoretical, _diff_da, _diff_ppm);
    r.combined_masses               = std::move(_adjusted);      // combined_ms2_frame_masses column (FragmentKey order, not mass-sorted)
    r.combined_ms2_fragment_ions    = std::move(_ions);
    r.combined_measured             = std::move(_measured);
    r.combined_theoretical          = std::move(_theoretical);
    r.combined_diff_da              = std::move(_diff_da);
    r.combined_diff_ppm             = std::move(_diff_ppm);

    // --- update_index ---
    r.update_index = m.update_index;

    r.trigger = trigger;
    r.trigger_scan_id = trigger_scan_id;

    logger_.writePooledModelRow(r);
    if (pooled_observer_) pooled_observer_({r.precursor_id, r.nominal_mass, r.trigger, r.trigger_scan_id, r.coverage_pct});
  }

} // namespace OpenMS
