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

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/PrecursorSelection.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/CandidateAdmission.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/NotchSelection.h>
#include <OpenMS/ANALYSIS/TOPDOWN/PeakGroup.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <set>
#include <sstream>

namespace OpenMS
{

  PrecursorSelection::PrecursorSelection(const Config& config, Deconvolution& deconv) :
      config_(config),
      deconv_(deconv)
  {
    // --- Load target log files ---
    const auto& targeting = config_.targeting();
    std::stringstream log_files_msg{};
    for (const auto& log_file : targeting.target_log_files)
    {
      log_files_msg << log_file << " ";
      std::ifstream instream(log_file);
      if (instream.good())
      {
        // Two passes over one file (survey re-planning). A Superseded= line names commands a LATER survey's re-plan
        // dropped before they were acquired, so it follows the Mass= lines it cancels: read the whole file first and
        // collect those ids, then parse as before, skipping a Mass= line whose ID= is among them -- a decision that
        // was never acquired is no observation for in_depth's 1 - prod(1 - qscore). Per file, because tracking ids
        // restart in every run. A log written before ID= existed has no such line and loads exactly as it did.
        std::vector<std::string> lines;
        std::set<std::string> superseded;
        {
          std::string raw;
          while (std::getline(instream, raw))
          {
            if (!raw.empty() && raw.back() == '\r') raw.pop_back();
            if (StringUtils::hasPrefix(raw, "Superseded="))
            {
              std::stringstream ids(raw.substr(11));
              std::string id;
              while (std::getline(ids, id, ' '))
                if (!id.empty()) superseded.insert(id);
            }
            lines.push_back(raw);
          }
        }
        auto idOf = [](const std::string& mass_line) {
          const Size st = mass_line.find("\tID=");
          if (st == std::string::npos) return std::string();
          const Size ed = mass_line.find('\t', st + 4);
          return std::string(mass_line.substr(st + 4, ed == std::string::npos ? std::string::npos : ed - st - 4));
        };

        double rt = .0, mass, qscore;
        int charge = 0;
        for (const std::string& line : lines)
        {
          // EVERY MS1 header sets `rt`, a "- 0 targets" one included. This loop used to skip those
          // headers, copying IdaLogger::parseFLASHIdaLog -- whose skip only keeps target-less scans
          // out of ITS map. Here a skipped header leaves `rt` at the PREVIOUS header's value, while
          // the survey's own AllMass= line still follows it (a 0-target survey writes one like any
          // other), so mode 3 filed that survey's masses under another survey's retention time --
          // and, before the first header with targets, under 0.0, which filterAndRank applies at
          // EVERY retention time (`prt != 0`). A 0-target header has no Mass= lines (the writer
          // prints one per command), so modes 1 and 2 load exactly what they loaded before.
          if (StringUtils::hasPrefix(line, "MS1"))
          {
            Size st = line.find("RT ") + 3;
            Size ed = line.find('(') - 2;
            std::string n = line.substr(st, ed - st + 1);
            rt = atof(n.c_str());
          }
          if (StringUtils::hasPrefix(line, "Mass"))
          {
            if (!superseded.empty() && superseded.count(idOf(line)) > 0) continue;
            Size st = 5;
            Size ed = line.find('\t');
            std::string n = line.substr(st, ed - st + 1);
            mass = atof(n.c_str());

            st = line.find("Score=") + 6;
            ed = line.find('\t', st);
            n = line.substr(st, ed - st + 1);
            qscore = atof(n.c_str());

            if (targeting.log_target_reference_charges)
            {
              st = line.find("Z=") + 2;
              ed = line.find('\t', st);
              n = line.substr(st, ed - st + 1);
              charge = StringUtils::toInt32(n);
            }

            if (targeting.mode == 1 || targeting.mode == 2)
            {
              if (target_mass_rt_map_.find(mass) == target_mass_rt_map_.end())
                target_mass_rt_map_[mass] = std::vector<double>();
              target_mass_rt_map_[mass].push_back(rt * 60.0);
              if (target_mass_qscore_map_.find(mass) == target_mass_qscore_map_.end())
                target_mass_qscore_map_[mass] = std::vector<double>();
              target_mass_qscore_map_[mass].push_back(qscore);
              if (targeting.mode == 1 && targeting.log_target_reference_charges) target_mass_charge_map_[mass].push_back(charge);
            }
          }
          else if (StringUtils::hasPrefix(line, "AllMass"))
          {
            if (targeting.mode == 3)
            {
              Size st = 8;
              Size ed = line.size();
              std::string n = line.substr(st, ed - st + 1);
              std::stringstream tmp_stream(n);
              std::string str;
              std::vector<double> results;
              while (getline(tmp_stream, str, ' '))
                results.push_back(atof(str.c_str()));
              if (exclusion_rt_masses_map_.find(rt * 60.0) == exclusion_rt_masses_map_.end())
                exclusion_rt_masses_map_[rt * 60.0] = std::vector<double>();
              for (double m : results)
                exclusion_rt_masses_map_[rt * 60.0].push_back(m);
            }
          }
        }
        instream.close();
      }
    }

    if (targeting.mode == 1)
      EventLog::say(OperatorKind::Info, "Target logs for inclusion mode: " + log_files_msg.str());
    else if (targeting.mode == 2)
      EventLog::say(OperatorKind::Info, "Target logs for in-depth mode: " + log_files_msg.str());
    else if (targeting.mode == 3)
      EventLog::say(OperatorKind::Info, "Target logs for exclusion mode: " + log_files_msg.str());

    // Parse TSV inclusion list files
    if (targeting.mode == 1 && !targeting.inclusion_list_file.empty())
    {
      parseInclusionListTSV_(targeting.inclusion_list_file);
      EventLog::say(OperatorKind::Info, std::to_string(inclusion_targets_.size()) + " targets loaded from " + targeting.inclusion_list_file);
    }
  }

  int PrecursorSelection::filterAndRank(const double* mzs, const double* ints, int length,
                                        double rt, int ms_level, double faims_cv, double survey_resolution)
  {
    journal_ = SelectionJournal();
    journal_seq_ = 0;
    acq_entry_valid_ = false;
    // ADR-0078: the resolving power the charge check reads -- the survey command's own, else ms_settings.ms1's.
    survey_r200_ = survey_resolution > 0.0 ? survey_resolution
                   : (config_.level(1).scans.empty() ? 0.0 : static_cast<double>(config_.level(1).scans[0].resolution));
    if (ms_level != 1)
    {
      return 0;
    }

    target_masses_.clear();
    excluded_masses_.clear();
    if (config_.targeting().mode == 1)  // Unified inclusion mode (merged mode 4 functionality)
    {
      collectInclusionTargets_(rt);
      deconv_.engine().setTargetMasses(target_masses_, false);
    }
    else if (config_.targeting().mode == 3)
    {
      for (const auto& [prt, masses] : exclusion_rt_masses_map_)
      {
        if (std::abs(rt - prt) >= config_.targeting().rt_window && prt != 0) continue;
        for (double mass : masses)
        {
          excluded_masses_.push_back(mass);
        }
      }
      std::sort(excluded_masses_.begin(), excluded_masses_.end());
    }

    selected_peak_groups_.clear();

    // Deconvolve MS1 spectrum (result stored in deconv_.deconvolvedMS1())
    deconv_.deconvolveMS1(mzs, ints, length, rt, faims_cv);
    if (after_deconvolve_) after_deconvolve_(deconv_.deconvolvedMS1());
    // per spec deconvolution
    filterPeakGroupsUsingMassExclusion_(ms_level, rt);
    return (int)selected_peak_groups_.size();
  }

  int PrecursorSelection::triggerNominal(size_t i) const
  {
    if (i < trigger_relabels_.size() && trigger_relabels_[i].has_value())
      return SpectralDeconvolution::getNominalMass(trigger_relabels_[i]->mass);
    return SpectralDeconvolution::getNominalMass(selected_peak_groups_[i].getMonoMass());
  }

  void PrecursorSelection::collectInclusionTargets_(double rt)
  {
    target_masses_.clear();
    active_targets_.clear();
    target_priority_map_.clear();

    // An active row's mass, and its priority for tie-breaking (the highest per nominal mass).
    auto addActive = [&](const InclusionTarget& target) {
      if (!target.isActiveAt(rt)) return;
      active_targets_.push_back(&target);
      target_masses_.push_back(target.mass);
      int nominal = SpectralDeconvolution::getNominalMass(target.mass);
      if (target_priority_map_.find(nominal) == target_priority_map_.end()
          || target.priority > target_priority_map_[nominal])
      {
        target_priority_map_[nominal] = target.priority;
      }
    };

    if (!inclusion_targets_.empty())  // TSV-based targets
    {
      for (const auto& target : inclusion_targets_) addActive(target);
    }
    else  // Legacy .log/.out targets: a reference mass is a target within rt_window of a reference acquisition of it
    {     // (log_target_rt_window false: at every retention time)
      for (const auto& [mass, rts] : target_mass_rt_map_)
      {
        if (! config_.targeting().log_target_rt_window)
        {
          target_masses_.push_back(mass);
          continue;
        }
        for (double prt : rts)
        {
          if (std::abs(rt - prt) < config_.targeting().rt_window)
          {
            target_masses_.push_back(mass);
            break;
          }
        }
      }
    }

    std::sort(target_masses_.begin(), target_masses_.end());
  }

  void PrecursorSelection::filterPeakGroupsUsingMassExclusion_(const int ms_level, const double rt)
  {
    // The RANKING sort now lives in Deconvolution.h so the observing arm can share it -- a monitor
    // scan runs none of the selection below, but its scan_results deconv_* columns must still be
    // ordered the way a survey's are, or column 1 means two things in one file (ADR-0042).
    // The inclusion-priority stable_sort immediately below stays HERE: it is a selection decision.
    sortByLevelMetric(deconv_.deconvolvedMS1(), config_, ms_level);

    // Apply priority tie-breaking when TSV targets exist (the ida.log targets carry no priority).
    if (config_.targeting().mode == 1 && !inclusion_targets_.empty())
    {
      std::stable_sort(deconv_.deconvolvedMS1().begin(), deconv_.deconvolvedMS1().end(),
        [this](const PeakGroup& a, const PeakGroup& b) {
          if (std::abs(a.getQscore() - b.getQscore()) < config_.targeting().tie_threshold)
          {
            int nom_a = SpectralDeconvolution::getNominalMass(a.getMonoMass());
            int nom_b = SpectralDeconvolution::getNominalMass(b.getMonoMass());
            int pri_a = target_priority_map_.count(nom_a) ? target_priority_map_.at(nom_a) : 0;
            int pri_b = target_priority_map_.count(nom_b) ? target_priority_map_.at(nom_b) : 0;
            return pri_a > pri_b;  // Higher priority first
          }
          return a.getQscore() > b.getQscore();
        });
    }

    Size mass_count = (Size)config_.level(ms_level).max_targets;
    trigger_charges_.clear();
    trigger_scores_.clear();
    trigger_charges_.reserve(mass_count);
    trigger_scores_.reserve(mass_count);
    trigger_left_isolation_mzs_.clear();
    trigger_left_isolation_mzs_.reserve(mass_count);
    trigger_right_isolation_mzs_.clear();
    trigger_right_isolation_mzs_.reserve(mass_count);
    trigger_ids_.clear();
    trigger_ids_.reserve(mass_count);
    trigger_acquisition_sets_.clear();
    trigger_acquisition_sets_.reserve(mass_count);
    trigger_relabels_.clear();
    trigger_relabels_.reserve(mass_count);
    trigger_charge_checks_.clear();
    trigger_charge_checks_.reserve(mass_count);

    selected_peak_groups_.reserve(mass_count);
    // What THIS survey has already done to each species, keyed by nominal mass (ADR-0036).
    //
    // Replaces a bare set of "nominal masses already acquired this survey", which refused every
    // later PeakGroup of a species outright. That was right while a species was one PeakGroup, and
    // wrong for an inclusion target, which is the one case that arrives SPLIT across several -- so
    // the charges only a sibling resolved were deferred until the first PeakGroup's were spent, and
    // lost entirely if the peak stopped eluting first.
    //
    // A record now carries what was RESOLVED (which decides whether a sibling can add anything),
    // what was ACQUIRED (which the sibling's own set is reduced by, so the scans partition), and the
    // survey's best score (so a low-scoring sibling cannot lower the bar the next survey faces).
    SurveyLedger survey_ledger;
    // ADR-0078: the candidates whose [CHARGE-CHECK] line this survey has written, by (nominal mass, anchor charge): a
    // later pass revisits a candidate and must not log its decision twice.
    std::set<std::pair<int, int>> charge_check_reported;

    std::set<double> current_selected_mzs;    // current selected mzs
    std::set<double> current_selected_masses; // current selected mzs

    std::unordered_map<int, double> new_mz_rt_map_;
    std::unordered_map<int, double> new_mass_rt_map_;
    std::unordered_map<int, double> new_all_mass_rt_map_;
    std::unordered_map<int, double> new_mass_score_map_;
    std::unordered_map<int, double> t_mass_score_map_;

    // IN-DEPTH mode (targeting == "in_depth"). NOT exclusion -- this comment said "exclusion mode"
    // for a long time while guarding mode 2, which is the opposite branch.
    //
    // Builds a de-prioritization product: t_mass_score_map_[nominal] *= (1 - qscore) over every
    // target-log observation in the RT window. A mass observed often, or observed well, drives the
    // product toward 0, and iteration 0 below then skips it while 1 - product exceeds
    // tqscore_threshold. It is SOFT: iteration 1 has no such guard and back-fills anything skipped,
    // so the effect is invisible unless the slot budget is contended.
    // TODO: Update IDScore bla, currently only qscore
    if (config_.targeting().mode == 2)
    {
      for (const auto& [mass, rts] : target_mass_rt_map_)
      {
        int nominal_mass = SpectralDeconvolution::getNominalMass(mass);
        auto qscores = target_mass_qscore_map_[mass];
        for (uint i = 0; i < rts.size(); i++)
        {
          double prt = rts[i];
          double qscore = qscores[i];
          if (std::abs(rt - prt) < config_.targeting().rt_window)
          {
            auto inter = t_mass_score_map_.find(nominal_mass);
            if (inter == t_mass_score_map_.end()) { t_mass_score_map_[nominal_mass] = 1 - qscore; }
            else { t_mass_score_map_[nominal_mass] *= 1 - qscore; }
          }
        }
      }
    }

    // remove expired entries for memory_.tqscore_exceeding_mz_rt_map_
    for (const auto& [m, r] : memory_.tqscore_exceeding_mz_rt_map_)
    {
      if (rt - r > config_.targeting().rt_window) { continue; }
      new_mz_rt_map_[m] = r;
    }
    new_mz_rt_map_.swap(memory_.tqscore_exceeding_mz_rt_map_);
    std::unordered_map<int, double>().swap(new_mz_rt_map_);

    // remove expired entries for memory_.tqscore_exceeding_mass_rt_map_
    for (const auto& [m, r] : memory_.tqscore_exceeding_mass_rt_map_)
    {
      if (rt - r > config_.targeting().rt_window) { continue; }
      new_mass_rt_map_[m] = r;
    }
    new_mass_rt_map_.swap(memory_.tqscore_exceeding_mass_rt_map_);
    std::unordered_map<int, double>().swap(new_mass_rt_map_);

    // remove expired entries for memory_.authored_acquired_rt_map_ (ADR-0028). Same keep-if-fresh shape:
    // a named charge becomes re-acquirable once its acquisition falls out of the RT window, which
    // is what the mass-keyed maps above have always done for masses.
    {
      std::map<std::pair<int, int>, double> fresh;
      for (const auto& [key, r] : memory_.authored_acquired_rt_map_)
      {
        if (rt - r > config_.targeting().rt_window) { continue; }
        fresh[key] = r;
      }
      memory_.authored_acquired_rt_map_.swap(fresh);
    }

    // remove expired entries for memory_.all_mass_rt_map_, memory_.mass_qscore_map_
    for (const auto& item : memory_.all_mass_rt_map_)
    {
      if (rt - item.second > config_.targeting().rt_window) { continue; }
      new_all_mass_rt_map_[item.first] = item.second;
      new_mass_score_map_[item.first] = memory_.mass_qscore_map_[item.first];
    }
    new_all_mass_rt_map_.swap(memory_.all_mass_rt_map_);
    std::unordered_map<int, double>().swap(new_all_mass_rt_map_);
    new_mass_score_map_.swap(memory_.mass_qscore_map_);
    std::unordered_map<int, double>().swap(new_mass_score_map_);

    // The entry state rollbackAcquisitionMemory() restores: after expiry, before any of this survey's
    // writes. Taken every survey whether or not anything rolls back.
    acq_entry_.tqscore_exceeding_mz_rt_map_ = memory_.tqscore_exceeding_mz_rt_map_;
    acq_entry_.tqscore_exceeding_mass_rt_map_ = memory_.tqscore_exceeding_mass_rt_map_;
    acq_entry_.all_mass_rt_map_ = memory_.all_mass_rt_map_;
    acq_entry_.mass_qscore_map_ = memory_.mass_qscore_map_;
    acq_entry_.authored_acquired_rt_map_ = memory_.authored_acquired_rt_map_;
    acq_entry_.target_mass_charge_map_ = target_mass_charge_map_;
    acq_entry_valid_ = true;

    const int selection_phase_start = 0;
    const int selection_phase_end = 2; // inclusive
    // When selection_phase == 0, consider only the masses whose tqscore did not exceed total qscore threshold.
    // when selection_phase == 1, consider all other masses for selection but the same m/z is avoided
    // when selection_phase == 2, consider all.
    // for target inclusive masses, qscore precursor snr threshold is not applied.
    // In all phase, for target exclusive mode, all the exclusive masses are excluded. For target inclusive mode, only the target masses are considered.

    // The SURVEY's species count, shared by every pass below. Two configurations walk the candidate
    // list more than once in one survey: in-depth mode (iteration 0, then the back-fill iteration 1)
    // and non-strict inclusion with live targets (phase 0 for targets, phase 1 for everything else).
    // A later pass may only fill the slots an earlier one left, and for single and multiplexed that
    // has always held, because their per-charge guard below reads selected_peak_groups_.size(),
    // which is per survey. "separate" skips that guard (it pushes once per CHARGE), and the
    // per-pass species_selected that bounds it instead restarted at 0 on every pass -- so each
    // pass spent max_precursors afresh and a survey could fragment twice the authored number of
    // species. This counter is what the per-charge guard reads for "separate".
    Size species_in_survey = 0;

    for (int iteration = config_.targeting().mode == 2 ? 0 : 1; iteration < 2; iteration++)
    // for mass exclusion, first collect masses with exclusion list. Then collect without exclusion. This works the best
    {
      for (int selection_phase = selection_phase_start; selection_phase <= selection_phase_end; selection_phase++)
      {
        // Phase 0: targets (for inclusion mode) or tqscore-filtered masses
        // Phase 1: non-targets (only if non-strict inclusion mode and targets exist)
        if (selection_phase > 0)
        {
          // Allow phase 1 only for non-strict inclusion mode with active targets
          if (!(config_.targeting().mode == 1 && !config_.targeting().strict_inclusion && target_masses_.size() > 0 && selection_phase == 1))
          {
            break;
          }
        }

        // The budget counts SPECIES, not acquisitions. It matters only for
        // precursor_charges: "separate", which emits one scan per charge state of ONE species and must
        // cost one slot for the whole envelope -- exactly what "multiplexed" costs for the same envelope
        // in a single scan. Counting acquisitions instead would make max_precursors: 3 spend everything
        // on the first species the moment it had three charges. In every other mode a PeakGroup pushes at
        // most once, so this equals selected_peak_groups_.size() and nothing changes.
        // Counted per PASS; the survey-wide count is species_in_survey above.
        Size species_selected = 0;

        // Did the candidate list end because the slot budget ran out, rather than because it ran
        // out of candidates? Read after the loop by the budget-exhausted diagnostic below.
        bool budget_ended_the_loop = false;

        // One PeakGroup's candidacy, as evaluate decided it and commit acquires it (ADR-0078 push 2: the per-PeakGroup body,
        // split at the verdict so a decision can be measured before anything is written). The fields are the body's locals.
        struct Candidate
        {
          const PeakGroup* pg = nullptr;
          int charge = 0;                  // the anchor
          double score = 0.0;
          double mass = 0.0;               // pg's mono mass
          double mz1 = 0.0, mz2 = 0.0;     // the anchor's window, margin included
          double center_mz = 0.0;
          int integer_mz = 0;
          int nominal_mass = 0;
          std::vector<int>* charges = nullptr;   // log_target_charges "reference": the matched ida.log target's charges
          double charges_key = 0.0;
          std::vector<int> authored;
          bool has_authored = false;
          const SpeciesSurveyRecord* seen = nullptr;
          AdmissionVerdict verdict;
          // ADR-0078. The LABEL is what the candidate is acquired as -- charge, mass, every key -- and differs from the
          // geometry (charge, the PeakGroup's window and envelope) only for a remeasured candidate.
          int label_charge = 0;
          bool relabel = false;
          std::vector<int> label_charges;      // a relabelled candidate's verdict.acquisition_charges, as acquired
          std::vector<int> dropped_siblings;   // a remeasured `separate` candidate's charges with no integer relabel
          std::optional<ChargeCheck::Record> check;
        };

        // ADR-0078: a candidate evaluated at a charge the charge check measured rather than at the one pickAnchor chose.
        // A swap is another PeakGroup at its own charge (geometry = label); a remeasure is the same PeakGroup's window
        // acquired at the measured charge and the mass re-read at it (geometry = the anchor, label = the measurement).
        struct AnchorOverride
        {
          int geometry_charge = 0;
          int label_charge = 0;
          double label_mass = 0.0;
        };

        // What one PeakGroup would be acquired as, decided and not yet written: the anchor, the geometry, the inclusion
        // match and the admission verdict. Pure -- every write to acquisition memory, the journal and the survey ledger
        // is commit's, and the exclusion-pass stamp sits between the two in the loop below. nullopt: the candidate is
        // skipped before admission (each was a `continue` of the per-PeakGroup body). With @p ov (the charge check's
        // swap or remeasure), the anchor is forced and every mass key is the override's.
        auto evaluate = [&](const PeakGroup& pg, const AnchorOverride* ov) -> std::optional<Candidate>
        {
          // The AUTHORED CHARGE SET in force for this species (ADR-0028). Resolved from the mass
          // alone, so it is available BEFORE the anchor is picked -- which it has to be, because
          // under an authored set the anchor is drawn from the set rather than from the envelope.
          const double mass_pg = ov != nullptr ? ov->label_mass : pg.getMonoMass();
          const double delta_pg = 2 * config_.level(1).tolerance_ppm * mass_pg * 1e-6;
          const int nominal_pg = SpectralDeconvolution::getNominalMass(mass_pg);
          const std::vector<int> authored =
              config_.targeting().mode == 1 ? authoredChargesFor_(mass_pg, delta_pg) : std::vector<int>();
          const bool has_authored = !authored.empty();

          // The ANCHOR pick now lives in CandidateAdmission.h, unchanged in what it decides: drawn
          // from the authored SET when the row names charges (SNR orders the named charges, it does
          // not gate them), otherwise the envelope's own representative or best-qscore charge.
          //
          // The guard is `reason`, NOT `resolved()`, and the two differ on purpose. Only the authored
          // path ever refused a candidate for having no anchor; the unauthored path has always taken
          // the envelope's charge as-is, including a representative charge the deconvolution never
          // assigned. Guarding on `resolved()` would tighten that, which is a behaviour change and
          // does not belong in a lift-and-shift.
          const std::vector<int> spent_charges = spentAuthoredCharges_(nominal_pg);
          auto ledger_it = survey_ledger.find(nominal_pg);
          const SpeciesSurveyRecord* seen =
              ledger_it != survey_ledger.end() ? &ledger_it->second : nullptr;

          AnchorContext anchor_ctx;
          anchor_ctx.authored = authored;
          anchor_ctx.spent_charges = spent_charges;
          anchor_ctx.seen = seen;
          anchor_ctx.min_charge = config_.level(ms_level).min_charge;
          anchor_ctx.charge_selection = config_.targeting().charge_selection;
          anchor_ctx.raw = &deconv_.deconvolvedMS1().getOriginalSpectrum();
          anchor_ctx.max_isolation_width = config_.targeting().max_isolation_width;

          AnchorChoice anchor;
          if (ov == nullptr)
          {
            anchor = pickAnchor(pg, anchor_ctx);
            if (anchor.reason != AdmissionReason::Admitted) { return std::nullopt; }
          }
          else
          {
            // The forced anchor keeps pickAnchor's guards and drops only its ranking: the window must be one the
            // PeakGroup resolved, the acquired charge must clear the floor and, under an authored set, be named and
            // unspent, and the candidate must complete something this survey has not yet acquired of the species.
            auto [lo, hi] = pg.getMzRange(ov->geometry_charge);
            if (hi <= lo) { return std::nullopt; }
            if (anchor_ctx.min_charge > 0 && ov->label_charge < anchor_ctx.min_charge) { return std::nullopt; }
            if (has_authored
                && (std::find(authored.begin(), authored.end(), ov->label_charge) == authored.end()
                    || std::find(spent_charges.begin(), spent_charges.end(), ov->label_charge) != spent_charges.end()))
              return std::nullopt;
            if (!CandidateAdmissionDetail::completesSomething(pg, authored, anchor_ctx.min_charge, seen)) { return std::nullopt; }
            anchor.charge = ov->geometry_charge;
            anchor.score = anchorScore(pg, ov->geometry_charge);
            anchor.reason = AdmissionReason::Admitted;
          }
          // No budget check for the additional charges of THIS species under "separate": the slot was
          // already paid for by the per-PeakGroup guard above, and the mode's contract is the whole
          // SNR-positive envelope. The set is bounded by the observed charge range and the SNR gate.
          //
          // The SURVEY-wide budget, which is what lets a later pass fill only what is left. single
          // and multiplexed push once per PeakGroup, so their acquisition count is the budget, as it
          // always was. "separate" pushes once per charge, so its budget is the survey's species
          // count: within the first pass it equals species_selected and this check cannot fire
          // before the per-PeakGroup guard does; it only stops a later pass from spending the
          // budget a second time.
          const bool survey_budget_spent =
              config_.targeting().precursor_charges == ChargeAcquisitionMode::Separate
                  ? species_in_survey >= mass_count
                  : selected_peak_groups_.size() >= mass_count;
          if (survey_budget_spent) { return std::nullopt; }
          int charge = anchor.charge;
          double score = anchor.score;

          // Per-level charge filter: ms1.min_charge controls what MS1 picks.
          //
          // Kept HERE, ahead of the geometry, rather than relying on admitCandidate's own copy of
          // the same rule. It used to guard the legacy charge-list matching below, whose `charges`
          // pointer outlived the candidate; that pointer is now per candidate, so the placement is
          // simply the original order. admitCandidate re-checks the floor because it must be
          // decidable on its own; that copy is unreachable from here and is meant to be.
          if (config_.level(ms_level).min_charge > 0 && charge < config_.level(ms_level).min_charge)
            return std::nullopt;

          double mass = ov != nullptr ? ov->label_mass : pg.getMonoMass();
          // The charge the candidate is acquired, matched and excluded at: the anchor, unless a remeasure relabels it.
          const int label_charge = ov != nullptr ? ov->label_charge : charge;

          auto [mz1, mz2] = pg.getMzRange(charge);

          double center_mz = (mz1 + mz2) / 2.0;

          mz1 -= optimal_window_margin_;
          mz2 += optimal_window_margin_;
          capTriggerWindow(mz1, mz2, center_mz, config_.targeting().max_isolation_width);
          int integer_mz = (int)round(center_mz);

          int nominal_mass = SpectralDeconvolution::getNominalMass(mass);
          bool target_matched = false;
          // With log_target_charges "reference": the charge list of the ida.log target THIS candidate is checked against, or
          // null. Declared per candidate, so that a candidate that matched no target cannot use up a charge of the target an
          // earlier candidate was checked against.
          std::vector<int>* charges = nullptr;
          double charges_key = 0.0;  // the target_mass_charge_map_ key `charges` points into, for the journal
          double snr_threshold = config_.targeting().snr_threshold;
          double qscore_threshold = config_.targeting().qscore_threshold;
          double tqscore_factor_for_exclusion = 1.0;



          // Only triggered in exclusion mode
          if (iteration == 0)
          {
            auto inter = t_mass_score_map_.find(nominal_mass);
            if (inter != t_mass_score_map_.end()) { tqscore_factor_for_exclusion = t_mass_score_map_[nominal_mass]; }
            if (1 - tqscore_factor_for_exclusion > config_.targeting().tqscore_threshold) { return std::nullopt; }
          }

          // Inclusion mode (unified: supports TSV-based targets and legacy .log/.out targets)
          if (config_.targeting().mode == 1 && target_masses_.size() > 0)
          {
            double delta = 2 * config_.level(1).tolerance_ppm * mass * 1e-6;
            auto ub = std::upper_bound(target_masses_.begin(), target_masses_.end(), mass + delta);

            while (!target_matched)
            {
              if (ub != target_masses_.end())
              {
                if (std::abs(*ub - mass) < delta) // target is detected.
                {
                  // Check charge matching for both TSV and legacy modes
                  if (!inclusion_targets_.empty())  // TSV mode
                  {
                    // A pure MASS question now. The mass matched at the binary search above, and
                    // any charge restriction the matching rows carry was already applied when the
                    // anchor was picked (authoredChargesFor_ + the authored anchor loop), so
                    // there is nothing left to reassign here.
                    //
                    // This replaces a loop over active_targets_ that took the first row whose
                    // charge fell inside the envelope WITHOUT checking that row's mass -- so with
                    // several rows live at one retention time the isolated charge could be
                    // supplied by an unrelated target, and which row won depended on std::sort's
                    // unspecified order among equal masses. Invisible in CI only because every
                    // committed list writes -1, which hit the `charge < 0` arm on the first row.
                    target_matched = true;
                  }
                  else if (! target_mass_charge_map_.empty())  // ida.log targets with log_target_charges "reference"
                  {
                    auto it = target_mass_charge_map_.find(*ub);
                    if (it != target_mass_charge_map_.end())
                    {
                      charges = &it->second;
                      charges_key = it->first;
                      target_matched = std::find(charges->begin(), charges->end(), label_charge) != charges->end();
                    }
                    else target_matched = true; // a mass with no charge list: matched on mass alone
                  }
                  else  // ida.log targets: mass targeting, any charge
                  {
                    target_matched = true;
                  }

                  if (!target_matched)
                  {
                    if (ub == target_masses_.begin()) { break; }
                    ub--;
                    continue;
                  }
                }
                if (mass - *ub > delta) { break; }
              }
              if (ub == target_masses_.begin()) { break; }
              ub--;
            }

            if (target_matched)
            {
              snr_threshold = 0.0;
              // Lowers the SELECTION floors only. A matched target still arms the exclusion bars on
              // tqscore_threshold and still meets the qscore bar: ADR-0037, which would have exempted
              // it, is withdrawn.
              qscore_threshold = 0.0;
            }
            else if (selection_phase == 0)
            {
              // Phase 0: only targets (strict behavior)
              return std::nullopt;
            }
            // Phase 1: non-targets proceed with default thresholds
          }
          else if (config_.targeting().mode == 1 && config_.targeting().strict_inclusion)
          {
            // Strict inclusion mode with no active targets - skip all candidates
            return std::nullopt;
          }
          // EXCLUSION mode (targeting == "exclusion_masses"). NOT deep -- this comment said
          // "deep mode" while guarding mode 3. Unlike the soft de-prioritization at mode 2, this
          // is a HARD skip: a matched mass is never selected, whatever the slot budget.
          else if (config_.targeting().mode == 3 && excluded_masses_.size() > 0)
          {
            bool to_exclude = false;
            double delta = 2 * config_.level(1).tolerance_ppm * mass * 1e-6;
            auto ub = std::upper_bound(excluded_masses_.begin(), excluded_masses_.end(), mass + delta);

            while (! to_exclude)
            {
              if (ub != excluded_masses_.end())
              {
                if (std::abs(*ub - mass) < delta) // target is detected.
                {
                  to_exclude = true;
                }
                if (mass - *ub > delta) { break; }
              }
              if (ub == excluded_masses_.begin()) { break; }
              ub--;
            }

            if (to_exclude) { return std::nullopt; }
          }

          if (current_selected_mzs.find(center_mz) != current_selected_mzs.end()) // mz has been triggered
          {
            if (selection_phase < selection_phase_end) { return std::nullopt; }
            if (! target_matched && current_selected_masses.find(pg.getMonoMass()) == current_selected_masses.end()) // but mass is different
            {
              return std::nullopt;
            }
          }

          // The per-candidate gates and dynamic exclusion now live in CandidateAdmission.h. Same
          // decisions and the same order among themselves: score, then the anchor's OWN SNR, then
          // exclusion -- per-charge for an authored species, ORed over the nominal-mass and
          // integer-m/z bars for everyone else. Exclusion applies only in the selection phases
          // that apply it at all, so the three lookups are gated here rather than inside.
          //
          // Two deliberate non-equivalences, both invisible in behaviour:
          //
          // - These sit AFTER the within-survey m/z dedup above, where the score and SNR gates used
          //   to sit before it. Both are side-effect-free skips of the same candidate, so which one
          //   reports first is unobservable; leaving the dedup textually in place keeps the diff
          //   legible.
          // - The score gate was a `break` out of the old one-element charge loop and is now a
          //   refusal. One anchor per PeakGroup (ADR-0021), so both reached the same next statement,
          //   the species count, which does not fire because nothing was pushed.
          //
          // spent_charges and anchor_spent answer DIFFERENT questions and neither derives from the
          // other: the notch filter reads the per-charge record unconditionally, the exclusion bar
          // only in the exclusion-applying phases.
          double bar_value = 0.0;
          bool   has_bar = false;
          {
            auto bar_it = memory_.mass_qscore_map_.find(nominal_mass);
            if (bar_it != memory_.mass_qscore_map_.end()) { bar_value = bar_it->second; has_bar = true; }
          }

          AdmissionContext adm_ctx;
          adm_ctx.has_authored = has_authored;
          adm_ctx.authored = authored;
          adm_ctx.spent_charges = spent_charges;
          adm_ctx.anchor_spent = selection_phase < selection_phase_end
                                 && memory_.authored_acquired_rt_map_.count({nominal_mass, label_charge}) > 0;
          adm_ctx.mass_barred = selection_phase < selection_phase_end
                                && memory_.tqscore_exceeding_mass_rt_map_.find(nominal_mass) != memory_.tqscore_exceeding_mass_rt_map_.end();
          adm_ctx.mz_barred = selection_phase < selection_phase_end
                              && memory_.tqscore_exceeding_mz_rt_map_.find(integer_mz) != memory_.tqscore_exceeding_mz_rt_map_.end();
          adm_ctx.qscore_bar = has_bar ? &bar_value : nullptr;
          adm_ctx.seen = seen;
          adm_ctx.fan_out = config_.targeting().precursor_charges != ChargeAcquisitionMode::Single;
          adm_ctx.min_charge = config_.level(ms_level).min_charge;
          adm_ctx.snr_threshold = config_.targeting().snr_threshold;
          adm_ctx.anchor_snr_threshold = snr_threshold;
          adm_ctx.qscore_threshold = qscore_threshold;
          adm_ctx.tqscore_threshold = config_.targeting().tqscore_threshold;
          // max_charge_states counts the SET (anchor + notches); max_notches counts notches
          // only -- hence the -1. 0 means unbounded, and MAX_NOTCHES_PER_STAGE stays the hard
          // ceiling because the notch block is ABI (ADR-0019/0040): maxAcquisitionSetSize.
          adm_ctx.max_notches = maxAcquisitionSetSize(config_.targeting().max_charge_states) - 1;
          adm_ctx.min_charge_states = config_.targeting().min_charge_states;
          adm_ctx.charge_selection = config_.targeting().charge_selection;
          adm_ctx.raw = &deconv_.deconvolvedMS1().getOriginalSpectrum();
          adm_ctx.max_isolation_width = config_.targeting().max_isolation_width;
          adm_ctx.where = "MS2 z=" + std::to_string(charge);

          AdmissionVerdict verdict = admitCandidate(pg, charge, score, adm_ctx);

          Candidate out{&pg, charge, score, mass, mz1, mz2, center_mz, integer_mz,
                        nominal_mass, charges, charges_key, authored, has_authored, seen, verdict};
          out.label_charge = label_charge;
          if (ov != nullptr && ov->geometry_charge != ov->label_charge && out.verdict.admit)
          {
            // ADR-0078, a remeasure: the set admission took is in the PeakGroup's charge space. Each member c is acquired
            // at c * z_meas / z_cmd when that is within 0.1 of an integer at or above the floor (the anchor always is:
            // it maps to z_meas); the rest are dropped. A `separate` set that falls below min_charge_states is refused.
            std::vector<int> kept;
            for (int c : out.verdict.acquisition_charges)
            {
              const double t = static_cast<double>(c) * ov->label_charge / ov->geometry_charge;
              const int r = static_cast<int>(std::lround(t));
              if (std::abs(t - r) > 0.1 || r < 1 || (anchor_ctx.min_charge > 0 && r < anchor_ctx.min_charge))
              {
                out.dropped_siblings.push_back(c);
                continue;
              }
              kept.push_back(c);
              out.label_charges.push_back(r);
            }
            out.verdict.acquisition_charges = kept;
            out.relabel = true;
            if (kept.empty()) out.verdict.admit = false;
            if (config_.targeting().precursor_charges == ChargeAcquisitionMode::Separate && !out.verdict.is_sibling
                && static_cast<int>(kept.size()) < std::max(1, config_.targeting().min_charge_states))
              out.verdict.admit = false;
          }
          return out;
        };

        // Acquires an admitted candidate: its stamps, its journal entries, the survey ledger, and one emitted record per
        // acquisition (one per charge under `separate`). The body of the old one-element charge loop after the verdict,
        // unchanged; its names are the candidate's.
        auto commit = [&](const Candidate& cand)
        {
          const PeakGroup& pg = *cand.pg;
          const int charge = cand.charge;
          const double score = cand.score;
          const double mass = cand.mass;
          const double mz1 = cand.mz1;
          const double mz2 = cand.mz2;
          const double center_mz = cand.center_mz;
          const int integer_mz = cand.integer_mz;
          const int nominal_mass = cand.nominal_mass;
          std::vector<int>* const charges = cand.charges;
          const double charges_key = cand.charges_key;
          const std::vector<int>& authored = cand.authored;
          const bool has_authored = cand.has_authored;
          const SpeciesSurveyRecord* const seen = cand.seen;
          const AdmissionVerdict& verdict = cand.verdict;
          // ADR-0078: the charge a member of the set is acquired at -- itself, unless a remeasure relabels it.
          auto labelOf = [&cand](int c) {
            if (!cand.relabel) return c;
            for (size_t k = 0; k < cand.verdict.acquisition_charges.size() && k < cand.label_charges.size(); ++k)
              if (cand.verdict.acquisition_charges[k] == c) return cand.label_charges[k];
            return cand.label_charge;
          };

          SpeciesStamps& species_stamps = journal_.species[nominal_mass];
          species_stamps.nominal_mass = nominal_mass;

          // The species' ACQUISITION CHARGE SET -- every charge this survey will fragment, not just
          // the anchor. Both non-single modes acquire the SAME set and differ only in scan count
          // (ADR-0016): multiplexed co-isolates it as notches in one scan, separate emits one scan
          // per member. Deriving both from this one call is what keeps that true; it is also how the
          // MS3 side does it (ProteoformTracker::planNextScans).
          //
          // Recording only the anchor would leave its siblings eligible and the next survey's
          // fallback would land on a charge already fragmented (ADR-0018). The set comes from the
          // same peakGroupNotchCandidates + selectNotches pair buildMS2 uses, so what is recorded as
          // acquired is by construction what gets isolated. Computed once: the qscore accumulation,
          // the RT map and the emit loop below must all record the same set.
          //
          // The anchor is `charge` as pickAnchor resolved it -- under an authored charge set that
          // is the highest-SNR NAMED charge, not the envelope's representative one. selectNotches
          // drops the anchor from its output, so a stale anchor would emit it twice.
          //
          // Computed inside admitCandidate, from the same peakGroupNotchCandidates + selectNotches
          // pair buildMS2 uses. Binding a reference here rather than copying keeps the single
          // source visible: the qscore accumulation, the per-charge record and the emit loop below
          // must all record the same set, and now they cannot each derive their own.
          const std::vector<int>& acquired_charges = verdict.acquisition_charges;
          std::vector<int> authored_dropped;  // named, observed, but refused -- reported below

          if (has_authored)
          {
            // Per-charge exclusion (ADR-0028): record what was actually isolated, charge by
            // charge, and write NO mass-keyed entry -- see the memory_.mass_qscore_map_ block below.
            // Each charge is journaled under ITSELF: under `separate` it commits with its own command.
            for (int c : acquired_charges)
            {
              memory_.authored_acquired_rt_map_[{nominal_mass, c}] = rt;
              species_stamps.per_charge[c].push_back(stamp_(MemoryStamp::Kind::AuthoredAcquired, nominal_mass, rt, c));
            }

            // Say what was named and refused. A silent drop reads as "we isolated everything you
            // asked for" when we did not -- the same failure shape [NOTCH-CLAMP] exists for.
            std::stringstream charge_set_msg;
            // rt identifies the survey. Without it, lines from different surveys -- and, in a
            // ctest log, from different engine runs -- are indistinguishable, which is most of
            // what made the CM-04 scoping failure slow to attribute.
            charge_set_msg << "[CHARGE-SET] rt=" << rt << " m=" << mass << " authored=";
            for (size_t ai = 0; ai < authored.size(); ++ai)
              charge_set_msg << (ai ? ";" : "") << authored[ai];
            charge_set_msg << " anchor=" << charge << " acquired=";
            for (size_t ai = 0; ai < acquired_charges.size(); ++ai)
              charge_set_msg << (ai ? "," : "") << acquired_charges[ai];
            // "unacquired", not "dropped": under `single` the other named charges are DEFERRED to
            // later surveys, not refused, and per-charge exclusion is what will deliver them.
            // Calling that a drop would read as a failure every single survey.
            for (int c : authored)
            {
              if (std::find(acquired_charges.begin(), acquired_charges.end(), c) != acquired_charges.end())
                continue;
              auto [lo, hi] = pg.getMzRange(c);
              authored_dropped.push_back(c);
              charge_set_msg << (authored_dropped.size() == 1 ? " unacquired=" : ",") << c << "(";
              // A charge an EARLIER PeakGroup of this species already isolated (ADR-0036). Ahead
              // of "not resolved" deliberately: this PeakGroup cannot see it either, so without
              // this arm a completed split envelope would report its own success as a failure.
              if (seen != nullptr
                  && std::find(seen->acquired.begin(), seen->acquired.end(), c) != seen->acquired.end())
                charge_set_msg << "acquired from an earlier peak group of this species";
              // "in this peak group", not "not resolved" flat. The old wording named the survey,
              // and it was wrong exactly when it mattered: an inclusion target arrives SPLIT
              // across PeakGroups, so a charge absent from THIS one is routinely resolved on a
              // sibling and acquired a moment later. It read as an instrument limitation and sent
              // every reader looking in the wrong place. Whether a sibling will supply it is not
              // knowable here -- this line is emitted before that PeakGroup is considered -- so
              // the honest claim is the narrow one.
              else if (hi <= lo) charge_set_msg << "not resolved in this peak group";
              else if (config_.level(ms_level).min_charge > 0 && c < config_.level(ms_level).min_charge)
                charge_set_msg << "below min_charge " << config_.level(ms_level).min_charge;
              // Ahead of the SNR arm deliberately: a spent charge has a perfectly good SNR and
              // would otherwise be reported as having failed a gate it never reached.
              else if (memory_.authored_acquired_rt_map_.count({nominal_mass, c}) > 0)
                charge_set_msg << "already acquired this rt window";
              else if (config_.targeting().precursor_charges == ChargeAcquisitionMode::Single)
                charge_set_msg << "deferred, precursor_charges single";
              else charge_set_msg << "snr " << pg.getChargeSNR(c) << " < " << config_.targeting().snr_threshold;
              charge_set_msg << ")";
            }
            EventLine() << charge_set_msg.str();
          }

          // Compute total qscore. Mass-keyed. Runs ONCE per species even when the scan isolates
          // several of its charges -- see the emit loop below for why that matters.
          //
          // Skipped entirely for an authored charge set (ADR-0028), and both halves have to go.
          // The tqscore_exceeding_* writes would retire the MASS after its first charge, leaving
          // the other named charges unreachable; and the "previously acquired with higher
          // qscore" guard is mass-keyed too, so on the next survey the second charge -- ranked
          // lower by construction -- would `continue` against the first charge's score. Per-charge
          // state was already recorded above.
          // Record what this survey has now done to the species (ADR-0036). Written HERE, after
          // every reader of `seen` above, so that pointer keeps meaning "what the species had
          // BEFORE this PeakGroup" for the whole candidate -- including the [CHARGE-SET] reason
          // ladder, which distinguishes a charge an earlier PeakGroup took from one nothing has
          // resolved.
          //
          // Written for every species, not only authored ones -- but for an unrestricted row
          // `intendedChargeSet` returns {} and the record stays empty, so `completesSomething`
          // refuses every sibling of one. Keeping the write unconditional means there is exactly
          // one place that decides who is owed charges (ADR-0036, amended 2026-08-28) instead of
          // a second scope test here that could drift from it.
          //
          // RESOLVED is what this PeakGroup could SEE, not what it took, and that is what
          // preserves ADR-0028's deferral: under `single` a PeakGroup resolves all of its named
          // charges while acquiring one, so a sibling offering the same charges adds nothing and
          // the rest still arrive one survey at a time.
          {
            SpeciesSurveyRecord& rec = survey_ledger[nominal_mass];
            rec.authored = authored;
            rec.mono_mass = mass;
            for (int c : intendedChargeSet(pg, authored, config_.level(ms_level).min_charge))
            {
              if (std::find(rec.resolved.begin(), rec.resolved.end(), c) == rec.resolved.end())
                rec.resolved.push_back(c);
            }
            for (int c : acquired_charges)
            {
              if (std::find(rec.acquired.begin(), rec.acquired.end(), labelOf(c)) == rec.acquired.end())
                rec.acquired.push_back(labelOf(c));
            }
          }

          // The ledger DECISION -- whether this survey beats the score the species was acquired at
          // -- was made inside admitCandidate and has already turned this candidate away if it did
          // not. What is left here is the WRITE, which belongs to the class that owns the maps.
          if (! has_authored)
          {
            memory_.mass_qscore_map_[nominal_mass] = verdict.record_score;
            species_stamps.species_level.push_back(stamp_(MemoryStamp::Kind::MassQscore, nominal_mass, verdict.record_score));
            if (verdict.arms_bars)
            {
              memory_.tqscore_exceeding_mass_rt_map_[nominal_mass] = rt;
              memory_.tqscore_exceeding_mz_rt_map_[integer_mz] = rt;
              species_stamps.species_level.push_back(stamp_(MemoryStamp::Kind::TqMassRt, nominal_mass, rt));
              species_stamps.species_level.push_back(stamp_(MemoryStamp::Kind::TqMzRt, integer_mz, rt));
            }
          }

          // log_target_charges "reference": the acquired charge of an ida.log target is used up
          if (config_.targeting().mode == 1 && charges != nullptr)
          {
            auto it = std::find(charges->begin(), charges->end(), cand.label_charge);
            if (it != charges->end()) {
              charges->erase(it);
              species_stamps.species_level.push_back(
                  stamp_(MemoryStamp::Kind::LegacyTargetChargeErase, nominal_mass, 0.0, cand.label_charge, charges_key));
            }
          }

          // Store acquisition. "separate" emits the acquisition charge set as one record PER charge
          // -- each its own Precursor with its own precursor_id (Config.h:82) -- while single and
          // multiplexed emit exactly one, byte-identically to before.
          //
          // The mass-level bookkeeping above stays deliberately OUTSIDE this loop. It ran once for
          // the species and must not run again per charge: the memory_.tqscore_exceeding_mass_rt_map_ guard
          // and the "previously acquired with higher qscore" guard in the memory_.mass_qscore_map_ block are
          // both keyed on nominal_mass, so a second pass would `continue` on every sibling -- the
          // first writes the mass on the anchor, and charges are ranked descending so every later
          // one scores lower. That is exactly why the fan-out could not simply be a walk of
          // charges_to_process, and why "separate" was inert whenever charge_based_exclusion --
          // the only thing that made that list multi-charge -- was off, i.e. in every shipped config.
          const bool emit_per_charge =
              config_.targeting().precursor_charges == ChargeAcquisitionMode::Separate;

          for (size_t ei = 0, emit_count = emit_per_charge ? acquired_charges.size() : 1;
               ei < emit_count; ++ei)
          {
            const int emit_charge = emit_per_charge ? acquired_charges[ei] : charge;

            // The anchor keeps the geometry computed above: inclusion-mode target matching may have
            // recomputed mz1/mz2/center_mz for a matched charge (:486-489), and recomputing here
            // would silently discard that. Siblings measure their own window the same way, margin
            // included, so every emitted record carries MEASURED geometry.
            double e_mz1 = mz1, e_mz2 = mz2, e_center_mz = center_mz;
            if (emit_charge != charge)
            {
              std::tie(e_mz1, e_mz2) = pg.getMzRange(emit_charge);
              e_center_mz = (e_mz1 + e_mz2) / 2.0;
              e_mz1 -= optimal_window_margin_;
              e_mz2 += optimal_window_margin_;
              capTriggerWindow(e_mz1, e_mz2, e_center_mz, config_.targeting().max_isolation_width);
            }

            memory_.id_mass_map_[memory_.window_id_] = nominal_mass;
            memory_.id_mz_map_[memory_.window_id_] = (int)round(e_center_mz);
            memory_.id_qscore_map_[memory_.window_id_] = score;
            memory_.id_charge_map_[memory_.window_id_] = labelOf(emit_charge);
            // The set the geometry writer isolates. Under Multiplexed it is carried for EVERY row:
            // buildMS2 writes exactly these notches, so the cap (max_charge_states), the ranking
            // (charge_selection) and a sibling's reduction (ADR-0036) reach the wire as admission
            // recorded them. Before ADR-0059 it was carried for authored rows only and buildMS2
            // re-derived the rest with its own cap of nine, so max_charge_states never reached the
            // instrument for an unrestricted row. Outside Multiplexed it stays the authored set
            // (empty for an unrestricted row), which is what the exploration path filters on.
            const bool multiplexed =
                config_.targeting().precursor_charges == ChargeAcquisitionMode::Multiplexed;
            trigger_acquisition_sets_.push_back((has_authored || multiplexed) ? acquired_charges : std::vector<int>());

            trigger_ids_.push_back(memory_.window_id_);
            memory_.window_id_++;

            selected_peak_groups_.push_back(pg);
            trigger_charges_.push_back(emit_charge);
            trigger_relabels_.push_back(cand.relabel ? std::optional<Relabel>(Relabel{labelOf(emit_charge), mass})
                                                      : std::optional<Relabel>());
            trigger_charge_checks_.push_back(cand.check);
            trigger_scores_.push_back(score);

            trigger_left_isolation_mzs_.push_back(e_mz1);
            trigger_right_isolation_mzs_.push_back(e_mz2);
            current_selected_masses.insert(pg.getMonoMass());
            current_selected_mzs.insert(e_center_mz);
          }
        };

        // ADR-0078: the charge check of an admitted candidate, before anything of it is written. Measures the anchor's charge
        // on the commanded window of this survey; a confident change 1..max_dz away swaps the candidate to the survey's
        // PeakGroup at the measured charge whose window centre lies in the commanded window (the highest qscore if several),
        // or, under single / separate with none (no MS2 sweep, no authored charges), remeasures it there. A swap or remeasure
        // the selection refuses drops the candidate: the slot stays free and nothing of it is written. Anything else keeps the
        // candidate, its record carried to the scan_commands row.
        auto checkCharge = [&](Candidate c0) -> std::optional<Candidate>
        {
          ChargeCheck::Settings st;
          st.min_score = config_.targeting().charge_check_min_score;
          st.max_dz = config_.targeting().charge_check_max_dz;
          st.min_resolvability = config_.targeting().charge_check_min_resolvability;
          const ChargeCheck::Measurement m =
              ChargeCheck::measure(deconv_.deconvolvedMS1().getOriginalSpectrum(), c0.mz1, c0.mz2, c0.center_mz, c0.charge,
                                   survey_r200_, config_.deconvolution().min_charge, config_.deconvolution().max_charge, st);
          ChargeCheck::Record rec;
          rec.status = m.status;
          rec.z_meas = m.z_meas;
          rec.z_cont = m.z_cont;
          rec.score = m.score;
          rec.resolvability = m.resolvability;
          rec.checked_charge = c0.charge;
          rec.checked_mass = c0.mass;

          const bool first = charge_check_reported.insert({c0.nominal_mass, c0.charge}).second;
          auto say = [&](const char* status, double to_mass, const std::vector<int>& dropped) {
            if (!first) return;
            std::ostringstream ev;
            ev << "[CHARGE-CHECK] rt=" << rt << " status=" << status << " mz=" << std::fixed << std::setprecision(4)
               << c0.center_mz << " z=" << c0.charge << "->" << m.z_meas << " mass=" << c0.mass;
            if (to_mass > 0.0) ev << "->" << to_mass;
            ev << std::setprecision(3) << " score=" << m.score << " res=" << m.resolvability;
            for (size_t k = 0; k < dropped.size(); ++k) ev << (k == 0 ? " dropped_siblings=" : ",") << dropped[k];
            EventLine() << ev.str();
          };

          if (m.status != ChargeCheck::Status::Changed)
          {
            if (m.status == ChargeCheck::Status::Inconsistent) say("inconsistent", 0.0, {});
            c0.check = rec;
            return c0;
          }

          const PeakGroup* swap_to = nullptr;
          for (const auto& other : deconv_.deconvolvedMS1())
          {
            if (&other == c0.pg) continue;
            auto [lo, hi] = other.getMzRange(m.z_meas);
            if (hi <= lo) continue;
            const double centre = (lo + hi) / 2.0;
            if (centre < c0.mz1 || centre > c0.mz2) continue;
            if (swap_to == nullptr || other.getQscore() > swap_to->getQscore()) swap_to = &other;
          }

          if (swap_to != nullptr)
          {
            // An authored row decides the swap's charge (Q6): the measured charge must be one it names and has not spent.
            const double mx = swap_to->getMonoMass();
            const std::vector<int> authored_x = config_.targeting().mode == 1
                                                    ? authoredChargesFor_(mx, 2 * config_.level(1).tolerance_ppm * mx * 1e-6)
                                                    : std::vector<int>();
            if (!authored_x.empty())
            {
              const std::vector<int> spent_x = spentAuthoredCharges_(SpectralDeconvolution::getNominalMass(mx));
              if (std::find(authored_x.begin(), authored_x.end(), m.z_meas) == authored_x.end()
                  || std::find(spent_x.begin(), spent_x.end(), m.z_meas) != spent_x.end())
              {
                rec.status = ChargeCheck::Status::Inconsistent;
                say("inconsistent", mx, {});
                c0.check = rec;
                return c0;
              }
            }
            const AnchorOverride ov{m.z_meas, m.z_meas, mx};
            std::optional<Candidate> cx = evaluate(*swap_to, &ov);
            if (!cx || !cx->verdict.admit)
            {
              say("swap_refused", mx, {});
              return std::nullopt;
            }
            rec.status = ChargeCheck::Status::Swapped;
            cx->check = rec;
            say("swapped", mx, {});
            return cx;
          }

          // Nothing to swap to: the remeasure, only where the command is built from this PeakGroup's own windows and no
          // authored charge set decides the charge (M_out = M_cmd * z_meas / z_cmd, the spec's re-read reduced).
          const double m_out = c0.mass * m.z_meas / c0.charge;
          const bool authored_out = config_.targeting().mode == 1
                                    && !authoredChargesFor_(m_out, 2 * config_.level(1).tolerance_ppm * m_out * 1e-6).empty();
          if (c0.has_authored || authored_out)
          {
            rec.status = ChargeCheck::Status::Inconsistent;
            say("inconsistent", m_out, {});
            c0.check = rec;
            return c0;
          }
          if (config_.targeting().precursor_charges == ChargeAcquisitionMode::Multiplexed || config_.hasExploration(2))
          {
            rec.status = ChargeCheck::Status::UnverifiedNoSpecies;
            c0.check = rec;
            return c0;
          }
          const AnchorOverride ov{c0.charge, m.z_meas, m_out};
          std::optional<Candidate> cr = evaluate(*c0.pg, &ov);
          if (!cr || !cr->verdict.admit)
          {
            say("remeasure_refused", m_out, cr ? cr->dropped_siblings : std::vector<int>());
            return std::nullopt;
          }
          rec.status = ChargeCheck::Status::Remeasured;
          cr->check = rec;
          say("remeasured", m_out, cr->dropped_siblings);
          return cr;
        };

        // Iterate over candidates (sorted by qscore)
        for (const auto& pg : deconv_.deconvolvedMS1())
        {
          // dont acquire the same mass multiple times
          if (species_selected >= mass_count) { budget_ended_the_loop = true; break; }
          const size_t pushed_before_pg = selected_peak_groups_.size();

          // ONE anchor per PeakGroup per survey: evaluate decides it, and how many charges the survey then FRAGMENTS is
          // decided by precursor_charges at commit's emit loop, from the PeakGroup's own envelope -- never here. (This was a
          // one-element loop over the anchor ending in an unconditional break, the remains of charge_based_exclusion's
          // multi-charge list, gone since ADR-0021: that list let one proteoform consume a slot per charge.)
          std::optional<Candidate> c = evaluate(pg, nullptr);
          if (!c) { continue; }
          // ADR-0078: an admitted candidate's charge is measured before anything of it is written. Off, this is today's path.
          if (config_.targeting().charge_check && c->verdict.admit)
          {
            c = checkCharge(std::move(*c));
            if (!c) { continue; }
          }

          // Acquisition memory is stamped once exclusion is cleared and BEFORE the qscore ledger
          // can refuse, so a candidate the ledger turns away still refreshes the record that keeps
          // its stored score alive through expiry. That ordering is the whole reason the verdict
          // reports passing exclusion separately from being admitted.
          //
          // Journaled the same way: the stamp is pending on the candidate, and goes with its species
          // if the candidate is admitted, or to the survey -- owned by no species -- if it is refused.
          if (c->verdict.passed_exclusion)
          {
            memory_.all_mass_rt_map_[c->nominal_mass] = rt;
            (c->verdict.admit ? journal_.species[c->nominal_mass].species_level : journal_.survey_level)
                .push_back(stamp_(MemoryStamp::Kind::AllMassRt, c->nominal_mass, rt));
          }
          if (! c->verdict.admit) { continue; }
          commit(*c);

          // One species consumed, however many acquisitions it produced -- and however many
          // PeakGroups it took to acquire (ADR-0036). A SIBLING completing a split envelope costs no
          // slot: the predicate that admitted it has just declared it the same species as the
          // PeakGroup that already paid. Counting it again would let one target eat the survey --
          // survey 20 of the inclusion golden carries five PeakGroups at 12351.30x against
          // max_precursors 5 -- and would contradict the admission decision in the same breath.
          if (selected_peak_groups_.size() > pushed_before_pg && !c->verdict.is_sibling)
          {
            ++species_selected;
            ++species_in_survey;
          }
        }

        // The slot budget ended the candidate list while a named charge was still owed (ADR-0036).
        //
        // The cap is deliberately HARD: a sibling costs no slot, but it is not examined once the
        // loop has stopped. Headroom is a configuration decision -- under `strict_inclusion` a
        // non-target never spends a slot and a sibling spends none either, so `max_precursors: 2`
        // leaves one target's siblings reachable across the whole list while the cap stays a cap.
        //
        // That leaves one silent failure: at `max_precursors: 1`, production's own value, a split
        // envelope can never be completed and nothing said so. This line says so, and only when it
        // actually cost something -- a species whose named set is fully acquired or fully spent
        // prints nothing. Rejecting `max_precursors: 1` at load was considered and refused: it is a
        // legal, working configuration whose behaviour is unchanged here; it simply cannot benefit.
        if (budget_ended_the_loop)
        {
          for (const auto& [nominal, rec] : survey_ledger)
          {
            if (rec.authored.empty()) continue;
            const std::vector<int> spent = spentAuthoredCharges_(nominal);
            std::vector<int> owed;
            for (int c : rec.authored)
            {
              if (std::find(rec.acquired.begin(), rec.acquired.end(), c) != rec.acquired.end()) continue;
              if (std::find(spent.begin(), spent.end(), c) != spent.end()) continue;
              owed.push_back(c);
            }
            if (owed.empty()) continue;

            std::stringstream budget_msg;
            budget_msg << "[CHARGE-SET] rt=" << rt << " m=" << rec.mono_mass << " authored=";
            for (size_t ai = 0; ai < rec.authored.size(); ++ai)
              budget_msg << (ai ? ";" : "") << rec.authored[ai];
            budget_msg << " unacquired=";
            for (size_t ai = 0; ai < owed.size(); ++ai)
              budget_msg << (ai ? "," : "") << owed[ai];
            budget_msg << " reason=budget_exhausted(max_precursors " << mass_count
                       << " spent before this species could be completed)";
            EventLine() << budget_msg.str();
          }
        }
      }
    }
  }

  MemoryStamp PrecursorSelection::stamp_(MemoryStamp::Kind kind, int key, double value, int charge, double legacy_mass)
  {
    MemoryStamp s;
    s.kind = kind;
    s.key = key;
    s.charge = charge;
    s.value = value;
    s.legacy_mass = legacy_mass;
    s.seq = journal_seq_++;
    return s;
  }

  void PrecursorSelection::rollbackAcquisitionMemory()
  {
    if (!acq_entry_valid_) return; // no snapshot of the current journal: there is nothing of it to undo
    memory_.tqscore_exceeding_mz_rt_map_ = acq_entry_.tqscore_exceeding_mz_rt_map_;
    memory_.tqscore_exceeding_mass_rt_map_ = acq_entry_.tqscore_exceeding_mass_rt_map_;
    memory_.all_mass_rt_map_ = acq_entry_.all_mass_rt_map_;
    memory_.mass_qscore_map_ = acq_entry_.mass_qscore_map_;
    memory_.authored_acquired_rt_map_ = acq_entry_.authored_acquired_rt_map_;
    target_mass_charge_map_ = acq_entry_.target_mass_charge_map_;
  }

  void PrecursorSelection::applyStamps(const std::vector<MemoryStamp>& stamps)
  {
    using K = MemoryStamp::Kind;
    for (const MemoryStamp& s : stamps)
    {
      switch (s.kind)
      {
        case K::AllMassRt: memory_.all_mass_rt_map_[s.key] = s.value; break;
        case K::MassQscore: memory_.mass_qscore_map_[s.key] = s.value; break;
        case K::TqMassRt: memory_.tqscore_exceeding_mass_rt_map_[s.key] = s.value; break;
        case K::TqMzRt: memory_.tqscore_exceeding_mz_rt_map_[s.key] = s.value; break;
        case K::AuthoredAcquired: memory_.authored_acquired_rt_map_[{s.key, s.charge}] = s.value; break;
        // ADR-0061 d.7: a close-out only ever EXTENDS a bar -- never moves its stamp earlier.
        case K::CloseOutMassRt:
        {
          auto it = memory_.tqscore_exceeding_mass_rt_map_.find(s.key);
          if (it == memory_.tqscore_exceeding_mass_rt_map_.end()) memory_.tqscore_exceeding_mass_rt_map_[s.key] = s.value;
          else it->second = std::max(it->second, s.value);
          break;
        }
        case K::CloseOutMzRt:
        {
          auto it = memory_.tqscore_exceeding_mz_rt_map_.find(s.key);
          if (it == memory_.tqscore_exceeding_mz_rt_map_.end()) memory_.tqscore_exceeding_mz_rt_map_[s.key] = s.value;
          else it->second = std::max(it->second, s.value);
          break;
        }
        case K::LegacyTargetChargeErase:
        {
          auto it = target_mass_charge_map_.find(s.legacy_mass);
          if (it == target_mass_charge_map_.end()) break;
          auto c = std::find(it->second.begin(), it->second.end(), s.charge);
          if (c != it->second.end()) it->second.erase(c);
          break;
        }
      }
    }
  }

  std::vector<MemoryStamp> PrecursorSelection::flatten(const SpeciesStamps& species)
  {
    std::vector<MemoryStamp> out = species.species_level;
    for (const auto& [charge, stamps] : species.per_charge)
    {
      out.insert(out.end(), stamps.begin(), stamps.end());
    }
    return out;
  }

  std::vector<const PeakGroup*> PrecursorSelection::findSpecies(int nominal) const
  {
    std::vector<const PeakGroup*> out;
    for (const auto& pg : deconv_.deconvolvedMS1())
    {
      if (std::abs(SpectralDeconvolution::getNominalMass(pg.getMonoMass()) - nominal) <= 1) out.push_back(&pg);
    }
    return out;
  }

  std::vector<std::pair<int, const PeakGroup*>> PrecursorSelection::rechooseCharges(int nominal, const std::vector<int>& exclude,
                                                                                    const std::vector<int>& allowed, int count) const
  {
    std::vector<std::pair<int, const PeakGroup*>> out;
    if (count <= 0) return out;
    const auto contains = [](const std::vector<int>& v, int z) { return std::find(v.begin(), v.end(), z) != v.end(); };

    // The same candidates, gate and ranking admission uses (peakGroupNotchCandidates, snr_threshold,
    // the precursor charge floor, charge_selection), so a re-chosen charge is one this survey would
    // have admitted.
    const MSSpectrum& raw = deconv_.deconvolvedMS1().getOriginalSpectrum();
    const int min_charge = config_.level(1).min_charge;
    std::vector<std::pair<NotchCandidate, const PeakGroup*>> cands;
    for (const PeakGroup* pg : findSpecies(nominal))
    {
      for (const NotchCandidate& n : peakGroupNotchCandidates(*pg, config_.targeting().max_isolation_width, &raw))
      {
        if (n.charge <= 0 || n.mz <= 0 || n.width <= 0) continue; // not isolatable
        if (n.snr < config_.targeting().snr_threshold) continue;  // below noise
        if (min_charge > 0 && n.charge < min_charge) continue;    // below min_precursor_charge
        if (contains(exclude, n.charge)) continue;
        if (!allowed.empty() && !contains(allowed, n.charge)) continue;
        cands.emplace_back(n, pg);
      }
    }
    const ChargeSelection rule = config_.targeting().charge_selection;
    std::stable_sort(cands.begin(), cands.end(),
                     [rule](const auto& a, const auto& b) { return chargeRanksBefore(a.first, b.first, rule); });
    for (const auto& [n, pg] : cands)
    {
      if (static_cast<int>(out.size()) >= count) break;
      const bool seen = std::any_of(out.begin(), out.end(), [&n](const auto& p) { return p.first == n.charge; });
      if (!seen) out.emplace_back(n.charge, pg);
    }
    return out;
  }

  void PrecursorSelection::removeFromExclusionList(int id)
  {
    // Only an id this class recorded has anything to undo. Looked up with find(), not operator[]: the
    // old `id >= window_id_` guard let a negative id through, and operator[] then default-inserted a
    // record for it -- nominal mass 0, m/z 0 -- into acquisition memory.
    const auto mass_it = memory_.id_mass_map_.find(id);
    if (mass_it == memory_.id_mass_map_.end()) { return; }
    const int nominal_mass = mass_it->second;
    const int integer_mz = memory_.id_mz_map_[id];
    const double qscore = memory_.id_qscore_map_[id];
    const int charge = memory_.id_charge_map_[id];

    // The two dynamic-exclusion bars.
    memory_.tqscore_exceeding_mass_rt_map_.erase(nominal_mass);
    memory_.tqscore_exceeding_mz_rt_map_.erase(integer_mz);

    // Remove the per-charge entry an authored charge set would have written (ADR-0028). Keyed on
    // the charge this very window isolated, so the named charge becomes selectable again rather
    // than the whole set.
    memory_.authored_acquired_rt_map_.erase({nominal_mass, charge});

    // The qscore ledger holds the score the species was LAST admitted at: admitCandidate admits only
    // a score >= the stored one and the caller then overwrites it (`4457abeb4c change algorithm to
    // max qscore`). This used to divide the stored value by (1 - qscore), the inverse of the running
    // product 1 - prod(1 - q_i) the ledger held before that change. Against a stored SCORE the
    // division RAISES the bar -- 0.6 / (1 - 0.6) = 1.5, which no survey reaches before the entry
    // expires -- so "remove" barred the mass harder than the acquisition had, and qscore 1 divided by
    // zero. A maximum cannot be un-taken, so the inverse is to forget the entry when THIS window set
    // it; a later acquisition of the same mass that stored another score is not being removed and
    // keeps its bar.
    const auto bar_it = memory_.mass_qscore_map_.find(nominal_mass);
    if (bar_it != memory_.mass_qscore_map_.end() && bar_it->second == qscore)
    {
      memory_.mass_qscore_map_.erase(bar_it);
    }

    // The record is consumed, so a second call for the same id undoes nothing twice.
    memory_.id_mass_map_.erase(id);
    memory_.id_mz_map_.erase(id);
    memory_.id_qscore_map_.erase(id);
    memory_.id_charge_map_.erase(id);
  }

  bool PrecursorSelection::hasAuthoredCharges(double mass) const
  {
    if (config_.targeting().mode != 1) return false;
    return !authoredChargesFor_(mass, 2 * config_.level(1).tolerance_ppm * mass * 1e-6).empty();
  }

  std::vector<int> PrecursorSelection::authoredChargesFor_(double mass, double delta) const
  {
    std::vector<int> out;
    // active_targets_ is already RT-filtered (filterAndRank, :190-207), so "active" needs no
    // second RT test here -- which is exactly what keeps two rows for one mass in DIFFERENT RT
    // windows independent while unioning two rows in the SAME window.
    for (const InclusionTarget* t : active_targets_)
    {
      if (std::abs(t->mass - mass) >= delta) continue;
      // An unrestricted row wins the union outright. Intersecting instead would let a bare `-1`
      // row silently narrow a neighbouring row's set, and "no charge named" has to mean "no
      // opinion", not "every charge".
      if (t->charges.empty()) return {};
      out.insert(out.end(), t->charges.begin(), t->charges.end());
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
  }

  std::vector<int> PrecursorSelection::spentAuthoredCharges_(int nominal_mass) const
  {
    // memory_.authored_acquired_rt_map_ is keyed on the pair, and std::map orders pairs lexicographically,
    // so one nominal mass's charges are a contiguous range. Walking it beats querying per charge:
    // the anchor pick, the notch filter and the exclusion bar all want the same set, and gathering
    // it once is what keeps them consulting identical state.
    std::vector<int> out;
    for (auto it = memory_.authored_acquired_rt_map_.lower_bound({nominal_mass, std::numeric_limits<int>::min()});
         it != memory_.authored_acquired_rt_map_.end() && it->first.first == nominal_mass; ++it)
    {
      out.push_back(it->first.second);
    }
    return out;
  }

  void PrecursorSelection::parseInclusionListTSV_(const std::string& filename)
  {
    std::ifstream instream(filename);
    if (!instream.good())
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }

    std::string line;
    bool header_skipped = false;

    while (std::getline(instream, line))
    {
      line = StringUtils::trim(line);
      if (line.empty() || StringUtils::hasPrefix(line, "#")) continue;

      StringList cells;
      StringUtils::split(line, '\t', cells);

      // Skip header row (check if first cell looks like "mass" header)
      if (!header_skipped && cells.size() > 0 && StringUtils::toLower(cells[0]) == "mass")
      {
        header_skipped = true;
        continue;
      }

      // Expect 5 columns: mass, charge, rt_start, rt_end, priority
      if (cells.size() < 5)
      {
        EventLine(EventLevel::Warn) << "[TARGETS-WARN] skipping malformed inclusion line (expected 5 columns): " << line;
        continue;
      }

      InclusionTarget target;
      target.mass = StringUtils::toDouble(cells[0]);

      // The AUTHORED CHARGE SET (ADR-0028). "-1" or empty leaves the row unrestricted and yields
      // an EMPTY set; a single charge is just a set of one; "10;13;16" names three.
      //
      // ';' rather than ',' deliberately: this file is tab-separated so either would parse, but a
      // spreadsheet in a comma-decimal locale writes 12351,3 and a comma list would then be
      // indistinguishable from a mangled number. The wire grammar's ',' axis is a different thing
      // in a different file and does not reach here.
      std::string charge_str = StringUtils::trim(cells[1]);
      if (!charge_str.empty() && charge_str != "-1")
      {
        // StringUtils::split pushes the whole string and returns false when the delimiter is absent, so
        // a lone "12" arrives here as a one-element list and needs no special case. It does NOT
        // trim on that path, hence the trim below.
        StringList charge_parts;
        StringUtils::split(charge_str, ';', charge_parts);
        for (const std::string& part : charge_parts)
        {
          const std::string tok = StringUtils::trimmed(part);
          if (tok.empty()) continue;
          const int z = StringUtils::toInt32(tok);
          // Loud rather than silent, per the strict-schema stance (ADR-0007): a charge that cannot
          // be isolated is a typo, and a row silently reduced to "unrestricted" would acquire the
          // whole envelope while reading as though it named three charges.
          if (z <= 0)
          {
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
              "inclusion list: charge must be a positive integer, a ';'-separated list of them, or -1",
              tok);
          }
          target.charges.push_back(z);
        }
        std::sort(target.charges.begin(), target.charges.end());
        target.charges.erase(std::unique(target.charges.begin(), target.charges.end()),
                             target.charges.end());
      }
      // RT values in minutes, convert to seconds
      target.rt_start = StringUtils::toDouble(cells[2]) * 60.0;
      target.rt_end = StringUtils::toDouble(cells[3]) * 60.0;
      target.priority = StringUtils::toInt32(cells[4]);

      inclusion_targets_.push_back(target);
    }

    // Sort by mass for efficient binary search later
    std::sort(inclusion_targets_.begin(), inclusion_targets_.end(),
      [](const InclusionTarget& a, const InclusionTarget& b) { return a.mass < b.mass; });
  }

} // namespace OpenMS
