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
// $Maintainer: Tom David Müller$
// $Authors: Kyowon Jeong, Tom David Müller $
// --------------------------------------------------------------------------


#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/IdaLogger.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ChanceMatch.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EngineClock.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/LogCell.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/LogFormat.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MS3FragmentMatcher.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3YieldModel.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanRole.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace OpenMS
{

  IdaLogger::~IdaLogger()
  {
    if (owns_event_log_) EventLog::closeFile();
  }

  IdaLogger::IdaLogger(const Config& config) :
      config_(config)
  {
    const auto& rt_cfg = config_.runtime();
    // Empty log_dir = open nothing. Otherwise log_dir is the already-created, already-resolved
    // run folder and every stream is <log_dir>/<fixed basename>. The host owns the filesystem:
    // this constructor never creates a directory, so a folder that does not exist leaves every
    // stream closed and every writer a no-op.
    const std::string dir = rt_cfg.log_dir.empty() ? std::string{} : rt_cfg.log_dir + "/";
    // ADR-0065: the event log opens with the run folder, and the lines Config emitted while it parsed are written
    // first. No folder: those lines are discarded (an open file another engine owns is left alone).
    EventLog::openFile(dir.empty() ? std::string{} : dir + kEventLogName);
    owns_event_log_ = !dir.empty();
    if (!dir.empty())
    {
      ida_log_stream_.open(dir + kIdaLogName, std::ios::app);
    }
    if (!dir.empty())
    {
      commands_tsv_stream_.open(dir + kScanCommandsName, std::ios::app);
      if (commands_tsv_stream_.is_open())
      {
        commands_tsv_stream_ << "tracking_id\tscan_type\tms_level\tparent_tracking_id\t"
                             // P5: per-MS1-selection precursor identity (plain decimal); 0 for MS1/AGC/untracked.
                             << "precursor_id\t"
                             << "priority\tmono_mass\tcharge\tprecursor_mz\tisolation_width\t"
                             << "qscore\tcharge_cos\tcharge_snr\tiso_cos\tsnr\tcharge_score\t"
                             << "activation\tcollision_energy\thcd_energy\t"
                             << "reaction_time\treagent_max_it\treagent_agc_target\t"
                             << "ppm_error\tprecursor_intensity\tpeakgroup_intensity\t"
                             << "ion_type\tion_index\t"
                             // The wide clipped b/y fragment ProForma of the MS3 target being fired.
                             // "" on MS1/MS2/AGC (no fragment sub-sequence).
                             << "ms3_proteoform\t"
                             << "scan_description\t"  // E6: raw descriptor, asserted == what's sent to instrument
                             << "faims_cv\t"
                             // faims_cv alone is ambiguous: 0.0 is both "no FAIMS" and a
                             // legitimate compensation voltage, and ADR-0012 made cv_values: [0]
                             // -- FAIMS on at CV 0 -- expressible. Without this column a reader
                             // cannot tell that run from a FAIMS-off one. Sits between faims_cv
                             // and enqueue_ts deliberately: enqueue_ts must stay the trailing
                             // column (FLASHIda_LoggingFields_test asserts headers.back()), and
                             // every scan_commands column index pinned by that test is < 29.
                             << "faims_enabled\t"
                             // ADR-0026 decision 6: the acquired scan range. Without it a scan whose range was BOUND
                             // to its isolation window and one whose range was hand-overridden in ms_settings emit
                             // byte-identical rows, so the escape hatch is undetectable from a run folder. Logged for
                             // EVERY command, not only exploration ones. 0 is a real value here -- "unset, use the
                             // instrument method default" -- and is deliberately not suppressed.
                             // Placed between faims_enabled and enqueue_ts for the same forced reason as faims_enabled
                             // above: FLASHIda_LoggingFields_test pins headers.back() == "enqueue_ts" and pins six
                             // scan_commands column indices, all <= 30, so slots 31/32 are the only pair of positions
                             // that satisfies both.
                             << "first_mass\tlast_mass\t"
                             // Survey re-planning: the survey whose ranking last chose the command (it may be newer
                             // than parent_tracking_id, the lineage) and the purity of its window on that survey.
                             // Empty on every row no survey decided. Same gap as above, for the same reason.
                             << "decision_survey_id\tisolation_purity\t"
                             // ADR-0069: the predicted bond yield E an MS3's yield gate admitted it at; -1 on every
                             // row no yield gate tested (MS1, MS2, an MS3 with its gate off or no ion index). Same
                             // gap as above, for the same reason.
                             << "predicted_bond_yield\t"
                             // ADR-0076: the witness probability W an MS3's `model: w` yield gate last decided it
                             // at, carried on the command (ScanCommand::witness_probability); -1 on every row no W
                             // gate scored. Same gap as above, for the same reason.
                             << "witness_probability\t"
                             // ADR-0072: the command's maximum injection time (ms), as sent: for a multiplexed scan
                             // the scan's configured max_it shared across its stage-0 windows. 0 = unset (the
                             // instrument method's own maximum applies), a real value, as in first_mass. Same gap
                             // as above, for the same reason.
                             << "max_it\t"
                             // ADR-0078: the charge check of the commanded precursor -- its status, the measured charge, the
                             // spacing as a continuous charge, the comb score, the resolvability at the anchor charge, and the
                             // anchor charge and mono mass selection first had (before a swap or a remeasure). Empty with the
                             // check off and on every row no survey decided. Same gap as above, for the same reason.
                             << "charge_check_status\tcharge_check_z\tcharge_check_z_cont\tcharge_check_score\t"
                             << "charge_check_resolvability\tchecked_charge\tchecked_mass\t"
                             // Engine build 1: the scan's AGC target as sent (0 = unset, the instrument's default),
                             // before enqueue_ts, which stays last.
                             << "agc_target\t"
                             << "enqueue_ts\n";
        commands_tsv_stream_.flush();
      }
    }
    if (!dir.empty())
    {
      results_tsv_stream_.open(dir + kScanResultsName, std::ios::app);
      if (results_tsv_stream_.is_open())
      {
        // scan_results is a pure acquisition-event log: identification payload
        // (tag_count/matched_protein/proteoform_sequence/fragment_count) moved to
        // identification.tsv (proteoform -> scan_commands.ms3_proteoform); tic_coverage
        // moved to identification.tsv; tag_count dropped. (34 -> 29 columns.)
        results_tsv_stream_ << "tracking_id\tms_level\tparent_tracking_id\t"
                            << "commands_pushed\tchild_ids\trt\t"
                            << "duration_ms\tduration_received_ms\tqueue_duration_ms\tinstrument_duration_ms\tprocessing_duration_ms\t"
                            // ADR-0048: precursor_share RENAMED in place from remaining_ratio (same index,
                            // 12). Deliberately a rename, not a reuse: the quantity changed (window over
                            // the whole scan, not over a CE-0 reference), and a renamed column makes every
                            // golden fail closed where a silently revalued one would pass.
                            << "mass_count\tprecursor_share\t"
                            // Per-scan identification YIELD, beside the other "how much did this scan
                            // return" columns. -1 = no tagger ran (MS1, MS3); 0 = ran, read nothing;
                            // >0 = real. tic_coverage also appears on identification.tsv, per ID row.
                            << "tag_count\tfragment_count\ttic_coverage\t"
                            << "exploration_group_id\texploration_metric\texploration_score\t"
                            << "variant_index\ttotal_variants\t"
                            << "winner_tracking_id\t"  // F5: group-completing exploration winner pointer
                            << "activation_type\tcollision_energy\treaction_time\t"
                            << "deconv_masses\tdeconv_qscores\tdeconv_charges\tdeconv_intensities\t"
                            << "resolve_ts\treceived_ts\tdequeue_ts\t"
                            // ADR-0038. Isobaric quantification, measured on the 'Q' quantification
                            // scan and nowhere else; every other row carries the sentinels. APPENDED,
                            // deliberately: every scan_results colIndex pinned in
                            // FLASHIda_LoggingFields_test's schema_column_counts is <= 21, so appending
                            // is the one placement that adds columns without invalidating a single pin
                            // -- only the count and headers.back() move.
                            << "quant_channels\tquant_condition_means\tquant_fold_change\tquant_p_value\tquant_verdict"
                            // ADR-0040's group block, renamed group_* by ADR-0056 (no vote any more)
                            // and carrying the aggregate it was decided on. APPENDED for the same reason
                            // the quant block above was: every pinned column index is lower.
                            << "\tgroup_verdict\tgroup_fold_change\tgroup_p_value\tgroup_channels"
                               "\tgroup_usable\tgroup_charges\tgroup_id_charge"
                            // ADR-0047 d.9: the Kinetic Model's live fit, on the row that completes a
                            // kinetic_model group and sentinel-valued everywhere else. APPENDED, for the
                            // reason the two blocks above were: every scan_results index pinned in
                            // FLASHIda_LoggingFields_test is <= 21, so only the count and headers.back()
                            // move. energy_source ends that block.
                            << "\tfit_p0\tfit_ce_max_s\tfit_width\tk2\tmodeled_ce\tmodeled_b"
                               "\tfit_points\tfit_rss\tenergy_source"
                            // ADR-0061 push 4b: the search pool's verdict and timing for this scan.
                            // APPENDED, for the reason the blocks above were; search_ms is headers.back().
                            << "\tsearch\tsearch_wait_ms\tsearch_ms\n";
        results_tsv_stream_.flush();
      }
    }
    if (!dir.empty())
    {
      identification_tsv_stream_.open(dir + kIdentificationName, std::ios::app);
      if (identification_tsv_stream_.is_open())
      {
        identification_tsv_stream_ << "tracking_id\tscan_mode\tms_level\t"
                                   // P5: per-MS1-selection precursor identity (plain decimal).
                                   << "precursor_id\t"
                                   << "ms1_precursor_mass\tms2_precursor_ion\tproteoform\t"
                                   // The Identification score: the number the close-out and the operator view read. It
                                   // swapped places with flash_extender_score, which is one of its terms (2026-11-12).
                                   << "identification_score\t"
                                   // Sequence tags FLASHTagger read off THIS spectrum, beside the other
                                   // "how strong is this ID" scalar. -1 on every MS3 row: that is a
                                   // POLICY, not an absence of tagging (MS3 exploration variants are
                                   // tagged via computeFragmentMatch_). An MS3 tag count would measure
                                   // the sub-fragment spectrum, not the precursor's identifiability.
                                   << "tag_count\t"
                                   << "ms2_fragments\tms2_fragment_masses\t"
                                   << "ppm_offset\tcorrection_factor\t"
                                   << "ms1_precursor_mz\tms1_precursor_charge\t"
                                   << "ms2_precursor_mass\tms2_precursor_mz\tms2_precursor_charge\t"
                                   << "start_pos\tend_pos\t"
                                   << "ms3_fragments\tms3_fragment_masses\t"
                                   // I2: isolation-window width / over-window SNR / selected-charge intensity,
                                   // for the MS2 precursor and (on MS3 rows) the MS3 fragment precursor.
                                   << "ms2_isolation_width\tms2_window_snr\tms2_charge_intensity\t"
                                   << "ms3_isolation_width\tms3_window_snr\tms3_charge_intensity\t"
                                   // Fragment-mass table (MS2 & MS3 rows): per-scan theoretical + residual.
                                   << "theoretical_masses\tdiff_da\tdiff_ppm\t"
                                   // One PeakGroup::getQscore() per MATCHED fragment, index-aligned with
                                   // the block above and with ms2_fragments/ms3_fragments -- all five
                                   // lists iterate the same match.fragments vector. Distinct from
                                   // scan_results' deconv_qscores, which reports EVERY deconvolved mass
                                   // of the spectrum; this is the matched subset.
                                   << "fragment_qscores\t"
                                   // C2: MS3 per-ion fragment coverage (distinct backbone bonds / (L-1)); -1 on MS2.
                                   << "ms3_fragment_coverage\t"
                                   // Per-scan TIC / matched-fragment coverage (moved here from scan_results).
                                   << "tic_coverage\t"
                                   // ADR-0049: Refine's candidate record, APPENDED so no existing column moves.
                                   // Sentinel-valued (-1 / empty) on every row Refine did not decide.
                                   << "annotation_score\ttotal_shift\tsecond_total_shift\tsecond_score\t"
                                   << "cut\tn_levels\tprecursor_mass_difference\t"
                                   // ADR-0061 push 4b, APPENDED: the protein (accession) the match chose, the
                                   // annotator's raw score, the FLASHExtender score of this scan's OWN match (-1 =
                                   // winner-re-matched row, no own ID; where identification_score was until 2026-11-12),
                                   // whether the Precursor was closed out, and the precursor mass the Extender inferred.
                                   << "protein\traw_score\tflash_extender_score\tclosed_out\tinferred_precursor_mass\t"
                                   // ADR-0064, APPENDED: what the identification bought at MS3 for quantification
                                   // (none | bought | no_cysteine | no_labelled_fragment | yield_refused).
                                   << "quant_ms3\t"
                                   // ADR-0074, APPENDED: the annotator's bond coverage and explained signal of the row's PrSM,
                                   // both fractions. -1 = none.
                                   << "bond_coverage\texplained_signal\t"
                                   // ADR-0075, APPENDED: the chance-match p-value and E-value of an own-search MS2 row,
                                   // and the confirmation p-value of a winner-re-matched or MS3 row. -1 = none.
                                   << "chance_p\tchance_e\tconfirmation_p\n";
        identification_tsv_stream_.flush();
      }
    }
    if (!dir.empty())
    {
      pooled_stream_.open(dir + kPooledIdentificationName, std::ios::app);
      if (pooled_stream_.is_open())
      {
        // P6: trajectory columns lead — trigger source and the tracking-id of the driving scan.
        pooled_stream_ << "trigger_scan_id\ttrigger\t"
                       // P5: per-MS1-selection precursor identity (the model key; plain decimal).
                       << "precursor_id\tupdate_index\t"
                       << "mono_mass\tproteoform\tflash_extender_score\t"
                       << "coverage_pct\tn_fragments\tlocalized_mods\tambiguous_mods\t"
                       // Fragment-mass table (grouped): masses + ion labels + measured/theoretical/residual,
                       // all aligned index-for-index with combined_ms2_frame_masses.
                       << "combined_ms2_frame_masses\tcombined_ms2_fragment_ions\t"
                       << "combined_measured_raw\tcombined_theoretical\tcombined_diff_da\tcombined_diff_ppm\t"
                       << "contributing_scan_ids\tnominal_mass\t"
                       // ADR-0061 push 4b, APPENDED: the accession of the protein the model's winner chose.
                       << "protein\n";
        pooled_stream_.flush();
      }
    }
    if (!dir.empty())
    {
      // ADR-0079: the W gate's stream. Opened in every run, so a method without a W gate writes its header only.
      ms3_gate_stream_.open(dir + kMs3GateName, std::ios::app);
      if (ms3_gate_stream_.is_open())
      {
        ms3_gate_stream_ << "parent_tracking_id\tcandidate\tvariant\ttracking_id\tparent_path\tsurvey_tracking_id\t"
                         << "plan_ts\teval_us\tn_candidates\tmax_targets\tgate_version\tmodel_sha8\tthreshold\tapplied\t"
                         << "planner_rank\tw_rank\ttarget_w\tw\tdecision\treason\tfailed_input\tin_sent\troom_before\t"
                         // The candidate's command, as scan_commands.tsv would print it (LogFormat.h).
                         << "mono_mass\tcharge\tprecursor_mz\tisolation_width\tqscore\tcharge_cos\tcharge_snr\tiso_cos\tsnr\t"
                         << "charge_score\tactivation\tcollision_energy\tppm_error\tprecursor_intensity\tpeakgroup_intensity\t"
                         << "ion_type\tion_index\tms3_proteoform\tscan_description\tfirst_mass\tlast_mass";
        for (int i = 0; i < kW17InputCount; ++i) ms3_gate_stream_ << "\tin_" << w17InputName(i);
        for (int i = 30; i < kW17InputCount; ++i) ms3_gate_stream_ << "\t" << w17InputName(i);
        ms3_gate_stream_ << "\tbuffer_kind_from\tscan_range_lo\tscan_range_hi\tbuffer_surveys\tbuffer_first_resolve_ts\t"
                         << "buffer_last_resolve_ts\tbuffer_last_survey_id\tbuffer_centroids\tlast_ms1_tracking_id\t"
                         << "last_ms1_resolve_ts\tn_uncovered\tuncovered_bonds\tcovered_bonds\n";
        ms3_gate_stream_.flush();
      }
      // ADR-0080: the SPS pool's stream. Opened in every run, so a method without a quantification MS3 writes its
      // header only.
      quant_ms3_stream_.open(dir + kQuantMs3Name, std::ios::app);
      if (quant_ms3_stream_.is_open())
      {
        quant_ms3_stream_ << "parent_tracking_id\tprecursor_id\ttracking_id\twindow\tion_type\tion_index\tcharge\tmz\t"
                          << "width\tms2_intensity\twindow_snr\tcys_positions\tpredicted_bond_yield\tstatus\n";
        quant_ms3_stream_.flush();
      }
    }
  }

  void IdaLogger::writeIDALogEntry(double rt, int tracking_id, int instrument_scan_number,
                                    const std::vector<ScanCommand>& ms2_commands,
                                    const std::vector<const PeakGroup*>& ms2_sources,
                                    const DeconvolvedSpectrum& all_peak_groups,
                                    const std::vector<int>& superseded)
  {
    if (!ida_log_stream_.is_open()) return;
    // After the is_open() check, so a run with no log_dir pays nothing at all.
    std::lock_guard<std::mutex> lk(ida_log_mutex_);

    // The access-id token stays the TRACKING id: it is the join key to scan_commands.tsv,
    // scan_results.tsv, identification.tsv and pooled_identification.tsv, and nothing else on this
    // line carries it.
    const std::string tracking_id_str = ScanCommandQueue::encode(tracking_id);

    // "MS1 Scan#" is the INSTRUMENT's scan number -- what places this entry in the converted data
    // file, and what the pre-port C# writer put here (ADR-0035). It used to be the tracking id, which
    // counts 1,2,3... while instrument scan numbers run into the thousands, so nothing keyed on it
    // could ever join. (Its original consumer, FLASHDeconv's ida.log path, is gone -- ADR-0046 joins
    // by tracking id instead.)
    //
    // Falling back to the tracking id (rather than writing 0, or refusing the entry) keeps an
    // offline or synthetically-driven run producing exactly the log it produced before.
    const int logged_scan_number = (instrument_scan_number > 0) ? instrument_scan_number : tracking_id;
    if (instrument_scan_number <= 0 && !warned_missing_scan_number_)
    {
      warned_missing_scan_number_ = true;
      EventLine(EventLevel::Warn) << "[SCAN-NUMBER-WARN] No instrument scan number supplied to processScan; ida.log 'MS1 Scan#' will "
                   "carry the tracking id instead, so this log cannot be placed against the converted "
                   "data file by scan number.";
    }

    ida_log_stream_ << "MS1 Scan# " << logged_scan_number
                    << " RT " << std::fixed << std::setprecision(4) << rt
                    << " (Access ID " << tracking_id_str << ") - "
                    << ms2_commands.size() << " targets\n";

    // Survey re-planning: the waiting commands this survey's re-plan dropped. ida.log stays a decision-time record,
    // so their Mass= lines stand in the older entries that decided them; this line is what tells the target-log
    // loader not to count them. Space-joined: the id alphabet has no space and does contain ';'.
    if (!superseded.empty())
    {
      ida_log_stream_ << "Superseded=";
      for (size_t i = 0; i < superseded.size(); ++i)
        ida_log_stream_ << (i > 0 ? " " : "") << ScanCommandQueue::encode(superseded[i]);
      ida_log_stream_ << "\n";
    }

    // Indexed, not range-for: ms2_sources is index-parallel to ms2_commands.
    for (size_t ci = 0; ci < ms2_commands.size(); ++ci)
    {
      const ScanCommand& cmd = ms2_commands[ci];
      double w1 = 0, w2 = 0;
      int charge = 0;
      if (cmd.num_stages > 0)
      {
        double center = cmd.stages[0].precursor_mz;
        double half_width = cmd.stages[0].isolation_width / 2.0;
        w1 = center - half_width;
        w2 = center + half_width;
        charge = cmd.stages[0].charge_state;
      }

      // ChargeRange is the SPECIES' measured envelope (ADR-0035 decision 6), read off the PeakGroup
      // this command was actually built from -- ms2_sources is index-parallel to ms2_commands, filled
      // at push time in FLASHIda::processScan. Not a mass lookup into all_peak_groups: several
      // PeakGroups routinely share one mass within a survey (ADR-0036 split envelopes -- 48 of the
      // 1324 committed golden target lines sit on a species with 2-4 of them), and each carries a
      // different charge subset, so a lookup would silently pick one of several answers.
      // A degenerate [z-z] would tell every reader of this log that the species was seen at one
      // charge only.
      // Missing source => fall back to the trigger charge, i.e. the pre-ADR-0035 output rather than
      // a fabricated range. FLASHIda_LoggingFields_test's any_wider assertion is what catches that
      // fallback becoming the norm.
      // The well-formedness test is not defensive noise: PeakGroup's members default to
      // min_abs_charge_ = 0, max_abs_charge_ = -1, so a group whose range was never set would print
      // "ChargeRange=[0--1]" -- an inverted range that both readers would parse without complaint.
      // Every selected PeakGroup comes out of the deconvolution with a real range, so this arm is
      // unreachable today; it exists so the fallback means the same thing on every path.
      int z_lo = charge, z_hi = charge;
      if (ci < ms2_sources.size() && ms2_sources[ci] != nullptr)
      {
        auto [lo, hi] = ms2_sources[ci]->getAbsChargeRange();
        if (lo > 0 && hi >= lo) { z_lo = lo; z_hi = hi; }
      }

      // Mass= sets its OWN format. It used to say std::defaultfloat with no precision, inheriting
      // whatever the previous field left -- and under defaultfloat precision counts SIGNIFICANT
      // DIGITS, not decimals. The first target of an entry inherited the header's setprecision(4)
      // (-> "1.235e+04") and every later one the previous line's Features setprecision(6)
      // (-> "12383.3"), against an AllMass= of 12351.3933 / 12383.3180. std::fixed is redundant on
      // the second and later targets and load-bearing on the first, so it is set unconditionally.
      ida_log_stream_ << "Mass=" << std::fixed << std::setprecision(4) << cmd.mono_mass
                      << "\tZ=" << charge
                      << "\tScore=" << std::fixed << std::setprecision(5) << cmd.qscore
                      << "\tWindow=[" << std::setprecision(4) << w1 << "-" << w2 << "]"
                      << "\tPrecursorIntensity=" << std::setprecision(5) << cmd.precursor_intensity
                      << "\tPrecursorMassIntensity=" << std::setprecision(5) << cmd.peakgroup_intensity
                      << "\tFeatures=["
                        << std::setprecision(6) << cmd.charge_cos << ","
                        << cmd.charge_snr << ","
                        << cmd.iso_cos << ","
                        << cmd.snr << ","
                        << cmd.charge_score << ","
                        << cmd.ppm_error << "]"
                      << "\tChargeRange=[" << z_lo << "-" << z_hi << "]"
                      << "\tHCD=" << cmd.hcd_energy
                      << "\tID=" << ScanCommandQueue::encode(cmd.scan_id) << "\n";   // what a later Superseded= names
    }

    // AllMass line
    ida_log_stream_ << "AllMass=";
    for (size_t i = 0; i < all_peak_groups.size(); i++)
    {
      if (i > 0) ida_log_stream_ << " ";
      ida_log_stream_.precision(4);
      ida_log_stream_ << std::fixed << all_peak_groups[i].getMonoMass();
    }
    ida_log_stream_ << "\n";
    ida_log_stream_.flush();
  }

  std::string IdaLogger::scanTypeFromDescription_(const ScanCommand& cmd)
  {
    // The six cases that used to sit here now live in ScanRole.h's traits table, which is the single
    // decoder for scan_description[3] (ADR-0042); a seventh, "window" (ADR-0071), was added there. The strings are UNCHANGED and must stay so: this is
    // scan_commands.tsv's `scan_type` column, and renaming one revalues 28 golden files. Pinned by
    // FLASHIda_exploration_test::roleName_matches_the_legacy_scan_type_strings.
    //
    // ADR-0038: 'F'/"followup" is retired. It named the scan quantification BOUGHT, which was
    // never measured; 'Q' names the scan quantification MEASURES.
    return roleNameOf(cmd);
  }

  void IdaLogger::writeScanCommandRow(const ScanCommand& cmd, int precursor_id, const std::string& ms3_proteoform,
                                      const DecisionInfo* decision)
  {
    if (!commands_tsv_stream_.is_open()) return;
    // The one writer called from the instrument event thread. Its own lock, so it never queues
    // behind a processScan-side row and its flush.
    std::lock_guard<std::mutex> lk(commands_tsv_mutex_);

    std::string id_str = ScanCommandQueue::encode(cmd.scan_id);
    std::string scan_type = scanTypeFromDescription_(cmd);

    // ADR-0079: the per-stage and scored cells come from LogFormat.h, the one formatter the W gate reads its inputs through.
    const ScanCommandCells cells = scanCommandCells(cmd);

    std::string parent_id(cmd.parent_scan_id);
    // The MS3's target ion, parsed off its scan_description by the one parser the yield model shares (Ms3YieldModel.h),
    // so the row's ion_index is the L the yield gate decided with.
    const std::pair<std::string, int> ion = ms3IonOf(cmd);
    const std::string& ion_type = ion.first;
    const int ion_index = ion.second;

    // ADR-0069: predicted_bond_yield. Recomputed from this command's own logged values by the function the planner
    // decided with (yieldInputsOf(ms3) == yieldInputsOf(ms_ctx, scores, ion): FLASHIda_Ms3YieldModel_test), under the
    // gate of the MS3's kind -- 'Q' the quantification gate, any other MS3 the characterization gate. -1 on every row
    // no yield gate tested: not an MS3, its gate unset or on model w (ADR-0076: W decides, never E), or a target with
    // no ion index.
    std::string predicted_bond_yield = "-1";
    if (cmd.msn_level == 3)
    {
      const std::optional<ScanRole> role = roleOf(cmd);
      const std::optional<YieldGateConfig>& yg = (role && *role == ScanRole::Quantification)
                                                     ? config_.quantification().ms3_yield_gate
                                                     : config_.characterization().yield_gate;
      if (yg && yg->model == YieldModel::BondYield)
      {
        const YieldPrediction pred = predictBondYield(yg->coefficients, yieldInputsOf(cmd));
        if (pred.tested)
        {
          std::ostringstream os;
          os << std::fixed << std::setprecision(4) << pred.e;
          predicted_bond_yield = os.str();
        }
      }
    }
    // ADR-0076: witness_probability is the value the command carries -- the W its W gate last decided it at -- because
    // W cannot be recomputed from the row (its inputs include engine state at planning). A command no W gate scored
    // keeps the -1.0 default and prints -1, like predicted_bond_yield. Own stream, so no precision leaks into the row.
    std::string witness_probability = "-1";
    if (cmd.witness_probability >= 0.0)
    {
      std::ostringstream os;
      os << std::fixed << std::setprecision(6) << cmd.witness_probability;
      witness_probability = os.str();
    }

    // Purity and the charge check's masses: fixed + 4, through LogFormat.h like every scored cell above. Never set a
    // precision on commands_tsv_stream_ itself: std::fixed/setprecision are sticky and would reformat faims_cv on every
    // later row.
    auto mz = [](double v) { return formatFixed4(v); };
    // The decision columns. Tracking id 0 is never issued, so 0 means no survey; a purity below 0 is
    // windowPurity's "not measurable" and is left empty rather than logged as a fraction it is not.
    std::string decision_survey, isolation_purity;
    if (decision != nullptr && decision->decision_survey_id > 0)
    {
      decision_survey = ScanCommandQueue::encode(decision->decision_survey_id);
      if (decision->isolation_purity >= 0.0) { isolation_purity = mz(decision->isolation_purity); }
    }
    // ADR-0078: the charge check's record, the values selection decided on. Every cell empty with the check off (no record)
    // and on every row no survey decided; a re-planned command's record is not_checked with the rest empty. Each value sets
    // its own precision (a local stream, as mz() above): masses 4 decimals, the measurement 3.
    std::string cc_status, cc_z, cc_z_cont, cc_score, cc_res, cc_checked_z, cc_checked_mass;
    if (decision != nullptr && decision->charge_check.has_value())
    {
      const ChargeCheck::Record& r = *decision->charge_check;
      auto d3 = [](double v) { std::ostringstream os; os << std::fixed << std::setprecision(3) << v; return os.str(); };
      cc_status = ChargeCheck::toString(r.status);
      if (r.status != ChargeCheck::Status::NotChecked)
      {
        cc_z = std::to_string(r.z_meas);
        cc_z_cont = d3(r.z_cont);
        cc_score = d3(r.score);
        cc_res = d3(r.resolvability);
        cc_checked_z = std::to_string(r.checked_charge);
        cc_checked_mass = mz(r.checked_mass);
      }
    }
    // Every cell that carries a tracking id goes through quoteLogCell (LogCell.h): ids 8,836 to 17,671
    // begin with '"', which CSV-style readers take as an opening quote. A no-op for every other cell.
    commands_tsv_stream_ << quoteLogCell(id_str) << "\t"
                         << scan_type << "\t"
                         << cmd.msn_level << "\t"
                         << quoteLogCell(parent_id) << "\t"
                         << precursor_id << "\t"          // P5: per-MS1-selection precursor identity
                         << cmd.priority << "\t"
                         << cells.mono_mass << "\t"
                         << cells.charge << "\t"
                         << cells.precursor_mz << "\t"
                         << cells.isolation_width << "\t"
                         << cells.qscore << "\t"
                         << cells.charge_cos << "\t"
                         << cells.charge_snr << "\t"
                         << cells.iso_cos << "\t"
                         << cells.snr << "\t"
                         << cells.charge_score << "\t"
                         << cells.activation << "\t"
                         << cells.collision_energy << "\t"
                         << cells.hcd_energy << "\t"
                         << cells.reaction_time << "\t"
                         << cells.reagent_max_it << "\t"
                         << cells.reagent_agc_target << "\t"
                         << cells.ppm_error << "\t"
                         << cells.precursor_intensity << "\t"
                         << cells.peakgroup_intensity << "\t"
                         << ion_type << "\t"
                         << ion_index << "\t"
                         << ms3_proteoform << "\t"        // wide MS3 fragment ProForma ("" for MS1/MS2/AGC)
                         << quoteLogCell(cmd.scan_description) << "\t"  // E6: raw descriptor (tab/newline-free by construction)
                         << cmd.faims_cv << "\t"
                         << cmd.faims_enabled << "\t"     // 0/1; disambiguates CV 0 from no FAIMS
                         << cells.first_mass << "\t"    // ADR-0026 d6: 0 = unset (instrument method default), a real value
                         << cells.last_mass << "\t"
                         << quoteLogCell(decision_survey) << "\t"
                         << isolation_purity << "\t"
                         << predicted_bond_yield << "\t"  // ADR-0069: E the yield gate admitted it at, else -1
                         << witness_probability << "\t"   // ADR-0076: W the W gate last decided it at, else -1
                         << cells.max_it << "\t"        // ADR-0072: the value sent (a multiplexed scan's share); 0 = unset
                         << cc_status << "\t"             // ADR-0078: the charge check, empty when it is off
                         << cc_z << "\t"
                         << cc_z_cont << "\t"
                         << cc_score << "\t"
                         << cc_res << "\t"
                         << cc_checked_z << "\t"
                         << cc_checked_mass << "\t"
                         << cmd.agc_target << "\t"         // engine build 1: the AGC target as sent; 0 = unset
                         << cmd.enqueue_timestamp_ms << "\n";
    commands_tsv_stream_.flush();
  }

  uint64_t IdaLogger::writeScanResultRow(const ScanRowDescriptor& row)
  {
    // ADR-0079: the row's resolve_ts is the W gate's clock (EngineClock: the steady clock, advanced only by a test) and
    // is returned -- the MS1 buffer and the last MS1 are stamped with it; with no stream open, the time the row would
    // have been written.
    if (!results_tsv_stream_.is_open()) return EngineClock::nowMs();
    std::lock_guard<std::mutex> lk(results_tsv_mutex_);

    // Alias the descriptor fields so the row-building body below is unchanged (byte-identical output).
    const std::string& tracking_id = row.tracking_id;
    const int ms_level = row.ms_level;
    const double rt = row.rt;
    const int mass_count = row.mass_count;
    const int commands_pushed = row.commands_pushed;
    const std::vector<std::string>& child_ids = row.child_ids;
    const uint64_t enqueue_ts = row.enqueue_ts;
    const uint64_t dequeue_ts = row.dequeue_ts;
    const uint64_t received_ts = row.received_ts;
    const DeconvolvedSpectrum* deconv_spectrum = row.deconv_spectrum;
    const std::string& parent_tracking_id = row.parent_tracking_id;
    const int exploration_group_id = row.exploration_group_id;
    const int exploration_metric = row.exploration_metric;
    const int variant_index = row.variant_index;
    const int total_variants = row.total_variants;
    const std::string& collision_energy = row.collision_energy;
    const double exploration_score = row.exploration_score;
    const double precursor_share = row.precursor_share;
    const std::string& activation_type = row.activation_type;
    const std::string& reaction_time = row.reaction_time;
    const std::string& winner_tracking_id = row.winner_tracking_id;

    uint64_t resolve_ts = EngineClock::nowMs();
    uint64_t duration = (enqueue_ts > 0) ? (resolve_ts - enqueue_ts) : 0;
    uint64_t duration_received = (enqueue_ts > 0 && received_ts > 0) ? (received_ts - enqueue_ts) : 0;
    uint64_t queue_duration = (dequeue_ts > 0 && enqueue_ts > 0) ? (dequeue_ts - enqueue_ts) : 0;
    uint64_t instrument_duration = (received_ts > 0 && dequeue_ts > 0) ? (received_ts - dequeue_ts) : 0;
    uint64_t processing_duration = (received_ts > 0) ? (resolve_ts - received_ts) : 0;

    std::string child_str;
    for (size_t i = 0; i < child_ids.size(); i++)
    {
      // The child_ids separator MUST be outside the 0x21-0x7E tracking-id alphabet
      // (encoded ids may contain ';', ',', '"', etc.); space (0x20) is the only printable
      // char the alphabet excludes, so ids can never collide with it. Readers unquote the
      // cell (LogCell.h) and then split on ' '.
      if (i > 0) child_str += " ";
      child_str += child_ids[i];
    }

    // Id-bearing cells through quoteLogCell (LogCell.h), as in writeScanCommandRow.
    results_tsv_stream_ << quoteLogCell(tracking_id) << "\t"
                        << ms_level << "\t"
                        << quoteLogCell(parent_tracking_id) << "\t"
                        << commands_pushed << "\t"
                        << quoteLogCell(child_str) << "\t"
                        << rt << "\t"
                        << duration << "\t"
                        << duration_received << "\t"
                        << queue_duration << "\t"
                        << instrument_duration << "\t"
                        << processing_duration << "\t"
                        << mass_count << "\t"
                        << formatSig6(precursor_share) << "\t"
                        // Identification yield. Emitted raw: results_tsv_stream_ is the one IdaLogger
                        // stream deliberately never given a precision, and both fixed/setprecision are
                        // sticky, so setting one here would reformat rt, precursor_share,
                        // exploration_score and the next row's deconv block. Two are ints anyway.
                        << row.tag_count << "\t"
                        << row.fragment_count << "\t"
                        << formatSig6(row.tic_coverage) << "\t"
                        << exploration_group_id << "\t"
                        << exploration_metric << "\t"
                        << exploration_score << "\t"
                        << variant_index << "\t"
                        << total_variants << "\t"
                        // F5: winner pointer — non-empty ONLY on the group-completing exploration row
                        // (the winning variant's encoded id); "" everywhere else.
                        << quoteLogCell(winner_tracking_id) << "\t";
    results_tsv_stream_ << activation_type << "\t"
                        << collision_energy << "\t"
                        << reaction_time << "\t";

    // Deconvolved masses, then the per-mass score, then the per-charge breakdown: one ';'-group per
    // PeakGroup in each column, with that group's observed charges and their OWN intensities ','-joined
    // inside, index-aligned.
    //
    //   deconv_masses       12358.31;15234.11
    //   deconv_qscores      0.83;0.44
    //   deconv_charges      12,14;9,10
    //   deconv_intensities  3e5,8e5;1e5,2e5
    //
    // deconv_qscores is the PER-MASS value: PeakGroupScoring's logistic evaluated at the representative
    // charge (getRepAbsCharge(), the max-ChargeSNR charge). It is therefore an ELEMENT of the per-charge
    // qscore set, not an aggregate of it -- which is also why it needs no ','-axis while charges and
    // intensities do -- and for a mass that was selected it equals that command's scan_commands.qscore.
    //
    // It is written unconditionally, on every MS level, and deliberately is NOT the config-dependent
    // selection score (charge_selection decides which charge's qscore that is, ADR-0059). One
    // definition everywhere means a reader can compare the column across rows, runs and configs without
    // first knowing which selection knobs were set. The one caveat is provenance, not definition:
    // exploration-variant rows are deconvolved by Exploration's SECOND Deconvolution instance, built
    // from a different tolerance list, so their scores are not directly comparable to production rows.
    //
    // deconv_intensities used to be getIntensity() -- the PeakGroup TOTAL, summed across charge states
    // -- and the charge information was only the [min,max] range, so the log could say how much signal
    // a mass carried but never how it was distributed across the envelope. That distribution is the
    // input to charge-state co-isolation: it is what decides which charges clear the SNR gate.
    // min/max are dropped as derivable from the charge list, so that reshape left three columns where
    // there had been four; deconv_qscores makes it four again for the unrelated reason above.
    //
    // A charge is listed only when it actually carries intensity, so the group is the OBSERVED
    // envelope rather than every integer in the range.
    if (deconv_spectrum != nullptr && deconv_spectrum->size() > 0)
    {
      for (size_t i = 0; i < deconv_spectrum->size(); i++)
      {
        if (i > 0) results_tsv_stream_ << ";";
        results_tsv_stream_ << formatSig6((*deconv_spectrum)[i].getMonoMass());   // ADR-0079: x_ms1_plan reads these cells
      }
      results_tsv_stream_ << "\t";
      // No std::fixed / setprecision here, deliberately: results_tsv_stream_ is the one IdaLogger stream
      // that is never given a precision, and both are STICKY -- setting them for this column would silently
      // reformat rt, precursor_share, exploration_score and the NEXT row's deconv_masses.
      for (size_t i = 0; i < deconv_spectrum->size(); i++)
      {
        if (i > 0) results_tsv_stream_ << ";";
        results_tsv_stream_ << (*deconv_spectrum)[i].getQscore();
      }
      results_tsv_stream_ << "\t";
      for (size_t i = 0; i < deconv_spectrum->size(); i++)
      {
        if (i > 0) results_tsv_stream_ << ";";
        auto [lo, hi] = (*deconv_spectrum)[i].getAbsChargeRange();
        bool first = true;
        for (int z = lo; z <= hi; ++z)
        {
          if ((*deconv_spectrum)[i].getChargeIntensity(z) <= 0) continue;
          if (!first) results_tsv_stream_ << ",";
          results_tsv_stream_ << z;
          first = false;
        }
      }
      results_tsv_stream_ << "\t";
      for (size_t i = 0; i < deconv_spectrum->size(); i++)
      {
        if (i > 0) results_tsv_stream_ << ";";
        auto [lo, hi] = (*deconv_spectrum)[i].getAbsChargeRange();
        bool first = true;
        for (int z = lo; z <= hi; ++z)
        {
          const float ci = (*deconv_spectrum)[i].getChargeIntensity(z);
          if (ci <= 0) continue;
          if (!first) results_tsv_stream_ << ",";
          results_tsv_stream_ << formatSig6(ci);
          first = false;
        }
      }
    }
    else
    {
      // One tab per gap BETWEEN the four deconv columns; the trailing tab before resolve_ts is emitted
      // below for both branches alike. Four columns => three tabs (it was two while there were three).
      results_tsv_stream_ << "\t\t\t";
    }
    // ADR-0038 quant block. Joined HERE rather than by the producer, so processScan hands over
    // values and never learns the delimiter. Built in a LOCAL ostringstream: std::fixed /
    // setprecision are sticky, and results_tsv_stream_ is deliberately left at the stream default
    // (see the notes above), which is also what renders the -1.0 sentinels as "-1".
    // Empty vector -> empty cell, which is the "not measured" sentinel for every non-'Q' row.
    auto joinQuant = [](const std::vector<double>& v) {
      std::ostringstream os;
      for (size_t i = 0; i < v.size(); ++i) { if (i) os << ';'; os << v[i]; }
      return os.str();
    };
    const std::string quant_channels_str = joinQuant(row.quant_channels);
    const std::string quant_means_str    = joinQuant(row.quant_condition_means);
    const std::string group_channels_str = joinQuant(row.group_channels);

    results_tsv_stream_ << "\t" << resolve_ts
                        << "\t" << received_ts
                        << "\t" << dequeue_ts
                        // ADR-0038. No stream manipulator here on purpose: std::fixed/setprecision are
                        // STICKY on this stream (see the notes above), and results_tsv_stream_ is
                        // deliberately left at the default, which is what renders the -1.0 sentinel as
                        // "-1" exactly like precursor_share and exploration_score already do.
                        << "\t" << quant_channels_str
                        << "\t" << quant_means_str
                        << "\t" << row.quant_fold_change
                        << "\t" << row.quant_p_value
                        << "\t" << row.quant_verdict
                        // ADR-0040/ADR-0056. Same no-manipulator rule as the quant block above: the
                        // stream's sticky flags are left at the default so the -1.0 sentinels render
                        // as "-1", identically to quant_fold_change beside them.
                        << "\t" << row.group_verdict
                        << "\t" << row.group_fold_change
                        << "\t" << row.group_p_value
                        << "\t" << group_channels_str
                        << "\t" << row.group_usable
                        << "\t" << row.group_charges
                        << "\t" << row.group_id_charge
                        // ADR-0047 d.9. Same no-manipulator rule again: the stream default renders the
                        // -1.0 sentinels as "-1" and the ints as themselves, and the real values at
                        // six significant digits like exploration_score beside them.
                        << "\t" << row.fit_p0
                        << "\t" << row.fit_ce_max_s
                        << "\t" << row.fit_width
                        << "\t" << row.k2
                        << "\t" << row.modeled_ce
                        << "\t" << row.modeled_b
                        << "\t" << row.fit_points
                        << "\t" << row.fit_rss
                        << "\t" << row.energy_source
                        // ADR-0061 push 4b. A string and two integers: still no manipulator on this stream.
                        << "\t" << row.search
                        << "\t" << row.search_wait_ms
                        << "\t" << row.search_ms << "\n";
    results_tsv_stream_.flush();
    return resolve_ts;
  }

  void IdaLogger::writeIdentificationRow(const IdRowDescriptor& row)
  {
    if (!identification_tsv_stream_.is_open()) return;
    std::lock_guard<std::mutex> lk(identification_tsv_mutex_);

    // Alias the descriptor fields so the row-building body below is unchanged (byte-identical output).
    const std::string& tracking_id = row.tracking_id;
    const int ms_level = row.ms_level;
    const char scan_mode = row.scan_mode;
    const Exploration::MS2Context& ctx = row.ctx;
    const FragmentAnalysis::ProteoformMatch& match = row.match;

    if (match.fragments.empty()) return;

    // CONTRACT: `match` = the identified species (MS2 = the MS2 proteoform; MS3 = the FRAGMENT
    // sub-sequence + its clipped mods, filled by calibrateAndScore), `ctx` = the acquisition context
    // (MS1/MS2/MS3 precursor identity + isolation). Source proteoform/PTMs/region from `match`; fall back
    // to the parent `ctx` only if `match` is unpopulated (defensive — a path that produced no match).
    const bool match_has_proteoform = !match.proteoform_sequence.empty();
    const std::string& id_proteoform = match_has_proteoform ? match.proteoform_sequence : ctx.proteoform_sequence;
    const std::vector<FragmentAnalysis::PTMSite>& id_ptm_sites = match_has_proteoform ? match.ptm_sites : ctx.ptm_sites;
    // region: the fragment sub-range (MS3) / proteoform region (MS2) from match.region_start/end (0-based,
    // exclusive end); fall back to the parent ctx range only if match has no region (region_start < 0).
    const bool use_match_region = (match.region_start >= 0);
    const int id_region_start = use_match_region ? match.region_start : ctx.start_pos;
    const int id_region_end   = use_match_region ? match.region_end   : ctx.end_pos;

    // FRESH PER-SCAN ambiguity (MS3): the identification leaf shows what THIS scan's ion looks like. Its
    // localizer (narrowFragmentPTMSites) brackets each mod over THIS scan's EQUIVALENT (full-protein) ions --
    // seeded WIDE over the fragment region [1,L] and tightened inward with the flip/mod-aware verdict shared
    // with pooled Pass B -- then MERGES any mods this scan cannot separate into one summed shift. So the leaf
    // reflects the per-scan evidence exactly: its ranges can be WIDER than the cumulative pooled log AND wider
    // than the scan_commands a-priori base (which is rendered pre-acquisition and cannot know the MS3 ions --
    // there is no longer a leaf-subset-of-scan_commands guarantee). `wide_sites` (from the shared
    // fragmentProFormaSites, region-frame RENDER context reconstructed from row.ctx) is passed only as the
    // a-priori classification reference, never as an output clamp. This writer emits ONLY identification.tsv;
    // pooled (ProteoformTracker) + scan_commands are untouched. MS2 rows keep their range as-is (narrowing is
    // an MS3-only, equivalent-frame notion).
    std::vector<FragmentAnalysis::PTMSite> narrowed_sites;
    const std::vector<FragmentAnalysis::PTMSite>* eff_ptm_sites = &id_ptm_sites;
    std::string id_render_seq = id_proteoform;   // default: the fragment sub-sequence carried by match
    if (ms_level == 3 && match_has_proteoform)
    {
      MS3FragmentMatcher::ProteoformContext render_ctx;
      render_ctx.region_start = ctx.start_pos;   // render context (region frame) from the cached MS2Context
      render_ctx.region_end = ctx.end_pos;
      render_ctx.ptm_sites = ctx.ptm_sites;
      render_ctx.protein_sequence = ctx.protein_sequence;
      render_ctx.protein_accession = ctx.protein_accession;
      std::string wide_seq;
      std::vector<FragmentAnalysis::PTMSite> wide_sites;
      const std::string& render_protein = config_.identification().proteinOr(ctx.protein_sequence);
      if (MS3FragmentMatcher::fragmentProFormaSites(render_protein, render_ctx,
              ctx.fragment_ion_type, ctx.fragment_ion_index, wide_seq, wide_sites))
      {
        // The matched ions' equiv indices are full-protein (computeEquivalentIon over the same region); the
        // render frame starts at region_start (prefix) / ends at region_end (suffix).
        const int P = static_cast<int>(render_protein.size());
        const int prefix_offset = std::max(ctx.start_pos, 0);
        const int suffix_offset = P - (ctx.end_pos < 0 ? P : ctx.end_pos);
        narrowed_sites = FragmentAnalysis::narrowFragmentPTMSites(
            wide_sites, static_cast<int>(wide_seq.size()), match.fragments,
            prefix_offset, suffix_offset);                                     // THIS scan's ions only
        eff_ptm_sites = &narrowed_sites;
        id_render_seq = wide_seq;                // render the SAME fragment scan_commands renders
      }
      else
      {
        // Defensive fallback (render ctx not populated, e.g. a degenerate row): previous behaviour.
        narrowed_sites = FragmentAnalysis::narrowFragmentPTMSites(
            match.ptm_sites, static_cast<int>(match.proteoform_sequence.size()), match.fragments,
            0, 0);   // the match's whole sequence: render frame == full-protein frame
        eff_ptm_sites = &narrowed_sites;
      }
    }

    // An MS2 match carries the FULL protein and its region separately: render the matched region (as the pooled log
    // and the MS3 rows do), not the whole reference. start_pos/end_pos keep their full-protein coordinates.
    // ADR-0067: prefixed with the search's fixed modifications as ProForma global modifications (empty: none).
    std::string proforma = std::string(config_.identification().fixed_mods.proformaPrefix())
        + ((ms_level != 3 && match_has_proteoform)
               ? FragmentAnalysis::regionProForma(match)
               : FragmentAnalysis::toProForma(id_render_seq, *eff_ptm_sites));

    std::ostringstream ms2_frags, ms2_masses;
    ms2_frags << std::fixed << std::setprecision(4);
    ms2_masses << std::fixed << std::setprecision(4);

    if (ms_level == 2)
    {
      for (size_t i = 0; i < match.fragments.size(); ++i)
      {
        if (i > 0) { ms2_frags << ";"; ms2_masses << ";"; }
        ms2_frags << match.fragments[i].ion_type << match.fragments[i].ion_index;
        ms2_masses << match.fragments[i].observed_mass;
      }
    }
    else
    {
      for (size_t i = 0; i < match.fragments.size(); ++i)
      {
        if (i > 0) { ms2_frags << ";"; ms2_masses << ";"; }
        // Proteoform frame (CONTEXT.md): the label an MS2 row of this proteoform gives the same ion.
        ms2_frags << match.fragments[i].equiv_type << match.fragments[i].equiv_frame_index;
        ms2_masses << match.fragments[i].adjusted_mass;
      }
    }

    std::ostringstream ms3_frags, ms3_masses;
    ms3_frags << std::fixed << std::setprecision(4);
    ms3_masses << std::fixed << std::setprecision(4);

    if (ms_level == 3)
    {
      for (size_t i = 0; i < match.fragments.size(); ++i)
      {
        if (i > 0) { ms3_frags << ";"; ms3_masses << ";"; }
        ms3_frags << match.fragments[i].ion_type << match.fragments[i].ion_index;   // raw MS3 sub-fragment (measured)
        ms3_masses << match.fragments[i].observed_mass;
      }
    }

    // Fragment-mass table theoretical + residual, per fragment, for BOTH levels (match.fragments): MS2 rows
    // carry the MS2 matcher's best_theo + diff, MS3 rows the equiv-frame theoretical + diff (calibrateAndScore).
    std::ostringstream frag_theo, frag_diff_da, frag_diff_ppm;
    frag_theo << std::fixed << std::setprecision(4);
    frag_diff_da << std::fixed << std::setprecision(4);
    frag_diff_ppm << std::fixed << std::setprecision(2);
    // One qscore per MATCHED fragment, built in this same loop so it is aligned with the mass table by
    // construction rather than by convention. Its OWN precision is set explicitly: this stream is
    // fixed/setprecision(4) but that state is re-established several times around the output statement,
    // and a qscore is a [0,1] probability, so 4 decimals is both sufficient and what its neighbours use.
    std::ostringstream frag_qscores;
    frag_qscores << std::fixed << std::setprecision(4);
    for (size_t i = 0; i < match.fragments.size(); ++i)
    {
      if (i > 0) { frag_theo << ";"; frag_diff_da << ";"; frag_diff_ppm << ";"; frag_qscores << ";"; }
      frag_theo << match.fragments[i].theoretical_mass;
      frag_diff_da << match.fragments[i].diff_da;
      frag_diff_ppm << match.fragments[i].diff_ppm;
      frag_qscores << match.fragments[i].qscore;
    }

    std::string precursor_ion;
    if (ms_level == 3 && ctx.fragment_ion_type != '\0')
      precursor_ion = std::string(1, ctx.fragment_ion_type)
                      + std::to_string(ctx.fragment_ion_index);

    identification_tsv_stream_
      << quoteLogCell(tracking_id) << "\t"   // LogCell.h, as in writeScanCommandRow
      << scan_mode << "\t"
      << ms_level << "\t"
      // P5: per-MS1-selection precursor identity (plain decimal).
      << row.precursor_id << "\t"
      // First float on this stream: establish std::fixed + setprecision(4) here (KEEP std::fixed explicit).
      << std::fixed << std::setprecision(4) << ctx.ms1_precursor_mass << "\t"
      << precursor_ion << "\t"
      << proforma << "\t"
      // The Identification score (the close-out's number; -1 = not searched). fixed+4 in effect.
      << formatFixed4(match.identification_score) << "\t"
      // -1 on every MS3 row by POLICY, not because nothing tagged: MS3 exploration variants ARE tagged
      // (computeFragmentMatch_), but a tag count there measures the sub-fragment spectrum rather than
      // the precursor's identifiability, which is not what this column means. On MS2 rows 0 is a real
      // reading -- the tagger ran and read nothing -- and stays distinct from -1.
      << (ms_level == 3 ? -1 : match.tag_count) << "\t"
      << ms2_frags.str() << "\t"
      << ms2_masses.str() << "\t"
      << std::setprecision(2) << match.ppm_offset << "\t"
      << std::setprecision(8) << match.correction_factor << "\t"
      // Re-establish setprecision(4) (sticky for every float below).
      << std::setprecision(4) << ctx.ms1_precursor_mz << "\t"
      << ctx.ms1_precursor_charge << "\t"
      << (ms_level == 3 ? ctx.fragment_mass : 0.0) << "\t"
      << (ms_level == 3 ? ctx.fragment_mz : 0.0) << "\t"
      << (ms_level == 3 ? ctx.fragment_charge : 0) << "\t"
      << id_region_start << "\t"
      << id_region_end << "\t"
      << ms3_frags.str() << "\t"
      << ms3_masses.str() << "\t"
      // I2: isolation-window reporting (std::fixed setprecision(4) still in effect). MS2 triplet always
      // written; MS3 triplet only on MS3 rows (0.0 otherwise), mirroring the fragment_* columns above.
      << ctx.ms2_isolation_width << "\t"
      << ctx.ms2_window_snr << "\t"
      << ctx.ms2_charge_intensity << "\t"
      << (ms_level == 3 ? ctx.ms3_isolation_width : 0.0) << "\t"
      << (ms_level == 3 ? ctx.ms3_window_snr : 0.0) << "\t"
      << (ms_level == 3 ? ctx.ms3_charge_intensity : 0.0) << "\t"
      // Fragment-mass table: per-scan theoretical + residual (Da, ppm) for MS2 AND MS3 fragments.
      << frag_theo.str() << "\t" << frag_diff_da.str() << "\t" << frag_diff_ppm.str() << "\t"
      // Per-matched-fragment deconvolution confidence, aligned with the three columns above.
      << frag_qscores.str() << "\t"
      // C2: MS3 per-ion fragment coverage (distinct backbone bonds / (L-1)); -1 on MS2. std::fixed setprecision(4) in effect.
      << (ms_level == 3 ? match.ms3_fragment_coverage : -1.0f) << "\t"
      // Per-scan TIC / matched-fragment coverage (moved from scan_results); the scan's actual value at this row.
      << row.tic_coverage << "\t";
    // ADR-0061 push 4b: the five columns after precursor_mass_difference, ending the row. Written by BOTH
    // terminators below through this one lambda, so they cannot drift apart. protein: the match's chosen
    // protein, else (an MS3 row, whose match is a fragment) the MS2 context's, else empty. The three doubles
    // set std::fixed + setprecision(4) explicitly at the point of writing (-1 prints -1.0000).
    const std::string& protein = !match.matched_protein.empty() ? match.matched_protein : ctx.protein_accession;
    auto writeSearchTail = [&]() {
      identification_tsv_stream_
        << protein << "\t"
        << std::fixed << std::setprecision(4) << match.raw_score << "\t"
        // C: FLASHExtender score of this scan's own match (-1 = winner-re-matched row, no own ID)
        << std::fixed << std::setprecision(4) << row.flash_extender_score << "\t"
        << (row.closed_out ? 1 : 0) << "\t"
        << std::fixed << std::setprecision(4) << match.inferred_precursor_mass << "\t"
        << row.quant_ms3 << "\t"  // ADR-0064
        << std::fixed << std::setprecision(4) << match.bond_coverage << "\t"      // ADR-0074
        << std::fixed << std::setprecision(4) << match.explained_signal << "\t"   // ADR-0074
        // ADR-0075: written from the log10 as strings ("2.71e-37"), so nothing underflows and no precision sticks
        << ChanceMatch::formatLog10Scientific(match.chance_log10_p) << "\t"
        << ChanceMatch::formatLog10Scientific(match.chance_log10_e) << "\t"
        << ChanceMatch::formatLog10Scientific(match.confirmation_log10_p) << "\n";
    };
    // ADR-0049: Refine's candidate record. The three doubles re-establish std::fixed + setprecision(4)
    // themselves (the stream's float convention) rather than inheriting whatever the last field left sticky.
    if (row.refine)
    {
      identification_tsv_stream_
        << row.annotation_score << "\t"
        << std::fixed << std::setprecision(4) << row.total_shift << "\t";
      if (row.has_second)
        identification_tsv_stream_ << std::fixed << std::setprecision(4) << row.second_total_shift << "\t" << row.second_score << "\t";
      else
        identification_tsv_stream_ << "\t" << -1 << "\t";
      identification_tsv_stream_
        << row.cut << "\t"
        << row.n_levels << "\t"
        << std::fixed << std::setprecision(4) << row.precursor_mass_difference << "\t";
      writeSearchTail();
    }
    else
    {
      identification_tsv_stream_ << "-1\t\t\t-1\t-1\t-1\t\t";
      writeSearchTail();
    }
    identification_tsv_stream_.flush();
  }

  void IdaLogger::writePooledModelRow(const PooledModelDescriptor& r)
  {
    if (!pooled_stream_.is_open()) return;
    std::lock_guard<std::mutex> lk(pooled_mutex_);

    // localized_mods and ambiguous_mods joined with ';' (no tracking-id collision risk: these are
    // human-readable strings, not encoded ids).
    std::string loc_str;
    for (size_t i = 0; i < r.localized_mods.size(); ++i)
    {
      if (i > 0) loc_str += ";";
      loc_str += r.localized_mods[i];
    }
    std::string amb_str;
    for (size_t i = 0; i < r.ambiguous_mods.size(); ++i)
    {
      if (i > 0) amb_str += ";";
      amb_str += r.ambiguous_mods[i];
    }
    // contributing_scan_ids joined with SPACE — the established delimiter that avoids the
    // tracking-id-alphabet ';' collision (same precedent as child_ids in writeScanResultRow).
    // Each id is base-94 encoded (ScanCommandQueue::encode) for consistency with every other
    // tracking-id in every stream — including the pooled trigger_scan_id (col 18) in this same row
    // and encode(cmd.scan_id) in writeScanCommandRow. Encoded ids are exactly 3 chars from the
    // 0x21-0x7E alphabet, so the space (0x20) delimiter never collides.
    std::string scan_ids_str;
    for (size_t i = 0; i < r.contributing_scan_ids.size(); ++i)
    {
      if (i > 0) scan_ids_str += " ";
      scan_ids_str += ScanCommandQueue::encode(r.contributing_scan_ids[i]);
    }
    // Fragment-mass table (grouped) — the aligned lists joined with ';'; ion labels are strings.
    auto joinDoubles = [](const std::vector<double>& v, int precision) -> std::string {
      std::ostringstream ss;
      ss << std::fixed << std::setprecision(precision);
      for (size_t i = 0; i < v.size(); ++i) { if (i > 0) ss << ";"; ss << v[i]; }
      return ss.str();
    };
    std::string ions_str;
    for (size_t i = 0; i < r.combined_ms2_fragment_ions.size(); ++i)
    { if (i > 0) ions_str += ";"; ions_str += r.combined_ms2_fragment_ions[i]; }
    const std::string masses_str   = joinDoubles(r.combined_masses, 4);      // combined_ms2_frame_masses (adjusted)
    const std::string measured_str = joinDoubles(r.combined_measured, 4);
    const std::string theo_str     = joinDoubles(r.combined_theoretical, 4);
    const std::string diff_da_str  = joinDoubles(r.combined_diff_da, 4);
    const std::string diff_ppm_str = joinDoubles(r.combined_diff_ppm, 2);

    // Id-bearing cells through quoteLogCell (LogCell.h), as in writeScanCommandRow.
    pooled_stream_ << quoteLogCell(r.trigger_scan_id) << "\t"
                   << r.trigger << "\t"
                   // P5: per-MS1-selection precursor identity (the model key).
                   << r.precursor_id << "\t"
                   << r.update_index << "\t"
                   << std::fixed << std::setprecision(4) << r.mono_mass << "\t"
                   << r.proforma << "\t"
                   << std::setprecision(4) << r.score << "\t"
                   << std::setprecision(4) << r.coverage_pct << "\t"
                   << r.n_fragments << "\t"
                   << loc_str << "\t"
                   << amb_str << "\t"
                   // Fragment-mass table (grouped): masses | ion labels | measured | theoretical | diff_da | diff_ppm.
                   << masses_str << "\t" << ions_str << "\t"
                   << measured_str << "\t" << theo_str << "\t" << diff_da_str << "\t" << diff_ppm_str << "\t"
                   << quoteLogCell(scan_ids_str) << "\t"
                   << r.nominal_mass << "\t"
                   << r.protein << "\n";   // ADR-0061 push 4b: a string, no precision
    pooled_stream_.flush();
  }

  std::map<int, std::vector<std::vector<float>>> IdaLogger::parseFLASHIdaLog(const std::string& in_log_file)
  {
    std::map<int, std::vector<std::vector<float>>>
      precursor_map_for_real_time_acquisition; // ms1 scan -> mass, charge ,score, mz range, precursor int, mass int, color

    if (in_log_file.empty()) { return precursor_map_for_real_time_acquisition; }

    std::ifstream f(in_log_file.c_str());
    if (! f.good())
    {
      EventLine(EventLevel::Warn) << "[TARGETS-WARN] target log " << in_log_file << " is not found; no targets are read from it.";
      return precursor_map_for_real_time_acquisition;
    }


    EventLog::say(OperatorKind::Info, "Target log: " + std::string(in_log_file));
    std::ifstream instream(in_log_file);
    if (instream.good())
    {
      std::string line;
      int scan = -1;   // no MS1 header seen yet; a Mass= line before one is not attributable
      float mass, charge, w1, w2, qscore, pint, mint, z1, z2;
      float features[6];
      while (std::getline(instream, line))
      {
        // " 0 targets" WITH THE LEADING SPACE. The bare substring also matches "10 targets" and
        // "20 targets", and command fan-out (one MS2 config x CE-sweep variant x charge under
        // `separate`) makes counts >= 10 routine -- the committed separate_charges golden alone
        // carries eight "- 10 targets" headers and one "- 20 targets". Each was silently dropped,
        // and its Mass= rows then landed under the PREVIOUS header's scan key.
        if (line.find(" 0 targets") != line.npos) { continue; }
        if (StringUtils::hasPrefix(line, "MS1"))
        {
          Size st = line.find("MS1 Scan# ") + 10;
          Size ed = line.find(' ', st);
          std::string n = line.substr(st, ed);
          scan = atoi(n.c_str());
          precursor_map_for_real_time_acquisition[scan]
            = std::vector<std::vector<float>>(); //// ms1 scan -> mass, charge ,score, mz range, precursor int, mass int, color
        }
        // A Mass= line before ANY header is not attributable to a scan. `scan` used to be
        // uninitialised here, so such a row was filed under whatever the stack held. Must sit AFTER
        // the MS1 block (which assigns `scan`) and BEFORE the Mass block. "AllMass=" does not have
        // the prefix "Mass", so this cannot swallow the AllMass line.
        if (StringUtils::hasPrefix(line, "Mass") && scan < 0) { continue; }
        if (StringUtils::hasPrefix(line, "Mass"))
        {
          Size st = 5;
          Size ed = line.find('\t');
          std::string n = line.substr(st, ed);
          mass = (float)atof(n.c_str());

          st = line.find("Z=") + 2;
          ed = line.find('\t', st);
          n = line.substr(st, ed);
          charge = (float)atof(n.c_str());

          st = line.find("Score=") + 6;
          ed = line.find('\t', st);
          n = line.substr(st, ed);
          qscore = (float)atof(n.c_str());

          st = line.find("[") + 1;
          ed = line.find('-', st);
          n = line.substr(st, ed);
          w1 = (float)atof(n.c_str());

          st = line.find('-', ed) + 1;
          ed = line.find(']', st);
          n = line.substr(st, ed);
          w2 = (float)atof(n.c_str());

          st = line.find("PrecursorIntensity=", ed) + 19;
          ed = line.find('\t', st);
          n = line.substr(st, ed);
          pint = (float)atof(n.c_str());

          st = line.find("PrecursorMassIntensity=", ed) + 23;
          ed = line.find('\t', st);
          n = line.substr(st, ed);
          mint = (float)atof(n.c_str());

          st = line.find("Features=", ed) + 9;
          // ed = line.find(' ', st);

          st = line.find('[', st) + 1;
          ed = line.find(',', st);
          n = line.substr(st, ed);
          features[0] = (float)atof(n.c_str());

          st = line.find(',', st) + 1;
          ed = line.find(',', st);
          n = line.substr(st, ed);
          features[1] = (float)atof(n.c_str());

          st = line.find(',', st) + 1;
          ed = line.find(',', st);
          n = line.substr(st, ed);
          features[2] = (float)atof(n.c_str());

          st = line.find(',', st) + 1;
          ed = line.find(',', st);
          n = line.substr(st, ed);
          features[3] = (float)atof(n.c_str());

          st = line.find(',', st) + 1;
          ed = line.find(',', st);
          n = line.substr(st, ed);
          features[4] = (float)atof(n.c_str());

          st = line.find(',', st) + 1;
          ed = line.find(']', st);
          n = line.substr(st, ed);
          features[5] = (float)atof(n.c_str());

          st = line.find("ChargeRange=[", ed) + 13;
          ed = line.find('-', st);
          n = line.substr(st, ed);
          z1 = (float)atof(n.c_str());

          st = line.find("-", ed) + 1;
          ed = line.find(']', st);
          n = line.substr(st, ed);
          z2 = (float)atof(n.c_str());
          std::vector<float> e(15);
          e[0] = mass;
          e[1] = charge;
          e[2] = qscore;
          e[3] = w1;
          e[4] = w2;
          e[5] = pint;
          e[6] = mint;
          e[7] = z1;
          e[8] = z2;
          for (int i = 9; i < 15; i++)
          {
            e[i] = features[i - 9];
          }
          precursor_map_for_real_time_acquisition[scan].push_back(e);
        }
      }
      instream.close();
    }
    else { EventLine(EventLevel::Warn) << "[TARGETS-WARN] target log " << in_log_file << " cannot be opened"; }
    int mass_cntr = 0;
    for (auto& v : precursor_map_for_real_time_acquisition)
    {
      std::sort(v.second.begin(), v.second.end(), [](const std::vector<float>& left, const std::vector<float>& right) { return left[0] < right[0]; });
      mass_cntr += v.second.size();
    }

    EventLog::say(OperatorKind::Info, "Target log: " + std::to_string(precursor_map_for_real_time_acquisition.size()) + " scans, "
                                          + std::to_string(mass_cntr) + " precursor masses");

    return precursor_map_for_real_time_acquisition;
  }


  void IdaLogger::writeMs3GateRows(const WitnessGate& gate)
  {
    if (!ms3_gate_stream_.is_open() || gate.records.empty()) return;
    std::lock_guard<std::mutex> lk(ms3_gate_mutex_);
    const WitnessPlanContext& ctx = gate.ctx;
    // Local streams for every value: nothing sticks to ms3_gate_stream_ (LogFormat.h's rule).
    auto prec = [](double v, int digits) {
      if (std::isnan(v)) return std::string("nan");
      std::ostringstream os;
      os << std::setprecision(digits) << v;
      return os.str();
    };
    auto optW = [&](double v) { return std::isnan(v) ? std::string() : prec(v, 17); };
    auto bondList = [](const std::vector<int>& b) {
      std::string out;
      for (size_t i = 0; i < b.size(); ++i) out += (i ? ";" : "") + std::to_string(b[i]);
      return out;
    };
    const std::string sha8 = gate.model != nullptr ? gate.model->sha8() : std::string();
    for (const WitnessRecord& r : gate.records)
    {
      const ScanCommandCells cells = scanCommandCells(r.cmd);
      ms3_gate_stream_ << quoteLogCell(ctx.parent_id) << "\t" << r.candidate << "\t" << r.variant << "\t"
                       << quoteLogCell(r.tracking_id) << "\t" << ctx.parent_path << "\t" << quoteLogCell(ctx.survey_id) << "\t"
                       << ctx.plan_ts << "\t" << gate.eval_us << "\t" << gate.candidates << "\t" << gate.max_targets << "\t"
                       << 17 << "\t" << sha8 << "\t" << formatSig6(gate.threshold) << "\t" << (gate.apply ? 1 : 0) << "\t"
                       << r.planner_rank << "\t" << r.w_rank << "\t" << optW(r.target_w) << "\t" << optW(r.w) << "\t"
                       << r.decision << "\t" << r.reason << "\t" << r.failed_input << "\t" << r.in_sent << "\t" << r.room_before << "\t"
                       << cells.mono_mass << "\t" << cells.charge << "\t" << cells.precursor_mz << "\t" << cells.isolation_width << "\t"
                       << cells.qscore << "\t" << cells.charge_cos << "\t" << cells.charge_snr << "\t" << cells.iso_cos << "\t"
                       << cells.snr << "\t" << cells.charge_score << "\t" << cells.activation << "\t" << cells.collision_energy << "\t"
                       << cells.ppm_error << "\t" << cells.precursor_intensity << "\t" << cells.peakgroup_intensity << "\t"
                       << r.ion_type << "\t" << r.ion_index << "\t" << r.ms3_proteoform << "\t" << quoteLogCell(r.cmd.scan_description)
                       << "\t" << cells.first_mass << "\t" << cells.last_mass;
      // The 38 inputs as passed to the trees (32-bit, 9 significant digits give each back exactly), then the eight
      // peak features in 64 bits (17 digits).
      for (int i = 0; i < kW17InputCount; ++i) ms3_gate_stream_ << "\t" << prec(static_cast<double>(r.x[static_cast<size_t>(i)]), 9);
      for (size_t k = 0; k < 8; ++k) ms3_gate_stream_ << "\t" << prec(ctx.pk3[k], 17);
      ms3_gate_stream_ << "\t" << ctx.buffer_kind_from << "\t" << formatSig6(ctx.scan_range_lo) << "\t" << formatSig6(ctx.scan_range_hi)
                       << "\t" << ctx.buffer_surveys << "\t" << ctx.buffer_first_resolve_ts << "\t" << ctx.buffer_last_resolve_ts << "\t"
                       << quoteLogCell(ctx.buffer_last_survey_id) << "\t" << ctx.buffer_centroids << "\t" << quoteLogCell(ctx.last_ms1_id)
                       << "\t" << ctx.last_ms1_ts << "\t" << r.bonds.n_uncovered << "\t" << bondList(r.bonds.uncovered) << "\t"
                       << bondList(r.bonds.covered) << "\n";
    }
    ms3_gate_stream_.flush();
  }

  void IdaLogger::writeQuantMs3Rows(const std::string& parent_id, int precursor_id,
                                    const std::vector<Exploration::QuantPoolRow>& rows)
  {
    if (!quant_ms3_stream_.is_open() || rows.empty()) return;
    std::lock_guard<std::mutex> lk(quant_ms3_mutex_);
    // Every value through its own formatter: nothing sticks to quant_ms3_stream_ (LogFormat.h's rule). The values are the
    // ones dispatchQuant tested and isolated.
    for (const Exploration::QuantPoolRow& r : rows)
    {
      std::string cys;   // space-joined, like every list cell
      for (size_t i = 0; i < r.cys_positions.size(); ++i) cys += (i ? " " : "") + std::to_string(r.cys_positions[i]);
      quant_ms3_stream_ << quoteLogCell(parent_id) << "\t" << precursor_id << "\t"
                        << (r.ms3_scan_id > 0 ? quoteLogCell(ScanCommandQueue::encode(r.ms3_scan_id)) : std::string()) << "\t"
                        << r.window << "\t" << r.ion_type << "\t" << r.ion_index << "\t" << r.charge << "\t"
                        << formatSig6(r.mz) << "\t" << formatSig6(r.width) << "\t" << formatSig6(r.ms2_intensity) << "\t"
                        << formatSig6(r.window_snr) << "\t" << cys << "\t" << formatSig6(r.predicted_bond_yield) << "\t"
                        << r.status << "\n";
    }
    quant_ms3_stream_.flush();
  }

}
