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

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/NotchSelection.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <limits>
#include <set>
#include <string>

namespace OpenMS
{

  // Static member definition: all 94 printable ASCII characters (0x21-0x7E)
  const std::string ScanCommandQueue::tracking_alphabet_ = "!\"#$%&'()*+,-./0123456789:;<=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[\\]^_`abcdefghijklmnopqrstuvwxyz{|}~";

  ScanCommandQueue::ScanCommandQueue(const Config& config) :
      config_(config)
  {
    last_agc_time_ = std::chrono::steady_clock::now();
  }

  // --- Tracking ID encoding/decoding ---

  std::string ScanCommandQueue::encode(int value)
  {
    const int base = static_cast<int>(tracking_alphabet_.size());
    char buf[4] = {tracking_alphabet_[0], tracking_alphabet_[0], tracking_alphabet_[0], '\0'};
    for (int i = 2; i >= 0; --i)
    {
      buf[i] = tracking_alphabet_[value % base];
      value /= base;
    }
    return std::string(buf);
  }

  void ScanCommandQueue::writeMs1Description(ScanCommand& cmd, ScanRole role)
  {
    // The 16 is the pre-existing scan_description budget the four migrated call sites all used, NOT
    // sizeof(scan_description) (256). Keeping it is what makes this byte-identical to them.
    const std::string id_str = encode(cmd.scan_id);
    std::snprintf(cmd.scan_description, 16, "%s%c", id_str.c_str(), roleMarker(role));
  }

  void ScanCommandQueue::writeWindowDescription(ScanCommand& cmd, double mono_mass, int charge)
  {
    if (mono_mass <= 0.0 || charge == 0)
    {
      writeMs1Description(cmd, ScanRole::Window);
      return;
    }
    writeMs2Description_(cmd, encode(cmd.scan_id), roleMarker(ScanRole::Window), mono_mass, charge);
  }

  int ScanCommandQueue::decode(const std::string& s) const
  {
    const int base = static_cast<int>(tracking_alphabet_.size());
    int value = 0;
    for (char c : s)
    {
      auto pos = tracking_alphabet_.find(c);
      if (pos == std::string::npos) return -1;
      value = value * base + static_cast<int>(pos);
    }
    return value;
  }

  std::string ScanCommandQueue::formatMassToken(double mass_kda, int charge, char ion_type, int ion_index)
  {
    // 15-char scan_description budget: id(3) + marker(1) + massToken(this) + '@'(1) + charge + ion.
    // Pack the most decimals that still leave the trailing ion intact (so the cap never truncates the ion).
    const int charge_digits = static_cast<int>(std::to_string(charge < 0 ? -charge : charge).size());
    const int ion_part = (ion_type != '\0' && ion_index > 0)
                           ? 1 + static_cast<int>(std::to_string(ion_index).size()) : 0;
    int token_budget = 15 - 5 - charge_digits - ion_part;  // 5 = id(3) + marker(1) + '@'(1)
    if (token_budget < 2) token_budget = 2;                // always allow at least "Nk"
    char buf[24];
    for (int d = 6; d >= 0; --d)
    {
      std::snprintf(buf, sizeof(buf), "%.*fk", d, mass_kda);
      if (static_cast<int>(std::strlen(buf)) <= token_budget) return std::string(buf);
    }
    std::snprintf(buf, sizeof(buf), "%.0fk", mass_kda);
    return std::string(buf);
  }

  int ScanCommandQueue::nextTrackingIdInt_()
  {
    const int base = static_cast<int>(tracking_alphabet_.size());
    const int max_id = base * base * base - 1;
    int id = tracking_id_counter_++;
    if (tracking_id_counter_ > max_id)
      tracking_id_counter_ = 1;  // wrap to 1, NOT 0 -- 0 is the reserved "no parent" sentinel.
                                 // See the counter's declaration in ScanCommandQueue.h.
    return id;
  }

  int ScanCommandQueue::nextTrackingId()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    return nextTrackingIdInt_();
  }

  // --- AGC and timing ---

  bool ScanCommandQueue::needsAGC() const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto now = std::chrono::steady_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(now - last_agc_time_).count();
    return static_cast<uint64_t>(elapsed) > config_.scheduling().agc_interval_ms;
  }

  uint64_t ScanCommandQueue::msSinceLastMS1() const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto now = std::chrono::steady_clock::now();
    return static_cast<uint64_t>(
      std::chrono::duration_cast<std::chrono::milliseconds>(now - last_ms1_time_).count());
  }

  bool ScanCommandQueue::takeMonitorDue(int idx, bool sweeping, double interval_ms)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    if (idx < 0 || idx > 1) return false;

    // Not sweeping (or not configured): RE-ARM. This is the whole reason the caller must reach here
    // on every drain rather than only while a sweep is running -- the reset is what makes the next
    // episode start with an anchor scan instead of inheriting the last one's elapsed clock.
    if (!sweeping)
    {
      monitor_armed_[idx] = false;
      return false;
    }

    const auto now = std::chrono::steady_clock::now();

    // EPISODE ANCHOR: this level has just started sweeping, so emit immediately and start the clock.
    // Deliberately independent of interval_ms -- a sweep shorter than one interval still gets the
    // one reading that says what the source looked like while it ran.
    if (!monitor_armed_[idx])
    {
      monitor_armed_[idx] = true;
      last_monitor_time_[idx] = now;
      return true;
    }

    const auto elapsed =
      std::chrono::duration_cast<std::chrono::milliseconds>(now - last_monitor_time_[idx]).count();
    if (static_cast<double>(elapsed) > interval_ms)
    {
      last_monitor_time_[idx] = now;
      return true;
    }
    return false;
  }

  void ScanCommandQueue::backdateMonitorClock(int idx, double ms)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    if (idx < 0 || idx > 1) return;
    last_monitor_time_[idx] -= std::chrono::milliseconds(static_cast<long long>(ms));
  }

  void ScanCommandQueue::recordMS1Time()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    last_ms1_time_ = std::chrono::steady_clock::now();
  }

  void ScanCommandQueue::recordAGCTime()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    last_agc_time_ = std::chrono::steady_clock::now();
  }

  // --- Command builders ---

  /// Recompute the log-only energy mirrors from the stages that own the truth.
  ///
  /// hcd_energy / hcd_energy_s1 duplicate stages[0]/stages[1].collision_energy purely so the log
  /// writers can emit them; nothing else in the engine reads them, and ScanFactory builds the
  /// instrument request from stages[] alone. Because they are a duplicate, they can go stale --
  /// buildMS3 refreshed stages[0].collision_energy from the tracker's per-ion stage0_params but
  /// left the mirror pointing at the MS2 context's energy.
  ///
  /// This runs in the BUILDERS, not only in push(), and the distinction is load-bearing: two
  /// independent readers hold copies of a command. push() takes its argument by value, so
  /// normalising there reaches the queued copy (which scan_commands.tsv reads at dequeue) but not
  /// the caller's copy -- and FLASHIda.cpp keeps exactly such a copy of every MS2 command to feed
  /// writeIDALogEntry. Setting the mirror at construction precedes both readers, so no command
  /// ever exists with a stale value.
  ///
  /// lround rather than a truncating cast mirrors ScanFactory's (int)Math.Round, so the logged
  /// value equals the value actually sent to the instrument.
  static void syncEnergyMirrors_(ScanCommand& cmd)
  {
    cmd.hcd_energy    = cmd.num_stages > 0 ? static_cast<int32_t>(std::lround(cmd.stages[0].collision_energy)) : 0;
    cmd.hcd_energy_s1 = cmd.num_stages > 1 ? static_cast<int32_t>(std::lround(cmd.stages[1].collision_energy)) : 0;
  }

  /// A scan's injection-time budget, shared across its stage-0 windows (ADR-0072).
  ///
  /// The instrument applies MaxIT to every fill of a multiplexed isolation, so a command that isolates N
  /// windows at stage 0 (the anchor plus its notches) and carried the configured max_it could inject for N
  /// times that. A configured max_it is the budget of the whole scan: each window gets an equal share.
  /// Stage 1's notches (an MS3's co-isolated fragment charges) are one simultaneous fill and do not count.
  ///
  /// Called by a builder once the command's stage-0 notches are written, with the value from the scan
  /// config -- never with another command's max_it, which is already a share. 0 (unset: the instrument
  /// method's own maximum applies, per window) stays 0.
  static double sharedMaxIt_(double scan_budget, const ScanCommand& cmd)
  {
    return scan_budget / std::max(1, windowsAtStage(cmd, 0));
  }

  // --- MS2 isolation geometry, shared by buildMS2 and reisolate ---
  //
  // Factored out of buildMS2 byte for byte, so a bought R a newer survey re-isolates (reisolate) carries
  // exactly the window buildMS2 would command for the same PeakGroup and charge -- one geometry, not two.
  // The width is ms2IsolationWidth (NotchSelection.h): the span plus the margin per side, at most @p max_width
  // (precursor_selection.max_isolation_width, ADR-0077), around the span's own centre.

  void ScanCommandQueue::applyIsolation_(ScanCommand& cmd, const PeakGroup& pg, int charge, double max_width)
  {
    auto [mz1, mz2] = pg.getMzRange(charge);
    double center_mz = (mz1 + mz2) / 2.0;
    double iso_width = ms2IsolationWidth(mz1, mz2, max_width);

    cmd.stages[0].precursor_mz = center_mz;
    cmd.stages[0].isolation_width = iso_width;
    cmd.stages[0].charge_state = charge;
  }

  std::vector<NotchCandidate> ScanCommandQueue::notchesFor_(const std::vector<NotchCandidate>& candidates, int anchor_charge,
                                                            const std::vector<int>& charges)
  {
    std::vector<NotchCandidate> notches;
    for (int c : charges)
    {
      if (c == anchor_charge) continue;   // the anchor is the stage itself
      for (const NotchCandidate& n : candidates)
        if (n.charge == c) { notches.push_back(n); break; }
    }
    return notches;
  }

  void ScanCommandQueue::applyPrecursorScores_(ScanCommand& cmd, const PeakGroup& pg, int charge)
  {
    cmd.qscore = pg.getQscore();
    cmd.mono_mass = pg.getMonoMass();
    cmd.charge_cos = pg.getChargeIsotopeCosine(std::abs(charge));
    cmd.charge_snr = pg.getChargeSNR(std::abs(charge));
    cmd.iso_cos = pg.getIsotopeCosine();
    cmd.snr = pg.getSNR();
    cmd.charge_score = pg.getChargeScore();
    cmd.ppm_error = pg.getAvgPPMError();
    cmd.precursor_intensity = pg.getChargeIntensity(std::abs(charge));
    cmd.peakgroup_intensity = pg.getIntensity();
  }

  void ScanCommandQueue::writeMs2Description_(ScanCommand& cmd, const std::string& id_str, char marker, double mono_mass, int charge)
  {
    std::string mass_tok = formatMassToken(mono_mass / 1000.0, charge, '\0', 0);
    std::snprintf(cmd.scan_description, 16, "%s%c%s@%d", id_str.c_str(), marker, mass_tok.c_str(), charge);
  }

  void ScanCommandQueue::relabelMS2(ScanCommand& cmd, double mono_mass, int charge, char marker)
  {
    if (cmd.num_stages > 0) cmd.stages[0].charge_state = charge;
    cmd.mono_mass = mono_mass;
    writeMs2Description_(cmd, encode(cmd.scan_id), marker, mono_mass, charge);
  }

  ScanCommand ScanCommandQueue::reisolate(const ScanCommand& r, const std::vector<std::pair<int, const PeakGroup*>>& picks,
                                          double max_width, char marker)
  {
    ScanCommand cmd = r;
    if (picks.empty() || picks.front().second == nullptr) return cmd;
    const int anchor = picks.front().first;
    const PeakGroup& anchor_pg = *picks.front().second;
    applyIsolation_(cmd, anchor_pg, anchor, max_width);

    // Stage 0's notches are the rest of the picks, each measured on the PeakGroup that resolved it (ADR-0036
    // siblings can split one species' charges across PeakGroups). The old set is cleared first: a rewrite with
    // fewer charges must not leave a stale window behind the new count.
    std::vector<NotchCandidate> notches;
    for (size_t k = 1; k < picks.size(); ++k)
    {
      if (picks[k].second == nullptr) continue;
      const auto found = notchesFor_(peakGroupNotchCandidates(*picks[k].second, max_width), anchor, {picks[k].first});
      notches.insert(notches.end(), found.begin(), found.end());
    }
    for (int j = 0; j < MAX_NOTCHES_PER_STAGE; ++j) cmd.notches[j] = Notch{};
    writeNotchesForStage(cmd, 0, notches);

    // The window count may have changed, and r.max_it is r's share. There is no scan config here, so the
    // scan's budget is recovered from the old command and shared again over the new windows (ADR-0072).
    cmd.max_it = sharedMaxIt_(r.max_it * windowsAtStage(r, 0), cmd);

    // What the window now isolates is described from the PeakGroup it was measured on, exactly as buildMS2
    // describes it: the scan_description's mass token and @z, and the precursor fields every log reads.
    applyPrecursorScores_(cmd, anchor_pg, anchor);
    writeMs2Description_(cmd, encode(r.scan_id), marker, anchor_pg.getMonoMass(), anchor);
    syncEnergyMirrors_(cmd);
    return cmd;
  }

  ScanCommand ScanCommandQueue::makeMS1() const
  {
    return makeMS1(config_.level(1).scans[0]);
  }

  ScanCommand ScanCommandQueue::makeMS1(const ScanConfig& scan) const
  {
    ScanCommand cmd{};
    cmd.msn_level = 1;
    cmd.priority = 3; // lowest priority -- MS1 is the fallback
    cmd.is_agc = 0;
    cmd.num_stages = 0;
    cmd.orbitrap_resolution = scan.resolution;
    cmd.agc_target = scan.agc_target;
    cmd.first_mass = scan.first_mass;
    cmd.last_mass = scan.last_mass;
    cmd.max_it = scan.max_it;
    cmd.microscans = scan.microscans;
    cmd.rf_lens = scan.rf_lens;
    cmd.source_cid = scan.source_cid;
    cmd.source_cid_scaling = scan.source_cid_scaling;
    cmd.faims_enabled = config_.faims().enabled ? 1 : 0;
    std::strncpy(cmd.data_type, scan.data_type.c_str(), sizeof(cmd.data_type) - 1);
    cmd.data_type[sizeof(cmd.data_type) - 1] = '\0';
    std::strncpy(cmd.scan_rate, scan.scan_rate.c_str(), sizeof(cmd.scan_rate) - 1);
    cmd.scan_rate[sizeof(cmd.scan_rate) - 1] = '\0';

    // Copy analyzer string safely
    std::strncpy(cmd.analyzer, scan.analyzer.c_str(), sizeof(cmd.analyzer) - 1);
    cmd.analyzer[sizeof(cmd.analyzer) - 1] = '\0';

    std::strncpy(cmd.scan_description, "S", sizeof(cmd.scan_description) - 1);
    cmd.scan_description[sizeof(cmd.scan_description) - 1] = '\0';

    return cmd;
  }

  ScanCommand ScanCommandQueue::makeAGC() const
  {
    ScanCommand cmd{};
    cmd.msn_level = 1;
    cmd.priority = 0; // highest priority -- AGC is time-critical
    cmd.is_agc = 1;
    cmd.num_stages = 0;
    cmd.orbitrap_resolution = 0;
    cmd.agc_target = 30000;
    cmd.first_mass = config_.level(1).scans[0].first_mass;
    cmd.last_mass = config_.level(1).scans[0].last_mass;
    cmd.max_it = 1;

    // The AGC prescan is split by physics, not by "whatever makeMS1 copies" (ADR-0011).
    //
    // SOURCE-REGION comes from the survey's config: these are upstream of the analyzer and decide
    // WHICH ions arrive, so a flux estimate taken through a different source configuration does not
    // describe the scans it is used to gain-correct. ScanFactory now emits this group
    // unconditionally, so leaving them at 0 here would actively command RF lens 0 rather than
    // omitting the key -- this is load-bearing, not cosmetic. Pre-port set exactly these three on
    // the AGC scan from MS1 (Flash.cs@cd0d086:282-284).
    cmd.rf_lens = config_.level(1).scans[0].rf_lens;
    cmd.source_cid = config_.level(1).scans[0].source_cid;
    cmd.source_cid_scaling = config_.level(1).scans[0].source_cid_scaling;
    cmd.faims_enabled = config_.faims().enabled ? 1 : 0;

    // ANALYZER-SIDE stays hardcoded, joining agc_target/max_it/analyzer/scan_rate above: this is a
    // fast ion-trap prescan, not a small copy of the Orbitrap survey. microscans in particular must
    // NOT come from config -- the shipped method.json sets ms1.microscans = 4, which would quadruple
    // a priority-0 scan with a 1 ms max IT. Both values are pre-port (Flash.cs@cd0d086:279,285).
    cmd.microscans = 1;
    std::strncpy(cmd.data_type, "Profile", sizeof(cmd.data_type) - 1);
    cmd.data_type[sizeof(cmd.data_type) - 1] = '\0';

    std::strncpy(cmd.scan_rate, "Turbo", sizeof(cmd.scan_rate) - 1);
    std::strncpy(cmd.analyzer, "IonTrap", sizeof(cmd.analyzer) - 1);
    cmd.analyzer[sizeof(cmd.analyzer) - 1] = '\0';
    std::strncpy(cmd.scan_description, "A", sizeof(cmd.scan_description) - 1);
    cmd.scan_description[sizeof(cmd.scan_description) - 1] = '\0';

    return cmd;
  }

  ScanCommand ScanCommandQueue::buildMS2(const PeakGroup& pg, int charge, const ScanConfig& scan_config, int priority, int parent_scan_id,
                                         const std::vector<int>* acquisition_set, char marker)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    ScanCommand cmd{};
    int id = nextTrackingIdInt_();
    cmd.scan_id = id;
    cmd.msn_level = 2;
    cmd.priority = priority;
    cmd.is_agc = 0;
    cmd.num_stages = 1;

    // Resolution and analyzer from the provided ScanConfig
    cmd.orbitrap_resolution = scan_config.resolution;
    std::strncpy(cmd.analyzer, scan_config.analyzer.c_str(), sizeof(cmd.analyzer) - 1);
    cmd.analyzer[sizeof(cmd.analyzer) - 1] = '\0';

    // Mass range from MS2 config (0 = unset, Thermo API inherits from method default)
    cmd.first_mass = scan_config.first_mass;
    cmd.last_mass = scan_config.last_mass;

    // Scan properties from the PASSED scan_config, like every other field in this function.
    // These two used to read config_.level(2).scans[0] directly, which silently overrode the
    // argument: FLASHIda.cpp loops over every level-2 scan config, so ms_settings.ms2[1..N]
    // acquired at ms2[0]'s AGC target and max IT -- and an exploration override of either key
    // was inert at level 2. buildMS3 and buildFollowUp never had this; buildMS2 was the outlier.
    // A ScanConfig fully determines its scan's instrument parameters (ADR-0009).
    // max_it is assigned after the notch block below: it is shared across the windows (ADR-0072).
    cmd.agc_target = scan_config.agc_target;

    // New scan parameters from MS2 config
    cmd.microscans = scan_config.microscans;
    cmd.rf_lens = scan_config.rf_lens;
    cmd.source_cid = scan_config.source_cid;
    cmd.source_cid_scaling = scan_config.source_cid_scaling;
    cmd.faims_enabled = config_.faims().enabled ? 1 : 0;
    std::strncpy(cmd.data_type, scan_config.data_type.c_str(), sizeof(cmd.data_type) - 1);
    cmd.data_type[sizeof(cmd.data_type) - 1] = '\0';
    std::strncpy(cmd.scan_rate, scan_config.scan_rate.c_str(), sizeof(cmd.scan_rate) - 1);
    cmd.scan_rate[sizeof(cmd.scan_rate) - 1] = '\0';

    // Isolation window from peak group m/z range
    applyIsolation_(cmd, pg, charge, config_.targeting().max_isolation_width);
    const double center_mz = cmd.stages[0].precursor_mz;

    // CE and activation from scan_config
    cmd.stages[0].collision_energy = static_cast<double>(scan_config.collision_energy);
    std::strncpy(cmd.stages[0].activation_type, scan_config.activation.c_str(),
                 sizeof(cmd.stages[0].activation_type) - 1);
    cmd.stages[0].activation_type[sizeof(cmd.stages[0].activation_type) - 1] = '\0';
    cmd.stages[0].reaction_time = scan_config.reaction_time;
    cmd.stages[0].reagent_max_it = scan_config.reagent_max_it;
    cmd.stages[0].reagent_agc_target = scan_config.reagent_agc_target;

    // Co-isolation notches: the other charge states of THIS SAME PeakGroup, when the acquisition mode
    // asks for them (ADR-0016). Geometry comes from getMzRange(z) per charge -- the same measured
    // window the anchor uses, never derived from theory.
    //
    // WHICH charges is the caller's decision, not this function's: @p acquisition_set is the set
    // admission recorded (anchor first, then the rest in charge_selection order, already gated,
    // authored-filtered, sibling-reduced and capped at max_charge_states). This walk is the one that
    // reaches the instrument, so it writes exactly that set. It used to re-run selectNotches here with
    // MAX_NOTCHES_PER_STAGE, so max_charge_states never reached the wire for an unrestricted row
    // (ADR-0059: the quant_multiplexed golden, cap 3, isolated ten charges) -- the wire disagreeing
    // with every record of itself, as an unfiltered authored set once did (acquired=16,13,10 logged
    // while the command carried all ten windows).
    //
    // With no set supplied (a direct caller with no admission behind it) the same policy is applied
    // here from config, so there is still exactly one ranking and one cap.
    if (config_.targeting().precursor_charges == ChargeAcquisitionMode::Multiplexed)
    {
      std::vector<NotchCandidate> notch_candidates = peakGroupNotchCandidates(pg, config_.targeting().max_isolation_width);
      std::vector<NotchCandidate> notches;
      if (acquisition_set != nullptr && !acquisition_set->empty())
      {
        notches = notchesFor_(notch_candidates, charge, *acquisition_set);
      }
      else
      {
        const int max_notches = maxAcquisitionSetSize(config_.targeting().max_charge_states) - 1;
        notches = selectNotches(notch_candidates, charge, config_.targeting().snr_threshold, config_.level(1).min_charge,
                                max_notches, config_.targeting().charge_selection, "MS2 z=" + std::to_string(charge));
      }
      writeNotchesForStage(cmd, 0, notches);
    }
    cmd.max_it = sharedMaxIt_(scan_config.max_it, cmd);

    // Scan description: {3-char ID}R{mass_kDa}k@{charge}  (adaptive-precision mass token)
    std::string id_str = encode(id);
    // `marker` is 'R' for an identification MS2 and 'Q' for the quantification scan (ADR-0038).
    // Both are built by this one function because they are the same KIND of command -- a rostered
    // MS2 of a selected precursor -- differing only in role, which is exactly what the marker says.
    writeMs2Description_(cmd, id_str, marker, pg.getMonoMass(), charge);

    // Precursor scoring data for diagnostic TSV output
    applyPrecursorScores_(cmd, pg, charge);
    cmd.pad2 = 0;   // hcd_energy is derived from stages[0] by syncEnergyMirrors_ below

    // Parent tracking ID. `> 0` is exactly right, but only because nextTrackingIdInt_ never issues
    // 0 -- it is the reserved "no parent / root" sentinel FLASHIda.cpp passes literally for a root
    // MS2. That reservation is the whole contract: while the counter DID issue 0, a survey holding
    // it produced MS2s with an empty parent_tracking_id, indistinguishable from having no parent.
    // The AGC prescan hid this by absorbing 0 on every fresh engine until ADR-0031 deleted it.
    //
    // buildMS3 and buildFollowUp encode their parent unconditionally, which reads as inconsistent
    // and is not: with 0 unreachable, every parent they are handed is a real id, so a guard there
    // could never fire. Do not "harmonise" by removing this one -- it is what keeps a root MS2's
    // parent empty rather than "!!!".
    if (parent_scan_id > 0)
    {
      std::string parent_enc = encode(parent_scan_id);
      std::strncpy(cmd.parent_scan_id, parent_enc.c_str(), 3);
      cmd.parent_scan_id[3] = '\0';
    }

    EventLine() << "[TRACK-CREATE] id=" << id_str
              << " ms_level=2"
              << " mz=" << center_mz
              << " z=" << charge
              << " mass=" << pg.getMonoMass();

    syncEnergyMirrors_(cmd);
    return cmd;
  }

  ScanCommandQueue::ComposedMS3 ScanCommandQueue::composeMS3(const ScanCommand& ms2_ctx, const ScanConfig& ms3_config,
                                          double frag_mz, int frag_charge, double iso_width, int parent_scan_id,
                                          char ion_type, int frag_index, int priority,
                                          const FragmentAnalysis::FragmentScores& frag_scores,
                                          const Ms2Params* stage0_params,
                                          const MS3FragmentMatcher::ProteoformContext& proto_ctx,
                                          const std::vector<NotchCandidate>* stage1_notches, char marker) const
  {
    // ADR-0079: composed WITHOUT a tracking id and without queue_mutex_ (a pure function of its arguments and the
    // config), so the W gate can read a candidate's cells exactly as scan_commands.tsv would print them before it
    // decides; assignMS3Id mints the id only for a command that is sent. scan_id stays 0 (never issued) and the
    // description's 3-character id prefix is a placeholder until then.
    ComposedMS3 out;
    ScanCommand& cmd = out.cmd;
    cmd = ScanCommand{};
    const int id = 0;
    // The wide MS3 fragment ProForma, stashed by assignMS3Id for the scan_commands.tsv ms3_proteoform column (drained
    // by takeMS3Proteoform).
    const std::string ms3_proteoform = MS3FragmentMatcher::fragmentProForma(
        config_.identification().proteinOr(proto_ctx.protein_sequence), proto_ctx, ion_type, frag_index);
    // ADR-0067: prefixed with the search's fixed modifications (ProForma global modifications; empty: none)
    if (!ms3_proteoform.empty()) out.ms3_proteoform = std::string(config_.identification().fixed_mods.proformaPrefix()) + ms3_proteoform;
    cmd.msn_level = 3;
    cmd.priority = priority;
    cmd.is_agc = 0;
    cmd.num_stages = 2;

    // Mass range from MS3 config (0 = unset, Thermo API inherits from method default)
    cmd.first_mass = ms3_config.first_mass;
    cmd.last_mass = ms3_config.last_mass;

    // max_it is assigned after stage 0's inherited notches below: it is shared across them (ADR-0072).
    cmd.agc_target = ms3_config.agc_target;
    cmd.orbitrap_resolution = ms3_config.resolution;
    std::strncpy(cmd.analyzer, ms3_config.analyzer.c_str(), sizeof(cmd.analyzer) - 1);
    cmd.analyzer[sizeof(cmd.analyzer) - 1] = '\0';

    // New scan parameters from MS3 config
    cmd.microscans = ms3_config.microscans;
    cmd.rf_lens = ms3_config.rf_lens;
    cmd.source_cid = ms3_config.source_cid;
    cmd.source_cid_scaling = ms3_config.source_cid_scaling;
    cmd.faims_enabled = config_.faims().enabled ? 1 : 0;
    std::strncpy(cmd.data_type, ms3_config.data_type.c_str(), sizeof(cmd.data_type) - 1);
    cmd.data_type[sizeof(cmd.data_type) - 1] = '\0';
    std::strncpy(cmd.scan_rate, ms3_config.scan_rate.c_str(), sizeof(cmd.scan_rate) - 1);
    cmd.scan_rate[sizeof(cmd.scan_rate) - 1] = '\0';

    // Parent tracking ID (mandatory param; caller passes the immediate parent, normally ms2_ctx.scan_id)
    std::string parent_enc = encode(parent_scan_id);
    std::strncpy(cmd.parent_scan_id, parent_enc.c_str(), 3);
    cmd.parent_scan_id[3] = '\0';

    // Stage 0: MS2 precursor (from MS2 context)
    cmd.stages[0] = ms2_ctx.stages[0];

    // Stage 0 override: if caller supplies per-ion optimised MS2 params, apply them now.
    // Precursor mz/isolation_width/charge_state are NOT overridden — those come from ms2_ctx
    // and describe the physical isolation window, which is fixed by the original MS2.
    if (stage0_params != nullptr)
    {
      cmd.stages[0].collision_energy = stage0_params->collision_energy;
      std::strncpy(cmd.stages[0].activation_type, stage0_params->activation_type.c_str(),
                   sizeof(cmd.stages[0].activation_type) - 1);
      cmd.stages[0].activation_type[sizeof(cmd.stages[0].activation_type) - 1] = '\0';
      cmd.stages[0].reaction_time = stage0_params->reaction_time;
    }

    // Stage 0's notches are INHERITED from the MS2 context, not re-selected (ADR-0016 decision 6):
    // if the MS2 co-isolated a charge set, the replay that regenerates the fragment must isolate the
    // same set, or it produces a fraction of the fragment signal the MS3 then tries to work with.
    // No SNR gate and no re-ranking here -- these already passed both when the MS2 was built, and
    // re-doing either would need the MS1 PeakGroup, which this builder does not have.
    //
    // Stage 0 and stage 1 own DISJOINT notch blocks, so this can never starve the fragment stage and
    // write order does not matter. It used to: both stages drew from one pool of
    // MAX_ISOLATION_STAGES - num_stages == 8 slots, stage 0 was written first and took all of them
    // whenever the parent MS2 was a full multiplex, and stage 1 -- the whole point of an MS3 -- was
    // left with zero (observed as notches/stage=[8,0] in the multiplexed_ms2 golden mode).
    {
      auto inherited_range = notchesForStage(ms2_ctx, 0);
      if (inherited_range.second > 0)
      {
        std::vector<NotchCandidate> inherited;
        inherited.reserve(inherited_range.second);
        for (int i = 0; i < inherited_range.second; ++i)
          inherited.push_back({inherited_range.first[i].charge_state,
                               inherited_range.first[i].precursor_mz,
                               inherited_range.first[i].isolation_width, 0.0, 0.0});
        writeNotchesForStage(cmd, 0, inherited);
      }
    }
    // The replay of the precursor fills once per stage-0 window; stage 1's notches below are one fill.
    cmd.max_it = sharedMaxIt_(ms3_config.max_it, cmd);

    // Stage 1: Fragment target
    cmd.stages[1].precursor_mz = frag_mz;
    cmd.stages[1].isolation_width = std::max(iso_width, 2.0);
    cmd.stages[1].charge_state = frag_charge;
    cmd.stages[1].collision_energy = static_cast<double>(ms3_config.collision_energy);
    std::strncpy(cmd.stages[1].activation_type, ms3_config.activation.c_str(), sizeof(cmd.stages[1].activation_type) - 1);
    cmd.stages[1].activation_type[sizeof(cmd.stages[1].activation_type) - 1] = '\0';
    cmd.stages[1].reaction_time = ms3_config.reaction_time;
    cmd.stages[1].reagent_max_it = ms3_config.reagent_max_it;
    cmd.stages[1].reagent_agc_target = ms3_config.reagent_agc_target;

    // Stage 1's notches: the other charge states of this fragment, chosen by the tracker, which has
    // already gated and ranked them. This stage's own MAX_NOTCHES_PER_STAGE block, independent of
    // stage 0's, so truncation here means the tracker handed over more than a 10-plex -- which its
    // own selectNotches clamp should have prevented. Report it rather than trimming in silence.
    if (stage1_notches != nullptr && !stage1_notches->empty())
    {
      const int wrote = writeNotchesForStage(cmd, 1, *stage1_notches);
      if (wrote < static_cast<int>(stage1_notches->size()))
        EventLine() << "[NOTCH-CLAMP] MS3 stage1 kept=" << wrote
                  << " dropped=" << (static_cast<int>(stage1_notches->size()) - wrote)
                  << " (over this stage's own cap of " << MAX_NOTCHES_PER_STAGE << ")";
    }

    // Description: {3-char ID}R{frag_mass_kDa}k@{frag_charge}[{ion_type}{frag_index}]  (adaptive-precision)
    std::string id_str = encode(id);
    double frag_mass_kda = frag_mz * frag_charge / 1000.0;
    if (ion_type != '\0' && frag_index > 0)
    {
      std::string mass_tok = formatMassToken(frag_mass_kda, frag_charge, ion_type, frag_index);
      std::snprintf(cmd.scan_description, 16, "%s%c%s@%d%c%d",
                    id_str.c_str(), marker, mass_tok.c_str(), frag_charge, ion_type, frag_index);
    }
    else
    {
      std::string mass_tok = formatMassToken(frag_mass_kda, frag_charge, '\0', 0);
      std::snprintf(cmd.scan_description, 16, "%s%c%s@%d",
                    id_str.c_str(), marker, mass_tok.c_str(), frag_charge);
    }

    // 2-stage scoring for the MS3 commands row: stage-0 = the MS2 precursor (carried from ms2_ctx),
    // stage-1 = the selected fragment precursor (frag_scores, re-computed from its PeakGroup).
    cmd.qscore               = ms2_ctx.qscore;               cmd.qscore_s1               = frag_scores.qscore;
    cmd.mono_mass            = ms2_ctx.mono_mass;            cmd.mono_mass_s1            = frag_scores.mono_mass;
    cmd.charge_cos           = ms2_ctx.charge_cos;           cmd.charge_cos_s1           = frag_scores.charge_cos;
    cmd.charge_snr           = ms2_ctx.charge_snr;           cmd.charge_snr_s1           = frag_scores.charge_snr;
    cmd.iso_cos              = ms2_ctx.iso_cos;              cmd.iso_cos_s1              = frag_scores.iso_cos;
    cmd.snr                  = ms2_ctx.snr;                  cmd.snr_s1                  = frag_scores.snr;
    cmd.charge_score         = ms2_ctx.charge_score;         cmd.charge_score_s1         = frag_scores.charge_score;
    cmd.ppm_error            = ms2_ctx.ppm_error;            cmd.ppm_error_s1            = frag_scores.ppm_error;
    cmd.precursor_intensity  = ms2_ctx.precursor_intensity;  cmd.precursor_intensity_s1  = frag_scores.precursor_intensity;
    cmd.peakgroup_intensity  = ms2_ctx.peakgroup_intensity;  cmd.peakgroup_intensity_s1  = frag_scores.peakgroup_intensity;
    // hcd_energy / hcd_energy_s1 are derived from stages[0]/stages[1] below. Copying
    // ms2_ctx.hcd_energy here was the stale-mirror bug: the stage0_params override above
    // refreshes stages[0].collision_energy but left this pointing at the MS2's energy.

    syncEnergyMirrors_(cmd);
    return out;
  }

  int ScanCommandQueue::assignMS3Id(ComposedMS3& composed)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    ScanCommand& cmd = composed.cmd;
    const int id = nextTrackingIdInt_();
    cmd.scan_id = id;
    // The description was composed with a 3-character placeholder id: every MS3 description starts with encode(id).
    const std::string id_str = encode(id);
    std::memcpy(cmd.scan_description, id_str.data(), 3);
    // Inline write: queue_mutex_ is held and is non-recursive.
    if (!composed.ms3_proteoform.empty()) ms3_cmd_proteoform_[id] = composed.ms3_proteoform;
    EventLine() << "[TRACK-CREATE] id=" << id_str
              << " ms_level=3"
              << " frag_mz=" << cmd.stages[1].precursor_mz;
    return id;
  }

  ScanCommand ScanCommandQueue::buildMS3(const ScanCommand& ms2_ctx, const ScanConfig& ms3_config,
                                          double frag_mz, int frag_charge, double iso_width, int parent_scan_id,
                                          char ion_type, int frag_index, int priority,
                                          const FragmentAnalysis::FragmentScores& frag_scores,
                                          const Ms2Params* stage0_params,
                                          const MS3FragmentMatcher::ProteoformContext& proto_ctx,
                                          const std::vector<NotchCandidate>* stage1_notches, char marker)
  {
    ComposedMS3 composed = composeMS3(ms2_ctx, ms3_config, frag_mz, frag_charge, iso_width, parent_scan_id, ion_type, frag_index, priority, frag_scores, stage0_params, proto_ctx, stage1_notches, marker);
    assignMS3Id(composed);
    return composed.cmd;
  }

  ScanCommand ScanCommandQueue::buildFollowUp(const ScanCommand& ctx,
      const ScanConfig& follow_up_config, char suffix, int priority)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    ScanCommand cmd = ctx;
    cmd.scan_id = nextTrackingIdInt_();
    cmd.priority = priority;

    // Follow-up's logical parent is the triggering MS2 (ctx) itself, not the grandparent MS1 that
    // ctx.parent_scan_id points to (#8). Mirror buildMS3 and encode ctx's own scan_id as the parent.
    std::string parent_enc = encode(ctx.scan_id);
    std::strncpy(cmd.parent_scan_id, parent_enc.c_str(), 3);
    cmd.parent_scan_id[3] = '\0';

    // A ScanConfig fully determines the scan's instrument parameters (ADR-0009), so EVERY one of
    // them comes from follow_up_config below. `cmd = ctx` above is deliberate and must stay: it
    // carries what makes this a follow-up *of that precursor* -- the targeting (mono_mass,
    // precursor_mz, isolation_width, charge_state), the precursor scoring fields, and faims_cv.
    // Rebuilding from ScanCommand{} instead would zero faims_cv, so the follow-up would be acquired
    // at a different compensation voltage and sample a different ion population entirely.
    std::strncpy(cmd.analyzer, follow_up_config.analyzer.c_str(), sizeof(cmd.analyzer) - 1);
    cmd.analyzer[sizeof(cmd.analyzer) - 1] = '\0';
    cmd.orbitrap_resolution = follow_up_config.resolution;
    cmd.agc_target = follow_up_config.agc_target;
    // The follow-up's own budget over the windows it inherited with `cmd = ctx` (ADR-0072). From the
    // config, never from ctx.max_it: that is already ctx's share.
    cmd.max_it = sharedMaxIt_(follow_up_config.max_it, cmd);
    cmd.first_mass = follow_up_config.first_mass;
    cmd.last_mass = follow_up_config.last_mass;
    cmd.microscans = follow_up_config.microscans;
    cmd.rf_lens = follow_up_config.rf_lens;
    cmd.source_cid = follow_up_config.source_cid;
    cmd.source_cid_scaling = follow_up_config.source_cid_scaling;
    cmd.faims_enabled = config_.faims().enabled ? 1 : 0;
    std::strncpy(cmd.data_type, follow_up_config.data_type.c_str(), sizeof(cmd.data_type) - 1);
    cmd.data_type[sizeof(cmd.data_type) - 1] = '\0';
    std::strncpy(cmd.scan_rate, follow_up_config.scan_rate.c_str(), sizeof(cmd.scan_rate) - 1);
    cmd.scan_rate[sizeof(cmd.scan_rate) - 1] = '\0';
    // hcd_energy is derived from stages[0] by syncEnergyMirrors_ below; the ctx copy this started from no longer
    // leaks through, since stages[0].collision_energy below is the follow-up's own energy.

    cmd.stages[0].collision_energy = static_cast<double>(follow_up_config.collision_energy);
    std::strncpy(cmd.stages[0].activation_type, follow_up_config.activation.c_str(),
                 sizeof(cmd.stages[0].activation_type) - 1);
    cmd.stages[0].activation_type[sizeof(cmd.stages[0].activation_type) - 1] = '\0';
    // Activation-coupled parameters MUST travel with the activation being overridden above.
    // Leaving them inherited is how an HCD follow-up ended up carrying the parent ETD's ion-ion
    // reaction settings (reaction_time/reagent_*), which reached the instrument via ScanFactory.
    cmd.stages[0].reaction_time = follow_up_config.reaction_time;
    cmd.stages[0].reagent_max_it = follow_up_config.reagent_max_it;
    cmd.stages[0].reagent_agc_target = follow_up_config.reagent_agc_target;

    std::string id_str = encode(cmd.scan_id);
    std::string mass_tok = formatMassToken(cmd.mono_mass / 1000.0, cmd.stages[0].charge_state, '\0', 0);
    std::snprintf(cmd.scan_description, 16, "%s%c%s@%d",
                  id_str.c_str(), suffix, mass_tok.c_str(), cmd.stages[0].charge_state);

    EventLine() << "[TRACK-CREATE] id=" << id_str
              << " ms_level=2 type=followup_" << suffix;

    syncEnergyMirrors_(cmd);
    return cmd;
  }

  // --- Queue operations ---

  void ScanCommandQueue::push(ScanCommand cmd)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    push_(cmd);
  }

  void ScanCommandQueue::pushAll(const std::vector<ScanCommand>& cmds)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    for (const ScanCommand& c : cmds) push_(c);
  }

  void ScanCommandQueue::push_(ScanCommand cmd)
  {
    // Backstop only -- the builders already did this at construction, which is what makes the
    // value correct for every reader rather than just for the queue (see syncEnergyMirrors_).
    // Same helper on the same input, so it cannot disagree with them; it exists so a future
    // command that reaches the queue without going through a builder still holds the invariant.
    syncEnergyMirrors_(cmd);

    // Causal invariant of survey re-planning: a command is only ever derived from one that went out. A parent
    // still registered in the plan registry was never dequeued, so its child could survive the parent's drop.
    const char* const parent_begin = cmd.parent_scan_id;
    const std::string parent(parent_begin, std::find(parent_begin, parent_begin + sizeof(cmd.parent_scan_id), '\0'));
    if (!parent.empty() && unit_of_.count(decode(parent)) > 0)
    {
      EventLine(EventLevel::Warn) << "[REPLAN-INVARIANT] child=" << encode(cmd.scan_id) << " parent=" << parent;
    }

    cmd.enqueue_timestamp_ms = static_cast<uint64_t>(
      std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count());
    int p = std::clamp(cmd.priority, 0, 3);
    queues_[p].push_back(cmd);
  }

  std::optional<ScanCommand> ScanCommandQueue::dequeue()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    return dequeue_();
  }

  std::optional<ScanCommand> ScanCommandQueue::dequeue_()
  {
    for (int p = 0; p < 4; ++p)
    {
      while (!queues_[p].empty())
      {
        ScanCommand cmd = queues_[p].front();
        // ADR-0082: a gated MS3 is decided here, at the head, before it is registered pending or commits anything. A
        // refused one has left the queue (with its sweep's other variants): take the next head.
        if (send_gate_ != nullptr && cmd.msn_level == 3 && !ms3_gate_plans_.empty() && !gateMs3_(cmd)) continue;
        queues_[p].pop_front();
        cmd.dequeue_timestamp_ms = static_cast<uint64_t>(
          std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now().time_since_epoch()).count());
        registerPending_(cmd);

        // Commit at dequeue: the first command of a unit to go out commits its species, and each command
        // commits the stamps of every charge it isolates (a multiplexed one: its notches too). Both move to the
        // inbox the analysis thread folds, in commit order.
        auto u = unit_of_.find(cmd.scan_id);
        if (u != unit_of_.end())
        {
          const int unit_id = u->second;
          PlanUnit& unit = units_.at(unit_id);
          if (!unit.committed)
          {
            unit.committed = true;
            for (const auto& s : unit.stamps.species_level)
            {
              inbox_.push_back(s);
              committed_since_fold_.push_back(s);
            }
          }
          for (const int z : isolatedCharges(cmd))
          {
            auto pc = unit.stamps.per_charge.find(z);
            if (pc != unit.stamps.per_charge.end())
            {
              for (const auto& s : pc->second)
              {
                inbox_.push_back(s);
                committed_since_fold_.push_back(s);
              }
              unit.stamps.per_charge.erase(pc);
            }
            unit.sent_charges.push_back(z);
          }
          unit_of_.erase(u);
          if (--unit.commands_left == 0) units_.erase(unit_id);
        }
        adjustable_.erase(cmd.scan_id);
        rescue_.erase(cmd.scan_id);   // ADR-0068: a sent rescue goes out as decided; no close-out withdraws it now
        commitMs3_(cmd.scan_id);   // ADR-0066: a registered MS3 commits its fragment (a miss when the registry is empty)
        return cmd;
      }
    }
    return std::nullopt;
  }

  void ScanCommandQueue::forgetQueued_(int scan_id)
  {
    ms3_gate_plans_.erase(scan_id);   // ADR-0082: a gated MS3 that leaves the queue unsent (expired, cancelled)
    adjustable_.erase(scan_id);
    rescue_.erase(scan_id);
    decision_info_.erase(scan_id);
    auto u = unit_of_.find(scan_id);
    if (u == unit_of_.end()) return;
    auto it = units_.find(u->second);
    unit_of_.erase(u);
    if (it != units_.end() && --it->second.commands_left == 0) units_.erase(it); // an uncommitted unit's stamps go with it
  }

  std::vector<int> ScanCommandQueue::isolatedCharges(const ScanCommand& cmd)
  {
    std::vector<int> zs;
    if (cmd.num_stages <= 0) return zs;
    zs.push_back(std::abs(cmd.stages[0].charge_state));
    const auto [notches, count] = notchesForStage(cmd, 0);
    for (int j = 0; j < count; ++j) zs.push_back(std::abs(notches[j].charge_state));
    return zs;
  }

  std::optional<ScanCommand> ScanCommandQueue::pushAndDequeue(ScanCommand cmd)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    push_(cmd);
    // Cannot be nullopt: push_ clamps into [0,3] and we hold the lock across both, so the queue we
    // just wrote to is still non-empty here. That is the whole point -- see the header.
    return dequeue_();
  }

  void ScanCommandQueue::registerPending(const ScanCommand& cmd)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    registerPending_(cmd);
  }

  void ScanCommandQueue::registerPending_(const ScanCommand& cmd)
  {
    pending_scan_map_[cmd.scan_id] = PendingEntry{cmd, ++pending_registrations_};

    // The MAX_IN_FLIGHT bound (see the header). Swept in batches rather than per registration: the
    // sweep walks the whole map, and once per IN_FLIGHT_SWEEP_EVERY registrations keeps that cost
    // negligible while still bounding the map. Under the lock the caller already holds, so a sweep
    // cannot race a resolvePending for the same id.
    if (pending_registrations_ % IN_FLIGHT_SWEEP_EVERY != 0) return;
    for (auto it = pending_scan_map_.begin(); it != pending_scan_map_.end();)
    {
      const uint64_t sent_since = pending_registrations_ - it->second.registration;
      if (sent_since <= MAX_IN_FLIGHT)
      {
        ++it;
        continue;
      }
      EventLine() << "[TRACK-LOST] id=" << encode(it->first)
                << " ms_level=" << it->second.cmd.msn_level
                << " sent_since=" << sent_since
                << " (no result came back; the engine stops waiting for it)";
      ms3_cmd_proteoform_.erase(it->first);  // drop any stashed MS3 proteoform (no-op once dequeued)
      it = pending_scan_map_.erase(it);
    }
  }

  std::optional<ScanCommand> ScanCommandQueue::resolvePending(int id)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto it = pending_scan_map_.find(id);
    if (it == pending_scan_map_.end())
      return std::nullopt;
    ScanCommand cmd = it->second.cmd;
    pending_scan_map_.erase(it);
    return cmd;
  }

  void ScanCommandQueue::cleanupExpired()
  {
    if (!config_.scheduling().timeout_enabled)
      return;

    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto now_ms = static_cast<uint64_t>(
      std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now().time_since_epoch()).count());
    std::vector<int> expired_ms3;   // ADR-0066: registered MS3s among the expired

    for (int p = 0; p < 4; ++p)
    {
      auto it = queues_[p].begin();
      while (it != queues_[p].end())
      {
        if (it->enqueue_timestamp_ms > 0 &&
            (now_ms - it->enqueue_timestamp_ms) > static_cast<uint64_t>(config_.scheduling().timeout_ms))
        {
          std::string id_str = encode(it->scan_id);
          EventLine() << "[TRACK-EXPIRE] id=" << id_str
                    << " age_ms=" << (now_ms - it->enqueue_timestamp_ms)
                    << " ms_level=" << it->msn_level;
          ms3_cmd_proteoform_.erase(it->scan_id);  // drop any stashed MS3 proteoform (no-op for non-MS3)
          forgetQueued_(it->scan_id);              // never acquired: leaves the plan registry (no-op if unregistered)
          if (ms3_item_of_.count(it->scan_id) > 0) expired_ms3.push_back(it->scan_id);
          it = queues_[p].erase(it);
        }
        else
        {
          ++it;
        }
      }
    }

    // ADR-0066: an expired registered MS3 whose item never went out withdraws the WHOLE item (an exploration group's
    // other variants too) into the inbox the analysis thread undoes. A committed item's expired variant only leaves
    // the registry (a committed group is not undone here, as without the registry).
    for (const int id : expired_ms3)
    {
      auto m = ms3_item_of_.find(id);
      if (m == ms3_item_of_.end()) continue;   // already taken with its item
      const auto [eid, iid] = m->second;
      ms3_item_of_.erase(m);
      auto e = ms3_entries_.find(eid);
      if (e == ms3_entries_.end()) continue;
      auto item = e->second.items.find(iid);
      if (item == e->second.items.end()) continue;
      if (item->second.committed)
      {
        if (--item->second.commands_left <= 0) e->second.items.erase(item);
        continue;
      }
      std::set<int> rest;
      for (const auto& c : item->second.commands)
        if (c.scan_id != id) rest.insert(c.scan_id);
      removeQueuedMs3_(rest);
      ms3_expired_inbox_.push_back(std::move(item->second));
      ms3_expired_entries_.insert(eid);
      e->second.items.erase(item);
    }
  }

  std::string ScanCommandQueue::peekMS3Proteoform(int scan_id) const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto it = ms3_cmd_proteoform_.find(scan_id);
    return it == ms3_cmd_proteoform_.end() ? std::string() : it->second;
  }

  std::string ScanCommandQueue::takeMS3Proteoform(int scan_id)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto it = ms3_cmd_proteoform_.find(scan_id);
    if (it == ms3_cmd_proteoform_.end()) return std::string();
    std::string pf = std::move(it->second);
    ms3_cmd_proteoform_.erase(it);
    return pf;
  }

  // --- Survey re-planning: the plan registry ---

  namespace
  {
    /// FAIMS CVs are authored values copied, never computed, so equality is exact up to representation.
    bool sameCv(double a, double b)
    {
      return std::abs(a - b) < 1e-6;
    }

    /// The admission key of a unit's anchor (its first command), as selection keyed the species: the nominal mass,
    /// the integer centre m/z buildMS2 isolated, the anchor charge, the score selection recorded (the unit's own
    /// MassQscore stamp, else the command's qscore) and whether an authored charge set governs it.
    UnitAdmissionKey anchorKey(const PlanUnit& u)
    {
      const ScanCommand& a = u.commands.front();
      UnitAdmissionKey k;
      k.nominal_mass = u.nominal_mass;
      k.anchor_charge = a.num_stages > 0 ? std::abs(a.stages[0].charge_state) : 0;
      k.integer_mz = static_cast<int>(std::round(a.stages[0].precursor_mz));
      k.score = a.qscore;
      for (const auto& s : u.stamps.species_level)
      {
        if (s.kind == MemoryStamp::Kind::MassQscore) k.score = s.value;
      }
      for (const auto& [z, stamps] : u.stamps.per_charge)
      {
        for (const auto& s : stamps)
        {
          if (s.kind == MemoryStamp::Kind::AuthoredAcquired) k.has_authored = true;
        }
      }
      return k;
    }
  } // namespace

  void ScanCommandQueue::dropUnits_(const std::set<int>& leaving, ReplanResult& r)
  {
    if (leaving.empty()) return;
    for (int p = 0; p < 4; ++p)
    {
      auto it = queues_[p].begin();
      while (it != queues_[p].end())
      {
        auto u = unit_of_.find(it->scan_id);
        if (u != unit_of_.end() && leaving.count(u->second) > 0)
        {
          r.dropped_scan_ids.push_back(it->scan_id);
          decision_info_.erase(it->scan_id);
          ms3_cmd_proteoform_.erase(it->scan_id);
          unit_of_.erase(u);
          it = queues_[p].erase(it);
        }
        else
        {
          ++it;
        }
      }
    }
    for (int id : leaving) units_.erase(id); // an uncommitted unit's stamps go with it: never acquired, never excluded
  }

  int ScanCommandQueue::findMs3Entry_(const Ms3ProteoformKey& key) const
  {
    int best = -1;
    double best_diff = 0.0;
    for (const auto& [id, e] : ms3_entries_)   // ascending id: a tie keeps the lowest
    {
      if (!sameProteoform(e.key, key, config_.level(1).tolerance_ppm)) continue;
      const double diff = std::abs(e.key.commanded_mass - key.commanded_mass);
      if (best < 0 || diff < best_diff)
      {
        best = id;
        best_diff = diff;
      }
    }
    return best;
  }

  void ScanCommandQueue::removeQueuedMs3_(const std::set<int>& ids)
  {
    if (ids.empty()) return;
    for (int p = 0; p < 4; ++p)
    {
      auto it = queues_[p].begin();
      while (it != queues_[p].end())
      {
        if (ids.count(it->scan_id) > 0) it = queues_[p].erase(it);
        else ++it;
      }
    }
    for (const int id : ids)
    {
      ms3_item_of_.erase(id);
      ms3_cmd_proteoform_.erase(id);
      ms3_gate_plans_.erase(id);   // ADR-0082
    }
  }

  void ScanCommandQueue::commitMs3_(int scan_id)
  {
    if (ms3_item_of_.empty()) return;
    auto m = ms3_item_of_.find(scan_id);
    if (m == ms3_item_of_.end()) return;
    const auto [eid, iid] = m->second;
    ms3_item_of_.erase(m);
    auto e = ms3_entries_.find(eid);
    if (e == ms3_entries_.end()) return;
    auto item = e->second.items.find(iid);
    if (item == e->second.items.end()) return;
    Ms3PlanItem& it = item->second;
    if (!it.committed)
    {
      it.committed = true;
      ++e->second.generation;
      auto& by_charge = e->second.sent[it.cleavage];
      for (const auto& [z, intensity] : it.charges)
      {
        auto zt = by_charge.find(z);
        if (zt == by_charge.end()) by_charge[z] = intensity;
        else zt->second = std::max(zt->second, intensity);
      }
      e->second.commit_log.push_back({e->second.generation, it.cleavage});
      e->second.committed_owner_nominals.insert({it.owner_precursor_id, it.nominal});
    }
    if (--it.commands_left <= 0) e->second.items.erase(item);
  }

  // --- The MS3 send gate (ADR-0082) ---

  void ScanCommandQueue::registerMs3Gate(int scan_id, Ms3GatePlan plan)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    if (send_gate_ == nullptr) return;
    auto c = gate_plan_count_.find(plan.parent_id);
    if (c == gate_plan_count_.end())
    {
      c = gate_plan_count_.emplace(plan.parent_id, 0).first;
      gate_plan_order_.push_back(plan.parent_id);
      // Bounded: a parent's MS3 are all planned within one dispatch, long before 20,000 later parents.
      while (gate_plan_order_.size() > 20000)
      {
        gate_plan_count_.erase(gate_plan_order_.front());
        gate_plan_order_.pop_front();
      }
      c = gate_plan_count_.find(plan.parent_id);
    }
    plan.plan_pos = ++c->second;
    ms3_gate_plans_[scan_id] = std::move(plan);
  }

  std::vector<Ms3GateRecord> ScanCommandQueue::takeMs3GateRecords()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    std::vector<Ms3GateRecord> out;
    out.swap(gate_records_);
    return out;
  }

  std::vector<Ms3Refused> ScanCommandQueue::takeMs3Refused()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    std::vector<Ms3Refused> out;
    out.swap(ms3_refused_inbox_);
    return out;
  }

  bool ScanCommandQueue::gateMs3_(ScanCommand& cmd)
  {
    auto g = ms3_gate_plans_.find(cmd.scan_id);
    if (g == ms3_gate_plans_.end()) return true;   // not gated: a Q MS3, a sweep's production MS3, a test's command
    Ms3GateRecord rec;
    rec.plan = std::move(g->second);
    ms3_gate_plans_.erase(g);
    rec.cmd = cmd;
    rec.model_sha8 = send_gate_->modelSha8();
    const std::vector<double>& thresholds = send_gate_->thresholds();
    rec.list_length = static_cast<int>(thresholds.size());

    // The unit the list counts (d.4): the proteoform's registry entry under per_proteoform, else the precursor id.
    int* sent_count = nullptr;
    const auto m = ms3_item_of_.find(cmd.scan_id);
    if (m != ms3_item_of_.end())
    {
      auto e = ms3_entries_.find(m->second.first);
      if (e != ms3_entries_.end())
      {
        rec.unit_kind = "proteoform";
        rec.unit = e->first;
        sent_count = &e->second.gate_sent;
      }
    }
    if (sent_count == nullptr)
    {
      rec.unit_kind = "precursor";
      rec.unit = rec.plan.precursor_id;
      sent_count = &gate_sent_by_precursor_[rec.plan.precursor_id];
    }

    // The 42 inputs and W at this dequeue, every variant of a sweep with its own (the gate's leaf mutex, under ours).
    rec.eval = send_gate_->evaluate(rec.plan, cmd.scan_id);

    if (rec.plan.sweep_group_id > 0 && rec.plan.sweep_head_sent)
    {
      // A later variant of a sweep whose first variant was sent: it follows (d.6), and does not count again.
      rec.decision = "decided_by_sweep_head";
      rec.sent = true;
      rec.sent_before = rec.plan.sweep_sent_before;
      rec.threshold = rec.plan.sweep_threshold;
    }
    else
    {
      rec.sent_before = *sent_count;
      rec.threshold = (*sent_count >= 0 && static_cast<size_t>(*sent_count) < thresholds.size())
                          ? thresholds[static_cast<size_t>(*sent_count)]
                          : std::numeric_limits<double>::quiet_NaN();
      const Ms3SendDecision d = Ms3SendGate::decide(rec.eval.w_live, thresholds, *sent_count);
      rec.decision = ms3SendDecisionName(d);
      rec.sent = (d == Ms3SendDecision::Sent);
      if (rec.sent)
      {
        ++*sent_count;   // only a sent MS3 counts; a sweep counts once, at its first variant
        if (rec.plan.sweep_group_id > 0)
          for (auto& [id, other] : ms3_gate_plans_)
            if (other.sweep_group_id == rec.plan.sweep_group_id)
            {
              other.sweep_head_sent = true;
              other.sweep_threshold = rec.threshold;
              other.sweep_sent_before = rec.sent_before;
            }
      }
    }

    const bool sent = rec.sent;
    const double w_live = rec.eval.w_live;
    const double w_static = rec.eval.w_static;
    const int sweep = rec.plan.sweep_group_id;
    gate_records_.push_back(std::move(rec));
    if (sent)
    {
      cmd.witness_probability = w_live;   // scan_commands.tsv's witness_probability: the W_live that sent it
      // d.9: its static W waits for its outcome (every sent variant of a sweep with its own, as in the replay).
      send_gate_->onSent(cmd.scan_id, w_static, sweep);
      return true;
    }
    refuseMs3_(cmd.scan_id, sweep);
    return false;
  }

  void ScanCommandQueue::refuseMs3_(int scan_id, int sweep_group_id)
  {
    std::set<int> ids{scan_id};
    if (sweep_group_id > 0)
      for (const auto& [id, plan] : ms3_gate_plans_)
        if (plan.sweep_group_id == sweep_group_id) ids.insert(id);

    // Governed (ADR-0066): the refused MS3's item goes the way of an expired one -- the whole unsent item (a sweep's
    // variants are one item) leaves the queue into the inbox the analysis thread undoes (its cleavage slot and 2x stamp).
    const auto m = ms3_item_of_.find(scan_id);
    if (m != ms3_item_of_.end())
    {
      const auto [eid, iid] = m->second;
      auto e = ms3_entries_.find(eid);
      if (e != ms3_entries_.end())
      {
        auto item = e->second.items.find(iid);
        if (item != e->second.items.end())
        {
          if (!item->second.committed)
          {
            for (const auto& c : item->second.commands) ids.insert(c.scan_id);
            removeQueuedMs3_(ids);
            ms3_expired_inbox_.push_back(std::move(item->second));
            ms3_expired_entries_.insert(eid);
            e->second.items.erase(item);
            return;
          }
          // A committed item cannot reach here (a sweep's later variants follow its sent head); for safety only its
          // queued commands leave, as an expired variant of a committed item does.
          int leaving = 0;
          for (const int id : ids)
          {
            const auto q = ms3_item_of_.find(id);
            if (q != ms3_item_of_.end() && q->second == std::make_pair(eid, iid)) ++leaving;
          }
          item->second.commands_left -= leaving;
          if (item->second.commands_left <= 0) e->second.items.erase(item);
        }
      }
      removeQueuedMs3_(ids);
      return;
    }

    // Ungoverned: the analysis thread forgets the ids and drops the sweep's Exploration group (d.6).
    removeQueuedMs3_(ids);
    Ms3Refused r;
    r.scan_ids.assign(ids.begin(), ids.end());
    r.sweep_group_id = sweep_group_id;
    ms3_refused_inbox_.push_back(std::move(r));
  }

  Ms3RegistrySnapshot ScanCommandQueue::ms3Snapshot(const Ms3ProteoformKey& key) const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    Ms3RegistrySnapshot snap;
    const int eid = findMs3Entry_(key);
    if (eid < 0) return snap;
    const Ms3Entry& e = ms3_entries_.at(eid);
    snap.found = true;
    snap.generation = e.generation;
    snap.sent = e.sent;
    return snap;
  }

  Ms3ReplanResult ScanCommandQueue::replaceMs3Plan(const Ms3ProteoformKey& key, std::vector<Ms3PlanItem> items,
                                                   uint64_t snapshot_generation, int max_targets)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    Ms3ReplanResult r;
    int eid = findMs3Entry_(key);
    if (eid < 0)
    {
      eid = ++ms3_entry_counter_;
      ms3_entries_[eid].key = key;
    }
    Ms3Entry& e = ms3_entries_.at(eid);
    r.entry_id = eid;
    for (const auto& [g, c] : e.commit_log)
      if (g > snapshot_generation) r.committed_in_gap.push_back(c);

    // 1. Withdraw the previous plan's items that never went out (queued commands only).
    std::set<int> out;
    for (auto it = e.items.begin(); it != e.items.end();)
    {
      if (it->second.committed)
      {
        ++it;
        continue;
      }
      for (const auto& c : it->second.commands)
      {
        out.insert(c.scan_id);
        r.withdrawn_scan_ids.push_back(c.scan_id);
      }
      r.withdrawn.push_back(std::move(it->second));
      it = e.items.erase(it);
    }
    removeQueuedMs3_(out);

    // 2. Insert the new plan, re-checked against what is sent NOW and the per-run cleavage cap.
    Ms3RegistrySnapshot current;
    current.found = true;
    current.generation = e.generation;
    current.sent = e.sent;
    std::set<Ms3Cleavage> cleavages;
    for (const auto& kv : e.sent) cleavages.insert(kv.first);
    for (auto& item : items)
    {
      bool ok = !item.commands.empty();
      for (const auto& [z, intensity] : item.charges)
        ok = ok && ms3Admits(current, item.cleavage, z, intensity);
      if (ok && cleavages.count(item.cleavage) == 0 && static_cast<int>(cleavages.size()) >= max_targets) ok = false;
      if (!ok)
      {
        for (const auto& c : item.commands)
        {
          r.reconciled_scan_ids.push_back(c.scan_id);
          ms3_cmd_proteoform_.erase(c.scan_id);   // buildMS3 stashed it at build time
          ms3_gate_plans_.erase(c.scan_id);       // ADR-0082: registered at planning, never pushed
        }
        r.reconciled.push_back(std::move(item));
        continue;
      }
      cleavages.insert(item.cleavage);
      const int iid = ++ms3_item_counter_;
      item.committed = false;
      item.commands_left = static_cast<int>(item.commands.size());
      for (const auto& c : item.commands)
      {
        push_(c);
        ms3_item_of_[c.scan_id] = {eid, iid};
        r.inserted_scan_ids.push_back(c.scan_id);
      }
      e.items[iid] = std::move(item);
    }
    r.committed_owner_nominals = e.committed_owner_nominals;
    return r;
  }

  Ms3Expired ScanCommandQueue::takeMs3Expired()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    Ms3Expired out;
    out.items.swap(ms3_expired_inbox_);
    // The entries' committed nominals NOW, not at expiry: a sibling that went out since still keeps the stamp.
    for (const int eid : ms3_expired_entries_)
    {
      const auto e = ms3_entries_.find(eid);
      if (e != ms3_entries_.end())
        out.committed_owner_nominals.insert(e->second.committed_owner_nominals.begin(), e->second.committed_owner_nominals.end());
    }
    ms3_expired_entries_.clear();
    return out;
  }

  ReplanResult ScanCommandQueue::closeOut(int nominal_mass, const std::vector<MemoryStamp>& stamps)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    ReplanResult r;
    for (const auto& s : stamps)
    {
      inbox_.push_back(s);
      committed_since_fold_.push_back(s);
    }
    std::set<int> leaving;
    for (const auto& [id, u] : units_)
    {
      if (u.nominal_mass != nominal_mass) continue;   // every CV: the species is closed out wherever it waits
      if (u.committed)
      {
        ++r.kept;
        continue;
      }
      leaving.insert(id);
      r.dropped_quant_groups.insert(r.dropped_quant_groups.end(), u.quant_group_ids.begin(), u.quant_group_ids.end());
      r.dropped_sweep_groups.insert(r.dropped_sweep_groups.end(), u.sweep_group_ids.begin(), u.sweep_group_ids.end());
    }
    dropUnits_(leaving, r);

    // ADR-0068: a registered rescue scan of the species still queued is withdrawn -- it was bought because the
    // identification was not enough. A sent one left rescue_ at its dequeue, so it is never touched here.
    std::set<int> rescues;
    for (const auto& [id, n] : rescue_)
      if (n == nominal_mass) rescues.insert(id);
    if (!rescues.empty())
    {
      for (int p = 0; p < 4; ++p)
      {
        auto it = queues_[p].begin();
        while (it != queues_[p].end())
        {
          if (rescues.count(it->scan_id) > 0)
          {
            r.dropped_scan_ids.push_back(it->scan_id);
            r.withdrawn_rescue_ids.push_back(it->scan_id);
            it = queues_[p].erase(it);
          }
          else ++it;
        }
      }
      for (const int id : rescues) forgetQueued_(id);   // erases rescue_ (and any decision info)
    }
    return r;
  }

  void ScanCommandQueue::registerRescue(int scan_id, int nominal_mass)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    rescue_[scan_id] = nominal_mass;
  }

  ReplanResult ScanCommandQueue::replacePlan(double cv, std::vector<PlanUnit> units, const std::vector<AdjustRequest>& adjust,
                                             const std::vector<int>& replace_remainder_of)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    ReplanResult r;

    // 1. Which units at this CV lose their queued commands: every uncommitted one, and the committed ones whose
    //    remainder the new plan re-derives. Every other committed unit is kept as it is.
    //    A replaced remainder hands over what it has sent AT THE SWAP: the drain may have sent more since the
    //    waitingAt snapshot the new plan was built from.
    std::set<int> leaving;
    std::map<int, std::vector<int>> sent_by_remainder; // nominal mass -> charges the replaced remainder sent
    for (const auto& [id, u] : units_)
    {
      if (!sameCv(u.faims_cv, cv)) continue;
      const bool remainder = std::find(replace_remainder_of.begin(), replace_remainder_of.end(), id) != replace_remainder_of.end();
      if (!u.committed || remainder)
      {
        leaving.insert(id);
        if (u.committed) sent_by_remainder[u.nominal_mass] = u.sent_charges;
        if (!u.committed)
        {
          r.dropped_quant_groups.insert(r.dropped_quant_groups.end(), u.quant_group_ids.begin(), u.quant_group_ids.end());
          r.dropped_sweep_groups.insert(r.dropped_sweep_groups.end(), u.sweep_group_ids.begin(), u.sweep_group_ids.end());
        }
      }
      else
      {
        ++r.kept;
      }
    }
    dropUnits_(leaving, r);

    // 2. Insert the new plan. A unit whose species committed since the last fold would have been refused had the
    //    survey seen that commit; it is reconciled away instead. A unit arriving committed is a remainder: it
    //    inherits what the unit it replaces sent, and is refused when that unit is gone (nothing left to replace).
    auto reconcile = [&r](const PlanUnit& refused) {
      r.reconciled_unit_ids.push_back(refused.unit_id);
      for (const auto& c : refused.commands) r.reconciled_scan_ids.push_back(c.scan_id);
      r.reconciled_quant_groups.insert(r.reconciled_quant_groups.end(), refused.quant_group_ids.begin(), refused.quant_group_ids.end());
      r.reconciled_sweep_groups.insert(r.reconciled_sweep_groups.end(), refused.sweep_group_ids.begin(), refused.sweep_group_ids.end());
    };
    for (auto& unit : units)
    {
      if (unit.commands.empty()) continue;
      if (unit.unit_id <= 0 || units_.count(unit.unit_id) > 0)
      {
        do
        {
          ++unit_id_counter_;
        } while (units_.count(unit_id_counter_) > 0);
        unit.unit_id = unit_id_counter_;
      }
      if (!unit.committed && wouldBar(committed_since_fold_, anchorKey(unit)))
      {
        reconcile(unit);
        continue;
      }
      if (unit.committed)
      {
        auto sent = sent_by_remainder.find(unit.nominal_mass);
        if (sent == sent_by_remainder.end())
        {
          reconcile(unit);
          continue;
        }
        unit.sent_charges = sent->second;
        PlanUnit unsent = unit;
        unsent.commands.clear();
        unsent.purity.clear();
        unsent.charge_check.clear();
        std::vector<int> already_sent; // a charge sent at the swap is never sent twice
        for (size_t k = 0; k < unit.commands.size(); ++k)
        {
          const ScanCommand& cmd = unit.commands[k];
          const int z = cmd.num_stages > 0 ? std::abs(cmd.stages[0].charge_state) : 0;
          if (std::find(unit.sent_charges.begin(), unit.sent_charges.end(), z) != unit.sent_charges.end())
          {
            already_sent.push_back(cmd.scan_id);
            continue;
          }
          unsent.commands.push_back(cmd);
          unsent.purity.push_back(k < unit.purity.size() ? unit.purity[k] : -1.0);
          unsent.charge_check.push_back(k < unit.charge_check.size() ? unit.charge_check[k] : std::optional<ChargeCheck::Record>());
        }
        if (unsent.commands.empty())
        {
          reconcile(unit);
          continue;
        }
        r.reconciled_scan_ids.insert(r.reconciled_scan_ids.end(), already_sent.begin(), already_sent.end());
        unit = std::move(unsent);
      }
      unit.faims_cv = cv;
      unit.commands_left = static_cast<int>(unit.commands.size());
      for (size_t k = 0; k < unit.commands.size(); ++k)
      {
        const ScanCommand& cmd = unit.commands[k];
        decision_info_[cmd.scan_id] = DecisionInfo{unit.decision_survey_id, k < unit.purity.size() ? unit.purity[k] : -1.0,
                                                  k < unit.charge_check.size() ? unit.charge_check[k] : std::optional<ChargeCheck::Record>()};
        push_(cmd);
        unit_of_[cmd.scan_id] = unit.unit_id;
      }
      ++r.added;
      const int id = unit.unit_id;
      units_[id] = std::move(unit);
    }

    // 3. Rewrite the adjustable commands in place: same scan id, same queue position, a fresh enqueue time.
    const auto now_ms = static_cast<uint64_t>(
      std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now().time_since_epoch()).count());
    for (const auto& a : adjust)
    {
      if (adjustable_.count(a.scan_id) == 0) continue;
      for (int p = 0; p < 4; ++p)
      {
        auto it = std::find_if(queues_[p].begin(), queues_[p].end(), [&a](const ScanCommand& c) { return c.scan_id == a.scan_id; });
        if (it == queues_[p].end()) continue;
        ScanCommand cmd = a.rewritten;
        cmd.scan_id = a.scan_id;
        cmd.priority = it->priority;
        syncEnergyMirrors_(cmd);
        cmd.enqueue_timestamp_ms = now_ms;
        *it = cmd;
        decision_info_[a.scan_id] = DecisionInfo{a.decision_survey_id, a.isolation_purity, a.charge_check};
        ++r.adjusted;
        break;
      }
    }
    return r;
  }

  void ScanCommandQueue::registerAdjustable(int scan_id, std::vector<int> covered_charges, int q_survey_id, int nominal_mass)
  {
    if (covered_charges.empty()) return; // nothing it may move to: it goes out as bought
    std::lock_guard<std::mutex> lock(queue_mutex_);
    adjustable_[scan_id] = AdjustableR{std::move(covered_charges), q_survey_id, nominal_mass};
    decision_info_[scan_id] = DecisionInfo{q_survey_id, -1.0,
                                          // ADR-0078: a bought R is never checked
                                          config_.targeting().charge_check ? std::optional<ChargeCheck::Record>(ChargeCheck::Record{})
                                                                           : std::optional<ChargeCheck::Record>()};
  }

  ScanCommandQueue::Waiting ScanCommandQueue::waitingAt(double cv) const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    Waiting w;
    for (const auto& [id, u] : units_)
    {
      if (!u.committed || !sameCv(u.faims_cv, cv)) continue;
      PlanUnit copy = u;
      copy.commands.clear();
      copy.purity.clear();
      copy.charge_check.clear();
      for (size_t k = 0; k < u.commands.size(); ++k)
      {
        if (unit_of_.count(u.commands[k].scan_id) == 0) continue; // already sent
        copy.commands.push_back(u.commands[k]);
        copy.purity.push_back(k < u.purity.size() ? u.purity[k] : -1.0);
        copy.charge_check.push_back(k < u.charge_check.size() ? u.charge_check[k] : std::optional<ChargeCheck::Record>());
      }
      if (!copy.commands.empty()) w.committed_units.push_back(std::move(copy));
    }
    for (int p = 0; p < 4; ++p)
    {
      for (const auto& c : queues_[p])
      {
        auto a = adjustable_.find(c.scan_id);
        if (a != adjustable_.end()) w.adjustable.push_back({c, a->second.covered_charges, a->second.nominal_mass});
      }
    }
    return w;
  }

  std::vector<MemoryStamp> ScanCommandQueue::takeCommitted()
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    std::vector<MemoryStamp> out = std::move(inbox_);
    inbox_.clear();
    committed_since_fold_.clear();
    return out;
  }

  std::optional<DecisionInfo> ScanCommandQueue::takeDecisionInfo(int scan_id)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    auto it = decision_info_.find(scan_id);
    if (it == decision_info_.end()) return std::nullopt;
    DecisionInfo info = it->second;
    decision_info_.erase(it);
    return info;
  }

  std::vector<int> ScanCommandQueue::cancelByScanIds(const std::vector<int>& scan_ids)
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    std::vector<int> removed;

    auto is_target = [&scan_ids](int id) {
      return std::find(scan_ids.begin(), scan_ids.end(), id) != scan_ids.end();
    };

    // Remove matching commands still waiting in the priority queues.
    for (int p = 0; p < 4; ++p)
    {
      auto it = queues_[p].begin();
      while (it != queues_[p].end())
      {
        if (is_target(it->scan_id))
        {
          removed.push_back(it->scan_id);
          EventLine() << "[TRACK-CANCEL] id=" << encode(it->scan_id)
                    << " ms_level=" << it->msn_level << " state=queued";
          ms3_cmd_proteoform_.erase(it->scan_id);  // drop any stashed MS3 proteoform (no-op for non-MS3)
          forgetQueued_(it->scan_id);              // never acquired: leaves the plan registry (no-op if unregistered)
          it = queues_[p].erase(it);
        }
        else
        {
          ++it;
        }
      }
    }

    // Remove matching in-flight commands from the pending map; their late
    // results are dropped once the caller erases the matching tracking entry.
    auto pit = pending_scan_map_.begin();
    while (pit != pending_scan_map_.end())
    {
      if (is_target(pit->first))
      {
        removed.push_back(pit->first);
        EventLine() << "[TRACK-CANCEL] id=" << encode(pit->first)
                  << " ms_level=" << pit->second.cmd.msn_level << " state=in-flight";
        ms3_cmd_proteoform_.erase(pit->first);  // drop any stashed MS3 proteoform (no-op for non-MS3)
        forgetQueued_(pit->first);              // registry hygiene, as for a queued one (no-op once dequeued)
        pit = pending_scan_map_.erase(pit);
      }
      else
      {
        ++pit;
      }
    }

    return removed;
  }

  // --- Introspection ---

  size_t ScanCommandQueue::pendingScanMapSize() const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    return pending_scan_map_.size();
  }

  size_t ScanCommandQueue::queueSize(int priority) const
  {
    std::lock_guard<std::mutex> lock(queue_mutex_);
    if (priority < 0 || priority > 3)
      return 0;
    return queues_[priority].size();
  }

} // namespace OpenMS
