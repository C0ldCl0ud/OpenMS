// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms1Buffer.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessModel.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommand.h>

#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace OpenMS
{
  /**
    @brief The plan-time inputs of the MS3 witness probability W (ADR-0082): helpers and the plan-level context.

    W decides each MS3 when the drain sends it (Ms3SendGate.h). Its 30 plan-time inputs are composed when the MS3 is
    planned, from the values the engine's logs show for them, read back at the precision they print it at (LogFormat.h):
    the MS3's own cells from its built command, the parent MS2's values as its scan_results.tsv and identification.tsv
    rows print them, the last MS1 row's masses. The survey kind the send-time peak features read is fixed here too.
  */

  /// @p v as a default-formatted ostream prints it (6 significant digits), read back.
  OPENMS_DLLAPI double asLoggedSig6(double v);
  /// @p v as std::fixed / setprecision(4) prints it, read back.
  OPENMS_DLLAPI double asLoggedFixed4(double v);

  /// The residue letters of a ProForma string: the leading <...> global modification removed, every [...] removed, and
  /// every other non-letter (parentheses of a ranged shift) dropped.
  OPENMS_DLLAPI std::string proformaLetters(const std::string& proforma);
  /// L of package 17: the capital letters of a ProForma string after removing its leading <...> and every [...].
  OPENMS_DLLAPI int proformaResidueCount(const std::string& proforma);
  /// 1 if a fragment's ProForma string, without its leading <...>, writes a mass shift ('['), else 0.
  OPENMS_DLLAPI bool proformaHasShift(const std::string& proforma);

  /// Stage @p stage (0 = the first ';'-group, -1 = the last) of a logged command cell, its first ','-value (the anchor of
  /// co-isolation notches), read back; NaN when empty.
  OPENMS_DLLAPI double loggedStage(const std::string& cell, int stage);

  /// The last MS1 whose scan_results row was written (any kind: a survey, a Monitor or a Window MS1, any CV), as the
  /// row prints it: the time, and each mass with its per-charge intensities summed.
  struct OPENMS_DLLAPI WitnessLastMs1
  {
    uint64_t resolve_ts = 0;                       ///< engine-clock ms; 0 = no MS1 resolved yet
    std::string tracking_id;
    std::vector<std::pair<double, double>> masses; ///< (mass, summed intensity), each as the row prints it
  };

  /// x_ms1_plan: the largest summed intensity of a mass of @p ms1 within 10 ppm of @p mono_mass at an offset of 0 or
  /// +-1.00335 Da; 0 when none matches.
  OPENMS_DLLAPI double witnessMs1Plan(const WitnessLastMs1& ms1, double mono_mass);

  /// The parent MS2's values its log rows print (scan_results.tsv, the first identification.tsv MS2 row): the parent
  /// side of the 29 raw inputs.
  struct OPENMS_DLLAPI WitnessParentRow
  {
    double id_score = std::numeric_limits<double>::quiet_NaN();          ///< identification_score, fixed 4
    double ms2_ions = std::numeric_limits<double>::quiet_NaN();          ///< entries of ms2_fragments (an empty list: 1)
    double mass_count = std::numeric_limits<double>::quiet_NaN();
    double tic_coverage = std::numeric_limits<double>::quiet_NaN();
    double precursor_share = std::numeric_limits<double>::quiet_NaN();
    double fragment_count = std::numeric_limits<double>::quiet_NaN();
    double tag_count = std::numeric_limits<double>::quiet_NaN();
  };

  /// The plan-level part of the send gate's inputs: what every MS3 of one plan shares.
  struct OPENMS_DLLAPI WitnessPlanContext
  {
    std::string parent_id;                 ///< the parent MS2's tracking id
    std::string survey_id;                 ///< the tracking id the parent MS2 was picked from (its parent_tracking_id)
    std::string parent_path = "regular";   ///< regular | sweep_winner
    WitnessParentRow parent;
    double x_ms1_plan = std::numeric_limits<double>::quiet_NaN();   ///< NaN: no MS1 resolved at or before the plan
    std::string last_ms1_id;
    uint64_t last_ms1_ts = 0;
    uint64_t plan_ts = 0;                  ///< the engine clock when the plan was made (ms)
    double mass_ms2 = std::numeric_limits<double>::quiet_NaN();     ///< stage 0 of mono_mass as logged
    /// The survey kind the send-time peak features read (ADR-0082 d.3): fixed at planning.
    Ms1Buffer::KindRef buffer_kind;
    /// MS1 (every kind) resolved at or before the plan, by the send gate's monotonic counter.
    uint64_t ms1_resolved_at_plan = 0;
  };

  /// The 29 plan-time raw values (Ms3WitnessModel.h's kW8* order) of one built MS3 command @p cmd and its rendered
  /// @p ms3_proteoform: the command's own cells as its scan_commands.tsv row prints them, and the parent and last-MS1
  /// values of @p ctx. A value that cannot be filled is NaN (missing in the trees).
  OPENMS_DLLAPI std::array<double, kW8RawCount> witnessPlanRaw(const ScanCommand& cmd, const std::string& ms3_proteoform,
                                                               const WitnessPlanContext& ctx);
} // namespace OpenMS
