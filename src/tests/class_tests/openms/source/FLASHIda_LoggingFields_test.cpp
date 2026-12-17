// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------
//
// Plausibility tests for the four FLASHIda log streams (ida_log, scan_commands.tsv,
// scan_results.tsv, identification.tsv). Per the agreed division of labor these are
// DRIFT-STABLE plausibility checks -- ranges / sets / signs / cross-field relationships /
// structural invariants -- NOT exact golden values. Only config-deterministic quantities
// (column counts, ms_level, scan_type, activation set, MS2 CE==29 / MS3 CE==35, the 15-float
// IDA-log length) are asserted exactly. Exact, all-execution-path behaviour locking lives in
// the C# golden suite (FLASHIdaLogGolden_test), which drives the real method.json configs.
//
// Coverage notes (intentional C++/C# split, not silent gaps):
//   * MS3-exploration *result* rows and the metric-dependent identification 'E'-row MIXED
//     behaviour are golden-locked in C# -- the single-group C++ driver stops at the first MS3
//     command, so those rows are not reliably reachable here.
//   * CORRECTED: sequence tagging DOES run on CE-sweep variants. This note used to claim the
//     opposite -- that exploration variant rows carry tag_count==0 because no tagging happens on
//     a variant -- and that is false in both directions. Exploration::computeExplorationScore_
//     calls computeFragmentMatch_, which reaches FragmentAnalysis::runTagBasedFragmentMatching_
//     via ProteoformTracker::identifyExplorationFragments and getTopFragmentMatches, and that
//     sets ProteoformMatch::tag_count unconditionally, before the empty-tags early return and
//     before any protein is consulted. Exploration variants have always had a real tag count; it
//     was simply never logged, since tag_count was dropped from every stream in the scan_results
//     slim-down. Nothing here was wrong about the OUTPUT -- only about the reason for it.

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/FragmentAnalysis.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>

#include "FLASHIda_TestHelpers.h"
#include "FLASHIda_LoggingFields_TestHelpers.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace OpenMS;

START_TEST(FLASHIda_LoggingFields, "$Id$")

/////////////////////////////////////////////////////////////
// §0 -- schema column counts + exact header order
/////////////////////////////////////////////////////////////
START_SECTION(schema_column_counts)
{
  const std::string dir = freshLogDir("lf_schema");

  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));  // constructor writes the three headers

  auto c = TSVFile::parse(dir + "/scan_commands.tsv");
  auto r = TSVFile::parse(dir + "/scan_results.tsv");
  auto i = TSVFile::parse(dir + "/identification.tsv");

  TEST_EQUAL(c.headers.size(), 46)   // E6: + scan_description; P5: + precursor_id; + ms3_proteoform (wide MS3 fragment); ADR-0012: + faims_enabled;
                                     // ADR-0026 d6: + first_mass/last_mass (32 -> 34). Inserted between faims_enabled and
                                     // enqueue_ts, so every c.colIndex pinned below and c.headers.back() are unchanged --
                                     // that they still pass IS the proof the insertion point was the only admissible one.
                                     // Survey re-planning: + decision_survey_id/isolation_purity (34 -> 36), in the same
                                     // gap before enqueue_ts and for the same reason.
                                     // ADR-0069: + predicted_bond_yield (36 -> 37), in the same gap, for the same reason.
                                     // ADR-0072: + max_it (37 -> 38), in the same gap, for the same reason.
                                     // ADR-0076: + witness_probability (38 -> 39), after predicted_bond_yield, same reason.
                                     // ADR-0078: + the 7 charge_check columns (39 -> 46), after max_it, same reason.
                                     // ADR-0082: - predicted_bond_yield (47 -> 46); witness_probability and max_it move
                                     // up one, enqueue_ts stays last.
  // E5: + ms_level; F5: + winner_tracking_id; slim-down: -5 id-payload cols (34->29); per-charge
  // deconv output replaced 4 columns (masses/intensities/min_charge/max_charge) with 3
  // (masses/charges/intensities), min and max being derivable from the charge list (29->28); then
  // + deconv_qscores, one PeakGroup::getQscore() per deconvolved mass, so the score the survey was
  // ranked on is logged beside the mass list rather than only for the masses that won a scan (28->29).
  // Then + tag_count/fragment_count/tic_coverage, the per-scan identification YIELD, inserted as a block
  // straight after remaining_ratio so it sits with the other "what did this scan return" columns
  // (29 -> 32). That placement DOES move things, and the previous note here -- "every r.colIndex pinned
  // below is <= 18, ahead of the deconv block, so none of them moved" -- is no longer true in either
  // clause: the pins now run to 21, and the deconv block starts at 25 rather than 22. The insertion
  // point was chosen for legibility rather than to dodge that churn, because golden comparison resolves
  // columns by header NAME: a reorder costs nothing at the goldens and only this section has to move.
  // Then ADR-0038: + quant_channels/quant_condition_means/quant_fold_change/quant_verdict, the isobaric
  // quantification result, measured on the 'Q' quantification scan and sentinel-valued on every other
  // row (32 -> 36). APPENDED after dequeue_ts rather than grouped with the other "what did this scan
  // return" columns, and that choice is load-bearing here: every r.colIndex pinned below is <= 21, so
  // appending is the one placement that adds four columns while leaving every single pin valid. Only
  // this count and r.headers.back() move -- which is the same admissibility argument ADR-0012 and
  // ADR-0026 d6 make above for scan_commands.
  // Then ADR-0040: + consensus_verdict/consensus_fold_change/consensus_agreement/consensus_charges/
  // consensus_id_charge, the quantification GROUP's decision -- written on whichever 'Q' completed its
  // group and empty on every other row (36 -> 41). Appended for exactly the reason ADR-0038's block
  // was, and the argument still holds unchanged: every r.colIndex pinned below is <= 21, so only this
  // count and r.headers.back() move.
  // Then ADR-0047/0048: remaining_ratio is RENAMED precursor_share in place (same index 12; the quantity
  // changed from a ratio against a CE-0 reference to the anchor window's share of the whole scan, and a
  // renamed column is what makes every golden fail closed rather than silently revalue), and the Kinetic
  // Model's live fit is appended -- fit_p0/fit_ce_max_s/fit_width/k2/modeled_ce/modeled_b/fit_points/
  // fit_rss/energy_source (41 -> 50), written only on the row that completes a kinetic_model group.
  // Appended for the same reason as the two blocks before it: every pin below is <= 21.
  // ADR-0056: +quant_p_value, consensus_* renamed group_* with +group_p_value and +group_channels (50 -> 53).
  // ADR-0061 push 4b: + search/search_wait_ms/search_ms, the search pool's verdict and timing, appended (53 -> 56).
  TEST_EQUAL(r.headers.size(), 56)
  // I2: +6 iso/snr/intensity; P5: +precursor_id; +theoretical_masses/diff_da/diff_ppm; C2:
  // +ms3_fragment_coverage; + tic_coverage; C: + flash_extender_score; then + tag_count (beside
  // flash_extender_score, the other "how strong is this ID" scalar) and + fragment_qscores (inside the
  // aligned fragment-mass table it is index-parallel with) -> 32 -> 34. Then ADR-0049: + annotation_score/
  // total_shift/second_total_shift/second_score/cut/n_levels/precursor_mass_difference, Refine's candidate
  // record, APPENDED after tic_coverage (34 -> 41) so every i.colIndex pinned below is unchanged and only
  // this count and i.headers.back() move. Sentinel-valued under characterization.method flashtnt.
  // ADR-0061 push 4b: + protein/raw_score/identification_score/closed_out/inferred_precursor_mass, appended
  // after precursor_mass_difference (41 -> 46). ADR-0064: + quant_ms3, appended last (46 -> 47).
  // ADR-0074: + bond_coverage/explained_signal, appended last (47 -> 49).
  // ADR-0075: + chance_p/chance_e/confirmation_p, appended last (49 -> 52).
  TEST_EQUAL(i.headers.size(), 52)

  // Spot-check exact header identities / order at the boundaries that matter for parsing.
  // NOTE: the four log streams were reordered for human legibility (LOG_COLUMN_ORDER_REFERENCE.md);
  // this section is the schema-order lock, so these indices ARE the new declared schema. Counts unchanged.
  TEST_EQUAL(c.headers.front(), std::string("tracking_id"))
  TEST_EQUAL(c.headers.back(), std::string("enqueue_ts"))        // reordered: enqueue_ts is now the trailing column
  TEST_EQUAL(c.colIndex("ms3_proteoform"), 27)
  TEST_EQUAL(c.colIndex("precursor_id"), 4)                      // P5 moved forward (right after parent_tracking_id)
  TEST_EQUAL(c.colIndex("scan_description"), 28)
  TEST_EQUAL(c.colIndex("hcd_energy"), 18)
  // ADR-0012. Deliberately inserted BETWEEN faims_cv and enqueue_ts rather than appended: every
  // scan_commands index pinned above is < 29, and enqueue_ts must remain headers.back(), so this
  // is the one position that adds a column without invalidating an existing pin.
  TEST_EQUAL(c.colIndex("faims_cv"), 29)
  TEST_EQUAL(c.colIndex("faims_enabled"), 30)
  TEST_EQUAL(c.colIndex("decision_survey_id"), 33)
  TEST_EQUAL(c.colIndex("isolation_purity"), 34)
  TEST_EQUAL(c.colIndex("predicted_bond_yield"), -1)          // ADR-0082: removed with the bond-yield model
  TEST_EQUAL(c.colIndex("witness_probability"), 35)           // ADR-0076: -1 on every row until a W gate scores it
  TEST_EQUAL(c.colIndex("max_it"), 36)                        // ADR-0072: the max_it sent; enqueue_ts stays last
  TEST_EQUAL(r.headers.front(), std::string("tracking_id"))
  TEST_EQUAL(r.colIndex("ms_level"), 1)
  TEST_EQUAL(r.headers.back(), std::string("search_ms"))      // ADR-0061 push 4b: the search block follows the kinetic one
  TEST_EQUAL(r.colIndex("energy_source"), 52)                 // ADR-0047: the kinetic block follows the consensus one
  // ADR-0061 push 4b: the search block, pinned as a contiguous run.
  TEST_EQUAL(r.colIndex("search"), 53)
  TEST_EQUAL(r.colIndex("search_wait_ms"), 54)
  TEST_EQUAL(r.colIndex("search_ms"), 55)
  TEST_EQUAL(r.colIndex("precursor_share"), 12)               // ADR-0048: renamed in place, never moved
  TEST_EQUAL(r.colIndex("winner_tracking_id"), 21)
  TEST_EQUAL(r.colIndex("processing_duration_ms"), 10)           // grouped up front with the other duration columns
  TEST_EQUAL(r.colIndex("child_ids"), 4)
  TEST_EQUAL(r.colIndex("exploration_group_id"), 16)
  // The identification-yield block, pinned as a contiguous run so a partial insert fails loudly.
  TEST_EQUAL(r.colIndex("tag_count"), 13)
  TEST_EQUAL(r.colIndex("fragment_count"), 14)
  TEST_EQUAL(r.colIndex("tic_coverage"), 15)
  TEST_EQUAL(i.headers.front(), std::string("tracking_id"))      // reordered: identification now leads with tracking_id
  TEST_EQUAL(i.headers.back(), std::string("confirmation_p"))   // ADR-0075: appended after explained_signal (ADR-0074)
  // ADR-0061 push 4b: the block after the refine record, pinned as a contiguous run.
  TEST_EQUAL(i.colIndex("protein"), 41)
  TEST_EQUAL(i.colIndex("raw_score"), 42)
  TEST_EQUAL(i.colIndex("flash_extender_score"), 43)          // swapped with identification_score (2026-11-12)
  TEST_EQUAL(i.colIndex("closed_out"), 44)
  TEST_EQUAL(i.colIndex("inferred_precursor_mass"), 45)
  TEST_EQUAL(i.colIndex("quant_ms3"), 46)
  TEST_EQUAL(i.colIndex("bond_coverage"), 47)                   // ADR-0074
  TEST_EQUAL(i.colIndex("explained_signal"), 48)
  TEST_EQUAL(i.colIndex("chance_p"), 49)                        // ADR-0075
  TEST_EQUAL(i.colIndex("chance_e"), 50)
  TEST_EQUAL(i.colIndex("confirmation_p"), 51)
  TEST_EQUAL(i.colIndex("annotation_score"), 34)                // the refine block, pinned as a contiguous run
  TEST_EQUAL(i.colIndex("total_shift"), 35)
  TEST_EQUAL(i.colIndex("second_total_shift"), 36)
  TEST_EQUAL(i.colIndex("second_score"), 37)
  TEST_EQUAL(i.colIndex("cut"), 38)
  TEST_EQUAL(i.colIndex("n_levels"), 39)
  TEST_EQUAL(i.colIndex("precursor_mass_difference"), 40)
  TEST_EQUAL(i.colIndex("identification_score"), 7)             // next to proteoform: the score the close-out reads
  TEST_EQUAL(i.colIndex("tag_count"), 8)                        // beside it: the other per-ID evidence scalar
  TEST_EQUAL(i.colIndex("fragment_qscores"), 31)                // inside the aligned table, right after diff_ppm
  TEST_EQUAL(i.colIndex("tic_coverage"), 33)                    // trailing column index
  TEST_EQUAL(i.colIndex("ms3_fragment_coverage"), 32)
  TEST_EQUAL(i.colIndex("precursor_id"), 3)
  TEST_EQUAL(i.colIndex("theoretical_masses"), 28)             // fragment-mass table: per-scan theoretical + residual (Da, ppm)
  TEST_EQUAL(i.colIndex("diff_da"), 29)
  TEST_EQUAL(i.colIndex("diff_ppm"), 30)
  TEST_EQUAL(i.colIndex("ms3_charge_intensity"), 27)           // I2 charge-intensity (new order)
  // I2 isolation/snr/intensity block, in the new order.
  TEST_EQUAL(i.colIndex("ms3_fragment_masses"), 21)
  TEST_EQUAL(i.colIndex("ms2_isolation_width"), 22)
  TEST_EQUAL(i.colIndex("ms2_window_snr"), 23)
  TEST_EQUAL(i.colIndex("ms2_charge_intensity"), 24)
  TEST_EQUAL(i.colIndex("ms3_isolation_width"), 25)
  TEST_EQUAL(i.colIndex("ms3_window_snr"), 26)
  TEST_EQUAL(i.colIndex("ms3_charge_intensity"), 27)
}
END_SECTION

/////////////////////////////////////////////////////////////
// ADR-0082 d.10 -- ms3_gate.tsv: opened in every run (a method without a yield gate writes its header only), one row per
// send-gate decision at an MS3's dequeue; the header is the order the C++ writer emits (IdaLogger::ms3GateColumns).
/////////////////////////////////////////////////////////////
START_SECTION(ms3_gate_columns)
{
  const std::string dir = freshLogDir("lf_ms3_gate");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto g = TSVFile::parse(dir + "/ms3_gate.tsv");
  TEST_EQUAL(g.headers.size(), 95)    // 19 identity and decision cells + 42 inputs + 16 buffer cells + 18 command cells
  TEST_EQUAL(g.rows.size(), 0)        // no yield gate: the header only
  TEST_EQUAL(g.headers == IdaLogger::ms3GateColumns(), true)
  TEST_EQUAL(g.headers.front(), std::string("tracking_id"))
  TEST_EQUAL(g.colIndex("parent_tracking_id"), 1)
  TEST_EQUAL(g.colIndex("unit"), 4)
  TEST_EQUAL(g.colIndex("send_ts"), 8)
  TEST_EQUAL(g.colIndex("threshold"), 11)
  TEST_EQUAL(g.colIndex("w_static"), 13)
  TEST_EQUAL(g.colIndex("d"), 14)
  TEST_EQUAL(g.colIndex("w_live"), 15)
  TEST_EQUAL(g.colIndex("decision"), 16)
  TEST_EQUAL(g.colIndex("missing_inputs"), 17)
  TEST_EQUAL(g.colIndex("in_frag_N"), 19)
  TEST_EQUAL(g.colIndex("in_x_ms2_ions"), 48)
  TEST_EQUAL(g.colIndex("in_pk3_since_start"), 49)   // W8's "pk3_since_start@send", without the "@send"
  TEST_EQUAL(g.colIndex("in_pk3_n_seen"), 56)
  TEST_EQUAL(g.colIndex("in_wait_s"), 57)
  TEST_EQUAL(g.colIndex("in_since_last_survey_s"), 60)
  TEST_EQUAL(g.colIndex("survey_tracking_id"), 61)
  TEST_EQUAL(g.colIndex("buffer_kind_from"), 62)
  TEST_EQUAL(g.colIndex("last_ms1_resolve_ts"), 76)
  TEST_EQUAL(g.colIndex("mono_mass"), 77)
  TEST_EQUAL(g.headers.back(), std::string("scan_description"))
  // ADR-0079's planning-time columns are gone.
  TEST_EQUAL(g.colIndex("planner_rank"), -1)
  TEST_EQUAL(g.colIndex("covered_bonds"), -1)
}
END_SECTION

/////////////////////////////////////////////////////////////
// ADR-0080 -- quant_ms3.tsv: opened in every run (a method without a quantification MS3 writes its header only), one
// row per SPS pool peak of a dispatch that bought; the header is the order the C++ writer emits.
/////////////////////////////////////////////////////////////
START_SECTION(quant_ms3_columns)
{
  const std::string dir = freshLogDir("lf_quant_ms3");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto q = TSVFile::parse(dir + "/quant_ms3.tsv");
  TEST_EQUAL(q.headers.size(), 13)   // ADR-0082: - predicted_bond_yield
  TEST_EQUAL(q.rows.size(), 0)        // no quantification MS3: the header only
  TEST_EQUAL(q.headers.front(), std::string("parent_tracking_id"))
  TEST_EQUAL(q.colIndex("tracking_id"), 2)
  TEST_EQUAL(q.colIndex("window"), 3)
  TEST_EQUAL(q.colIndex("window_snr"), 10)
  TEST_EQUAL(q.colIndex("cys_positions"), 11)
  TEST_EQUAL(q.headers.back(), std::string("status"))
}
END_SECTION

/////////////////////////////////////////////////////////////
// §C1 -- scan_commands.tsv : MS2 (recording) columns
/////////////////////////////////////////////////////////////
START_SECTION(commands_ms2_columns)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_c1");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto cycle = runFullCycle(&ida, ms1, ms2);
  TEST_TRUE(cycle.ms2_cmds.size() > 0)

  auto t = TSVFile::parse(dir + "/scan_commands.tsv");
  int lvl = t.colIndex("ms_level");
  ABORT_IF(lvl < 0)

  bool found = false;
  bool tid_ok = true, type_ok = true, act_ok = true, ce_ok = true, qsc_ok = true;
  bool snr_ok = true, ppm_ok = true, pint_ok = true, parent_ok = true, ion_ok = true, nosemi = true, pby_ok = true;
  bool maxit_ok = true;
  for (const auto& row : t.rows)
  {
    if (lvl >= (int)row.size() || row[lvl] != "2") continue;
    found = true;
    tid_ok    = tid_ok    && isTrackingId(cell(t, row, "tracking_id"));
    type_ok   = type_ok   && (cell(t, row, "scan_type") == "recording");
    act_ok    = act_ok    && inActivationSet(cell(t, row, "activation"));
    ce_ok     = ce_ok     && std::abs(toD(cell(t, row, "collision_energy")) - 29.0) < 1.0;  // [cx] MS2 CE
    qsc_ok    = qsc_ok    && inUnit(toD(cell(t, row, "qscore")));
    snr_ok    = snr_ok    && nonNegFinite(toD(cell(t, row, "snr")));
    ppm_ok    = ppm_ok    && finiteVal(toD(cell(t, row, "ppm_error")));
    pint_ok   = pint_ok   && posFinite(toD(cell(t, row, "precursor_intensity")));
    parent_ok = parent_ok && isTrackingId(cell(t, row, "parent_tracking_id"));  // == its MS1
    ion_ok    = ion_ok    && cell(t, row, "ion_type").empty() && (cell(t, row, "ion_index") == "0");
    pby_ok    = pby_ok    && (cell(t, row, "witness_probability") == "-1");   // ADR-0076: no W gate scores an MS2
    maxit_ok  = maxit_ok  && (cell(t, row, "max_it") == "0.0000");            // ADR-0072: this config's ms2 sets none
    nosemi    = nosemi    && (cell(t, row, "charge").find(';') == std::string::npos)
                         && (cell(t, row, "qscore").find(';') == std::string::npos);  // single stage
    TEST_TRUE(inMass(toD(cell(t, row, "mono_mass"))))
    TEST_TRUE(inChargeD(toD(cell(t, row, "charge"))))
    TEST_TRUE(posFinite(toD(cell(t, row, "precursor_mz"))))
    TEST_TRUE(posFinite(toD(cell(t, row, "isolation_width"))))
    TEST_EQUAL(row.size(), t.headers.size())
  }
  TEST_TRUE(found)
  TEST_TRUE(tid_ok)  TEST_TRUE(type_ok)  TEST_TRUE(act_ok)  TEST_TRUE(ce_ok)
  TEST_TRUE(qsc_ok)  TEST_TRUE(snr_ok)   TEST_TRUE(ppm_ok)  TEST_TRUE(pint_ok)
  TEST_TRUE(parent_ok) TEST_TRUE(ion_ok) TEST_TRUE(nosemi) TEST_TRUE(pby_ok)
  TEST_TRUE(maxit_ok)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §C2 -- scan_commands.tsv : MS3 two-stage columns + 2-stage scoring
/////////////////////////////////////////////////////////////
START_SECTION(commands_ms3_two_stage)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_c2");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto cycle = runFullCycle(&ida, ms1, ms2);
  TEST_TRUE(cycle.ms3_cmds.size() > 0)  // MS3 must fire, else this section asserts nothing

  auto t = TSVFile::parse(dir + "/scan_commands.tsv");
  int lvl = t.colIndex("ms_level");
  ABORT_IF(lvl < 0)

  // §C2 lineage guard (P5): map every source-MS2 command's tracking_id -> its (single, no-';') precursor
  // charge. MS2 rows carry one charge state (the MS1 selection's charge); MS3 rows join back to it via
  // parent_tracking_id. Built in a first pass so the MS3 loop below can resolve each MS3's true source MS2.
  std::map<std::string, double> ms2charge;
  for (const auto& row : t.rows)
  {
    if (lvl >= (int)row.size() || row[lvl] != "2") continue;
    ms2charge[cell(t, row, "tracking_id")] = toD(cell(t, row, "charge"));  // single-stage: no ';'
  }

  bool found = false, stage1_populated = false;
  bool charge2_ok = true, ce_stage1_ok = true, act2_ok = true, ion_ok = true, parent_ok = true;
  bool score2_ok = true, hcd_stage1_ok = true, pby_ok = true;
  bool lineage_ok = true, lineage_checked = false;  // §C2: fragment charge bounded by its REAL source-MS2 charge
  for (const auto& row : t.rows)
  {
    if (lvl >= (int)row.size() || row[lvl] != "3") continue;
    found = true;

    // Per-stage cols carry exactly two ';'-tokens (MS2 isolation ; MS3 fragmentation).
    auto chg = splitTokens(cell(t, row, "charge"), ';');
    auto ce  = splitTokens(cell(t, row, "collision_energy"), ';');
    auto act = splitTokens(cell(t, row, "activation"), ';');
    auto hcd = splitTokens(cell(t, row, "hcd_energy"), ';');
    // stage-0 = MS2 precursor charge (>= min_charge); stage-1 = FRAGMENT charge (1..parent), not min_charge-bounded
    charge2_ok = charge2_ok && chg.size() == 2 && inChargeD(toD(chg[0])) && inFragCharge(toD(chg[1]), toD(chg[0]));
    ce_stage1_ok = ce_stage1_ok && ce.size() == 2 && std::abs(toD(ce[1]) - 35.0) < 1.0;  // [cx] MS3 CE
    act2_ok = act2_ok && act.size() == 2 && inActivationSet(act[0]) && inActivationSet(act[1]);
    hcd_stage1_ok = hcd_stage1_ok && hcd.size() == 2 && std::abs(toD(hcd[1]) - 35.0) < 1.0;

    ion_ok = ion_ok && ionTypeOk(cell(t, row, "ion_type")) && (std::atoi(cell(t, row, "ion_index").c_str()) >= 1);
    pby_ok = pby_ok && (cell(t, row, "witness_probability") == "-1");   // ADR-0076: no W gate in this config
    std::string parent = cell(t, row, "parent_tracking_id");
    parent_ok = parent_ok && isTrackingId(parent);  // == its MS2

    // §C2 POSITIVE LINEAGE GUARD (P5): pin the MS3 fragment charge to the charge of the REAL source MS2
    // it descends from -- not just to the MS3 row's own self-reported stage-0. Join the MS3 to its parent
    // MS2 (parent_tracking_id), then require (a) the parent resolves to a logged MS2 row and (b) the
    // fragment charge (chg[1]) fits inside that source MS2's charge. Because the per-MS1-selection model
    // is now single-charge, the MS3's source MS2 IS the charge context, so the row's own stage-0 must
    // equal the source-MS2 charge. Pre-P5 (nominal-mass model pooling cytC@8/@10/@15) this fired the
    // [8;9] inversion: stage-0 logged 8 (one selection's trigger) while the fragment's source MS2 was z=15
    // -> inFragCharge(9, 8) == false here. This is a real assertion, not vacuous (see below).
    if (chg.size() == 2)
    {
      lineage_checked = true;
      double frag_charge = toD(chg[1]);
      bool has_parent = ms2charge.count(parent) > 0;
      lineage_ok = lineage_ok
                && has_parent                                                 // MS3 -> real source MS2
                && (toD(chg[0]) == ms2charge[parent])                         // stage-0 == source-MS2 charge (pins it)
                && inFragCharge(frag_charge, ms2charge[parent]);             // fragment <= REAL source charge
    }

    // The 11 scoring cols are 2-stage 'stage0;stage1'. stage0 == parent MS2 score (range-checked);
    // stage1 is the fresh fragment score (allowed 0, but at least one row must populate it).
    const char* scoring[] = {"mono_mass","qscore","charge_cos","charge_snr","iso_cos","snr",
                             "charge_score","ppm_error","precursor_intensity","peakgroup_intensity"};
    for (const char* col : scoring)
    {
      auto tok = splitTokens(cell(t, row, col), ';');
      score2_ok = score2_ok && (tok.size() == 2) && finiteVal(toD(tok[0])) && finiteVal(toD(tok[1]));
    }
    auto mm1 = splitTokens(cell(t, row, "mono_mass"), ';');
    auto qs1 = splitTokens(cell(t, row, "qscore"), ';');
    if (mm1.size() == 2 && toD(mm1[1]) > 0.0) stage1_populated = true;          // fragment has a real mass
    if (qs1.size() == 2) { TEST_TRUE(inUnit(toD(qs1[1]))) }                     // fresh pg.getQscore() in [0,1]
  }
  TEST_TRUE(found)
  TEST_TRUE(charge2_ok)  TEST_TRUE(ce_stage1_ok)  TEST_TRUE(act2_ok)  TEST_TRUE(hcd_stage1_ok)
  TEST_TRUE(ion_ok)      TEST_TRUE(parent_ok)     TEST_TRUE(score2_ok)  TEST_TRUE(pby_ok)
  TEST_TRUE(stage1_populated)  // proves the MS3 2-stage scoring plumb reached the writer
  TEST_TRUE(lineage_checked)   // §C2: at least one MS3 two-stage charge cell was joined to its source MS2
  TEST_TRUE(lineage_ok)        // §C2: every MS3 fragment charge fits inside its REAL source-MS2 charge
}
END_SECTION

/////////////////////////////////////////////////////////////
// §C2b -- scan_commands.tsv : hcd_energy is a faithful mirror of the stages' collision energies
/////////////////////////////////////////////////////////////
START_SECTION(commands_hcd_energy_matches_stage_ce)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_c2b");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto cycle = runFullCycle(&ida, ms1, ms2);
  TEST_TRUE(cycle.ms3_cmds.size() > 0)  // MS3 must fire, else this section asserts nothing

  auto t = TSVFile::parse(dir + "/scan_commands.tsv");
  int lvl = t.colIndex("ms_level");
  ABORT_IF(lvl < 0)

  // hcd_energy is a LOG-ONLY mirror of the stages' collision energies, now derived in
  // ScanCommandQueue::push rather than assigned by each builder. It went stale on the MS3 path:
  // buildMS3 refreshed stages[0].collision_energy from the tracker's per-ion stage0_params but
  // kept hcd_energy from the MS2 context, so 522 exploration-MS3 rows logged an energy the
  // instrument never used (e.g. collision_energy "40;35" beside hcd_energy "30;35").
  //
  // This is the structural half of the guard -- the token-for-token invariant, checked for every
  // command with stages, independent of which values the data happens to produce. The C# suite
  // owns the exact-value side by comparing against the built instrument request.
  bool mirror_ok = true, checked_ms3 = false, checked_msn = false;
  for (const auto& row : t.rows)
  {
    if (lvl >= (int)row.size()) continue;
    const std::string& level = row[lvl];
    if (level != "2" && level != "3") continue;   // MS1/AGC rows are stage-less placeholders

    auto ce  = splitTokens(cell(t, row, "collision_energy"), ';');
    auto hcd = splitTokens(cell(t, row, "hcd_energy"), ';');
    const size_t want = (level == "3") ? 2 : 1;
    if (ce.size() != want || hcd.size() != want) { mirror_ok = false; continue; }

    checked_msn = true;
    for (size_t i = 0; i < want; ++i)
    {
      // hcd_energy is int32, collision_energy is a double -- compare after rounding, matching
      // both the engine's lround and ScanFactory's (int)Math.Round.
      mirror_ok = mirror_ok && (std::llround(toD(hcd[i])) == std::llround(toD(ce[i])));
    }
    if (level == "3") checked_ms3 = true;
  }
  TEST_TRUE(checked_msn)   // fail-closed: at least one MSn row was compared
  TEST_TRUE(checked_ms3)   // fail-closed: the two-stage path specifically was exercised
  TEST_TRUE(mirror_ok)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §C3 -- scan_commands.tsv : MS1 / AGC stage-less rows
/////////////////////////////////////////////////////////////
START_SECTION(commands_ms1_agc_stageless)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_c3");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto t = TSVFile::parse(dir + "/scan_commands.tsv");
  int lvl = t.colIndex("ms_level");
  ABORT_IF(lvl < 0)

  bool found = false, type_ok = true, act_ok = true, zero_ok = true, parent_ok = true, ion_ok = true, maxit_ok = true;
  for (const auto& row : t.rows)
  {
    if (lvl >= (int)row.size() || row[lvl] != "1") continue;
    found = true;
    std::string st = cell(t, row, "scan_type");
    type_ok = type_ok && (st == "survey" || st == "agc");
    // ADR-0072: the max_it sent -- ms_settings.ms1's 246 on a survey, makeAGC's fixed 1 on the prescan
    maxit_ok = maxit_ok && (cell(t, row, "max_it") == (st == "agc" ? "1.0000" : "246.0000"));
    act_ok  = act_ok  && (cell(t, row, "activation") == "none");
    // stage-less placeholders: per-stage numerics literal "0", scoring scalars "0"
    zero_ok = zero_ok && (cell(t, row, "charge") == "0") && (cell(t, row, "precursor_mz") == "0")
                      && (cell(t, row, "isolation_width") == "0") && (cell(t, row, "collision_energy") == "0")
                      && (cell(t, row, "mono_mass") == "0") && (cell(t, row, "qscore") == "0");
    parent_ok = parent_ok && cell(t, row, "parent_tracking_id").empty();
    ion_ok = ion_ok && cell(t, row, "ion_type").empty() && (cell(t, row, "ion_index") == "0");
    TEST_EQUAL(row.size(), t.headers.size())
  }
  TEST_TRUE(found)
  TEST_TRUE(type_ok)  TEST_TRUE(act_ok)  TEST_TRUE(zero_ok)  TEST_TRUE(parent_ok)  TEST_TRUE(ion_ok)
  TEST_TRUE(maxit_ok)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §C(expl) -- exploration variant commands carry scan_type=="exploration"
/////////////////////////////////////////////////////////////
START_SECTION(commands_exploration_marker)
{
  // Pure MS2 exploration: plain exploration config (target_mode 0) selects the top MS1
  // precursor and sweeps CE variants -- no inclusion pinning needed (that is only for
  // making MS3 fire on the cytC proteoform).
  auto ms1 = loadTsvScans(FI_MS1_STD);
  auto ms2 = loadTsvScans(FI_MS2_HCD);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_cE");
  std::string json = injectRuntime(explorationConfig(), dir);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto r = driveOneExplorationGroup(&ida, ms1, ms2[0]);
  TEST_TRUE(r.group_commands > 0)

  auto t = TSVFile::parse(dir + "/scan_commands.tsv");
  int lvl = t.colIndex("ms_level");
  ABORT_IF(lvl < 0)

  bool found_expl = false;
  for (const auto& row : t.rows)
  {
    if (cell(t, row, "scan_type") == "exploration")
    {
      found_expl = true;
      TEST_TRUE(isTrackingId(cell(t, row, "tracking_id")))
      TEST_TRUE(inActivationSet(cell(t, row, "activation")))
      TEST_EQUAL(row.size(), t.headers.size())
    }
  }
  TEST_TRUE(found_expl)  // exploration CE-sweep variants overwrite the desc marker to 'E'
}
END_SECTION

/////////////////////////////////////////////////////////////
// §C(decision) -- decision_survey_id / isolation_purity on every survey-decided MS2 (survey re-planning)
/////////////////////////////////////////////////////////////
START_SECTION(decision_columns_on_every_survey_decided_ms2)
{
  // A command a survey DECIDED is one that survey's scan_results row lists in child_ids: the commands its plan
  // put in the queue, a re-planned remainder included (under the survey that re-planned it). Every such MS2
  // names that survey in decision_survey_id, and its isolation_purity is the purity of its own window on that
  // survey's raw spectrum -- recomputed here from the fixture the drive fed for that id, so the logged value is
  // checked against the decision's input rather than against itself. Every other row -- MS1, MS3, a sweep's
  // production follow-up -- was decided by no survey and leaves both cells empty.
  struct Counts { int decided = 0, decided_expl = 0, undecided_ms2 = 0, ms3 = 0; };
  auto check = [](const std::string& dir, const AcqResult& acq, const std::vector<ScanData>& ms1) {
    Counts n;
    std::map<std::string, const ScanData*> spectrum_of;   // survey tracking id -> the spectrum fed for it
    for (size_t k = 0; k < acq.ms1_cmds.size() && k < ms1.size(); ++k)
      spectrum_of[ScanCommandQueue::encode(acq.ms1_cmds[k].scan_id)] = &ms1[k];
    std::map<std::string, ScanCommand> cmd_of;           // the dequeued command, at full double precision
    for (const auto& c : acq.all_cmds) cmd_of[ScanCommandQueue::encode(c.scan_id)] = c;

    auto res = TSVFile::parse(dir + "/scan_results.tsv");
    auto cmds = TSVFile::parse(dir + "/scan_commands.tsv");
    std::map<std::string, std::string> decided_by;       // child id -> the survey that listed it
    for (const auto& row : res.rows)
    {
      if (cell(res, row, "ms_level") != "1") continue;
      for (const auto& kid : splitTokens(cell(res, row, "child_ids"), ' '))
        decided_by[kid] = cell(res, row, "tracking_id");
    }

    for (const auto& row : cmds.rows)
    {
      const std::string id = cell(cmds, row, "tracking_id");
      const std::string survey = cell(cmds, row, "decision_survey_id");
      const std::string purity = cell(cmds, row, "isolation_purity");
      const int level = std::atoi(cell(cmds, row, "ms_level").c_str());
      const auto d = decided_by.find(id);
      if (level != 2 || d == decided_by.end())
      {
        if (level == 2) n.undecided_ms2++;
        if (level == 3) n.ms3++;
        TEST_TRUE(survey.empty())
        TEST_TRUE(purity.empty())
        continue;
      }
      n.decided++;
      const std::string type = cell(cmds, row, "scan_type");
      if (type == "exploration") n.decided_expl++;
      TEST_TRUE(type == "recording" || type == "quantification" || type == "exploration")   // R / Q / E
      TEST_EQUAL(survey, d->second)
      TEST_TRUE(!purity.empty())
      const double logged = toD(purity);
      TEST_TRUE(inUnit(logged))

      const auto s = spectrum_of.find(survey);
      const auto c = cmd_of.find(id);
      TEST_TRUE(s != spectrum_of.end() && c != cmd_of.end())
      if (s == spectrum_of.end() || c == cmd_of.end()) continue;
      MSSpectrum raw;
      for (size_t i = 0; i < s->second->mzs.size(); ++i)
        if (s->second->ints[i] > 0) raw.emplace_back(s->second->mzs[i], s->second->ints[i]);
      const ScanCommand& cmd = c->second;
      const double half = cmd.stages[0].isolation_width / 2.0;
      const double expected = FragmentAnalysis::windowPurity(raw, cmd.stages[0].precursor_mz - half,
                                                             cmd.stages[0].precursor_mz + half, cmd.precursor_intensity);
      // Written at four decimals: half a unit in the last place, plus rounding slack.
      const bool same = std::abs(logged - expected) <= 6e-5;
      if (!same) std::cout << "[DECISION] id=" << id << " logged=" << purity << " expected=" << expected << std::endl;
      TEST_TRUE(same)
    }
    return n;
  };

  // 1) Regular MS2 + MS3 (cytC, inclusion, ambiguity): R rows decided, MS3 rows not.
  {
    auto ms1 = loadTsvScans(FI_MS1_CYTC);
    auto ms2 = loadTsvScans(FI_MS2_CYTC);
    ABORT_IF(ms1.empty() || ms2.empty())
    const std::string dir = freshLogDir("lf_decision_regular");
    std::string json = buildJsonWithLogDir(dir, true);
    FLASHIda ida(const_cast<char*>(json.c_str()));
    const int budget = 256 + 64 * static_cast<int>(ms1.size() + ms2.size());
    AcqResult acq = runInterleaved(&ida, ms1, ms2, nullptr, budget);
    const Counts n = check(dir, acq, ms1);
    TEST_TRUE(n.decided > 0)   // vacuity guards: both row shapes must occur
    TEST_TRUE(n.ms3 > 0)
  }

  // 2) An MS2 sweep closed by a production follow-up: E variants decided, the follow-up not.
  {
    auto ms1 = loadTsvScans(CYTC_MS1);
    auto ms2 = loadTsvScans(CYTC_MS2);
    ABORT_IF(ms1.empty() || ms2.empty())
    std::string cfg = inclusionPinCytc(ms3SelectionOnlyConfig());
    {
      auto p = cfg.find("\"metric\": \"mass_count\"");
      ABORT_IF(p == std::string::npos)
      cfg.insert(p, "\"overrides\": { \"analyzer\": \"Orbitrap\" }, ");   // non-empty overrides -> production follow-up
    }
    const std::string dir = freshLogDir("lf_decision_sweep");
    cfg = injectRuntime(cfg, dir);
    FLASHIda ida(const_cast<char*>(cfg.c_str()));
    const int budget = 256 + 64 * static_cast<int>(ms1.size() + 1);
    AcqResult acq = runInterleaved(&ida, ms1, std::vector<ScanData>{ms2[0]}, nullptr, budget);
    const Counts n = check(dir, acq, ms1);
    TEST_TRUE(n.decided_expl > 0)
    TEST_TRUE(n.undecided_ms2 > 0)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// §R1 -- scan_results.tsv : MS1 row columns + child_ids join + pinned defaults
/////////////////////////////////////////////////////////////
START_SECTION(results_ms1_columns)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_r1");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto cmds = TSVFile::parse(dir + "/scan_commands.tsv");
  auto res = TSVFile::parse(dir + "/scan_results.tsv");
  auto level = commandLevels(cmds);

  std::set<std::string> cmd_ids;
  for (const auto& kv : level) cmd_ids.insert(kv.first);

  bool found = false;
  for (const auto& row : res.rows)
  {
    std::string tid = cell(res, row, "tracking_id");
    auto it = level.find(tid);
    if (it != level.end() && it->second != 1) continue;  // MS2/MS3 -> not an MS1 row (MS1 surveys now sit in
                                                          // scan_commands.tsv with ms_level=1; classify by value)
    found = true;
    // mass_count == deconv_masses token count
    int mc = std::atoi(cell(res, row, "mass_count").c_str());
    auto masses = splitTokens(cell(res, row, "deconv_masses"), ';');
    TEST_EQUAL((int)masses.size(), mc)

    // Per-charge deconv output: the three columns are INDEX-ALIGNED, one ';'-group per PeakGroup, and
    // within a group one ','-token per observed charge. Any reader pairing a charge with its intensity
    // depends on that alignment, so it is asserted rather than assumed. A charge is listed only when it
    // carries intensity, so a group is the observed envelope and never the full [min,max] range.
    auto dcharges = splitTokens(cell(res, row, "deconv_charges"), ';');
    auto dints = splitTokens(cell(res, row, "deconv_intensities"), ';');
    TEST_EQUAL(dcharges.size(), masses.size())
    TEST_EQUAL(dints.size(), masses.size())
    bool per_charge_aligned = true;
    for (size_t g = 0; g < dcharges.size(); ++g)
    {
      auto zs = splitTokens(dcharges[g], ',');
      auto is = splitTokens(dints[g], ',');
      per_charge_aligned = per_charge_aligned && (zs.size() == is.size()) && !zs.empty();
      for (const auto& z : zs) per_charge_aligned = per_charge_aligned && std::atoi(z.c_str()) > 0;
      for (const auto& v : is) per_charge_aligned = per_charge_aligned && toD(v) > 0.0;
    }
    TEST_TRUE(per_charge_aligned)
    // deconv_qscores is PER-MASS, not per-charge: one PeakGroup::getQscore() per ';'-group and no
    // ','-axis at all, so its group count is exactly deconv_masses' (that 1:1 index alignment is what
    // lets a reader put a score on a mass). The value is a logistic output (PeakGroupScoring::getQscore
    // returns 1/(1+exp(score))), hence strictly positive and bounded by 1.
    auto qs = splitTokens(cell(res, row, "deconv_qscores"), ';');
    TEST_EQUAL(qs.size(), masses.size())
    bool q_in_range = true;
    for (const auto& q : qs) q_in_range = q_in_range && toD(q) > 0.0 && toD(q) <= 1.0;
    TEST_TRUE(q_in_range)
    // child_ids space-split, each a real command id, count == commands_pushed
    auto kids = splitTokens(cell(res, row, "child_ids"), ' ');
    int pushed = std::atoi(cell(res, row, "commands_pushed").c_str());
    TEST_EQUAL((int)kids.size(), pushed)
    bool kids_ok = true;
    for (const auto& k : kids) kids_ok = kids_ok && cmd_ids.count(k) > 0;
    TEST_TRUE(kids_ok)
    // pinned MS1 defaults (tag_count/matched_protein/proteoform_sequence removed from scan_results)
    TEST_TRUE(cell(res, row, "parent_tracking_id").empty())
    TEST_EQUAL(cell(res, row, "exploration_group_id"), std::string("-1"))
    TEST_EQUAL(cell(res, row, "exploration_metric"), std::string("0"))
    TEST_EQUAL(cell(res, row, "variant_index"), std::string("-1"))
    TEST_EQUAL(cell(res, row, "total_variants"), std::string("0"))
    TEST_EQUAL(cell(res, row, "activation_type"), std::string(""))
    TEST_TRUE(toD(cell(res, row, "exploration_score")) < 0.0)   // -1 sentinel
    TEST_TRUE(toD(cell(res, row, "precursor_share")) < 0.0)   // an MS1 isolates nothing: -1 (ADR-0048)
    // The kinetic block is sentinel-valued on every row that does not complete a kinetic_model group.
    TEST_EQUAL(cell(res, row, "modeled_ce"), std::string("0"))
    TEST_EQUAL(cell(res, row, "fit_points"), std::string("0"))
    TEST_EQUAL(cell(res, row, "k2"), std::string("-1"))
    TEST_EQUAL(cell(res, row, "energy_source"), std::string(""))
    TEST_TRUE(toD(cell(res, row, "rt")) >= 0.0 && toD(cell(res, row, "rt")) <= FI_RT_WINDOW)
  }
  TEST_TRUE(found)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §R2 -- scan_results.tsv : MS2-normal CE/activation/reaction (single stage)
//        (the "+ tag_count" this banner used to promise went out with the scan_results slim-down;
//         the body below has checked no such column since, as its own note at the deconv block says)
/////////////////////////////////////////////////////////////
START_SECTION(results_ms2_normal_columns)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_r2");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto cmds = TSVFile::parse(dir + "/scan_commands.tsv");
  auto res = TSVFile::parse(dir + "/scan_results.tsv");
  auto level = commandLevels(cmds);

  bool found = false;
  for (const auto& row : res.rows)
  {
    std::string tid = cell(res, row, "tracking_id");
    auto it = level.find(tid);
    if (it == level.end() || it->second != 2) continue;  // MS2 rows only
    found = true;
    // single stage: no ';' in CE/activation/reaction
    TEST_TRUE(cell(res, row, "collision_energy").find(';') == std::string::npos)
    TEST_TRUE(cell(res, row, "activation_type").find(';') == std::string::npos)
    TEST_TRUE(cell(res, row, "reaction_time").find(';') == std::string::npos)
    TEST_TRUE(posFinite(toD(cell(res, row, "collision_energy"))))            // ctx.stages[0].CE
    TEST_TRUE(inActivationSet(cell(res, row, "activation_type")))
    TEST_TRUE(nonNegFinite(toD(cell(res, row, "reaction_time"))))
    // tag_count + tic_coverage removed from scan_results (tic_coverage now on identification.tsv; §T9 covers it)
    // deconv_qscores is written on EVERY MS level, not just the MS1 survey §R1 checks: one value per
    // deconvolved mass, so an MS2 row's list is index-aligned with its own deconv_masses. Unguarded on
    // purpose -- an MS2 that deconvolved nothing logs both cells empty, and 0 == 0 still holds.
    TEST_EQUAL(splitTokens(cell(res, row, "deconv_qscores"), ';').size(),
               splitTokens(cell(res, row, "deconv_masses"), ';').size())
    // non-exploration: exploration cols pinned
    TEST_EQUAL(cell(res, row, "exploration_group_id"), std::string("-1"))
    TEST_EQUAL(cell(res, row, "variant_index"), std::string("-1"))
    TEST_TRUE(isTrackingId(cell(res, row, "parent_tracking_id")))            // == its MS1
  }
  TEST_TRUE(found)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §I3 -- identification.tsv : the MS3 fragment-frame invariant on an inclusion-pinned cytC run.
//        This banner used to promise a scan_results tag_count (>0, not the FASTA-gated 0) alongside a
//        proteoform matching identification.tsv for the same tracking id. Neither survives: both columns
//        left scan_results in the slim-down, as the body's own NOTE records. What the section actually
//        locks now is that an MS3 row's proteoform is the FRAGMENT sub-sequence -- bare-residue count ==
//        end_pos - start_pos. The START_SECTION name is left alone deliberately: it is this file's
//        navigation index, and renaming it changes ctest output for no gain.
/////////////////////////////////////////////////////////////
START_SECTION(results_identification_tag_count_and_proforma)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_i3");
  // inclusion-pinned cytC identification (target_mode=1, M-start proteoform) -- the exact case that
  // used to log tag_count=0 because no FASTA tag database was loaded (tag targeting is retired, ADR-0061).
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto idf = TSVFile::parse(dir + "/identification.tsv");
  ABORT_IF(idf.rows.size() == 0)   // identification must fire, else this gate proves nothing

  // NOTE: the former scan_results tag_count>0 + proteoform-equality checks were removed — tag_count is
  // dropped from all logs and scan_results no longer carries a proteoform (MS2 proteoform lives only on
  // identification.tsv; the wide MS3 fragment on scan_commands.ms3_proteoform). The MS3 fragment-frame
  // invariant below (identification proteoform bare-len == end_pos-start_pos) remains this section's lock.

  // Fragment-identity invariant: an MS3 identification row's proteoform is the FRAGMENT sub-sequence the
  // MS3 precursor covers, so its bare-residue count (mods stripped) MUST equal end_pos - start_pos. The
  // pre-fix behaviour logged the full PARENT proteoform (e.g. 105-mer cytC) against a narrower fragment
  // range, which would fail this. Runs on any MS3 identification row the cycle produced; the exact per-row
  // proteoform values are golden-locked in C#.
  for (const auto& row : idf.rows)
  {
    if (std::atoi(cell(idf, row, "ms_level").c_str()) != 3) continue;
    const std::string pf = cell(idf, row, "proteoform");
    const int start = std::atoi(cell(idf, row, "start_pos").c_str());
    const int end   = std::atoi(cell(idf, row, "end_pos").c_str());
    if (pf.empty() || end <= start) continue;   // no fragment sub-range on this row
    int bare = 0; for (char c : pf) if (c >= 'A' && c <= 'Z') ++bare;   // strip [..]/(..) mod annotations
    TEST_EQUAL(bare, end - start)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// §ID1 -- identification runs with characterization OFF when a sequence is supplied.
//
// Exploration::initiateNextLevel owns identification AND MS3 target selection, with the former above the
// latter, and it used to bail at its entry gate whenever characterization.mode was off. So "no MS3"
// silently meant "no sequence tags, no fragment matches, no identification.tsv row". Identification is now
// gated by the identification section; DISPATCH by its characterization block (ADR-0061).
//
// This section is the ONLY thing that observes that change. It is byte-identical on every golden mode --
// the 9 mode: off modes carry an empty sequence and return at the new gate, and the 13 others already
// identified -- so no golden can see it, and without this the whole engine change would be
// indistinguishable from an empty commit.
/////////////////////////////////////////////////////////////
START_SECTION(identification_runs_without_characterization)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_id1");
  // The same inclusion-pinned cytC recipe §I3 drives, with exactly ONE thing removed: the
  // identification.characterization block, whose presence is the MS3 switch (ADR-0061). The reference
  // stays, and so does ms_settings.ms3 (permitted-but-inert without the block), so the only difference
  // from a run that identifies today is the thing under test. (The old mode "off" flip kept the block's
  // max_targets 10, which bounds the matched fragments behind tic_coverage; identification without a
  // block uses 3. Nothing below reads it.)
  std::string json = buildJsonWithLogDir(dir, true);
  const size_t key = json.find("\"characterization\"");
  ABORT_IF(key == std::string::npos)   // recipe reshaped: the removal would silently be a no-op and §ID1 vacuous
  const size_t comma = json.rfind(',', key);
  const size_t close = json.find('}', key);   // the block holds no nested object
  ABORT_IF(comma == std::string::npos || close == std::string::npos)
  json.erase(comma, close + 1 - comma);
  TEST_TRUE(json.find("\"characterization\"") == std::string::npos)

  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  // (1) Identification RAN. Fails if the entry gate was not relaxed -- and, just as importantly, if the
  // matcher were left to selectNextLevelTargets' default arm, which returns 0 without calling a matcher
  // when the next level's metric is None. mode: off projects exactly that None, so relaxing the gate
  // without naming the matcher produces zero rows here and nothing else in the suite would notice.
  auto idf = TSVFile::parse(dir + "/identification.tsv");
  TEST_TRUE(idf.rows.size() > 0)

  // (2) NO MS3 was dispatched. Fails if the dispatch conditions were DROPPED rather than moved down to
  // the next_cfg.scans[0] read they protect.
  auto cmds = TSVFile::parse(dir + "/scan_commands.tsv");
  int ms3_cmds = 0;
  for (const auto& row : cmds.rows)
    if (cell(cmds, row, "ms_level") == "3") ms3_cmds++;
  TEST_EQUAL(ms3_cmds, 0)

  // (3) The pooled model was NOT built. Fails if the dispatch gate landed BELOW the pooled baseline
  // (tracker feedScan + finalizeMS2) rather than above the scan-config read -- the one placement that
  // still segfaults on a mode: off config carrying no ms_settings.ms3 block.
  auto pooled = TSVFile::parse(dir + "/pooled_identification.tsv");
  TEST_EQUAL(pooled.rows.size(), 0)

  // (4) Every identification row is an MS2 row: with no MS3 acquired there is nothing else to identify.
  bool all_ms2 = true;
  for (const auto& row : idf.rows)
    all_ms2 = all_ms2 && cell(idf, row, "ms_level") == "2";
  TEST_TRUE(all_ms2)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §Y1 -- scan_results.tsv : the identification-yield sentinels, per row type.
//
//   -1  no tagger ran on this spectrum   (MS1 rows, and every MS3 row)
//    0  it ran and read nothing          (a real negative result for a real protein)
//   >0  real count
//
// The -1/0 distinction is the whole reason these columns are not plain counts, so it is what this
// section locks. Exact values are golden-locked in C#; this asserts the vocabulary.
//
// tic_coverage is deliberately NOT in the matrix. It is real and non-negative on MS3 rows (a
// matched-fragment ratio), so asserting tic < 0 there would be wrong -- its -1 means only "identification
// did not run", which on this recipe is never true at MS2 and never asserted at MS3.
/////////////////////////////////////////////////////////////
START_SECTION(results_identification_yield_sentinels_by_row_type)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_y1");
  std::string json = buildJsonWithLogDir(dir, true);   // identifying cytC recipe: MS2 rows carry real counts
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto res = TSVFile::parse(dir + "/scan_results.tsv");
  ABORT_IF(res.rows.size() == 0)

  bool saw_ms1 = false, saw_ms2 = false;
  for (const auto& row : res.rows)
  {
    const int lvl   = std::atoi(cell(res, row, "ms_level").c_str());
    const int tags  = std::atoi(cell(res, row, "tag_count").c_str());
    const int frags = std::atoi(cell(res, row, "fragment_count").c_str());

    if (lvl == 1 || lvl == 3)
    {
      // No tagger runs on a survey or on an MS3 spectrum. Fails if a fill site was missed and the
      // column silently reported 0 instead -- which would read as "ran, found nothing".
      TEST_EQUAL(tags, -1)
      TEST_EQUAL(frags, -1)
      saw_ms1 = saw_ms1 || lvl == 1;
    }
    else if (lvl == 2)
    {
      // Identification ran on this recipe, so 0 is admissible but -1 is not.
      TEST_TRUE(tags >= 0)
      TEST_TRUE(frags >= 0)
      saw_ms2 = true;
    }
  }
  // Both arms must actually have been exercised, or the matrix above proves nothing.
  TEST_TRUE(saw_ms1)
  TEST_TRUE(saw_ms2)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §Y1b -- identification.tsv : the chance-match columns by row kind (ADR-0075).
//
// An own-search MS2 row (its own FLASHExtender score) carries chance_p in (0, 1] and chance_e > 0 and no confirmation_p;
// a winner-re-matched row (flash_extender_score -1) and an MS3 row carry confirmation_p in (0, 1] and no chance_*. The
// cells are scientific strings written from the log10, so they are read by mantissa and exponent (a p of 1e-401 is a
// valid cell no double holds).
// FAILS UNDER: a fill site missed (-1 where a value belongs), a value on the wrong row kind, or a p above 1.
/////////////////////////////////////////////////////////////
START_SECTION(chance_columns_by_row_kind)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_chance");
  std::string json = buildJsonWithLogDir(dir, true);   // the identifying cytC recipe
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto idf = TSVFile::parse(dir + "/identification.tsv");
  ABORT_IF(idf.rows.size() == 0)

  // mantissa and exponent of a cell; false for "-1" or anything that is not d.dde[+-]dd
  auto sci = [](const std::string& s, double& mantissa, int& exponent) {
    const size_t e = s.find('e');
    if (s == "-1" || e == std::string::npos) return false;
    mantissa = std::stod(s.substr(0, e));
    exponent = std::stoi(s.substr(e + 1));
    return mantissa >= 1.0 && mantissa < 10.0;
  };
  auto isProbability = [&](const std::string& s) {
    double m = 0;
    int x = 0;
    return s == "0" || (sci(s, m, x) && (x < 0 || (x == 0 && m <= 1.0)));
  };
  auto isPositive = [&](const std::string& s) {
    double m = 0;
    int x = 0;
    return sci(s, m, x);
  };

  int own = 0;
  for (const auto& row : idf.rows)
  {
    const int lvl = std::atoi(cell(idf, row, "ms_level").c_str());
    const bool rematched = lvl == 2 && toD(cell(idf, row, "flash_extender_score")) == -1.0;
    if (lvl == 2 && !rematched)
    {
      TEST_TRUE(isProbability(cell(idf, row, "chance_p")))
      TEST_TRUE(isPositive(cell(idf, row, "chance_e")))
      TEST_EQUAL(cell(idf, row, "confirmation_p"), "-1")
      ++own;
    }
    else if (rematched || lvl == 3)
    {
      TEST_EQUAL(cell(idf, row, "chance_p"), "-1")
      TEST_EQUAL(cell(idf, row, "chance_e"), "-1")
      TEST_TRUE(isProbability(cell(idf, row, "confirmation_p")))
    }
  }
  TEST_TRUE(own > 0)   // the own-search arm must run, or the matrix above proves nothing
}
END_SECTION

/////////////////////////////////////////////////////////////
// §Y2 -- identification.tsv : fragment_qscores is one qscore per MATCHED fragment.
//
// All five list columns on this stream iterate the same match.fragments vector, so a single alignment
// check covers every one of them. This is what would catch wiring only ONE of the two matchers: the MS2
// leg lives in runTagBasedFragmentMatching_ and the MS3 leg in calibrateAndScore, and they are entirely
// separate code paths, so a half-done job leaves MS3 rows aligned but uniformly zero.
/////////////////////////////////////////////////////////////
START_SECTION(identification_fragment_qscores_align_and_are_probabilities)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  const std::string dir = freshLogDir("lf_y2");
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  runFullCycle(&ida, ms1, ms2);

  auto idf = TSVFile::parse(dir + "/identification.tsv");
  ABORT_IF(idf.rows.size() == 0)

  int rows_with_frags = 0;
  for (const auto& row : idf.rows)
  {
    const int lvl = std::atoi(cell(idf, row, "ms_level").c_str());
    auto qs   = splitTokens(cell(idf, row, "fragment_qscores"), ';');
    auto theo = splitTokens(cell(idf, row, "theoretical_masses"), ';');
    auto ions = splitTokens(cell(idf, row, lvl == 3 ? "ms3_fragments" : "ms2_fragments"), ';');

    TEST_EQUAL(qs.size(), theo.size())
    TEST_EQUAL(qs.size(), ions.size())

    for (const auto& q : qs)
      TEST_TRUE(inUnit(toD(q)))   // qscore is a probability from the same logistic as deconv_qscores

    if (!qs.empty()) rows_with_frags++;
  }
  TEST_TRUE(rows_with_frags > 0)   // an all-empty stream would satisfy every equality above vacuously
}
END_SECTION

/////////////////////////////////////////////////////////////
// §F8-excl -- exclusion (mode 2) tqscore SOFT DE-PRIORITIZATION COVERAGE. NOT an engine bug: the enum is
//   correct (2=exclusion/tqscore reading 'Mass' lines, 3=deep/AllMass). The mode-2 target-log tqscore is a
//   SOFT, iteration-0-only DE-PRIORITIZATION (PrecursorSelection drops tqscore-exceeding masses FIRST, then
//   BACKFILLS any remaining MS2 slots), NOT a hard exclusion. So with a slack slot budget the de-prioritized
//   target is backfilled in iteration 1 and re-selected — the old !hasNear(excl, target) assertion was wrong
//   (it asserted hard elimination, which only the dedicated ProcessScan::processScan_mass_exclusion hard-
//   exclusion test covers). To make the soft de-prioritization OBSERVABLE we drive a RICH multi-precursor
//   survey (ms1_ecoli_rich, >=9 selectable masses/scan) with max_targets==1: the single MS2 slot then goes to
//   a non-suppressed competitor and the de-prioritized target is genuinely selected-OUT. Mode-0 (no log,
//   max_targets==1) confirms the engine WOULD pick that target as its top pick; mode-2 with the target-log
//   then de-prioritizes it out. Set membership only -> drift-stable.
/////////////////////////////////////////////////////////////
START_SECTION(exclusion_mode2_tqscore_suppresses_target_mass)
{
  // Rich co-eluting E. coli survey: >=9 selectable precursors per scan, so a max_targets==1 slot budget is
  // genuinely contended — exactly the condition under which SOFT de-prioritization is observable.
  const std::string FI_MS1_ECOLI = "../../FlashIDA/test-data/spectra/ms1_ecoli_rich.txt";
  auto ms1 = loadTsvScans(FI_MS1_ECOLI);
  auto ms2 = loadTsvScans(FI_MS2_HCD);
  ABORT_IF(ms1.empty() || ms2.empty())

  // target_logs + max_targets vary. tqscore_threshold is read from deconvolution.tqscore_threshold
  // (Config.cpp:302) = 0.9; rt_window 180 >> the tiny ecoli RTs, so every target-log observation is within
  // window of every survey scan.
  auto cfg = [](int mode, int max_targets, const std::string& target_log_json) {
    // target_mode was an int; targeting is a string enum. Mapped from the CODE
    // (PrecursorSelection.cpp:136-139): 2 is in-depth and 3 is exclusion, which is the reverse of
    // what the old doc comments claimed.
    const char* targeting = mode == 1 ? "inclusion"
                          : mode == 2 ? "in_depth"
                          : mode == 3 ? "exclusion_masses" : "none";
    std::ostringstream o;
    o << R"({
      "deconvolution": { "score_threshold": 0.0, "tqscore_threshold": 0.9, "min_charge": 4, "max_charge": 50, "min_mass": 500, "max_mass": 50000, "tol": [10, 10, 10] },
      "precursor_selection": { "rt_window": 180, "targeting": ")" << targeting << R"(", "consider_all_charges": false, "strict_inclusion": false, "tie_threshold": 0.1, "rank_by": "qscore", "max_precursors": )" << max_targets << R"( },
      "quantification": { "enabled": false, "reporter_mz_tol": 0.002, "fold_change_threshold": 1.4 },
      "faims": { "cv_values": [], "max_cv_skip": 0 },
      "ms_settings": { "ms1": { "analyzer": "Orbitrap", "first_mass": 500, "last_mass": 2000, "resolution": 120000, "agc_target": 800000, "max_it": 246 }, "ms2": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29, "resolution": 120000 } },
      "scheduling": { "cycle_time": { "enabled": false, "value_ms": 60000 }, "scan_timeout": { "enabled": false, "value_ms": 30000 }, "agc_interval_seconds": 999999 },
      "files": { "target_logs": [)" << target_log_json << R"(], "inclusion_list": "" }
    })";
    return o.str();
  };

  // Each invocation builds its OWN engine, so each takes its own log folder (tag).
  auto selectedMs2Masses = [&](const std::string& json, const std::string& tag) {
    const std::string dir = freshLogDir(tag);
    std::string full = injectRuntime(json, dir);
    FLASHIda ida(const_cast<char*>(full.c_str()));
    runFullCycle(&ida, ms1, ms2);
    auto cmds = TSVFile::parse(dir + "/scan_commands.tsv");
    std::vector<double> masses;
    for (const auto& row : cmds.rows)
      if (std::atoi(cell(cmds, row, "ms_level").c_str()) == 2)
        masses.push_back(toD(cell(cmds, row, "mono_mass")));
    return masses;
  };

  // 1) DDA baseline (mode 0, no target log, max_targets==1): the top pick per scan. dda aggregates one pick
  //    per scan, so >=2 entries means the survey is productive (NON-VACUITY guard) — NOT a per-scan
  //    >=2-selectable precondition (the slack-vs-tight contrast below is what certifies contention). The mass
  //    we then de-prioritize is dda[0].
  auto dda = selectedMs2Masses(cfg(0, 1, ""), "lf_f8excl_1");
  ABORT_IF(dda.size() < 2)
  const double target = dda[0];

  // 2) Write a target log re-observing `target` twice within rt_window at qscore 0.7
  //    -> tqscore = 1 - (1-0.7)^2 = 0.91 > 0.9. (Mass<TAB>Score=<TAB>Z= format, mirrors test_target_log.log.)
  const std::string log_path = "lf_f8excl_target.log";
  {
    std::ofstream lg(log_path);
    lg << "MS1 RT 0.05 (scan)\n"
       << "Mass " << std::to_string(target) << "\tScore=0.7\tZ=4\n"
       << "MS1 RT 0.10 (scan)\n"
       << "Mass " << std::to_string(target) << "\tScore=0.7\tZ=4\n";
  }

  // 3) Exclusion (mode 2) with that target log, STILL max_targets==1: the lone MS2 slot must go to a
  //    non-suppressed competitor (the rich survey has >=8 others), so the de-prioritized `target` is
  //    selected-OUT of the single slot. With a slack budget it would be backfilled — hence max_targets==1.
  auto excl = selectedMs2Masses(cfg(2, 1, "\"" + log_path + "\""), "lf_f8excl_2");

  auto hasNear = [&](const std::vector<double>& v, double t){
    for (double m : v) if (std::abs(m - t) < 0.5) return true;   // same nominal mass (suppression is per-nominal)
    return false;
  };
  TEST_TRUE(hasNear(dda, target))    // sanity: DDA (mode 0) picks `target` as its top pick
  // §F8-excl SOFT DE-PRIORITIZATION: the mode-2 target-log tqscore (>0.9) is a SOFT iteration-0 de-
  //   prioritization — the engine drops `target` to the back of the iteration-0 ranking. With only ONE MS2
  //   slot and >=8 non-suppressed competitors, `target` loses that slot and does NOT appear among the mode-2
  //   selections. This proves the SOFT de-prioritization path (target de-prioritized, selected only when a
  //   slack slot lets it backfill), distinct from HARD exclusion (covered by
  //   ProcessScan::processScan_mass_exclusion). Set membership only -> drift-stable.
  TEST_TRUE(!hasNear(excl, target))

  // 4) SLACK budget (mode 2, SAME target log, max_targets==64 >> the >=9-19 selectable/scan): iteration 0 can
  //    no longer fill every slot from non-suppressed competitors, so iteration 1 runs WITHOUT the tqscore
  //    filter and BACKFILLS the de-prioritized `target` -> it IS re-selected. This is the decisive SOFT proof:
  //    dropped at budget 1, backfilled at budget 64. A HARD exclusion would suppress it at ANY budget
  //    (that path is covered by ProcessScan::processScan_mass_exclusion).
  auto slack = selectedMs2Masses(cfg(2, 64, "\"" + log_path + "\""), "lf_f8excl_3");
  TEST_TRUE(hasNear(slack, target))

  std::remove(log_path.c_str());
}
END_SECTION

/////////////////////////////////////////////////////////////
// §L1 -- ida_log : all 15 floats plausible + cross-field relationships
/////////////////////////////////////////////////////////////
START_SECTION(ida_log_all15_fields)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  ABORT_IF(ms1.empty())

  const std::string dir = freshLogDir("lf_l1");
  std::string json = buildJsonWithLogDir(dir);
  FLASHIda ida(const_cast<char*>(json.c_str()));

  // Drive the MS1 surveys via the canonical interleaved driver: the engine emits each survey command
  // and we feed the next cytC MS1 scan back stamped with the engine's OWN tracking id (was
  // pushAllScans' fabricated encode(800000+i) ids, which the always-on MS1 gate now rejects -> 0
  // precursors -> empty log). The ida_log is written at MS1 time; ms2 selection is "none" here so MS2
  // commands are recorded but not fed (no MS2 fixture needed). Standard-DDA MS1 selection (qscore,
  // threshold 0.0) still picks the top precursors per cytC scan -> >=1 emitted MS2 command, the
  // faithful analog of the old total>0 (MS2 commands pushed during MS1 processing).
  AcqResult acq = runInterleaved(&ida, ms1, std::vector<ScanData>{});
  TEST_TRUE(acq.ms2_cmds.size() > 0)

  auto parsed = IdaLogger::parseFLASHIdaLog(dir + "/ida.log");
  TEST_TRUE(parsed.size() > 0)
  bool any = false;
  bool any_wider = false;
  for (const auto& entry : parsed)
  {
    for (const auto& p : entry.second)
    {
      any = true;
      TEST_EQUAL(p.size(), 15)
      TEST_TRUE(inMass(p[0]))                       // e0 mass
      TEST_TRUE(inChargeD(p[1]))                    // e1 charge
      TEST_TRUE(inUnit(p[2]))                       // e2 qscore
      TEST_TRUE(posFinite(p[3]))                    // e3 window lo
      TEST_TRUE(p[4] > p[3])                        // e4 window hi > lo
      TEST_TRUE(posFinite(p[5]))                    // e5 precursor intensity
      TEST_TRUE(posFinite(p[6]))                    // e6 precursor mass intensity
      TEST_TRUE(inUnit(p[9]))                       // e9 charge_cos
      TEST_TRUE(nonNegFinite(p[10]))                // e10 charge_snr
      TEST_TRUE(inUnit(p[11]))                      // e11 iso_cos
      TEST_TRUE(nonNegFinite(p[12]))                // e12 snr
      TEST_TRUE(inUnit(p[13]))                      // e13 charge_score
      TEST_TRUE(finiteVal(p[14]))                   // e14 ppm_error
      // e7/e8 ChargeRange is the species' MEASURED charge envelope (ADR-0035 decision 6), read off
      // the PeakGroup the command was built from -- it used to be the trigger charge printed twice,
      // which told every reader of the log that the species was seen at one charge only.
      const int z_lo   = (int)std::lround(p[7]);
      const int z_hi   = (int)std::lround(p[8]);
      const int z_trig = (int)std::lround(p[1]);
      TEST_TRUE(z_lo <= z_hi)                       // well ordered
      TEST_TRUE(z_lo <= z_trig && z_trig <= z_hi)   // the isolated charge is inside the envelope
      TEST_TRUE(z_lo > 0 && z_hi < 100)
      if (z_hi > z_lo) any_wider = true;
    }
  }
  TEST_TRUE(any)
  // The non-vacuity of the block above. A reverted fix -- or an ms2_sources wiring fault falling
  // back to [trigger-trigger] on every line -- satisfies BOTH inequalities everywhere, so only
  // "at least one line reports a genuinely wider envelope" can catch it.
  TEST_TRUE(any_wider)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §L2 -- ida_log : two MS1 scans => two distinct keys
/////////////////////////////////////////////////////////////
START_SECTION(ida_log_multi_scan_distinct_keys)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.size() < 2 || ms2.empty())

  const std::string dir = freshLogDir("lf_l2");
  // Selecting config: a standard-DDA "none" config (enable_ms3=false) logs every MS1 as "0 targets",
  // which parseFLASHIdaLog skips -> no log groups. enable_ms3=true gives ms2 selection="intensity"
  // + inclusion, so each MS1 selects >=1 precursor -> a NON-empty log group.
  std::string json = buildJsonWithLogDir(dir, true);
  FLASHIda ida(const_cast<char*>(json.c_str()));

  // Feed TWO MS1 surveys under the engine's OWN emitted tracking ids (no invented ids). ms1[1] =
  // scan 134 carries the cytC envelope (ms1[0] = scan 132 is a weak edge scan). runFullAcquisition
  // feeds the 2nd survey at rt+1000 (beyond RT_window 180) so its precursor re-selects.
  AcqResult acq = runFullAcquisition(&ida, ms1[1], ms2[0], 300, /*n_ms1=*/2);
  ABORT_IF(acq.ms1_cmds.size() < 2)
  std::string id0(acq.ms1_cmds[0].scan_description, 3), id1(acq.ms1_cmds[1].scan_description, 3);
  TEST_TRUE(id0 != id1)                          // the engine minted two distinct tracking ids

  // What makes the KEYS distinct is now the INSTRUMENT scan number, not the tracking id (ADR-0035):
  // runFullAcquisition steps the fixture's scan_id per replay, so the two surveys are scans 134 and
  // 135 -- what a real instrument would produce, and what FLASHDeconv joins against. Leave the
  // tracking-id assertion above in place: it still pins that the engine is chaining real ids, which
  // is what lets the surveys be fed back at all.
  auto parsed = IdaLogger::parseFLASHIdaLog(dir + "/ida.log");
  TEST_TRUE(parsed.size() >= 2)                  // two non-"0 targets" MS1 groups, distinct scans

  // The keys ARE the fed instrument scan numbers, not the tracking ids -- pin it directly, or a
  // regression to tracking-id keying would still satisfy the >= 2 above.
  const int base_scan = instrumentScanNumberOf(ms1[1]);
  TEST_TRUE(parsed.count(base_scan) == 1)
  TEST_TRUE(parsed.count(base_scan + 1) == 1)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §L3 -- ida_log : Mass= renders identically to AllMass= (ADR-0035 decision 5)
/////////////////////////////////////////////////////////////
START_SECTION(ida_log_mass_matches_allmass_byte_for_byte)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  ABORT_IF(ms1.empty())

  const std::string dir = freshLogDir("lf_l3");
  std::string json = buildJsonWithLogDir(dir);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  AcqResult acq = runInterleaved(&ida, ms1, std::vector<ScanData>{});
  TEST_TRUE(acq.ms2_cmds.size() > 0)

  // RAW TEXT, deliberately NOT parseFLASHIdaLog: that reader atof()s every field into a float,
  // which absorbs exactly the rendering defect under test. The goldens cannot see it either --
  // GoldenNumericComparer tolerances Mass= at RelTol 1e-3, i.e. +/-12.35 Da at 12 kDa, so a wrong
  // Mass= passes a full golden regression with headroom to spare. This assertion is the ONLY gate
  // on ADR-0035 decision 5.
  //
  // Mass= used to be written `std::defaultfloat` with no precision of its own, inheriting the
  // header's setprecision(4) on the first target of an entry and the previous line's Features
  // setprecision(6) thereafter -- and under defaultfloat precision counts SIGNIFICANT DIGITS. The
  // committed goldens still show what that produced: Mass=1.235e+04 against an AllMass= of
  // 12351.3933, and Mass=12383.3 against 12383.3180.
  std::ifstream f(dir + "/ida.log");
  TEST_TRUE(f.good())

  std::vector<std::string> pending;   // Mass= tokens of the entry currently being read
  int entries_checked = 0, targets_checked = 0;
  std::string line;
  while (std::getline(f, line))
  {
    if (line.rfind("Mass=", 0) == 0)   // "AllMass=" does not carry this prefix
    {
      const std::size_t tab = line.find('\t');
      TEST_TRUE(tab != std::string::npos)
      if (tab != std::string::npos) pending.push_back(line.substr(5, tab - 5));
    }
    else if (line.rfind("AllMass=", 0) == 0)
    {
      std::set<std::string> all;
      std::istringstream is(line.substr(8));
      std::string tok;
      while (is >> tok) all.insert(tok);

      for (const std::string& m : pending)
      {
        // Byte-exact, not toleranced. cmd.mono_mass IS pg.getMonoMass() (ScanCommandQueue.cpp), and
        // the selected PeakGroups are drawn from the same DeconvolvedSpectrum that writes AllMass=,
        // so a miss can only mean a precision regression or a provenance break -- never a valid case.
        const bool found = (all.find(m) != all.end());
        if (!found)
          std::cout << "ida.log: Mass=" << m << " is not a token of its entry's AllMass= list"
                    << std::endl;
        TEST_TRUE(found)
        targets_checked++;
      }
      if (!pending.empty()) entries_checked++;
      pending.clear();
    }
  }
  // Fail closed: an empty log, or one whose entries carry no targets, must not read as a pass.
  TEST_TRUE(entries_checked > 0)
  TEST_TRUE(targets_checked > 0)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §L4 -- ida_log : every emitted number renders at its pinned width (drift guard)
/////////////////////////////////////////////////////////////
START_SECTION(ida_log_target_line_precision_is_pinned)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  ABORT_IF(ms1.empty())

  const std::string dir = freshLogDir("lf_l4");
  std::string json = buildJsonWithLogDir(dir);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  AcqResult acq = runInterleaved(&ida, ms1, std::vector<ScanData>{});
  TEST_TRUE(acq.ms2_cmds.size() > 0)

  // Guards the defect CLASS rather than the one instance. Every number in this file goes through
  // ONE ostream whose format flags and precision are STICKY, so a field that does not set its own
  // precision silently inherits the previous field's -- which is precisely how Mass= came to render
  // at 4 significant digits and then 6. Pinning the rendered width of every token means the next
  // field appended to these lines cannot repeat it silently.
  //
  // -1 == scientific notation, which no field here should ever produce; it is the signature of
  // defaultfloat with a precision smaller than the value's exponent.
  auto decimalsOf = [](const std::string& t) -> int {
    if (t.find('e') != std::string::npos || t.find('E') != std::string::npos) return -1;
    const std::size_t dot = t.find('.');
    return (dot == std::string::npos) ? 0 : (int)(t.size() - dot - 1);
  };
  // Split "a-b" on the separating '-', not on a leading sign: the separator is the first '-'
  // preceded by a digit. Window's lower bound is center - width/2 and may in principle be negative.
  auto splitDash = [](const std::string& s, std::string& a, std::string& b) -> bool {
    for (std::size_t i = 1; i < s.size(); ++i)
      if (s[i] == '-' && std::isdigit((unsigned char)s[i - 1]))
      { a = s.substr(0, i); b = s.substr(i + 1); return true; }
    return false;
  };
  auto inner = [](const std::string& v) {   // strip [ ]
    return (v.size() >= 2 && v.front() == '[' && v.back() == ']') ? v.substr(1, v.size() - 2) : v;
  };

  std::ifstream f(dir + "/ida.log");
  TEST_TRUE(f.good())
  int headers = 0, targets = 0, allmass_tokens = 0;
  std::string line;
  while (std::getline(f, line))
  {
    if (line.rfind("MS1 Scan# ", 0) == 0)
    {
      const std::size_t rt = line.find(" RT ");
      TEST_TRUE(rt != std::string::npos)
      if (rt == std::string::npos) continue;
      const std::size_t beg = rt + 4;
      const std::size_t end = line.find(' ', beg);
      // RT is the field whose setprecision(4) leaked into the first target's Mass=.
      TEST_EQUAL(decimalsOf(line.substr(beg, end - beg)), 4)
      headers++;
    }
    else if (line.rfind("AllMass=", 0) == 0)
    {
      std::istringstream is(line.substr(8));
      std::string tok;
      while (is >> tok) { TEST_EQUAL(decimalsOf(tok), 4) allmass_tokens++; }
    }
    else if (line.rfind("Mass=", 0) == 0)
    {
      std::map<std::string, std::string> fld;
      std::istringstream is(line);
      std::string part;
      while (std::getline(is, part, '\t'))
      {
        const std::size_t eq = part.find('=');
        if (eq != std::string::npos) fld[part.substr(0, eq)] = part.substr(eq + 1);
      }
      TEST_EQUAL(fld.size(), 10)         // Mass Z Score Window PrecursorIntensity
                                         // PrecursorMassIntensity Features ChargeRange HCD ID
      // ID is the command's encoded tracking id, not a number: no precision applies to it, and since
      // '.' is a letter of the base-94 alphabet it is pinned by shape rather than by decimalsOf.
      TEST_TRUE(isTrackingId(fld["ID"]))
      TEST_EQUAL(decimalsOf(fld["Mass"]), 4)                       // == AllMass, byte for byte
      TEST_EQUAL(decimalsOf(fld["Z"]), 0)                          // int32_t
      TEST_EQUAL(decimalsOf(fld["Score"]), 5)
      TEST_EQUAL(decimalsOf(fld["PrecursorIntensity"]), 5)
      TEST_EQUAL(decimalsOf(fld["PrecursorMassIntensity"]), 5)
      TEST_EQUAL(decimalsOf(fld["HCD"]), 0)                        // int32_t

      std::string a, b;
      TEST_TRUE(splitDash(inner(fld["Window"]), a, b))
      TEST_EQUAL(decimalsOf(a), 4)
      TEST_EQUAL(decimalsOf(b), 4)

      TEST_TRUE(splitDash(inner(fld["ChargeRange"]), a, b))
      TEST_EQUAL(decimalsOf(a), 0)                                 // ints, both ends
      TEST_EQUAL(decimalsOf(b), 0)

      std::istringstream fs(inner(fld["Features"]));
      std::string ftok;
      int nfeat = 0;
      while (std::getline(fs, ftok, ',')) { TEST_EQUAL(decimalsOf(ftok), 6) nfeat++; }
      TEST_EQUAL(nfeat, 6)
      targets++;
    }
  }
  // Fail closed on every line class this guard covers.
  TEST_TRUE(headers > 0)
  TEST_TRUE(targets > 0)
  TEST_TRUE(allmass_tokens > 0)
}
END_SECTION

/////////////////////////////////////////////////////////////
// §X5 -- scan_description cap (≤15 + NUL) + id/ion round-trip (B4 pinned)
/////////////////////////////////////////////////////////////
START_SECTION(scan_description_cap_roundtrip)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.empty() || ms2.empty())

  // No log folder on purpose: this section only inspects the DRAINED ScanCommand buffers, so an empty
  // log_dir ("open nothing") is the right config -- it writes no files at all.
  std::string json = buildJsonWithLogDir("", true);
  FLASHIda ida(const_cast<char*>(json.c_str()));
  auto cycle = runFullCycle(&ida, ms1, ms2);
  TEST_TRUE(cycle.ms3_cmds.size() > 0)

  for (const auto& c : cycle.ms3_cmds)
  {
    std::string desc(c.scan_description);
    TEST_TRUE(desc.size() <= 15)                 // snprintf(...,16,...) cap (intended instrument limit)
    TEST_TRUE(desc.size() >= 4)
    TEST_TRUE(isTrackingId(desc.substr(0, 3)))   // id prefix round-trips
    TEST_TRUE(desc[3] == 'R' || desc[3] == 'E')  // MS3 recording / exploration marker
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// §X6 -- parent_tracking_id resolution over a full INCLUSION-mode acquisition
//
// Drives the engine the way Flash.cs does: getNextScanCommand -> feed the matching
// scan back stamped with THAT command's engine-emitted scan_description, so every
// MS1->MS2->MS3 link uses the engine's own ids end-to-end (no test-fabricated ids).
// The inclusion-pinned cytC MS3 recipe (buildJsonWithLogDir enable_ms3=true) is the
// C++-facing equivalent of method_inclusion.json + the MS3 mode-1 HCD recipe: target_mode=1
// + inclusion_cytc.txt + the M-starting cytC proteoform.  HARD requirement: EVERY non-empty
// parent_tracking_id in scan_commands.tsv must resolve to an engine-emitted command id, with
// MS2->MS1 / MS3->MS2 lineage.
/////////////////////////////////////////////////////////////
START_SECTION(parent_tracking_id_resolution)
{
  auto ms1 = loadTsvScans(CYTC_MS1);
  auto ms2 = loadTsvScans(CYTC_MS2);
  ABORT_IF(ms1.size() < 2 || ms2.empty())

  const std::string dir = freshLogDir("lf_x6");
  std::string json = buildJsonWithLogDir(dir, true);  // inclusion (target_mode 1) + MS3
  FLASHIda ida(const_cast<char*>(json.c_str()));

  // Single-MS1 engine-chained acquisition: the engine emits the MS1 command, we feed the cytC
  // MS1 back under that id; the resulting MS2s (and any MS3s) chain off the engine's own ids.
  // ms1[1] = scan 134 carries the cytC envelope (ms1[0] = scan 132 is a weak edge scan from which
  // the engine correctly selects 0 precursors).
  AcqResult acq = runFullAcquisition(&ida, ms1[1], ms2[0]);
  TEST_TRUE(acq.ms2_cmds.size() >= 1)  // inclusion mode must trigger >=1 MS2 on the pinned cytC precursor

  auto cmds = TSVFile::parse(dir + "/scan_commands.tsv");

  // Hard plausibility gate: every non-empty parent_tracking_id resolves to a known engine-emitted id.
  // The engine chains ids itself here, so the fed-id universe is empty -- all known ids come from the
  // commands TSV's own tracking_id column (MS1 survey, AGC, MS2, MS3 are all written there).
  std::string err;
  bool resolved = validateParentTrackingIds(cmds, std::vector<std::string>(), err);
  TEST_EQUAL(err, std::string(""))  // surface the offending parent id on failure
  TEST_TRUE(resolved)

  // Explicit lineage: MS2 parents are MS1 ids; MS3 parents are MS2 ids.
  auto level = commandLevels(cmds);
  bool checked_ms2 = false, checked_ms3 = false, lineage_ok = true;
  for (const auto& row : cmds.rows)
  {
    int lvl = std::atoi(cell(cmds, row, "ms_level").c_str());
    std::string parent = cell(cmds, row, "parent_tracking_id");
    if (lvl == 2 && !parent.empty())
    {
      checked_ms2 = true;
      // parent is an MS1 survey: present as a known id but NOT itself an MS2/MS3 command
      auto it = level.find(parent);
      lineage_ok = lineage_ok && (it == level.end() || it->second == 1);
    }
    else if (lvl == 3 && !parent.empty())
    {
      checked_ms3 = true;
      lineage_ok = lineage_ok && level.count(parent) && level[parent] == 2;  // MS3 parent is an MS2
    }
  }
  TEST_TRUE(checked_ms2)
  TEST_TRUE(lineage_ok)
  (void)checked_ms3;  // MS3 rows are recipe-dependent; lineage is asserted WHEN present
}
END_SECTION

/////////////////////////////////////////////////////////////
// §T9 -- cytC REAL-MS3 fragment data via ion-name-keyed real-spectrum feed (skips cleanly if absent)
//
// This section proves the real MS3 path end-to-end on REAL data: under the inclusion-pinned, EXHAUSTIVE
// MS3 mode-1 recipe (buildJsonWithLogDir enable_ms3=true), the engine emits ion-targeted MS3 commands;
// each command's scan_description encodes its precursor fragment ion ({id}R{mass}k@{charge}{ion}{idx}).
// runFullCycle decodes that ion and feeds the matching REAL per-ion MS3 spectrum from the manifest built
// by globbing ms3_cytc_<ion>_scan<N>.txt in the spectra dir; commands whose ion is absent are SKIPPED
// (tolerated). After the slim-down the identification payload is off scan_results: the gate checks each
// MS3 scan_results row has a resolvable parent; the wide MS3 fragment proteoform on scan_commands.ms3_proteoform
// is a clipped fragment (bare<105); >=1 identification MS3 row carries ms3_fragments + tic_coverage; and the
// T-N2 subset (identification ⊆ scan_commands, strictly-narrower>=1) holds on real MS3 data. Guarded on the
// manifest: if no fixtures exist this section asserts nothing and passes. Exact values golden-locked in C#.
/////////////////////////////////////////////////////////////
START_SECTION(results_ms3_real_fragment_data)
{
  // Build the ion -> [ScanData...] manifest by globbing the spectra dir for ms3_cytc_<ion>_scan<N>.txt.
  auto manifest = buildMs3IonManifest("../../FlashIDA/test-data/spectra");
  if (manifest.empty())
  {
    // No real MS3 fragment fixtures available -- skip cleanly (do NOT fabricate). The
    // match-dependent path's exactness is golden-locked in the C# suite.
    TEST_TRUE(true)
  }
  else
  {
    auto ms1 = loadTsvScans(CYTC_MS1);
    auto ms2 = loadTsvScans(CYTC_MS2);  // scan57 ladder -> proteoform context (auto-PTM)
    ABORT_IF(ms1.empty() || ms2.empty())

    const std::string dir = freshLogDir("lf_t9");
    // M-start, inclusion-pinned, MS3 mode-1, EXHAUSTIVE MS3 emission: pass ms3_max_targets=50 (scoped to
    // §T9 only; other enable_ms3 sections keep the engine default ~10). 50 > cytC's ~16-20 detectable
    // fragment ions, so emission stays exhaustive while keeping the section's runtime in check.
    // F9: capture identification.tsv too — the matched-fragment FLOOR now lives there (ms3_fragments), since
    // scan_results fragment_count is sentinelized to -1.
    std::string json = withMs3OffsetStart(buildJsonWithLogDir(dir, true, "HCD", 50));   // ADR-0081: its fixtures' start
    FLASHIda ida(const_cast<char*>(json.c_str()));

    // Mirror the shared harness wiring; feed the REAL per-ion MS3 spectrum keyed by the decoded descriptor ion.
    CycleResult cyc = runFullCycle(&ida, ms1, ms2, &manifest);
    TEST_TRUE(cyc.ms3_cmds.size() > 0)  // engine issued MS3 command(s)

    // Q2: every emitted MS3 command descriptor that carries an ion decodes to a valid, non-truncated ion
    // (ion_type in {a,b,c,x,y,z}, ion_index >= 1). The no-ion form is tolerated (not counted as a failure).
    int decoded_ion_cmds = 0;
    for (const auto& c : cyc.ms3_cmds)
    {
      char t; int idx;
      if (decodeTrailingIon(c.scan_description, t, idx))  // false == no-ion branch (tolerated)
      {
        TEST_TRUE(ionTypeOk(std::string(1, t)) && idx >= 1)
        ++decoded_ion_cmds;
      }
    }
    TEST_TRUE(decoded_ion_cmds > 0)  // >=1 ion-targeted MS3 emitted

    auto cmds  = TSVFile::parse(dir + "/scan_commands.tsv");
    auto res   = TSVFile::parse(dir + "/scan_results.tsv");
    auto level = commandLevels(cmds);

    // The wide MS3 fragment proteoform moved from scan_results to scan_commands.ms3_proteoform. Build a
    // tracking_id -> proteoform map so the fragment-frame checks below join against scan_commands.
    std::map<std::string, std::string> cmd_ms3pf;
    for (const auto& row : cmds.rows)
    {
      if (std::atoi(cell(cmds, row, "ms_level").c_str()) != 3) continue;
      const std::string pf = cell(cmds, row, "ms3_proteoform");
      if (!pf.empty()) cmd_ms3pf[cell(cmds, row, "tracking_id")] = pf;
    }

    // GATE: every MS3 result row is a terminal MS3 with a resolvable MS2 parent (the fragment identity /
    // match now lives on scan_commands + identification, asserted below — no id payload on scan_results).
    int ms3_rows = 0;
    for (const auto& row : res.rows)
    {
      std::string tid = cell(res, row, "tracking_id");
      auto it = level.find(tid);
      if (it == level.end() || it->second != 3) continue;  // MS3 result rows only
      ++ms3_rows;
      TEST_TRUE(isTrackingId(cell(res, row, "parent_tracking_id")))       // resolvable MS2 parent
    }
    TEST_TRUE(ms3_rows > 0)

    // C1: the wide MS3 fragment proteoform on scan_commands is the CLIPPED FRAGMENT (bare-residue count
    // < full cytC 105), not the 105-mer parent it came from. >=1 FED MS3 command must carry it.
    int matched_cmd = 0;
    for (const auto& kv : cmd_ms3pf)
    {
      TEST_TRUE(isProForma(kv.second))
      int bare = 0; for (char ch : kv.second) if (ch >= 'A' && ch <= 'Z') ++bare;
      TEST_TRUE(bare > 0 && bare < 105)   // ISSUE(C1): the clipped b/y fragment, not the 105-mer parent
      ++matched_cmd;
    }
    TEST_TRUE(matched_cmd >= 1)  // Q1 GATE: >=1 FED MS3 command carries a clipped fragment proteoform

    // F9: the matched-fragment FLOOR relocated from scan_results.fragment_count to identification.tsv —
    // >=1 MS3 identification row carries a non-empty ms3_fragments list (matched-ness lives where it belongs).
    auto idf = TSVFile::parse(dir + "/identification.tsv");
    int ms3_id_with_frags = 0;
    for (const auto& row : idf.rows)
    {
      if (std::atoi(cell(idf, row, "ms_level").c_str()) != 3) continue;
      if (cell(idf, row, "ms3_fragments").empty()) continue;
      ++ms3_id_with_frags;
      // C2: MS3 per-ion coverage is a fraction in [0,1] on a matched MS3 identification row.
      double cov = toD(cell(idf, row, "ms3_fragment_coverage"));
      TEST_TRUE(cov >= 0.0 && cov <= 1.0)
      // tic_coverage moved here from scan_results: a matched MS3 scan has a real (>0), in-unit coverage.
      TEST_TRUE(toD(cell(idf, row, "tic_coverage")) > 0.0 && inUnit(toD(cell(idf, row, "tic_coverage"))))
    }
    TEST_TRUE(ms3_id_with_frags >= 1)

    // C1 cross-file tie: for the same MS3 tracking_id, scan_commands' wide fragment proteoform bare-length
    // == identification's fragment span (end_pos - start_pos). Both share the fragment frame; a parent
    // render (105) would break this. Matches by tracking_id, not row order.
    std::map<std::string, int> id_span;
    for (const auto& row : idf.rows)
    {
      if (std::atoi(cell(idf, row, "ms_level").c_str()) != 3) continue;
      if (cell(idf, row, "proteoform").empty()) continue;
      id_span[cell(idf, row, "tracking_id")] =
        std::atoi(cell(idf, row, "end_pos").c_str()) - std::atoi(cell(idf, row, "start_pos").c_str());
    }
    int tied = 0;
    for (const auto& kv : cmd_ms3pf)   // tracking_id -> wide fragment proteoform (scan_commands)
    {
      auto s = id_span.find(kv.first);
      if (s == id_span.end()) continue;
      int bare = 0; for (char ch : kv.second) if (ch >= 'A' && ch <= 'Z') ++bare;
      TEST_EQUAL(bare, s->second)   // scan_commands fragment length == identification fragment span
      ++tied;
    }
    TEST_TRUE(tied >= 1)

    // T9: under Change L the identification MS3 proteoform is a per-scan EQUIV-frame bracket. It no longer
    // satisfies id-subset-of-cmd (it seeds wide over [1,L] and may EXCEED the scan_commands base) nor exact
    // size-equality (it MERGES co-observed mods into one summed shift). What still holds on real MS3 data, and
    // is asserted here: the leaf never SPLITS a cmd mod (leaf count <= cmd count); every leaf range is
    // well-formed; a wide (ambiguous) cmd mod exists to resolve; and the leaf actually RE-BRACKETS vs the wide
    // base on >=1 row -- i.e. the narrower is active and evidence-driven, not a pass-through of the wide base.
    // (This replaces the retired strictly_narrower>=1: pre-fix the leaf==cmd wide gave 0 re-brackets -> FAILS;
    // the pre-fix flip bug re-bracketed to the WRONG place -> the ground-truth anchors, not this row, catch it.)
    int cmp_rows = 0, leaf_active = 0, wide_cmd_ranges = 0;
    for (const auto& row : idf.rows)
    {
      if (std::atoi(cell(idf, row, "ms_level").c_str()) != 3) continue;
      if (cell(idf, row, "ms3_fragments").empty()) continue;   // matched MS3 rows only
      auto cit = cmd_ms3pf.find(cell(idf, row, "tracking_id"));
      if (cit == cmd_ms3pf.end()) continue;                    // need the paired scan_commands proteoform
      auto id_ranges  = parseModRanges(cell(idf, row, "proteoform"));
      auto cmd_ranges = parseModRanges(cit->second);           // wide fragment from scan_commands
      TEST_TRUE(id_ranges.size() <= cmd_ranges.size())         // Change L merges co-observed mods; never splits
      for (const auto& cr : cmd_ranges)
        if (cr.first != cr.second) ++wide_cmd_ranges;          // an ambiguous (wide) cmd mod exists to resolve
      for (size_t k = 0; k < id_ranges.size(); ++k)
        TEST_TRUE(id_ranges[k].first >= 1 && id_ranges[k].first <= id_ranges[k].second)   // well-formed range
      if (id_ranges != cmd_ranges) ++leaf_active;              // leaf re-bracketed (narrowed/widened/merged) vs base
      ++cmp_rows;
    }
    TEST_TRUE(cmp_rows >= 1)
    // Precondition for the "leaf active" check to be meaningful: >=1 compared row must carry a WIDE (ambiguous)
    // scan_commands mod. If a future FLASHExtender/fixture change localized every MS3 mod, this fails with a
    // self-explaining message instead of an opaque leaf_active miss.
    TEST_TRUE(wide_cmd_ranges >= 1)
    TEST_TRUE(leaf_active >= 1)   // the leaf narrower is active & evidence-driven, not a copy of the wide base
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// §IONP -- ion-decode parity vectors (C# <-> C++ drift guard)
//
// decodeTrailingIonKey (FLASHIda_TestHelpers.h) and the C# DecodeIonFromScanDescription
// (FLASHIdaLogGolden_test.cs) MUST decode the trailing precursor-ion key identically,
// byte-for-byte. These are the SHARED parity vectors used in BOTH suites (the C# twin
// asserts the same table). Each row: a raw scan_description and its expected ion key
// (or the no-ion / malformed form, which must decode to "none"). Covers the
// '@'-inside-the-id, multi-digit charge+index, no-ion, MS1-survey, invalid-type, and
// index-0 / empty edge cases. If this section diverges, the two decoders have drifted.
/////////////////////////////////////////////////////////////
START_SECTION(ion_decode_parity_vectors)
{
  struct Vec { const char* desc; bool ok; const char* expected; };
  const Vec vectors[] = {
    {"!#@R4.450k@5y38", true,  "y38"},   // '@' INSIDE the 3-char id (!#@); rfind/LAST '@' is the charge delim
    {"!!!R1.000k@2b10", true,  "b10"},
    {"AAAR12.351k@3y5", true,  "y5"},
    {"JJJR2.0k@12c144", true,  "c144"},  // multi-digit charge + index
    {"!!!R5.0k@4",      false, ""},      // no-ion form (nothing after the charge digits)
    {"!!\"S",           false, ""},      // MS1 survey descriptor, no '@'
    {"!!!R5.0k@2d10",   false, ""},      // invalid ion type 'd'
    {"!!!R5.0k@2y0",    false, ""},      // index 0 (<1) invalid
    {"",                false, ""},      // empty
  };
  for (const auto& v : vectors)
  {
    std::string key;
    bool decoded = decodeTrailingIonKey(std::string(v.desc), key);
    TEST_EQUAL(decoded, v.ok)
    if (v.ok) { TEST_EQUAL(key, std::string(v.expected)) }
  }
}
END_SECTION

/////////////////////////////////////////////////////////////

END_TEST
