// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>

#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include "FLASHIda_EventCapture.h"

using namespace OpenMS;

// Guards the two-decision-section config schema: the projection that derives every level's
// selection state from characterization.mode, name resolution for ms_settings.additional_ms2, and
// the validation that replaced four different silent guesses.
//
// One binary with four sections rather than four binaries, deliberately: a C++ test runs in CI only
// if it is listed in BOTH the build --target list and the ctest -R alternation in
// .github/workflows/flashida-ci.yml. Four registrations are four chances to build a test that never
// executes.

namespace
{
  // Minimal loadable config. `extra` is spliced in at the top level so a section can add or
  // override whatever it is probing.
  std::string cfgJson(const std::string& precursor_extra = "",
                      const std::string& identification = "",
                      const std::string& ms_settings_extra = "")
  {
    return std::string(R"({
      "deconvolution": { "tol": [10, 10, 10] },
      "precursor_selection": { "rank_by": "qscore", "max_precursors": 5)") + precursor_extra + R"( },
      )" + identification + R"(
      "ms_settings": {
        "ms1": { "analyzer": "Orbitrap", "resolution": 120000 },
        "ms2": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29 })"
        + ms_settings_extra + R"(
      }
    })";
  }

  // ADR-0049 sections (characterization.method / refine / discriminating).
  const std::string kMs3 =
    R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })";

  std::string refineMessage(const std::string& json)
  {
    try { Config c(json); } catch (const std::exception& e) { return std::string(e.what()); }
    return std::string("<no exception>");
  }

  bool contains(const std::string& hay, const std::string& needle)
  {
    return hay.find(needle) != std::string::npos;
  }
}

START_TEST(Config_SchemaProjection, "$Id$")

// ---------------------------------------------------------------------------------------------
START_SECTION(projection_covers_all_three_levels)
{
  // THE regression this file exists for.
  //
  // MSLevelConfig::selection defaults to None (it defaulted to Intensity, which meant merely
  // DEFINING a scan config switched a level on). With that default, a projection that assigns only
  // levels 2 and 3 leaves level 1 at None -- and FLASHIda.cpp:168 then short-circuits before MS1
  // selection, so the instrument acquires NOTHING AT ALL, silently. No golden would show a wrong
  // value; the run is simply empty. Assert level 1 explicitly.
  {
    Config cfg(cfgJson());  // mode: off
    TEST_EQUAL((int)cfg.level(1).selection, (int)SelectionMetric::QScore)
    TEST_EQUAL((int)cfg.level(2).selection, (int)SelectionMetric::None)
    TEST_EQUAL((int)cfg.level(3).selection, (int)SelectionMetric::None)
    TEST_EQUAL(cfg.level(1).max_targets, 5)   // max_precursors == the MS2 count
  }

  // rank_by drives level 1 and is INDEPENDENT of mode: MS3 off must not disable MS1 selection.
  {
    Config cfg(cfgJson(R"(, "rank_by": "intensity")"));
    TEST_EQUAL((int)cfg.level(1).selection, (int)SelectionMetric::Intensity)
    TEST_EQUAL((int)cfg.level(2).selection, (int)SelectionMetric::None)
  }

  // mode != off turns BOTH downstream gates on together. MS3 requires level 2 AND level 3 non-None
  // (FLASHIda.cpp:366, Exploration.cpp:728 and :730); driving both from one enum is what makes
  // "MS3 on with MS2 off" unrepresentable instead of merely discouraged.
  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "max_targets": 7, "min_fragment_charge": 2 } },)",
      R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })"));
    TEST_EQUAL((int)cfg.level(1).selection, (int)SelectionMetric::QScore)
    TEST_EQUAL(cfg.level(2).selection != SelectionMetric::None, true)
    TEST_EQUAL(cfg.level(3).selection != SelectionMetric::None, true)
    // Authored in characterization, READ off level 2 -- the budget and fragment-charge floor are
    // consumed at ProteoformTracker.cpp:354 and Exploration.cpp:800.
    TEST_EQUAL(cfg.level(2).max_targets, 7)
    TEST_EQUAL(cfg.level(2).min_charge, 2)
    TEST_EQUAL((int)cfg.characterization().objective, (int)CharacterizationObjective::Ambiguity)
  }

  // coverage derives the other objective from the same key.
  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "coverage" } },)",
      R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })"));
    TEST_EQUAL((int)cfg.characterization().objective, (int)CharacterizationObjective::Coverage)
  }

  // fragments (ADR-0052) carries its own objective -- without it the mode would run as ambiguity --
  // and switches levels 2 and 3 on like every other on-value.
  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments" } },)",
      R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })"));
    TEST_EQUAL((int)cfg.characterization().mode, (int)CharacterizationMode::Fragments)
    TEST_EQUAL((int)cfg.characterization().objective, (int)CharacterizationObjective::Fragments)
    TEST_EQUAL(cfg.level(2).selection != SelectionMetric::None, true)
    TEST_EQUAL(cfg.level(3).selection != SelectionMetric::None, true)
  }

  // levels_ is always {1,2,3}. toleranceList() walks it POSITIONALLY to build the DoubleList that
  // constructs Deconvolution, so a level going missing would shift every tols_[ms_level-1] index.
  {
    Config cfg(cfgJson());
    TEST_EQUAL(cfg.levels().size(), 3)
  }
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// The fourth mode (ADR-0023). It needed no edit in applyCharacterizationMode_ -- levels 2 and 3
// derive from `mode != Off`, an inequality rather than an enumeration of on-values -- and this
// section is what pins that. If anyone rewrites the projection as a list of on-values, level 1 or
// the level-2/3 pair silently drops out for exhaustive, and the failure is an empty run rather than
// a wrong value.
START_SECTION(exhaustive_projects_every_level)
{
  const std::string ms3 =
    R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })";

  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "exhaustive", "max_targets": 3, "min_target_mass": 700 } },)", ms3));

    // Level 1 MUST be assigned, and from rank_by rather than from the mode. MSLevelConfig::selection
    // defaults to None, and an unassigned level 1 makes FLASHIda.cpp short-circuit EVERY MS1 -- the
    // instrument acquires nothing at all, silently, with no wrong value anywhere to notice.
    TEST_EQUAL((int)cfg.level(1).selection, (int)SelectionMetric::QScore)
    TEST_EQUAL(cfg.level(2).selection != SelectionMetric::None, true)
    TEST_EQUAL(cfg.level(3).selection != SelectionMetric::None, true)

    // Authored in characterization, read off level 2. The level's own default is 10, so this
    // distinguishes "projected" from "left at the default".
    TEST_EQUAL(cfg.level(2).max_targets, 3)

    // The mode carries its OWN objective. objective defaults to Ambiguity, so a mode that assigned
    // only `mode` would be byte-identical to "ambiguity" everywhere the engine actually branches.
    TEST_EQUAL((int)cfg.characterization().objective, (int)CharacterizationObjective::Exhaustive)
    TEST_REAL_SIMILAR(cfg.characterization().min_target_mass, 700.0)
  }

  // A fourth legal value did not loosen the strictness: unknown and wrong-case mode values still
  // throw, and so does an unknown key beside the new one.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "Exhaustive" } },)", ms3)))
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "exhaustve" } },)", ms3)))
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "P" }, "characterization": { "mode": "exhaustive", "min_targt_mass": 700 } },)", ms3)))

  // min_target_mass is a plain optional key, not an exhaustive-only one: it parses under any mode
  // and simply goes unread. Gating it on the mode would make toggling the mode off a two-key edit.
  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "min_target_mass": 900 } },)", ms3));
    TEST_REAL_SIMILAR(cfg.characterization().min_target_mass, 900.0)
    TEST_EQUAL((int)cfg.characterization().objective, (int)CharacterizationObjective::Ambiguity)
  }

  // Absent => 0, i.e. off. This is what keeps every existing config's pool unchanged.
  {
    Config cfg(cfgJson());
    TEST_REAL_SIMILAR(cfg.characterization().min_target_mass, 0.0)
  }
}
END_SECTION

// ---------------------------------------------------------------------------------------------
START_SECTION(scan_name_resolution)
{
  const std::string two_extra_scans =
    R"(, "additional_ms2": {
         "etd_extra": { "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 10 },
         "aaa_first": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 20 } })";

  // ORDER COMES FROM THE REFERENCE ARRAY, never from iterating the map. nlohmann's object_t is a
  // std::map, so map iteration would sort these alphabetically and put aaa_first before etd_extra
  // -- silently reordering MS2 dispatch, and with it scan_commands row order and child_ids.
  {
    Config cfg(cfgJson(R"(, "additional_scans": ["etd_extra", "aaa_first"])",
                       "", two_extra_scans));
    TEST_EQUAL(cfg.level(2).scans.size(), 3)             // ms2 + two extras
    TEST_EQUAL(cfg.level(2).scans[0].activation, "HCD")  // ms_settings.ms2 always first
    TEST_EQUAL(cfg.level(2).scans[1].activation, "ETD")  // array order, NOT alphabetical
    TEST_EQUAL(cfg.level(2).scans[2].collision_energy, 20)
  }

  // A definition that nobody references is NOT in the roster, so it never fires.
  {
    Config cfg(cfgJson("", "", two_extra_scans));
    TEST_EQUAL(cfg.level(2).scans.size(), 1)
  }

  // Dangling reference: hard error, and the message lists what IS defined.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "additional_scans": ["nope"])",
                   "", two_extra_scans)))

  // Duplicate reference.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "additional_scans": ["etd_extra", "etd_extra"])",
                   "", two_extra_scans)))

  // Name grammar: outer map keys are user-authored so they cannot be allowlisted; they are
  // validated as snake_case identifiers instead.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", "",
      R"(, "additional_ms2": { "ETD Extra": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 20 } })")))

  // Reserved words would make a reference ambiguous with a level name or with "no scans".
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", "",
      R"(, "additional_ms2": { "none": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 20 } })")))

  // Inner objects are still validated against the 17-key scan allowlist. Returning early for any
  // Dictionary (the old C#-side behaviour) would let this load clean and drop the key.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", "",
      R"(, "additional_ms2": { "bad": { "IsolationMode": "Quadrupole" } })")))

  // Array form is a migration error, not a generic unknown-key one.
  TEST_EXCEPTION(std::invalid_argument,
    Config(std::string(R"({ "deconvolution": { "tol": [10,10,10] },
      "ms_settings": { "ms1": {}, "ms2": [ { "activation": "HCD", "collision_energy": 29 } ] } })")))

  // So is a surviving selection_strategy block.
  TEST_EXCEPTION(std::invalid_argument,
    Config(std::string(R"({ "deconvolution": { "tol": [10,10,10] },
      "selection_strategy": { "ms1": { "selection": "qscore" } } })")))
}
END_SECTION

// ---------------------------------------------------------------------------------------------
START_SECTION(enum_strictness)
{
  // Four parsers used to guess on an unrecognised value, and they guessed in DIFFERENT directions:
  //   selection  -> Intensity  (a typo ENABLED a level)
  //   metric     -> None       (a typo collapsed an N-variant sweep to one scan)
  //   objective  -> Ambiguity  (a typo silently picked an objective)
  // A characterization block's mode names an objective (ADR-0061): "off" is refused, and so is any typo.

  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "Off" } },)")))     // wrong case
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "covrage" } },)"))) // typo
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "rank_by": "QScore")")))                            // wrong case
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "targeting": "exclusion")")))                       // near-miss: it is exclusion_masses
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "fragmentcount" })")))

  // The legal values still load.
  {
    Config a(cfgJson(R"(, "targeting": "in_depth")"));
    TEST_EQUAL(a.targeting().mode, 2)          // 2 is IN-DEPTH per PrecursorSelection.cpp:138-141,
    Config b(cfgJson(R"(, "targeting": "exclusion_masses")"));
    TEST_EQUAL(b.targeting().mode, 3)          // ...and 3 is exclusion. The old doc comments had
  }                                            // these two the wrong way round in three files.

  // tolerance_ppm is first-class; leaving it in the overrides map is an explicit error rather than
  // the old silent drop (it used to be extracted and ERASED before Exploration.cpp:605 tested that
  // same map for emptiness to decide whether to acquire the production scan).
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "mass_count", "overrides": { "tolerance_ppm": "8" } })")))
}
END_SECTION

// ---------------------------------------------------------------------------------------------
START_SECTION(sweep_step_and_required_scan_validation)
{
  // A non-positive step is not a no-op: Exploration.cpp's
  //     for (ce = ce_min; ce <= ce_max + 1e-9; ce += ce_step)
  // never advances, so it spins forever INSIDE processScan -- on the C# ActionBlock thread, with
  // the instrument still waiting for commands. A hang, not an error. Validated on NEITHER side
  // before this change.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "mass_count", "ce_min": 15, "ce_max": 50, "ce_step": 0 })")))
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "mass_count", "ce_min": 15, "ce_max": 50, "ce_step": -1 })")))
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "mass_count", "reaction_time_min": 1, "reaction_time_max": 9, "reaction_time_step": 0 })")))

  // A valid sweep loads.
  {
    Config cfg(cfgJson(R"(, "exploration": { "metric": "mass_count", "ce_min": 15, "ce_max": 50, "ce_step": 1 })"));
    TEST_EQUAL((int)cfg.level(2).exploration, (int)ExplorationMetric::MassCount)
    // Unset exploration tolerance falls back to the level's base tol, matching what the old
    // overrides path produced.
    TEST_REAL_SIMILAR(cfg.level(2).exploration_tolerance_ppm, 10.0)
  }

  // mode != off REQUIRES ms_settings.ms3. This is the converse of "mode: off does not FORBID an
  // ms3 block", and it is the direction that segfaults: Exploration::initiateNextLevel reads
  // next_cfg.scans[0] unguarded, so a reachable MS3 with no level-3 scan config is an OOB read.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity" } },)")))

  // MS3 also requires a protein sequence: a characterization block lives inside identification, whose
  // reference is required (ADR-0061).
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "characterization": { "mode": "ambiguity" } },)",
      R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })")))

  // ...and an identification without characterization does NOT forbid an ms3 block, so switching MS3
  // off is deleting that one block.
  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" } },)",
      R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })"));
    TEST_EQUAL((int)cfg.level(3).selection, (int)SelectionMetric::None)
  }
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// The two charge-acquisition keys (ADR-0016). Both take the same three values through one shared
// parse, and both default to Single so an existing config is unaffected.
START_SECTION(charge_acquisition_modes_parse)
{
  // Absent => Single at both levels. This is what keeps the feature byte-identical when unused.
  {
    Config cfg(cfgJson());
    TEST_EQUAL((int)cfg.targeting().precursor_charges, (int)ChargeAcquisitionMode::Single)
    TEST_EQUAL((int)cfg.characterization().fragment_charges, (int)ChargeAcquisitionMode::Single)
  }

  {
    Config cfg(cfgJson(R"(, "precursor_charges": "separate")"));
    TEST_EQUAL((int)cfg.targeting().precursor_charges, (int)ChargeAcquisitionMode::Separate)
  }
  {
    Config cfg(cfgJson(R"(, "precursor_charges": "multiplexed")"));
    TEST_EQUAL((int)cfg.targeting().precursor_charges, (int)ChargeAcquisitionMode::Multiplexed)
  }
  {
    Config cfg(cfgJson("",
        R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "fragment_charges": "multiplexed" } },)",
        R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })"));
    TEST_EQUAL((int)cfg.characterization().fragment_charges, (int)ChargeAcquisitionMode::Multiplexed)
  }
}
END_SECTION

// An unknown VALUE throws rather than defaulting. The whole reason characterization.mode was made to
// throw is that its predecessor silently mapped anything-but-"coverage" to ambiguity, so a typo'd
// mode meant the opposite of what it said. Same failure shape here: a typo'd "Multiplexed" that
// quietly meant "single" would look like the feature simply not working.
START_SECTION(charge_acquisition_unknown_value_throws)
{
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "precursor_charges": "Multiplexed")")))
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "precursor_charges": "all")")))
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("",
          R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "fragment_charges": "Separate" } },)",
          R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })")))
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// ADR-0059: precursor_selection.charge_selection (and the retired reselect_charges).
START_SECTION(charge_selection_parses)
{
  TEST_EQUAL((int)Config(cfgJson()).targeting().charge_selection, (int)ChargeSelection::Snr)   // absent => snr
  TEST_EQUAL((int)Config(cfgJson(R"(, "charge_selection": "snr")")).targeting().charge_selection, (int)ChargeSelection::Snr)
  TEST_EQUAL((int)Config(cfgJson(R"(, "charge_selection": "qscore")")).targeting().charge_selection, (int)ChargeSelection::Qscore)
  TEST_EQUAL((int)Config(cfgJson(R"(, "charge_selection": "intensity")")).targeting().charge_selection, (int)ChargeSelection::Intensity)
  TEST_EQUAL((int)Config(cfgJson(R"(, "charge_selection": "purity")")).targeting().charge_selection, (int)ChargeSelection::Purity)
}
END_SECTION

START_SECTION(charge_selection_unknown_value_throws)
{
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "charge_selection": "SNR")")))
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "charge_selection": "purest")")))
  try
  {
    Config bad(cfgJson(R"(, "charge_selection": "purest")"));
  }
  catch (const std::invalid_argument& e)
  {
    const std::string msg = e.what();
    for (const char* v : {"\"snr\"", "\"qscore\"", "\"intensity\"", "\"purity\""})
      TEST_EQUAL(msg.find(v) != std::string::npos, true)   // the error names all four values
  }
}
END_SECTION

START_SECTION(purity_under_multiplexed_throws)
{
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson(R"(, "charge_selection": "purity", "precursor_charges": "multiplexed")")))
  // single and separate load; so does any other rule under multiplexed.
  Config single(cfgJson(R"(, "charge_selection": "purity", "precursor_charges": "single")"));
  Config separate(cfgJson(R"(, "charge_selection": "purity", "precursor_charges": "separate")"));
  Config mux(cfgJson(R"(, "charge_selection": "intensity", "precursor_charges": "multiplexed")"));
  TEST_EQUAL((int)separate.targeting().charge_selection, (int)ChargeSelection::Purity)
  TEST_EQUAL((int)mux.targeting().charge_selection, (int)ChargeSelection::Intensity)
}
END_SECTION

// Retired before it shipped: every survey now re-plans the waiting work of its CV, so there is
// nothing left to switch. Either value is a migration error, and the message names the ADR.
START_SECTION(reselect_charges_is_a_migration_error)
{
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "reselect_charges": true)")))
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "reselect_charges": false)")))
  try
  {
    Config bad(cfgJson(R"(, "reselect_charges": false)"));
  }
  catch (const std::invalid_argument& e)
  {
    const std::string msg = e.what();
    TEST_EQUAL(msg.find("reselect_charges is retired") != std::string::npos, true)
    TEST_EQUAL(msg.find("ADR-0060") != std::string::npos, true)
  }
}
END_SECTION

// The retired bool gets a migration error naming its replacement, not the generic unknown-key
// message -- checked before the allowlist precisely so the message can be specific.
START_SECTION(ms3_all_charges_is_a_migration_error)
{
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("",
          R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "ms3_all_charges": true } },)",
          R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })")))
}
END_SECTION

// Same treatment for the retired developer flag (ADR-0021). It earns a specific message rather than
// the generic unknown-key one for a reason peculiar to this key: its documented job was exclusion
// KEYING, but it was also the only thing that made precursor_charges: "separate" fan out. A reader
// told merely "unknown key" would remove it and silently lose the multi-charge acquisition they were
// relying on, with nothing pointing at "separate" as the replacement. Both values must throw --
// `false` was the default, so a config carrying it is the common case, not the exotic one.
START_SECTION(charge_based_exclusion_is_a_migration_error)
{
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "charge_based_exclusion": true)")))
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(R"(, "charge_based_exclusion": false)")))
}
END_SECTION

// Drift guard, C++ half (ADR-0030). ScanFactory.NeedsReactionTime is the other half, pinned by
// ScanFactoryTests.NeedsReactionTime_MatchesEngineActivationSet.
//
// These predicates now answer TWO questions that used to be answered separately, which is what makes
// pinning them worthwhile. In Config they said which parameters an activation must arrive with; in
// Exploration::buildVariants_ they now also decide which axis of a sweep varies and which axis that
// activation's baseline zeroes; and in C# the reaction-time half decides whether the ReactionTime key
// reaches the instrument at all. A set that drifts therefore changes what is acquired and what is
// commanded, without changing anything the engine logs.
//
// Exact sets, not spot checks: an over-broad predicate is the failure that matters. Adding "CID" to
// needsReactionTime would start emitting a reaction time on every CID scan, and no existing assertion
// anywhere would notice.
START_SECTION(activation_coupling_predicates_are_the_declared_set)
{
  TEST_EQUAL(needsReactionTime("ETD"), true)
  TEST_EQUAL(needsReactionTime("EThcD"), true)
  TEST_EQUAL(needsReactionTime("ETciD"), true)
  TEST_EQUAL(needsReactionTime("HCD"), false)
  TEST_EQUAL(needsReactionTime("CID"), false)
  TEST_EQUAL(needsReactionTime("UVPD"), false)
  TEST_EQUAL(needsReactionTime(""), false)
  TEST_EQUAL(needsReactionTime("etd"), false)     // ordinal, case-sensitive -- see the C# mirror
  TEST_EQUAL(needsReactionTime("EtCID"), false)   // the one spelling is ETciD (PSI-MS MS:1003182; ADR-0054 d.7)

  TEST_EQUAL(needsCollisionEnergy("HCD"), true)
  TEST_EQUAL(needsCollisionEnergy("CID"), true)
  TEST_EQUAL(needsCollisionEnergy("EThcD"), true)
  TEST_EQUAL(needsCollisionEnergy("ETciD"), true)
  TEST_EQUAL(needsCollisionEnergy("ETD"), false)
  TEST_EQUAL(needsCollisionEnergy("UVPD"), false)
  TEST_EQUAL(needsCollisionEnergy(""), false)
  TEST_EQUAL(needsCollisionEnergy("hcd"), false)
  TEST_EQUAL(needsCollisionEnergy("EtCID"), false)

  // EThcD and ETciD are the activations in both sets, and that is load-bearing: it is what makes
  // buildVariants_ take the cross-product branch and sweep BOTH axes for them.
  TEST_EQUAL(needsCollisionEnergy("EThcD") && needsReactionTime("EThcD"), true)
  TEST_EQUAL(needsCollisionEnergy("ETciD") && needsReactionTime("ETciD"), true)
}
END_SECTION

// Exact set, as the activation predicates above: the engine now BRANCHES on this string (ADR-0045 --
// a trap pre-scan is not deconvolved, and a trap sweep must use remaining_precursor), so a value the
// set does not name must fail at load rather than miss both gates and reach the instrument verbatim.
START_SECTION(analyzer_is_a_closed_set)
{
  TEST_EQUAL(isKnownAnalyzer("Orbitrap"), true)
  TEST_EQUAL(isKnownAnalyzer("IonTrap"), true)
  TEST_EQUAL(isKnownAnalyzer(""), true)          // five of the six parse sites default to "" (= instrument method default)
  TEST_EQUAL(isKnownAnalyzer("iontrap"), false)  // ordinal, case-sensitive
  TEST_EQUAL(isKnownAnalyzer("Iontrap"), false)
  TEST_EQUAL(isKnownAnalyzer("ITMS"), false)
  TEST_EQUAL(isKnownAnalyzer("FTMS"), false)
  TEST_EQUAL(isTrapAnalyzer("IonTrap"), true)
  TEST_EQUAL(isTrapAnalyzer("Orbitrap"), false)
  TEST_EQUAL(isTrapAnalyzer(""), false)          // unset is NOT the trap: a method-default trap is invisible to the rule (ADR-0045, recorded gap)

  // Load-time enforcement at both kinds of site: a scan object, and overrides.analyzer.
  auto probe = [](const std::string& ms2_analyzer, const std::string& override_analyzer) {
    return std::string(R"({
      "deconvolution": { "tol": [10, 10, 10] },
      "precursor_selection": { "rank_by": "qscore", "max_precursors": 3,
        "exploration": { "metric": "remaining_precursor", "ce_min": 20.0, "ce_max": 30.0, "ce_step": 5.0,
                         "overrides": { "analyzer": ")" + override_analyzer + R"(" } } },
      "ms_settings": {
        "ms1": { "analyzer": "Orbitrap", "resolution": 120000 },
        "ms2": { "analyzer": ")" + ms2_analyzer + R"(", "activation": "HCD", "collision_energy": 29 }
      }
    })");
  };
  Config ok_a{probe("Orbitrap", "IonTrap")};   // positive control
  Config ok_b{probe("", "Orbitrap")};          // "" is legal in a scan object
  TEST_EXCEPTION(std::invalid_argument, Config(probe("Iontrap", "IonTrap")))   // scan object
  TEST_EXCEPTION(std::invalid_argument, Config(probe("Orbitrap", "iontrap")))  // overrides
  TEST_EXCEPTION(std::invalid_argument, Config(probe("FTMS", "Orbitrap")))

  // A present-but-null analyzer keeps today's behaviour: the generated schema reference carries nulls.
  const std::string null_ms1 = R"({ "deconvolution": { "tol": [10,10,10] },
    "precursor_selection": { "rank_by": "qscore", "max_precursors": 3 },
    "ms_settings": { "ms1": { "analyzer": null, "resolution": 120000 },
                     "ms2": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29 } } })";
  Config ok_c{null_ms1};
  TEST_STRING_EQUAL(ok_c.level(1).scans[0].analyzer, "")
  // A non-string, non-null value is a typo, not a default. FAILS WHEN the check runs on the coerced
  // std::string: str()'s is_string() guard turns 5 into "" and the config would load clean.
  const std::string int_ms1 = R"({ "deconvolution": { "tol": [10,10,10] },
    "precursor_selection": { "rank_by": "qscore", "max_precursors": 3 },
    "ms_settings": { "ms1": { "analyzer": 5, "resolution": 120000 },
                     "ms2": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29 } } })";
  TEST_EXCEPTION(std::invalid_argument, Config{int_ms1})
}
END_SECTION

// An authored scan config pairing an activation with a zero on its coupled axis LOADS (ADR-0030).
// This used to throw. The guard's stated purpose was to stop ScanFactory silently dropping a zero
// reaction time so the instrument fell back to its own method default; that key is now gated on the
// activation rather than the value, so the value reaches the instrument and the silence is gone.
// Both branches were dropped together, so ETD and HCD stay symmetric.
// The sweep GRID is authored, not floored (ADR-0029): Exploration raises only its own synthesized
// baseline to MIN_REACTION_TIME_MS. So a grid starting below the floor would put a scan the
// instrument rejects into every sweep, AND -- because the baseline would no longer coincide with the
// grid's first point -- resurrect the duplicate reference scan the suppression rule removes. Both
// failures are visible only on the hardware, so this rejects the config at load instead.
//
// Both arms matter. The ETD arm is the guard; the HCD arm is what stops it being written over-broad,
// since reaction_time_min defaults to 0 and every CE-only config leaves it there.
START_SECTION(etd_sweep_rejects_sub_floor_reaction_time_min)
{
  auto sweep = [](const std::string& acts, const std::string& rt_min) {
    return R"(, "exploration": { "metric": "mass_count", "ce_min": 15, "ce_max": 50, "ce_step": 5,
                                 "reaction_time_min": )" + rt_min + R"(, "reaction_time_max": 20,
                                 "reaction_time_step": 5, "activations": [)" + acts + R"(] })";
  };

  // ETD swept + a sub-floor reaction_time_min -> rejected.
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(sweep(R"("ETD")", "0"))))
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(sweep(R"("ETD")", "0.01"))))
  // EThcD sweeps BOTH axes, so it needs the reaction time too.
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(sweep(R"("EThcD")", "0"))))
  // One offending activation in a list is enough.
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(sweep(R"("HCD", "ETD")", "0"))))

  // At the floor exactly, and above it -> accepted.
  Config at_floor{cfgJson(sweep(R"("ETD")", "0.03"))};
  TEST_REAL_SIMILAR(at_floor.level(2).rt_min, MIN_REACTION_TIME_MS)
  Config above{cfgJson(sweep(R"("ETD")", "5"))};
  TEST_REAL_SIMILAR(above.level(2).rt_min, 5.0)

  // NOT over-broad: a CE-only sweep leaves reaction_time_min at its 0 default and must still load.
  // Getting this wrong would reject every committed exploration config except the ETD one.
  Config hcd_only{cfgJson(sweep(R"("HCD")", "0"))};
  TEST_REAL_SIMILAR(hcd_only.level(2).rt_min, 0.0)
  Config cid_only{cfgJson(sweep(R"("CID")", "0"))};
  TEST_REAL_SIMILAR(cid_only.level(2).rt_min, 0.0)
}
END_SECTION

/////////////////////////////////////////////////////////////
// ADR-0047: the kinetic_model metric and its authored, never-defaulted k2
/////////////////////////////////////////////////////////////

START_SECTION(kinetic_model_parses_and_requires_its_object)
{
  const std::string kin = R"(, "exploration": { "metric": "kinetic_model", "ce_min": 1, "ce_max": 50, "ce_step": 10,
                               "activations": ["HCD"], "kinetic_model": { "k2": { "HCD": 0.0388 } } })";
  Config cfg(cfgJson(kin));
  TEST_EQUAL((int)cfg.level(2).exploration, (int)ExplorationMetric::KineticModel)
  TEST_EQUAL(isMeasuringMetric(ExplorationMetric::KineticModel), true)
  TEST_REAL_SIMILAR(cfg.level(2).kinetic_k2.at("HCD"), 0.0388)
  // metric without the object -> throw
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["HCD"] })")))
  // swept activation without a k2 entry -> throw (no default, ADR-0047 d.6)
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["CID"],
                                         "kinetic_model": { "k2": { "HCD": 0.0388 } } })")))
  // k2 <= 0 -> throw
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["HCD"],
                                         "kinetic_model": { "k2": { "HCD": 0 } } })")))
  // unknown key inside the object -> throw (strict schema, ADR-0007)
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["HCD"],
                                         "kinetic_model": { "k2": { "HCD": 0.0388 }, "cap": 1.1 } })")))
  // activations empty -> the base scan's activation (HCD) is the swept one and must have an entry
  Config implicit(cfgJson(R"(, "exploration": { "metric": "kinetic_model",
                                                "kinetic_model": { "k2": { "HCD": 0.0388 } } })"));
  TEST_REAL_SIMILAR(implicit.level(2).kinetic_k2.at("HCD"), 0.0388)
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model",
                                         "kinetic_model": { "k2": { "CID": 0.004 } } })")))
}
END_SECTION

START_SECTION(kinetic_model_object_without_the_metric_throws)
{
  // Review Focus 5: an authored k2 nobody reads is the stomped-key shape (ADR-0040's snr_threshold).
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "remaining_precursor",
                                         "kinetic_model": { "k2": { "HCD": 0.0388 } } })")))
}
END_SECTION

START_SECTION(kinetic_model_sweeps_one_ce_swept_activation)
{
  // Plan-level constraint, flagged to the owner at plan review: the model is defined on collision energy and
  // one k2 feeds one pool, so a kinetic_model sweep names exactly one activation, and that activation must be
  // CE-ONLY (HCD or CID). An ETD sweep varies reaction time and has no CE axis to fit; an EThcD sweep has BOTH
  // axes, so validate requires a reaction-time range for it and buildVariants_ emits the CE x RT cross product --
  // duplicate CEs at different reaction times, which the 1-D Gompertz does not model, and a follow-up whose
  // reaction time nobody decided (final review, Important #2). Rejected at load.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["HCD", "CID"],
                                         "kinetic_model": { "k2": { "HCD": 0.0388, "CID": 0.004 } } })")))
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["ETD"],
                                         "reaction_time_min": 5, "reaction_time_max": 25, "reaction_time_step": 5,
                                         "kinetic_model": { "k2": { "ETD": 0.01 } } })")))
  // EThcD: a legal range on both axes, so the ONLY thing refusing it is the kinetic guard.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["EThcD"],
                                         "ce_min": 20, "ce_max": 40, "ce_step": 10,
                                         "reaction_time_min": 5, "reaction_time_max": 25, "reaction_time_step": 10,
                                         "kinetic_model": { "k2": { "EThcD": 0.02 } } })")))
  // CID is a CE-only activation and loads.
  Config cid(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["CID"],
                                           "kinetic_model": { "k2": { "CID": 0.0388 } } })"));
  TEST_REAL_SIMILAR(cid.level(2).kinetic_k2.at("CID"), 0.0388)
}
END_SECTION

START_SECTION(kinetic_model_is_allowed_on_the_trap_and_rejected_under_multiplexing)
{
  Config trap(cfgJson(R"(, "exploration": { "metric": "kinetic_model", "activations": ["HCD"],
                                            "overrides": { "analyzer": "IonTrap" },
                                            "kinetic_model": { "k2": { "HCD": 0.0388 } } })"));
  TEST_EQUAL((int)trap.level(2).exploration, (int)ExplorationMetric::KineticModel)
  // the share reads the ANCHOR window only, so co-isolation decides nothing about the siblings (ADR-0048 d.1)
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson(R"(, "precursor_charges": "multiplexed",
                        "exploration": { "metric": "kinetic_model", "activations": ["HCD"],
                                         "kinetic_model": { "k2": { "HCD": 0.0388 } } })")))
}
END_SECTION

START_SECTION(zero_on_a_coupled_axis_is_accepted)
{
  // ms_settings.ms2 itself, NOT an additional_ms2 block: the check only ever ran over the dispatch
  // ROSTER (an unreferenced definition never fires), so probing it through an unreferenced block
  // would pass whether or not the guard is still there.
  auto ms2Json = [](const std::string& scan_body) {
    return std::string(R"({
      "deconvolution": { "tol": [10, 10, 10] },
      "precursor_selection": { "rank_by": "qscore", "max_precursors": 5 },
      "ms_settings": {
        "ms1": { "analyzer": "Orbitrap", "resolution": 120000 },
        "ms2": )") + scan_body + R"(
      }
    })";
  };

  // ETD at reaction_time 0 loads. This threw before ADR-0030.
  //
  // KNOWN, ACCEPTED GAP: unlike the exploration sweep, an AUTHORED scan config is not floored to
  // MIN_REACTION_TIME_MS and is not rejected for sitting below it, so this config commands a
  // reaction time the instrument refuses -- on every MS2 of the run. It fails loudly at the device
  // rather than silently inheriting the method default, which is the property ADR-0030 bought, but
  // it is not caught at load. Deliberate: only the sweep path, where a zero floor is the natural way
  // to ask for "no reaction", is guarded (see etd_sweep_rejects_sub_floor_reaction_time_min).
  Config etd{ms2Json(R"({ "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 0 })")};
  TEST_EQUAL(etd.level(2).scans.empty(), false)
  TEST_REAL_SIMILAR(etd.level(2).scans[0].reaction_time, 0.0)

  // HCD at collision_energy 0 -- the symmetric case, dropped in the same change so the two coupled
  // axes keep the same rule. It is also the CE an exploration baseline has always commanded.
  Config hcd{ms2Json(R"({ "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 0 })")};
  TEST_EQUAL(hcd.level(2).scans.empty(), false)
  TEST_EQUAL(hcd.level(2).scans[0].collision_energy, 0)
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// Quantification (ADR-0038). These live here rather than in ConfigSchemaParity_test because the
// generated reference fixture keeps quantification DISABLED -- enabling it would invert the level-2
// roster, so that test's 17-key ms_settings.ms2 block (which reads level(2).scans[0]) would compare
// the wrong scan. The inversion is behaviour, so it is pinned here.

// cfgJson splices its `characterization` argument verbatim at the top level, so it doubles as the
// slot for a quantification section; `ms_settings_extra` is spliced inside ms_settings.
#define QUANT_ON(body) R"("quantification": )" body R"(,)"
#define MS2_QUANT R"(, "ms2_quant": { "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 12 })"

START_SECTION(quantification_inverts_the_level2_roster)
{
  // THE structural claim of ADR-0038. With quantification on, the QUANTIFICATION scan takes the
  // roster's primary slot -- it is the screen, so it must be acquired to decide anything -- and
  // ms_settings.ms2 becomes the identification scan a differential verdict buys, held on the quant
  // config rather than dispatched. Without this, ms2 would fire unconditionally and the screen
  // would never be acquired at all.
  Config on(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex",
        "conditions": [ { "name": "a", "channels": ["126","127","128"] },
                        { "name": "b", "channels": ["129","130","131"] } ] })"), MS2_QUANT));
  TEST_EQUAL(on.level(2).scans.size(), 1)
  // scans[0] is ms2_quant (ETD), NOT ms_settings.ms2 (HCD). Asserting the activation rather than
  // "is non-empty" is the point: both configs are present, so only the value distinguishes them.
  TEST_STRING_EQUAL(on.level(2).scans[0].activation, "ETD")
  TEST_REAL_SIMILAR(on.level(2).scans[0].reaction_time, 12.0)
  TEST_STRING_EQUAL(on.quantification().identification_scan.activation, "HCD")
  TEST_EQUAL(on.quantification().identification_scan.collision_energy, 29)

  // Quantification OFF puts ms_settings.ms2 back on the roster -- i.e. every other mode is
  // untouched, which is what keeps 'R' meaning "identification MS2" everywhere.
  Config off(cfgJson("", "", MS2_QUANT));
  TEST_EQUAL(off.level(2).scans.size(), 1)
  TEST_STRING_EQUAL(off.level(2).scans[0].activation, "HCD")
  // ...and ms2_quant is still PARSED when off, so the schema fixture can see its keys.
  TEST_STRING_EQUAL(off.quantification().quantification_scan.activation, "ETD")
}
END_SECTION

START_SECTION(quantification_conditions_resolve_by_channel_name)
{
  // Channel NAMES become ordinals into the scheme's getChannelInformation() at load, so nothing
  // downstream needs the name->m/z table and a typo cannot silently read the wrong intensity.
  Config cfg(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt10plex",
        "conditions": [ { "name": "a", "channels": ["126","127C"] },
                        { "name": "b", "channels": ["130N","131"] } ] })"), MS2_QUANT));
  const auto& q = cfg.quantification();
  TEST_EQUAL(q.conditions.size(), 2)
  TEST_EQUAL(q.conditions[0].channels.size(), 2)
  // tmt10plex order: 126,127N,127C,128N,128C,129N,129C,130N,130C,131
  TEST_EQUAL(q.conditions[0].channels[0], 0)  // 126
  TEST_EQUAL(q.conditions[0].channels[1], 2)  // 127C -- NOT 127N, which is the 6.32 mDa neighbour
  TEST_EQUAL(q.conditions[1].channels[0], 7)  // 130N
  TEST_EQUAL(q.conditions[1].channels[1], 9)  // 131

  // A name that is not a channel of the SELECTED scheme is a load error. "127C" exists in
  // tmt10plex and not in tmt6plex, so this also proves the check is scheme-aware rather than a
  // static list.
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex",
        "conditions": [ { "name": "a", "channels": ["127C"] },
                        { "name": "b", "channels": ["131"] } ] })"), MS2_QUANT)))
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "not_a_scheme",
        "conditions": [ { "name": "a", "channels": ["126"] },
                        { "name": "b", "channels": ["131"] } ] })"), MS2_QUANT)))
}
END_SECTION

START_SECTION(quantification_structural_rejections)
{
  const std::string conds = R"("conditions": [ { "name": "a", "channels": ["126","127","128"] },
                                               { "name": "b", "channels": ["129","130","131"] } ])";

  // 1. enabled with no ms2_quant: nothing is rostered, ms_settings.ms2 stays unconditional, and the
  //    run is plain DDA that silently quantifies nothing. Note the ms_settings_extra is OMITTED.
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )" + conds + R"( })"), "")))

  // 2. conditions absent, and not-exactly-two. There is deliberately no fallback behind these: the
  //    positional 3-vs-3 split they replace was correct only for six-plex.
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex" })"), MS2_QUANT)))
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex",
        "conditions": [ { "name": "a", "channels": ["126"] } ] })"), MS2_QUANT)))
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex",
        "conditions": [ { "name": "a", "channels": ["126"] }, { "name": "b", "channels": ["129"] },
                        { "name": "c", "channels": ["131"] } ] })"), MS2_QUANT)))

  // 3. quantification + level-2 exploration. Exploration replaces the roster with CE-sweep variants,
  //    so the quantification scan is never dispatched and every variant is labelled 'E' -- never
  //    measured, never buying anything. The feature dies completely, and the one guard that might
  //    have caught it (exactly-one-scan-config at a swept level) is SATISFIED, because the inverted
  //    roster has exactly one entry. That is why this needs its own rejection.
  TEST_EXCEPTION(std::invalid_argument,
      // `metric` is what actually switches exploration on -- it defaults to "none", so an
      // exploration block without it leaves hasExploration(2) false and would prove nothing here.
      Config(cfgJson(R"(, "exploration": { "metric": "fragment_count", "activations": ["HCD"],
                                           "ce_min": 20, "ce_max": 30, "ce_step": 5 })",
                     QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )" + conds + R"( })"), MS2_QUANT)))

  // Disabled + incomplete is LEGAL: 40 of the 41 committed configs carry a quantification block
  // with neither conditions nor ms2_quant, and they must keep loading untouched.
  Config ok(cfgJson("", QUANT_ON(R"({ "enabled": false })"), ""));
  TEST_EQUAL(ok.quantification().enabled, false)
  TEST_EQUAL(ok.level(2).scans.size(), 1)
}
END_SECTION

START_SECTION(quantification_explicit_nulls_are_treated_as_absent)
{
  // REGRESSION. ToCppJson uses the STOCK JavaScriptSerializer, which EMITS nulls -- so every
  // config that authors neither key sends `"conditions": null, "correction_matrix": null`. A bare
  // contains() check then reads "present but not an array" and threw for ALL 41 committed configs,
  // which is 68 C# failures and an engine that will not construct. Hence `is_null()`.
  //
  // Asserted with quantification DISABLED because that is the shape 40 of the 41 configs have.
  Config nulls(cfgJson("", QUANT_ON(R"({ "enabled": false, "conditions": null,
                                         "correction_matrix": null })"), ""));
  TEST_EQUAL(nulls.quantification().enabled, false)
  TEST_EQUAL(nulls.quantification().conditions.empty(), true)
  TEST_EQUAL(nulls.quantification().correction_matrix.empty(), true)
  // ...and ms_settings.ms2 is still rostered, i.e. such a config is an ordinary DDA run.
  TEST_EQUAL(nulls.level(2).scans.size(), 1)
  TEST_STRING_EQUAL(nulls.level(2).scans[0].activation, "HCD")

  // A null ms2_quant is likewise absent rather than an empty scan config.
  Config nulls2(cfgJson("", QUANT_ON(R"({ "enabled": false })"), R"(, "ms2_quant": null)"));
  TEST_EQUAL(nulls2.quantification().has_quant_scan, false)
  TEST_EQUAL(nulls2.level(2).scans.size(), 1)
}
END_SECTION

START_SECTION(quantification_retired_keys_are_migration_errors)
{
  // Both earn their own message rather than a bare "unknown key", because deleting the key is the
  // wrong fix for follow_up_scan -- the block it named still has to go somewhere (ms2_quant).
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": false, "follow_up_scan": "whatever" })"), "")))
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": false, "only_one_condition": true })"), "")))
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// ADR-0039: the quantification OBJECTIVE. Until this ADR, what a verdict bought was a hardcoded
// `verdict == Differential` in FLASHIda.cpp with no config surface at all.
// ---------------------------------------------------------------------------------------------

// The two conditions every section below shares. Named a/b so `enriched_in` has something to
// resolve against, and so the "either" collision has a control.
// ONE LINE, no continuation: a raw string literal does not process `\`-newline, so a continuation
// would put a literal backslash inside the JSON.
#define QUANT_CONDS R"("conditions": [ { "name": "a", "channels": ["126","127","128"] }, { "name": "b", "channels": ["129","130","131"] } ])"

START_SECTION(quantification_identify_parses_and_rejects)
{
  auto withIdentify = [](const std::string& body) {
    return cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )"
                                + std::string(QUANT_CONDS) + R"(, )" + body + R"( })"), MS2_QUANT);
  };

  // All four values reach their enumerator. Asserting the enumerator rather than "it loaded" is the
  // point: a parse that accepted the string and assigned nothing would ship byte-identical to
  // `differential` -- exactly the inert-mode trap ADR-0023 D-a documents for characterization.mode.
  TEST_EQUAL(Config(withIdentify(R"("identify": "differential")")).quantification().identify
                 == QuantIdentify::Differential, true)
  TEST_EQUAL(Config(withIdentify(R"("identify": "quantified")")).quantification().identify
                 == QuantIdentify::Quantified, true)
  TEST_EQUAL(Config(withIdentify(R"("identify": "all")")).quantification().identify
                 == QuantIdentify::All, true)
  TEST_EQUAL(Config(withIdentify(R"("identify": "none")")).quantification().identify
                 == QuantIdentify::None, true)

  // Unauthored defaults to Differential -- this is what makes ADR-0039 byte-identical for the 41
  // committed configs, none of which authors the key.
  TEST_EQUAL(Config(withIdentify(R"("reporter_mz_tol": 0.002)")).quantification().identify
                 == QuantIdentify::Differential, true)

  // Explicit null is "unauthored", NOT a throw. ToCppJson uses the stock JavaScriptSerializer,
  // which emits nulls; a bare .value() here would throw a type_error for every config that leaves
  // the key alone, which is how `conditions` broke all 41 configs once.
  TEST_EQUAL(Config(withIdentify(R"("identify": null)")).quantification().identify
                 == QuantIdentify::Differential, true)

  // Hard-rejected, not defaulted. Case matters, whitespace matters, and a plausible-but-wrong word
  // must not silently select a different acquisition policy.
  TEST_EXCEPTION(std::invalid_argument, Config(withIdentify(R"("identify": "Differential")")))
  TEST_EXCEPTION(std::invalid_argument, Config(withIdentify(R"("identify": "differential ")")))
  TEST_EXCEPTION(std::invalid_argument, Config(withIdentify(R"("identify": "any")")))
  TEST_EXCEPTION(std::invalid_argument, Config(withIdentify(R"("identify": "")")))
  // "off" is the characterization.mode spelling, and the one an author is most likely to reach for
  // when they mean "none". It must not quietly disable the buy.
  TEST_EXCEPTION(std::invalid_argument, Config(withIdentify(R"("identify": "off")")))
}
END_SECTION

START_SECTION(quantification_enriched_in_resolves_by_condition_name)
{
  auto withEnriched = [](const std::string& body) {
    return cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )"
                                + std::string(QUANT_CONDS) + R"(, )" + body + R"( })"), MS2_QUANT);
  };

  // Named by CONDITION, resolved to an ordinal at load. Direction is never authored as up/down:
  // fold_change = gmean(conditions[0]) / gmean(conditions[1]), so "up" would mean enriched in
  // conditions[0] and would invert silently if the array were reordered.
  TEST_EQUAL(Config(withEnriched(R"("enriched_in": "a")")).quantification().enriched_in, 0)
  TEST_EQUAL(Config(withEnriched(R"("enriched_in": "b")")).quantification().enriched_in, 1)

  // -1 is "either direction" -- ADR-0038's symmetric test, and the default.
  TEST_EQUAL(Config(withEnriched(R"("enriched_in": "either")")).quantification().enriched_in, -1)
  TEST_EQUAL(Config(withEnriched(R"("reporter_mz_tol": 0.002)")).quantification().enriched_in, -1)
  TEST_EQUAL(Config(withEnriched(R"("enriched_in": null)")).quantification().enriched_in, -1)

  // An unknown name fails at LOAD. Silently ignoring it would run the experiment in whichever
  // direction happened to be first, with nothing anywhere saying so.
  TEST_EXCEPTION(std::invalid_argument, Config(withEnriched(R"("enriched_in": "treated")")))
  // Condition names are case-sensitive, like every other enum in this schema.
  TEST_EXCEPTION(std::invalid_argument, Config(withEnriched(R"("enriched_in": "A")")))

  // enriched_in authored with NO conditions at all is rejected rather than ignored. This is why the
  // resolution sits outside the conditions block: inside it, this config would load with
  // enriched_in silently at -1.
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": false, "enriched_in": "a" })"), MS2_QUANT)))

  // "either" is the sentinel, so a condition may not claim the name -- otherwise enriched_in:
  // "either" is ambiguous and the losing reading is silently the wrong direction.
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex",
        "conditions": [ { "name": "either", "channels": ["126","127","128"] },
                        { "name": "b", "channels": ["129","130","131"] } ] })"), MS2_QUANT)))
  // Rejected even with quantification OFF: the name is unusable either way, and a config that
  // loads while disabled and throws when enabled is the worse failure.
  TEST_EXCEPTION(std::invalid_argument,
      Config(cfgJson("", QUANT_ON(R"({ "enabled": false,
        "conditions": [ { "name": "a", "channels": ["126"] },
                        { "name": "either", "channels": ["131"] } ] })"), "")))
}
END_SECTION

START_SECTION(quantification_requires_the_identification_scan)
{
  // ADR-0039's fourth structural rejection, and it closes a LIVE gap rather than guarding a new
  // one. Config assigns quant_.identification_scan only `if (has_primary_ms2)`, so without
  // ms_settings.ms2 the scan a verdict buys is built from a DEFAULT-CONSTRUCTED ScanConfig. That
  // was latent while only a Differential verdict reached it; `identify: "all"` fires it on every
  // precursor, so the guard lands in the same change that widens the gap.
  //
  // cfgJson always emits ms_settings.ms2, so these configs are written out in full.
  auto noMs2 = [](const std::string& quant_body) {
    return std::string(R"({
      "deconvolution": { "tol": [10, 10, 10] },
      "precursor_selection": { "rank_by": "qscore", "max_precursors": 5 },
      "quantification": )") + quant_body + R"(,
      "ms_settings": {
        "ms1": { "analyzer": "Orbitrap", "resolution": 120000 },
        "ms2_quant": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 30 }
      }
    })";
  };

  // The message is asserted, not just the exception type. Config ALREADY rejects a missing
  // ms_settings.ms2 via `level(1).selection != None && level(2).scans.empty()` -- but that guard
  // reads the ROSTER, and in a quant config the roster is non-empty because the 'Q' scan holds it.
  // So the pre-existing guard cannot fire here, and a bare TEST_EXCEPTION would pass on either
  // one: this whole section would stay green with the ADR-0039 throw deleted.
  auto throwMessage = [](const std::string& json) {
    try { Config c(json); } catch (const std::exception& e) { return std::string(e.what()); }
    return std::string("<no exception>");
  };
  auto isTheNewGuard = [](const std::string& msg) {
    // "is not set" (ADR-0039) vs the pre-existing "is not defined".
    return msg.find("ms_settings.ms2 is not set") != std::string::npos;
  };

  const std::string enabled_body = R"({ "enabled": true, "labelling": "tmt6plex", )"
                                   + std::string(QUANT_CONDS) + R"( })";
  TEST_EXCEPTION(std::invalid_argument, Config(noMs2(enabled_body)))
  TEST_EQUAL(isTheNewGuard(throwMessage(noMs2(enabled_body))), true)

  // Still required under identify: "none", where it is INERT. Required-but-inert rather than
  // optional is deliberate (ADR-0013's ms_settings.ms3 rule): it keeps all four identify values
  // interchangeable, so flipping the objective can never invalidate a config.
  const std::string none_body = R"({ "enabled": true, "labelling": "tmt6plex", "identify": "none", )"
                                + std::string(QUANT_CONDS) + R"( })";
  TEST_EXCEPTION(std::invalid_argument, Config(noMs2(none_body)))
  TEST_EQUAL(isTheNewGuard(throwMessage(noMs2(none_body))), true)

  // The two guards cover DISJOINT states, which is why both are needed. With quantification off the
  // roster is empty, so the pre-existing roster guard fires and the ADR-0039 one -- gated on
  // `enabled` alongside its three ADR-0038 siblings -- does not.
  TEST_EQUAL(isTheNewGuard(throwMessage(noMs2(R"({ "enabled": false })"))), false)
  TEST_EQUAL(throwMessage(noMs2(R"({ "enabled": false })")).find("is not defined")
                 != std::string::npos, true)

  // The control: the same config WITH ms_settings.ms2 loads, so the rejection is about the missing
  // key and not about anything else in the fixture.
  Config ok(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )"
                                 + std::string(QUANT_CONDS) + R"( })"), MS2_QUANT));
  TEST_EQUAL(ok.quantification().has_identification_scan, true)
  TEST_STRING_EQUAL(ok.quantification().identification_scan.activation, "HCD")
}
END_SECTION

START_SECTION(quantification_inert_enriched_in_is_a_warning_not_a_throw)
{
  // enriched_in restricts only the `differential` objective. Under the other three it is inert --
  // and inert is announced with [CONFIG-WARN], NOT rejected.
  //
  // This is a deliberate decision, so it gets a test rather than being left to chance. A throw
  // would force a second edit every time `identify` is flipped and would invalidate a lab template
  // that sets enriched_in once and switches objectives between runs. The distinction from
  // only_one_condition, which ADR-0038 deleted, is that this key is LIVE under `differential`;
  // only_one_condition was unreachable in every possible config. It is ms_settings.ms3-under-
  // mode-off, which ADR-0013 explicitly permits.
  auto withBoth = [](const std::string& identify, const std::string& enriched) {
    return cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )"
                                + std::string(QUANT_CONDS) + R"(, "identify": ")" + identify
                                + R"(", "enriched_in": ")" + enriched + R"(" })"), MS2_QUANT);
  };

  // Loads, and the resolved ordinal is PRESERVED rather than quietly reset -- so flipping identify
  // back to "differential" restores the intended direction with a one-word edit.
  Config all(withBoth("all", "b"));
  TEST_EQUAL(all.quantification().enriched_in, 1)
  TEST_EQUAL(all.quantification().identify == QuantIdentify::All, true)

  Config none(withBoth("none", "a"));
  TEST_EQUAL(none.quantification().enriched_in, 0)

  Config quantified(withBoth("quantified", "b"));
  TEST_EQUAL(quantified.quantification().enriched_in, 1)

  // The combination it is NOT inert in.
  Config diff(withBoth("differential", "b"));
  TEST_EQUAL(diff.quantification().enriched_in, 1)
  TEST_EQUAL(diff.quantification().identify == QuantIdentify::Differential, true)
}
END_SECTION

// ---- ADR-0056: the authored quantification test, the empty condition, the group aggregate --------

// Function-scope lambdas, not a namespace: START_TEST opens a function body.
// A quantification section with the shared conditions plus `body`, under precursor_selection
// `precursor_extra`. Every ADR-0056 section below builds its config through this one helper.
auto quantCfg = [](const std::string& body, const std::string& precursor_extra = std::string()) {
  return cfgJson(precursor_extra,
                 QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )"
                          + std::string(QUANT_CONDS) + (body.empty() ? std::string() : ", " + body) + R"( })"),
                 MS2_QUANT);
};

// Loads `json` and returns every event Config emitted (ADR-0065: its event log, no longer stdout), so a
// [CONFIG-WARN] is ASSERTED rather than inferred from "it loaded". The sink goes with the scope, throw or not.
auto loadAndCapture = [](const std::string& json) {
  EventCapture cap;
  { Config c(json); }
  return cap.str();
};

START_SECTION(quantification_test_parses_and_rejects)
{
  // Each value reaches its enumerator -- a parse that accepted the string and assigned nothing would
  // ship byte-identical to fold_change, the inert-mode trap ADR-0023 D-a names.
  TEST_EQUAL(Config(quantCfg(R"("test": "fold_change")")).quantification().test == QuantTest::FoldChange, true)
  TEST_EQUAL(Config(quantCfg(R"("test": "welch")")).quantification().test == QuantTest::Welch, true)
  TEST_EQUAL(Config(quantCfg(R"("test": "welch_and_fold_change")")).quantification().test
                 == QuantTest::WelchAndFoldChange, true)
  // Unauthored and explicit null (the C# serializer emits nulls) are the default, fold_change.
  TEST_EQUAL(Config(quantCfg("")).quantification().test == QuantTest::FoldChange, true)
  TEST_EQUAL(Config(quantCfg(R"("test": null)")).quantification().test == QuantTest::FoldChange, true)
  // Rejected, never defaulted.
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("test": "Welch")")))
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("test": "t_test")")))
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("test": "")")))

  // The scalar keys reach the struct with their authored values, and default where unauthored.
  Config d(quantCfg(""));
  TEST_REAL_SIMILAR(d.quantification().p_value_threshold, 0.05)
  TEST_REAL_SIMILAR(d.quantification().fold_change_threshold, 1.4)
  TEST_EQUAL(d.quantification().scan_normalize, true)
  TEST_EQUAL(d.quantification().min_usable_scans, 1)
  Config a(quantCfg(R"("test": "welch", "p_value_threshold": 0.01, "scan_normalize": false)"));
  TEST_REAL_SIMILAR(a.quantification().p_value_threshold, 0.01)
  TEST_EQUAL(a.quantification().scan_normalize, false)
}
END_SECTION

START_SECTION(quantification_empty_condition_and_aggregate_parse_and_reject)
{
  TEST_EQUAL(Config(quantCfg("")).quantification().empty_condition == EmptyCondition::Differential, true)
  TEST_EQUAL(Config(quantCfg(R"("empty_condition": "differential")")).quantification().empty_condition
                 == EmptyCondition::Differential, true)
  TEST_EQUAL(Config(quantCfg(R"("empty_condition": "incomplete")")).quantification().empty_condition
                 == EmptyCondition::Incomplete, true)
  TEST_EQUAL(Config(quantCfg(R"("empty_condition": null)")).quantification().empty_condition
                 == EmptyCondition::Differential, true)
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("empty_condition": "incomplete_channels")")))
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("empty_condition": "absent")")))

  TEST_EQUAL(Config(quantCfg("")).quantification().aggregate == QuantAggregate::Median, true)
  TEST_EQUAL(Config(quantCfg(R"("aggregate": "median")")).quantification().aggregate == QuantAggregate::Median, true)
  TEST_EQUAL(Config(quantCfg(R"("aggregate": "mean")")).quantification().aggregate == QuantAggregate::Mean, true)
  TEST_EQUAL(Config(quantCfg(R"("aggregate": "sum")")).quantification().aggregate == QuantAggregate::Sum, true)
  TEST_EQUAL(Config(quantCfg(R"("aggregate": null)")).quantification().aggregate == QuantAggregate::Median, true)
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("aggregate": "Median")")))
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("aggregate": "polish")")))
}
END_SECTION

START_SECTION(quantification_welch_needs_two_channels_per_condition)
{
  // A Welch test computes a variance per condition, which needs two values. One channel is legal
  // under fold_change (a ratio of one to three is a ratio) and a load error under either Welch test.
  const std::string one_v_three =
    R"("conditions": [ { "name": "a", "channels": ["126"] }, { "name": "b", "channels": ["129","130","131"] } ])";
  auto cfg = [&](const std::string& test, bool enabled) {
    return cfgJson("", QUANT_ON(R"({ "enabled": )" + std::string(enabled ? "true" : "false")
                                + R"(, "labelling": "tmt6plex", )" + one_v_three
                                + R"(, "test": ")" + test + R"(" })"), MS2_QUANT);
  };
  Config fc(cfg("fold_change", true));
  TEST_EQUAL(fc.quantification().conditions[0].channels.size(), 1)
  TEST_EXCEPTION(std::invalid_argument, Config(cfg("welch", true)))
  TEST_EXCEPTION(std::invalid_argument, Config(cfg("welch_and_fold_change", true)))
  // Like its siblings, the rule lives inside `if (enabled)`: a disabled section is never rejected.
  Config off(cfg("welch", false));
  TEST_EQUAL(off.quantification().enabled, false)
}
END_SECTION

START_SECTION(quantification_min_usable_scans_needs_separate)
{
  // single and multiplexed put one member in every group, so a floor above 1 could never be met.
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("min_usable_scans": 2)")))
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("min_usable_scans": 2)", R"(, "precursor_charges": "multiplexed")")))
  Config sep(quantCfg(R"("min_usable_scans": 2)",
                      R"(, "precursor_charges": "separate", "min_charge_states": 2, "max_charge_states": 3)"));
  TEST_EQUAL(sep.quantification().min_usable_scans, 2)
  // 1 is legal everywhere.
  Config one(quantCfg(R"("min_usable_scans": 1)", R"(, "precursor_charges": "multiplexed")"));
  TEST_EQUAL(one.quantification().min_usable_scans, 1)
  // Disabled: not rejected.
  Config off(cfgJson("", QUANT_ON(R"({ "enabled": false, "labelling": "tmt6plex", )"
                                  + std::string(QUANT_CONDS) + R"(, "min_usable_scans": 2 })"), MS2_QUANT));
  TEST_EQUAL(off.quantification().min_usable_scans, 2)
}
END_SECTION

START_SECTION(quantification_min_usable_scans_is_bounded_by_the_charge_set)
{
  // Above max_charge_states no group can ever hold enough members: a throw, the A27 min > max shape.
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("min_usable_scans": 4)",
                                 R"(, "precursor_charges": "separate", "min_charge_states": 2, "max_charge_states": 3)")))
  // max_charge_states 0 means "no cap", so there is nothing to exceed.
  const std::string uncapped = loadAndCapture(
      quantCfg(R"("min_usable_scans": 4)", R"(, "precursor_charges": "separate", "min_charge_states": 4)"));
  TEST_EQUAL(uncapped.find("min_usable_scans") == std::string::npos, true)
  // Above min_charge_states it can be met only by species resolving more charges than admission
  // requires: loads, and says so.
  const std::string warned = loadAndCapture(
      quantCfg(R"("min_usable_scans": 2)", R"(, "precursor_charges": "separate", "min_charge_states": 1)"));
  TEST_EQUAL(warned.find("[CONFIG-WARN] quantification.min_usable_scans") != std::string::npos, true)
  // At or below min_charge_states: silent.
  const std::string quiet = loadAndCapture(
      quantCfg(R"("min_usable_scans": 2)", R"(, "precursor_charges": "separate", "min_charge_states": 2)"));
  TEST_EQUAL(quiet.find("min_usable_scans") == std::string::npos, true)
}
END_SECTION

// ---- ADR-0057: authored channel normalisation ------------------------------------------------------

START_SECTION(quantification_channel_normalization_parses_and_rejects)
{
  // Absent, null and {} are all "off".
  TEST_EQUAL(Config(quantCfg("")).quantification().channel_normalization.empty(), true)
  TEST_EQUAL(Config(quantCfg(R"("channel_normalization": null)")).quantification().channel_normalization.empty(), true)
  TEST_EQUAL(Config(quantCfg(R"("channel_normalization": {})")).quantification().channel_normalization.empty(), true)

  // All six, resolved to ORDINALS in channel order regardless of authoring order.
  Config all(quantCfg(R"("channel_normalization": { "131": 0.6, "126": 0.1, "127": 0.2, "128": 0.3, "129": 0.4, "130": 0.5 })"));
  const auto& f = all.quantification().channel_normalization;
  TEST_EQUAL(f.size(), 6)
  TEST_REAL_SIMILAR(f[0], 0.1)
  TEST_REAL_SIMILAR(f[3], 0.4)
  TEST_REAL_SIMILAR(f[5], 0.6)

  // The assigned channels are all that is required; an unassigned one would hold 1.0. (tmt6plex
  // has no unassigned channel under QUANT_CONDS, so the unassigned case is a 2-vs-2 grouping.)
  Config two(cfgJson("", QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex",
      "conditions": [ { "name": "a", "channels": ["126","127"] }, { "name": "b", "channels": ["129","130"] } ],
      "channel_normalization": { "126": 0.5, "127": 0.5, "129": 0.25, "130": 0.25 } })"), MS2_QUANT));
  TEST_REAL_SIMILAR(two.quantification().channel_normalization[2], 1.0)   // 128, unassigned
  TEST_REAL_SIMILAR(two.quantification().channel_normalization[3], 0.25)

  // An assigned channel without a factor would compare corrected against uncorrected.
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("channel_normalization": { "126": 1, "127": 1, "128": 1, "130": 1, "131": 1 })")))
  // A channel the scheme does not have.
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("channel_normalization": { "126": 1, "127": 1, "128": 1, "129": 1, "130": 1, "131": 1, "127N": 1 })")))
  // Not a positive finite divisor.
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("channel_normalization": { "126": 0, "127": 1, "128": 1, "129": 1, "130": 1, "131": 1 })")))
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("channel_normalization": { "126": -1, "127": 1, "128": 1, "129": 1, "130": 1, "131": 1 })")))
  TEST_EXCEPTION(std::invalid_argument,
                 Config(quantCfg(R"("channel_normalization": { "126": "1", "127": 1, "128": 1, "129": 1, "130": 1, "131": 1 })")))
  // An array would be positional -- exactly what naming the channels exists to avoid.
  TEST_EXCEPTION(std::invalid_argument, Config(quantCfg(R"("channel_normalization": [1, 1, 1, 1, 1, 1])")))
  // Validated outside `enabled`, like the channel names it resolves.
  TEST_EXCEPTION(std::invalid_argument,
                 Config(cfgJson("", QUANT_ON(R"({ "enabled": false, "labelling": "tmt6plex", )"
                                             + std::string(QUANT_CONDS) + R"(, "channel_normalization": { "126": 1 } })"),
                                MS2_QUANT)))
}
END_SECTION

START_SECTION(quantification_unread_threshold_is_a_warning_not_a_throw)
{
  // A threshold the authored test does not read is announced, never rejected, so flipping `test`
  // never invalidates a template (ADR-0039's enriched_in treatment, ADR-0056 decision 1).
  const std::string p_under_fc = loadAndCapture(quantCfg(R"("test": "fold_change", "p_value_threshold": 0.01)"));
  TEST_EQUAL(p_under_fc.find("[CONFIG-WARN] quantification.p_value_threshold") != std::string::npos, true)
  const std::string fc_under_welch = loadAndCapture(quantCfg(R"("test": "welch", "fold_change_threshold": 1.5)"));
  TEST_EQUAL(fc_under_welch.find("[CONFIG-WARN] quantification.fold_change_threshold") != std::string::npos, true)
  // Both are read under welch_and_fold_change, and a default value is not "authored": silent.
  const std::string both = loadAndCapture(
      quantCfg(R"("test": "welch_and_fold_change", "p_value_threshold": 0.01, "fold_change_threshold": 1.5)"));
  TEST_EQUAL(both.find("_threshold") == std::string::npos, true)
  const std::string defaults = loadAndCapture(quantCfg(R"("test": "welch")"));
  TEST_EQUAL(defaults.find("_threshold") == std::string::npos, true)
}
END_SECTION

// ---- ADR-0064: quantification.scan, ms3_targets, ms_settings.ms3_quant ----------------------------
#define MS3_QUANT R"(, "ms3_quant": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 80, "first_mass": 120, "last_mass": 140 })"
#define IDENT_TH R"("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10 },)"

// A quantification section reading at MS3: `body` is spliced after the shared conditions; `ident` is the identification
// section (IDENT_TH by default); `ms_extra` the ms_settings additions (ms2_quant + ms3_quant by default).
auto q3Cfg = [](const std::string& body, const std::string& ident = IDENT_TH,
                const std::string& ms_extra = std::string(MS2_QUANT) + MS3_QUANT) {
  return cfgJson("", ident + QUANT_ON(R"({ "enabled": true, "labelling": "tmt6plex", )" + std::string(QUANT_CONDS)
                                      + (body.empty() ? std::string() : ", " + body) + R"( })"),
                 ms_extra);
};

START_SECTION(quantification_scan_and_ms3_targets_parse_and_reject)
{
  // Unauthored: ms2, one target -- ADR-0038's behaviour, byte for byte.
  Config def(quantCfg(""));
  TEST_EQUAL(def.quantification().scan == QuantScan::Ms2, true)
  TEST_EQUAL(def.quantification().ms3_targets, 1)
  TEST_EQUAL(def.quantification().screensAtMs2(), true)
  TEST_EQUAL(def.quantification().readsAtMs3(), false)
  // Each value reaches its enumerator.
  Config ms3(q3Cfg(R"("scan": "ms3", "ms3_targets": 2)"));
  TEST_EQUAL(ms3.quantification().scan == QuantScan::Ms3, true)
  TEST_EQUAL(ms3.quantification().ms3_targets, 2)
  TEST_EQUAL(ms3.quantification().screensAtMs2(), false)
  TEST_EQUAL(ms3.quantification().readsAtMs3(), true)
  Config both(q3Cfg(R"("scan": "both")"));
  TEST_EQUAL(both.quantification().scan == QuantScan::Both, true)
  TEST_EQUAL(both.quantification().screensAtMs2(), true)
  TEST_EQUAL(both.quantification().readsAtMs3(), true)
  // ms3_quant parsed as a scan config.
  TEST_STRING_EQUAL(ms3.quantification().ms3_quant_scan.activation, "HCD")
  TEST_EQUAL(ms3.quantification().ms3_quant_scan.collision_energy, 80)
  TEST_EQUAL(ms3.quantification().has_ms3_quant_scan, true)
  // Explicit nulls (the C# serializer) are the defaults.
  Config nulls(q3Cfg(R"("scan": null, "ms3_targets": null)"));
  TEST_EQUAL(nulls.quantification().scan == QuantScan::Ms2, true)
  TEST_EQUAL(nulls.quantification().ms3_targets, 1)
  // Case-sensitive and closed; a count below one or not an integer is refused.
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "MS3")")))
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "ms4")")))
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "ms3", "ms3_targets": 0)")))
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "ms3", "ms3_targets": 1.5)")))
}
END_SECTION

START_SECTION(quantification_ms3_keeps_ms2_primary_and_both_inverts)
{
  // ms3 has no screen: ms_settings.ms2 (HCD 29) is the primary MS2 even with ms2_quant authored.
  Config ms3(q3Cfg(R"("scan": "ms3")"));
  TEST_EQUAL(ms3.level(2).scans.size(), 1)
  TEST_STRING_EQUAL(ms3.level(2).scans[0].activation, "HCD")
  TEST_EQUAL(ms3.level(2).scans[0].collision_energy, 29)
  // ...and ms2_quant is not required under ms3.
  Config ms3_no_q(q3Cfg(R"("scan": "ms3")", IDENT_TH, MS3_QUANT));
  TEST_STRING_EQUAL(ms3_no_q.level(2).scans[0].activation, "HCD")
  // both keeps ADR-0038's inversion: ms2_quant (ETD) is primary.
  Config both(q3Cfg(R"("scan": "both")"));
  TEST_STRING_EQUAL(both.level(2).scans[0].activation, "ETD")
  // ...and needs ms2_quant like ms2.
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "both")", IDENT_TH, MS3_QUANT)))
}
END_SECTION

START_SECTION(quantification_ms3_structural_rejections)
{
  for (const char* sc : {R"("scan": "ms3")", R"("scan": "both")"})
  {
    // A loadable baseline, so each throw below is the rule it names and not something else.
    Config ok(q3Cfg(sc));
    TEST_EQUAL(ok.quantification().readsAtMs3(), true)
    // identification with a threshold is what buys the MS3.
    TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(sc, "")))
    TEST_EXCEPTION(std::invalid_argument,
                   Config(q3Cfg(sc, R"("identification": { "reference": { "sequence": "PEPTCIDEK" } },)")))
    // stage 1 must be authored.
    TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(sc, IDENT_TH, MS2_QUANT)))
    // iodoTMT is a 6-plex reagent.
    TEST_EXCEPTION(std::invalid_argument,
        Config(cfgJson("", std::string(IDENT_TH) + QUANT_ON(R"({ "enabled": true, "labelling": "tmt10plex", )"
                       R"("conditions": [ { "name": "a", "channels": ["126","127N"] }, { "name": "b", "channels": ["130C","131"] } ], )"
                       + std::string(sc) + R"( })"), std::string(MS2_QUANT) + MS3_QUANT)))
    // ADR-0067 d.7: the label is an entry of the fixed-modification table, which Refine reads too, so Refine is allowed.
    Config refine(q3Cfg(sc, R"("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10, "method": "refine" },)"));
    TEST_EQUAL(refine.identification().method == AnnotationMethod::Refine, true)
    TEST_REAL_SIMILAR(refine.identification().fixed_mods.delta('C'), 329.226595)
  }
  // ms3: no verdict buys anything, so identify / enriched_in are refused (non-default = authored).
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "ms3", "identify": "all")")))
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "ms3", "enriched_in": "a")")))
  // both: identify none would buy no identification scan, so no MS3 ever.
  TEST_EXCEPTION(std::invalid_argument, Config(q3Cfg(R"("scan": "both", "identify": "none")")))
  Config both_all(q3Cfg(R"("scan": "both", "identify": "all")"));
  TEST_EQUAL(both_all.quantification().identify == QuantIdentify::All, true)
  // Quantification off: scan ms3 is inert and nothing is required (the generated reference relies on it).
  Config off(cfgJson("", QUANT_ON(R"({ "enabled": false, "scan": "ms3" })"), ""));
  TEST_EQUAL(off.quantification().readsAtMs3(), false)
  // ms2 with the MS3 keys authored: a warning, never a throw.
  const std::string warn = loadAndCapture(q3Cfg(R"("ms3_targets": 2)"));
  TEST_EQUAL(warn.find("[CONFIG-WARN] quantification.ms3_targets") != std::string::npos, true)
}
END_SECTION

// ADR-0067 push 2: under quantification.scan ms3/both the iodoTMT label already fixes every C (ADR-0064), so a fixed
// modification of C is refused; one of another residue loads, and a fixed C loads under scan ms2.
START_SECTION(fixed_mod_on_c_is_refused_under_the_ms3_label)
{
  const std::string fixed_c =
      R"JSON("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10, "flashtnt": { "fixed_mod": ["Carbamidomethyl (C)"] } },)JSON";
  const std::string fixed_m =
      R"JSON("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10, "flashtnt": { "fixed_mod": ["Oxidation (M)"] } },)JSON";
  for (const char* sc : {R"("scan": "ms3")", R"("scan": "both")"})
  {
    std::string msg;
    try
    {
      Config refused(q3Cfg(sc, fixed_c));
    }
    catch (const std::invalid_argument& e)
    {
      msg = e.what();
    }
    TEST_EQUAL(msg.find("a fixed modification of C cannot be combined with quantification.scan") != std::string::npos, true)
    Config other(q3Cfg(sc, fixed_m));
    TEST_REAL_SIMILAR(other.identification().fixed_mods.delta('M'), 15.994915)
  }
  Config ms2(q3Cfg(R"("scan": "ms2")", fixed_c));
  TEST_REAL_SIMILAR(ms2.identification().fixed_mods.delta('C'), 57.021464)
}
END_SECTION

// ADR-0067 d.7: under quantification.scan ms3/both the iodoTMT label (ADR-0064) is an entry of the fixed-modification table,
// added by Config: flashtnt.fixed_mod carries "iodoTMT6plex (C)" (so FLASHTnT and the Tagger/Extender get it) and fixed_mods
// fixes it on C, beside any authored fixed modification of another residue. Under ms2, or with quantification off, it is absent.
START_SECTION(the_ms3_label_is_a_table_entry)
{
  auto hasLabel = [](const Config& c) {
    const auto& fm = c.identification().flashtnt.fixed_mod;
    return std::find(fm.begin(), fm.end(), std::string("iodoTMT6plex (C)")) != fm.end();
  };
  const std::string fixed_m =
      R"JSON("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10, "flashtnt": { "fixed_mod": ["Oxidation (M)"] } },)JSON";
  for (const char* sc : {R"("scan": "ms3")", R"("scan": "both")"})
  {
    Config label(q3Cfg(sc));
    TEST_EQUAL(hasLabel(label), true)
    TEST_REAL_SIMILAR(label.identification().fixed_mods.delta('C'), 329.226595)
    Config both(q3Cfg(sc, fixed_m));
    TEST_EQUAL(hasLabel(both), true)
    TEST_REAL_SIMILAR(both.identification().fixed_mods.delta('C'), 329.226595)
    TEST_REAL_SIMILAR(both.identification().fixed_mods.delta('M'), 15.994915)
  }
  Config ms2(q3Cfg(R"("scan": "ms2")"));
  TEST_EQUAL(hasLabel(ms2), false)
  TEST_EQUAL(ms2.identification().fixed_mods.delta('C'), 0.0)
  Config off(cfgJson("", std::string(IDENT_TH) + QUANT_ON(R"({ "enabled": false, "scan": "ms3" })"), ""));
  TEST_EQUAL(hasLabel(off), false)
  TEST_EQUAL(off.identification().fixed_mods.delta('C'), 0.0)
}
END_SECTION

#undef IDENT_TH
#undef MS3_QUANT
#undef QUANT_CONDS
#undef QUANT_ON
#undef MS2_QUANT

// SP-CS1: precursor_selection.snr_threshold is AUTHORABLE (ADR-0040).
//
// It was assigned a hardcoded 1.0 at the very END of parseJSONConfig_, after every section had been
// read -- so a config could carry the key, the allowlist could accept it, and the value would still
// be overwritten before validate(). This test fails against that arrangement, which is the point:
// adding the parse without deleting the assignment is the only plausible way to get this wrong, and
// it is exactly the shape (bound, documented, inert) that only_one_condition spent its whole life in.
START_SECTION(snr_threshold_is_authorable_and_defaults_to_one)
{
  Config def(cfgJson());
  TEST_REAL_SIMILAR(def.targeting().snr_threshold, 1.0)   // unauthored: the pre-ADR-0040 constant

  Config authored(cfgJson(R"(, "snr_threshold": 3.5)"));
  TEST_REAL_SIMILAR(authored.targeting().snr_threshold, 3.5)
}
END_SECTION

// SP-CS2: the two charge-set bounds parse, default to their inert values, and reject the one pair
// that cannot be satisfied (ADR-0040).
//
// min > max is not merely odd -- the cap truncates the acquisition charge set BELOW the floor, so
// admitCandidate refuses every species and the run acquires nothing, with no wrong value anywhere to
// notice. The guard is gated on max > 0 so the default (0 = no cap) can never trip it.
START_SECTION(charge_state_bounds_parse_and_an_unsatisfiable_pair_throws)
{
  Config def(cfgJson());
  TEST_EQUAL(def.targeting().max_charge_states, 0)   // 0 = all, the pre-ADR-0040 behaviour
  TEST_EQUAL(def.targeting().min_charge_states, 1)   // 1 = no floor

  Config bounded(cfgJson(R"(, "max_charge_states": 3, "min_charge_states": 2)"));
  TEST_EQUAL(bounded.targeting().max_charge_states, 3)
  TEST_EQUAL(bounded.targeting().min_charge_states, 2)

  // Unsatisfiable: floor above cap.
  TEST_EXCEPTION(std::invalid_argument,
                 Config(cfgJson(R"(, "max_charge_states": 2, "min_charge_states": 4)")))

  // Equal is fine -- exactly one set size satisfies both.
  Config tight(cfgJson(R"(, "max_charge_states": 3, "min_charge_states": 3)"));
  TEST_EQUAL(tight.targeting().min_charge_states, 3)

  // A floor with NO cap is fine, and is the combination the quant configs actually author.
  Config floor_only(cfgJson(R"(, "min_charge_states": 2)"));
  TEST_EQUAL(floor_only.targeting().min_charge_states, 2)
  TEST_EQUAL(floor_only.targeting().max_charge_states, 0)
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// identification.method / identification.refine / mode "discriminating" (ADR-0049, ADR-0061).
// Messages are asserted where a bare TEST_EXCEPTION could pass on a different, pre-existing guard.
// Helpers (kMs3, refineMessage, contains) are in the anonymous namespace at the top of the file.

START_SECTION(method_defaults_to_flashtnt_and_parses_refine)
{
  // No method, no block: FLASHTnT, and the seven defaults of RefineSettings.
  {
    Config c1(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" } },)"));
    TEST_EQUAL((int)c1.identification().method, (int)AnnotationMethod::FlashTnT)
    TEST_EQUAL(c1.identification().has_refine_block, false)
    const RefineSettings& d = c1.identification().refine;
    TEST_REAL_SIMILAR(d.fdr, 0.2)
    TEST_EQUAL(d.shuffles, 300)
    TEST_REAL_SIMILAR(d.grid_da, 0.01)
    TEST_REAL_SIMILAR(d.max_shift_da, 700.0)
    TEST_EQUAL(d.min_ions, 3)
    TEST_EQUAL(d.max_levels, 20)
    TEST_EQUAL(d.jump_penalty, 2)
  }

  // All seven authored non-default, and tolerance_ppm taken from level 2 (deconvolution.tol[1]).
  {
    Config c2(R"({
      "deconvolution": { "tol": [10, 7, 5] },
      "precursor_selection": { "rank_by": "qscore", "max_precursors": 5 },
      "identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine",
        "refine": { "fdr": 0.25, "shuffles": 50, "grid_da": 0.02, "max_shift_da": 300, "min_ions": 4,
                    "max_levels": 7, "jump_penalty": 3 } },
      "ms_settings": {
        "ms1": { "analyzer": "Orbitrap", "resolution": 120000 },
        "ms2": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29 }
      }
    })");
    TEST_EQUAL((int)c2.identification().method, (int)AnnotationMethod::Refine)
    TEST_EQUAL(c2.identification().has_refine_block, true)
    const RefineSettings& r = c2.identification().refine;
    TEST_REAL_SIMILAR(r.fdr, 0.25)
    TEST_EQUAL(r.shuffles, 50)
    TEST_REAL_SIMILAR(r.grid_da, 0.02)
    TEST_REAL_SIMILAR(r.max_shift_da, 300.0)
    TEST_EQUAL(r.min_ions, 4)
    TEST_EQUAL(r.max_levels, 7)
    TEST_EQUAL(r.jump_penalty, 3)
    TEST_REAL_SIMILAR(r.tolerance_ppm, c2.level(2).tolerance_ppm)
    TEST_REAL_SIMILAR(r.tolerance_ppm, 7.0)  // distinguishes level 2 from levels 1 and 3
  }

  // Case-sensitive, like mode; and an unknown value throws with the method named.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "Refine" },)")))
  TEST_EQUAL(contains(refineMessage(cfgJson("",
    R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "tnt" },)")),
    "identification.method"), true)
}
END_SECTION

START_SECTION(refine_block_under_flashtnt_throws)
{
  // Explicit flashtnt and the default alike.
  for (const std::string& meth : {std::string(R"("method": "flashtnt", )"), std::string()})
  {
    const std::string msg = refineMessage(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, )" + meth
      + R"("refine": { "fdr": 0.2 } },)"));
    TEST_EQUAL(contains(msg, "identification.refine"), true)
    TEST_EQUAL(contains(msg, "identification.method"), true)
  }
}
END_SECTION

START_SECTION(discriminating_under_flashtnt_throws)
{
  // A reference and ms3 present, so neither pre-existing mode guard can be what fires.
  const std::string msg = refineMessage(cfgJson("",
    R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "discriminating" } },)", kMs3));
  TEST_EQUAL(contains(msg,
    "identification.characterization.mode \"discriminating\" requires identification.method \"refine\""), true)

  // Case-sensitive like every other mode value.
  TEST_EXCEPTION(std::invalid_argument,
    Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine", "characterization": { "mode": "Discriminating" } },)", kMs3)))
}
END_SECTION

START_SECTION(discriminating_under_refine_projects_level_selection)
{
  Config cfg(cfgJson("",
    R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine", "characterization": { "mode": "discriminating", "max_targets": 4 } },)",
    kMs3));
  TEST_EQUAL((int)cfg.characterization().mode, (int)CharacterizationMode::Discriminating)
  TEST_EQUAL((int)cfg.characterization().objective, (int)CharacterizationObjective::Discriminating)
  TEST_EQUAL((int)cfg.level(1).selection, (int)SelectionMetric::QScore)
  TEST_EQUAL(cfg.level(2).selection != SelectionMetric::None, true)
  TEST_EQUAL(cfg.level(3).selection != SelectionMetric::None, true)
  TEST_EQUAL(cfg.level(2).max_targets, 4)
}
END_SECTION

START_SECTION(discriminating_with_ms3_exploration_throws)
{
  // The discriminating round pools evidence only on the regular MS3 return path; MS3 exploration variants return on
  // the exploration branch and would leave the round incomplete forever, so the pairing is refused at load.
  const std::string expl =
    R"("exploration": { "metric": "fragment_count", "ce_min": 15, "ce_max": 35, "ce_step": 10 })";
  const std::string msg = refineMessage(cfgJson("",
    R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine", "characterization": { "mode": "discriminating", )"
    + expl + " } },",
    kMs3));
  TEST_EQUAL(contains(msg,
    "identification.characterization.mode \"discriminating\" does not yet pool MS3 exploration variants; disable "
    "identification.characterization.exploration or choose another mode (ADR-0049)."), true)

  // Positive control: the same exploration block under another mode loads, so the block itself is not what fires.
  Config ok(cfgJson("",
    R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine", "characterization": { "mode": "exhaustive", )"
    + expl + " } },",
    kMs3));
  TEST_EQUAL(ok.hasExploration(3), true)
}
END_SECTION

START_SECTION(refine_bounds_are_validated)
{
  auto withRefine = [](const std::string& block) {
    return cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine", "refine": { )"
      + block + R"( } },)");
  };
  // Each violation throws and names its key.
  const std::pair<const char*, const char*> bad[] = {
    {"fdr", R"("fdr": 0)"},
    {"fdr", R"("fdr": 1.5)"},
    {"shuffles", R"("shuffles": 0)"},
    {"grid_da", R"("grid_da": 0)"},
    {"max_shift_da", R"("max_shift_da": -1)"},
    {"min_ions", R"("min_ions": 0)"},
    {"max_levels", R"("max_levels": 0)"},
    {"jump_penalty", R"("jump_penalty": 0)"},
  };
  for (const auto& [key, block] : bad)
  {
    const std::string msg = refineMessage(withRefine(block));
    TEST_EQUAL(contains(msg, std::string("identification.refine.") + key), true)
  }
  // The edges that are legal load clean.
  Config edge(withRefine(R"("fdr": 1.0, "shuffles": 1, "min_ions": 1, "max_levels": 1, "jump_penalty": 1)"));
  TEST_REAL_SIMILAR(edge.identification().refine.fdr, 1.0)
  TEST_EQUAL(edge.identification().refine.jump_penalty, 1)
}
END_SECTION

START_SECTION(refine_block_unknown_key_throws)
{
  const std::string msg = refineMessage(cfgJson("",
    R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "method": "refine", "refine": { "fdr": 0.5, "alpha": 0.1 } },)"));
  TEST_EQUAL(contains(msg, "unknown key(s) in 'identification.refine'"), true)
  TEST_EQUAL(contains(msg, "alpha"), true)
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// ADR-0061. The identification section's PRESENCE is the matching switch (it was a non-empty
// characterization.protein_sequence) and its nested characterization block's presence is the MS3
// switch (it was mode != "off"). Every refusal below asserts its message, because a bare
// TEST_EXCEPTION would pass on the generic unknown-key error the dedicated message exists to replace.
START_SECTION(identification_section_presence_switches_and_refusals)
{
  // Absent: nothing is matched and MS3 is off.
  {
    Config cfg(cfgJson());
    TEST_EQUAL(cfg.identification().enabled(), false)
    TEST_EQUAL(cfg.identification().sequence, "")
    TEST_EQUAL((int)cfg.characterization().mode, (int)CharacterizationMode::Off)
    TEST_EQUAL((int)cfg.level(2).selection, (int)SelectionMetric::None)
  }
  // Present without characterization: matched, no MS3; the flashtnt block reads into identification.
  {
    Config cfg(cfgJson("",
      R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "flashtnt": { "min_length": 4, "max_mod_mass": 650 } },)"));
    TEST_EQUAL(cfg.identification().enabled(), true)
    TEST_EQUAL(cfg.identification().sequence, "PEPTIDEK")
    TEST_EQUAL(cfg.identification().flashtnt.min_length, 4)
    TEST_EQUAL(cfg.identification().flashtnt.max_length, 8)
    TEST_REAL_SIMILAR(cfg.identification().flashtnt.max_mod_mass, 650.0)
    TEST_EQUAL((int)cfg.characterization().mode, (int)CharacterizationMode::Off)
    TEST_EQUAL((int)cfg.level(3).selection, (int)SelectionMetric::None)
  }
  // A null section, as the C# serializer emits for an unauthored one, is absent.
  {
    Config cfg(cfgJson("", R"("identification": null,)"));
    TEST_EQUAL(cfg.identification().enabled(), false)
  }

  // Refusals, each naming what to do instead.
  const std::pair<std::string, std::string> refused[] = {
    {R"("identification": { "method": "flashtnt" },)", "identification.reference is required"},
    {R"("identification": { "reference": { "sequence": "" } },)", "identification.reference.sequence is empty"},
    {R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "max_targets": 3 } },)",
     "identification.characterization.mode is required"},
    {R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "off" } },)",
     "delete the characterization block"},
    {R"("characterization": { "mode": "off" },)", "moved into 'identification'"},
    {R"("flashtnt": { "min_length": 3 },)", "moved to identification.flashtnt"},
    {R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "protein_sequence": "PEPTIDEK" } },)",
     "moved to identification.reference.sequence"},
    {R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "ambiguity", "method": "refine" } },)",
     "moved to identification.method"},
  };
  for (const auto& [member, needle] : refused)
  {
    const std::string msg = refineMessage(cfgJson("", member, kMs3));
    TEST_EQUAL(contains(msg, needle), true)
    TEST_EQUAL(contains(msg, "ADR-0061"), true)
  }

  // identification.search_threads (ADR-0062 d.1): unauthored = the core count minus two, at least 1;
  // authored = a whole number of workers, at least 1.
  {
    Config cfg(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" } },)"));
    const int cores = static_cast<int>(std::thread::hardware_concurrency());
    TEST_EQUAL(cfg.identification().search_threads, std::max(1, cores - 2))
    TEST_EQUAL(cfg.identification().search_threads >= 1, true)
  }
  {
    Config cfg(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "search_threads": 3 },)"));
    TEST_EQUAL(cfg.identification().search_threads, 3)
  }
  for (const std::string bad : {"0", "-1", "2.5", "\"4\""})
  {
    const std::string msg = refineMessage(cfgJson("",
        R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "search_threads": )" + bad + " },"));
    TEST_EQUAL(contains(msg, "identification.search_threads"), true)
    TEST_EQUAL(contains(msg, "ADR-0062"), true)
  }

  // characterization.order: absent and null are ranked; "random" and "interleaved" parse; anything else is refused,
  // case included.
  {
    const std::string ms3 = R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 35 })";
    auto ordered = [&ms3](const std::string& order) {
      return cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments")"
                             + (order.empty() ? std::string() : R"(, "order": )" + order) + " } },", ms3);
    };
    TEST_EQUAL((int)Config(ordered("")).characterization().send_order, (int)Ms3SendOrder::Ranked)
    TEST_EQUAL((int)Config(ordered("null")).characterization().send_order, (int)Ms3SendOrder::Ranked)
    TEST_EQUAL((int)Config(ordered("\"ranked\"")).characterization().send_order, (int)Ms3SendOrder::Ranked)
    TEST_EQUAL((int)Config(ordered("\"random\"")).characterization().send_order, (int)Ms3SendOrder::Random)
    TEST_EQUAL((int)Config(ordered("\"interleaved\"")).characterization().send_order, (int)Ms3SendOrder::Interleaved)
    for (const std::string bad : {"\"Random\"", "1"})
      TEST_EQUAL(contains(refineMessage(ordered(bad)),
                          "identification.characterization.order must be \"ranked\", \"random\" or \"interleaved\""), true)

    // ADR-0073: "interleaved" loads under the three modes whose plans have groups, and is refused under the two
    // whose plans have none; the refusal names the modes that take it. "random" still loads under those two.
    auto inMode = [&ms3](const std::string& mode, const std::string& order) {
      const std::string method = (mode == "discriminating") ? R"("method": "refine", )" : "";
      return cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, )" + method
                             + R"("characterization": { "mode": ")" + mode + R"(", "order": ")" + order + R"(" } },)", ms3);
    };
    for (const std::string mode : {"ambiguity", "coverage", "fragments"})
      TEST_EQUAL((int)Config(inMode(mode, "interleaved")).characterization().send_order, (int)Ms3SendOrder::Interleaved)
    for (const std::string mode : {"exhaustive", "discriminating"})
    {
      const std::string msg = refineMessage(inMode(mode, "interleaved"));
      TEST_EQUAL(contains(msg, "identification.characterization.order \"interleaved\""), true)
      TEST_EQUAL(contains(msg, "\"ambiguity\""), true)
      TEST_EQUAL(contains(msg, "\"coverage\""), true)
      TEST_EQUAL(contains(msg, "\"fragments\""), true)
      TEST_EQUAL(contains(msg, "got mode \"" + mode + "\""), true)
      TEST_EQUAL(contains(msg, "ADR-0073"), true)
      TEST_EQUAL((int)Config(inMode(mode, "random")).characterization().send_order, (int)Ms3SendOrder::Random)
    }
  }
}
END_SECTION

// identification.characterization.proteins: absent and null are no filter; an entry names the whole identifier or the
// accession of db|ACC|NAME, case-sensitive; an empty list or a blank entry is refused.
// FAILS UNDER: a substring or case-insensitive match, the NAME token accepted, or an empty list read as "no filter".
START_SECTION(characterization_proteins_list)
{
  const std::string ms3 = R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 35 })";
  auto withProteins = [&ms3](const std::string& value) {
    return cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments")"
                           + (value.empty() ? std::string() : R"(, "proteins": )" + value) + " } },", ms3);
  };
  for (const std::string none : {"", "null"})
  {
    Config c(withProteins(none));
    TEST_EQUAL(c.characterization().proteins.empty(), true)
    TEST_EQUAL(c.characterization().listsProtein("sp|P0A955|ALKH_ECOLI"), true)
    TEST_EQUAL(c.characterization().listsProtein(""), true)
  }
  Config listed(withProteins(R"(["P0A7K2", "sp|P0ABA0|ATPF_ECOLI"])"));
  const CharacterizationConfig& cz = listed.characterization();
  TEST_EQUAL(cz.proteins.size(), 2)
  TEST_EQUAL(cz.listsProtein("sp|P0A7K2|RL7_ECOLI"), true)      // by its accession
  TEST_EQUAL(cz.listsProtein("sp|P0ABA0|ATPF_ECOLI"), true)     // by the whole identifier
  TEST_EQUAL(cz.listsProtein("P0A7K2"), true)                   // a bare identifier
  TEST_EQUAL(cz.listsProtein("sp|P0A955|ALKH_ECOLI"), false)
  TEST_EQUAL(cz.listsProtein(""), false)                        // an unidentified model has no protein
  TEST_EQUAL(CharacterizationConfig::proteinEntryNames("RL7_ECOLI", "sp|P0A7K2|RL7_ECOLI"), false)
  TEST_EQUAL(CharacterizationConfig::proteinEntryNames("p0a7k2", "sp|P0A7K2|RL7_ECOLI"), false)
  TEST_EQUAL(CharacterizationConfig::proteinEntryNames("P0A7K", "sp|P0A7K2|RL7_ECOLI"), false)
  TEST_EQUAL(CharacterizationConfig::proteinEntryNames("sp", "sp|P0A7K2|RL7_ECOLI"), false)
  for (const std::string bad : {"[]", "\"P0A7K2\"", "1"})
    TEST_EQUAL(contains(refineMessage(withProteins(bad)), "identification.characterization.proteins must be a non-empty list"), true)
  for (const std::string bad : {"[1]", "[\"\"]", "[null]"})
    TEST_EQUAL(contains(refineMessage(withProteins(bad)), "identification.characterization.proteins entries must be non-empty strings"), true)
}
END_SECTION

// ---- ADR-0068 / ADR-0070: ms_settings.ms2_rescue, a list of scan configs ----------------------------------------
#define MS2_RESCUE R"(, "ms2_rescue": [ { "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 12 } ])"
#define MS2_RESCUE_SET R"(, "ms2_rescue": [ { "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 12 }, { "analyzer": "Orbitrap", "activation": "EThcD", "reaction_time": 10, "collision_energy": 25 } ])"
#define RESCUE_IDENT R"("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10 },)"

START_SECTION(ms2_rescue_is_parsed_onto_identification)
{
  Config c(cfgJson("", RESCUE_IDENT, MS2_RESCUE));
  TEST_EQUAL(c.identification().hasRescue(), true)
  ABORT_IF(c.identification().rescue_scans.size() != 1)
  TEST_STRING_EQUAL(c.identification().rescue_scans[0].activation, "ETD")
  TEST_REAL_SIMILAR(c.identification().rescue_scans[0].reaction_time, 12.0)
  // Held on identification, never on the dispatch roster: ms_settings.ms2 stays the one unconditional MS2.
  TEST_EQUAL(c.level(2).scans.size(), 1)
  TEST_STRING_EQUAL(c.level(2).scans[0].activation, "HCD")
}
END_SECTION

START_SECTION(ms2_rescue_absent_is_off)
{
  Config c(cfgJson("", RESCUE_IDENT));
  TEST_EQUAL(c.identification().hasRescue(), false)
}
END_SECTION

// ADR-0070 d.1: the set is kept in the order the method lists it.
START_SECTION(ms2_rescue_entries_parse_in_order)
{
  Config c(cfgJson("", RESCUE_IDENT, MS2_RESCUE_SET));
  ABORT_IF(c.identification().rescue_scans.size() != 2)
  TEST_STRING_EQUAL(c.identification().rescue_scans[0].activation, "ETD")
  TEST_STRING_EQUAL(c.identification().rescue_scans[1].activation, "EThcD")
  TEST_EQUAL(c.identification().rescue_scans[1].collision_energy, 25)
  TEST_EQUAL(c.level(2).scans.size(), 1)   // still off the roster
}
END_SECTION

// ADR-0070 d.2: ADR-0068's bare object is refused with the migration hint, not read as a one-entry set or as no rescue.
START_SECTION(ms2_rescue_object_is_refused_with_a_hint)
{
  const std::string msg = refineMessage(cfgJson("", RESCUE_IDENT,
      R"(, "ms2_rescue": { "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 12 })"));
  TEST_EQUAL(contains(msg, "ms_settings.ms2_rescue"), true)
  TEST_EQUAL(contains(msg, "wrap the object in [ ]"), true)
}
END_SECTION

// ADR-0070 d.6: an empty list is not a switch-off; the key is omitted for that.
START_SECTION(ms2_rescue_empty_is_refused)
{
  const std::string msg = refineMessage(cfgJson("", RESCUE_IDENT, R"(, "ms2_rescue": [])"));
  TEST_EQUAL(contains(msg, "empty list"), true)
  TEST_EQUAL(contains(msg, "Omit ms2_rescue"), true)
}
END_SECTION

// ADR-0070 d.6: two identical entries are refused; an entry identical to ms_settings.ms2 is a legitimate method.
START_SECTION(ms2_rescue_identical_entries_are_refused)
{
  const std::string etd = R"({ "analyzer": "Orbitrap", "activation": "ETD", "reaction_time": 12 })";
  const std::string msg = refineMessage(cfgJson("", RESCUE_IDENT, ", \"ms2_rescue\": [ " + etd + ", " + etd + " ]"));
  TEST_EQUAL(contains(msg, "entries 1 and 2 are the same scan"), true)
  // the same as ms2 (cfgJson's HCD 29) loads
  Config c(cfgJson("", RESCUE_IDENT,
      R"(, "ms2_rescue": [ { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29 } ])"));
  TEST_EQUAL(c.identification().rescue_scans.size(), 1)
}
END_SECTION

// ADR-0070 d.5: with MS3 on and per_proteoform off, a set of more than one says that each rescue plans its own MS3.
// FAILS UNDER: no warning, a warning for a one-entry set, or one when per_proteoform folds them into one plan.
START_SECTION(ms2_rescue_set_without_per_proteoform_warns)
{
  auto ident = [](const std::string& per_proteoform) {
    return std::string(R"("identification": { "reference": { "sequence": "PEPTCIDEK" }, "threshold": 10, )"
                       R"("characterization": { "mode": "ambiguity")") + per_proteoform + " } },";
  };
  const std::string warn = "[CONFIG-WARN] ms_settings.ms2_rescue";
  TEST_EQUAL(contains(loadAndCapture(cfgJson("", ident(""), MS2_RESCUE_SET + kMs3)), warn), true)
  TEST_EQUAL(contains(loadAndCapture(cfgJson("", ident(""), MS2_RESCUE + kMs3)), warn), false)
  TEST_EQUAL(contains(loadAndCapture(cfgJson("", ident(R"(, "per_proteoform": true)"), MS2_RESCUE_SET + kMs3)), warn), false)
  TEST_EQUAL(contains(loadAndCapture(cfgJson("", RESCUE_IDENT, MS2_RESCUE_SET)), warn), false)   // no MS3 at all
}
END_SECTION

START_SECTION(ms2_rescue_without_threshold_is_refused)
{
  TEST_EXCEPTION(std::invalid_argument,
                 Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTCIDEK" } },)", MS2_RESCUE)))
}
END_SECTION

START_SECTION(ms2_rescue_without_identification_is_refused)
{
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson("", "", MS2_RESCUE)))
}
END_SECTION
#undef RESCUE_IDENT
#undef MS2_RESCUE_SET
#undef MS2_RESCUE

// ---------------------------------------------------------------------------------------------
// ADR-0082: identification.characterization.yield_gate, the MS3 send gate. Absent or null: no gate. Present: `thresholds`
// is required (1-10 values in [0, 1)), `live_calibration` a boolean (absent or null: true). The keys of the gates it
// replaces (ADR-0069's bond yield, ADR-0079's planning-time W) and quantification.ms3_yield_gate are refused with a
// migration message.
const std::string kWMs3 = R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 35 })";
// A characterization gate block `gate`, characterization keys `charact_extra` and precursor_selection keys
// `precursor_extra`.
auto wCfg = [&kWMs3](const std::string& gate, const std::string& charact_extra = "", const std::string& precursor_extra = "") {
  return cfgJson(precursor_extra,
                 R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments", )"
                     + charact_extra + R"("yield_gate": )" + gate + R"( } },)",
                 kWMs3);
};

START_SECTION(yield_gate_parses_thresholds_and_live_calibration)
{
  // Absent and null: no gate.
  TEST_EQUAL(Config(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments" } },)",
                            kWMs3)).characterization().yield_gate.has_value(), false)
  TEST_EQUAL(Config(wCfg("null")).characterization().yield_gate.has_value(), false)
  // The coverage operating point: every value reaches the struct, in order; live_calibration defaults to true.
  {
    Config c(wCfg(R"({ "thresholds": [0.0, 0.4, 0.4] })"));
    TEST_EQUAL(c.characterization().yield_gate.has_value(), true)
    const YieldGateConfig& g = *c.characterization().yield_gate;
    TEST_EQUAL(g.thresholds.size(), 3)
    ABORT_IF(g.thresholds.size() != 3)
    TEST_REAL_SIMILAR(g.thresholds[0], 0.0)
    TEST_REAL_SIMILAR(g.thresholds[1], 0.4)
    TEST_REAL_SIMILAR(g.thresholds[2], 0.4)
    TEST_EQUAL(g.live_calibration, true)
  }
  // The ambiguity operating point, live_calibration written both ways and null.
  {
    Config c(wCfg(R"({ "thresholds": [0.0, 0.7], "live_calibration": false })"));
    TEST_EQUAL(c.characterization().yield_gate->thresholds.size(), 2)
    TEST_EQUAL(c.characterization().yield_gate->live_calibration, false)
  }
  TEST_EQUAL(Config(wCfg(R"({ "thresholds": [0.0], "live_calibration": true })")).characterization().yield_gate->live_calibration, true)
  TEST_EQUAL(Config(wCfg(R"({ "thresholds": [0.0], "live_calibration": null })")).characterization().yield_gate->live_calibration, true)
  for (const std::string bad : {"\"false\"", "0", "1", "[]"})
    TEST_EQUAL(contains(refineMessage(wCfg(R"({ "thresholds": [0.0], "live_calibration": )" + bad + " }")),
                        "identification.characterization.yield_gate.live_calibration must be true or false"), true)
}
END_SECTION

START_SECTION(yield_gate_thresholds_required_and_in_range)
{
  // Required: absent or null is refused, never defaulted.
  TEST_EQUAL(contains(refineMessage(wCfg("{}")), "identification.characterization.yield_gate.thresholds is required"), true)
  TEST_EQUAL(contains(refineMessage(wCfg(R"({ "thresholds": null })")), "identification.characterization.yield_gate.thresholds is required"),
             true)
  // An array of 1-10 numbers.
  for (const std::string bad : {"[]", "0.5", "\"0.5\"", "{}", "[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]"})
    TEST_EQUAL(contains(refineMessage(wCfg(R"({ "thresholds": )" + bad + " }")),
                        "identification.characterization.yield_gate.thresholds must be an array of 1-10 numbers"), true)
  TEST_EQUAL(Config(wCfg(R"({ "thresholds": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0] })")).characterization().yield_gate->thresholds.size(), 10)
  // Each value in [0, 1): 0 and just under 1 load; 1, a negative, a string and null are refused.
  TEST_REAL_SIMILAR(Config(wCfg(R"({ "thresholds": [0.999] })")).characterization().yield_gate->thresholds[0], 0.999)
  for (const std::string bad : {"[1.0]", "[1.5]", "[-0.1]", "[0.0, 1]", "[\"0.4\"]", "[null]"})
    TEST_EQUAL(contains(refineMessage(wCfg(R"({ "thresholds": )" + bad + " }")),
                        "identification.characterization.yield_gate.thresholds values must be numbers in [0, 1)"), true)
  // The block itself must be an object; an unknown key is refused by name.
  TEST_EQUAL(contains(refineMessage(wCfg("1")), "identification.characterization.yield_gate must be an object"), true)
  {
    const std::string msg = refineMessage(wCfg(R"({ "thresholds": [0.0], "treshold": 1 })"));
    TEST_EQUAL(contains(msg, "unknown key(s) in 'identification.characterization.yield_gate'"), true)
    TEST_EQUAL(contains(msg, "treshold"), true)
  }
}
END_SECTION

// FAILS UNDER: an old key silently ignored (a method written for the bond yield or package 17 would load under W8).
START_SECTION(yield_gate_old_keys_refused)
{
  for (const std::string old : {R"("model": "w")", R"("model": "bond_yield")", R"("threshold": 0.5)", R"("intercept": -30.0)",
                                 R"("fragment_intensity": 1.5)", R"("precursor_intensity": 0.5)", R"("precursor_charge": -0.1)",
                                 R"("mass_ratio": -2.5)", R"("fragment_iso_cos": 20.0)", R"("rank_by": "yield")",
                                 R"("apply": false)"})
  {
    const std::string msg = refineMessage(wCfg(R"({ "thresholds": [0.0], )" + old + " }"));
    TEST_EQUAL(contains(msg, "is removed (ADR-0082)"), true)
    TEST_EQUAL(contains(msg, "\"thresholds\""), true)   // the migration names the new key
  }
  // Without thresholds, an old key is still refused as removed (its message, not "thresholds is required").
  TEST_EQUAL(contains(refineMessage(wCfg(R"({ "model": "w", "threshold": 0.5 })")), "is removed (ADR-0082)"), true)
  // A null old key is no value: accepted.
  TEST_EQUAL(Config(wCfg(R"({ "thresholds": [0.0], "model": null, "threshold": null })")).characterization().yield_gate.has_value(), true)
}
END_SECTION

// FAILS UNDER: the quantification gate parsed or silently ignored (the 'Q' MS3 is ungated, ADR-0082 d.1).
START_SECTION(quant_ms3_yield_gate_refused)
{
  TEST_EQUAL(contains(refineMessage(q3Cfg(R"("scan": "ms3", "ms3_yield_gate": {})")), "quantification.ms3_yield_gate is removed (ADR-0082)"),
             true)
  TEST_EQUAL(contains(refineMessage(q3Cfg(R"("scan": "ms3", "ms3_yield_gate": { "threshold": 0.5 })")),
                      "quantification.ms3_yield_gate is removed (ADR-0082)"), true)
  TEST_EQUAL(contains(refineMessage(quantCfg(R"("ms3_yield_gate": {})")), "quantification.ms3_yield_gate is removed (ADR-0082)"), true)
  // Null is no block: accepted, with no warning about it.
  TEST_EQUAL(Config(q3Cfg(R"("scan": "ms3", "ms3_yield_gate": null)")).quantification().readsAtMs3(), true)
  TEST_EQUAL(contains(loadAndCapture(q3Cfg(R"("scan": "ms3", "ms3_yield_gate": null)")), "ms3_yield_gate"), false)
}
END_SECTION

// ADR-0082 d.8: the scope W8 was fitted in. Refused at load: precursor or fragment charges other than single, modes
// exhaustive and discriminating, an MS3 activation other than CID. Not refused any more: the order random and interleaved
// (the plan's order is the send order the gate decides in).
// FAILS UNDER: a gated method outside the fitted scope evaluated, or a send order refused that the gate now decides in.
START_SECTION(yield_gate_scope_refusals)
{
  const std::string gate = R"({ "thresholds": [0.0, 0.4, 0.4] })";
  TEST_EQUAL(contains(refineMessage(wCfg(gate, R"("fragment_charges": "multiplexed", )")),
                      "cannot run with identification.characterization.fragment_charges \"multiplexed\""), true)
  TEST_EQUAL(contains(refineMessage(wCfg(gate, R"("fragment_charges": "separate", )")),
                      "cannot run with identification.characterization.fragment_charges \"separate\""), true)
  TEST_EQUAL(contains(refineMessage(wCfg(gate, "", R"(, "precursor_charges": "multiplexed")")),
                      "cannot run with precursor_selection.precursor_charges \"multiplexed\""), true)
  TEST_EQUAL(Config(wCfg(gate, R"("fragment_charges": "single", )")).characterization().yield_gate.has_value(), true)
  for (const std::string mode : {"exhaustive", "discriminating"})
  {
    const std::string cfg = cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, )"
                                          + std::string(mode == "discriminating" ? R"("method": "refine", )" : "")
                                          + R"("characterization": { "mode": ")" + mode + R"(", "yield_gate": )" + gate + R"( } },)",
                                    kWMs3);
    TEST_EQUAL(contains(refineMessage(cfg), "cannot run with identification.characterization.mode \"exhaustive\" or \"discriminating\""), true)
  }
  for (const std::string mode : {"fragments", "coverage", "ambiguity"})
  {
    const std::string cfg = cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, )"
                                          R"("characterization": { "mode": ")" + mode + R"(", "yield_gate": )" + gate + R"( } },)",
                                    kWMs3);
    TEST_EQUAL(Config(cfg).characterization().yield_gate.has_value(), true)
  }
  const std::string hcd_ms3 = R"(, "ms3": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 35 })";
  TEST_EQUAL(contains(refineMessage(cfgJson("", R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments", "yield_gate": )"
                                                    + gate + R"( } },)", hcd_ms3)),
                      "an MS3 activation other than CID"), true)
  for (const std::string order : {"ranked", "random", "interleaved"})
    TEST_EQUAL(Config(wCfg(gate, R"("order": ")" + order + R"(", )")).characterization().yield_gate.has_value(), true)
}
END_SECTION

// ---------------------------------------------------------------------------------------------
// exploration.order: when a sweep acquires its grid points. Absent or null: ascending, the grid order every sweep had.
// "random": each triggered sweep in its own reproducible order. Set per level, in each level's own block; anything else
// throws naming the path (a typo must not silently keep the energy confounded with sweep position).
START_SECTION(exploration_order_parses_and_rejects)
{
  const std::string ms3 = R"(, "ms3": { "analyzer": "Orbitrap", "activation": "CID", "collision_energy": 25 })";
  auto both = [&ms3](const std::string& ms2_order, const std::string& ms3_order) {
    auto blk = [](const std::string& order) {
      return std::string(R"("exploration": { "metric": "mass_count", "ce_min": 20, "ce_max": 40, "ce_step": 10, "activations": ["HCD"])")
             + (order.empty() ? std::string() : ", \"order\": " + order) + " }";
    };
    return cfgJson(", " + blk(ms2_order),
                   R"("identification": { "reference": { "sequence": "PEPTIDEK" }, "characterization": { "mode": "fragments", )"
                       + std::string(R"("exploration": { "metric": "mass_count", "ce_min": 20, "ce_max": 40, "ce_step": 10, "activations": ["CID"])")
                       + (ms3_order.empty() ? std::string() : ", \"order\": " + ms3_order) + " } } },",
                   ms3);
  };
  {
    Config c(both("", ""));
    TEST_EQUAL(c.level(2).sweep_order == SweepOrder::Ascending, true)
    TEST_EQUAL(c.level(3).sweep_order == SweepOrder::Ascending, true)
  }
  {
    Config c(both("null", "\"ascending\""));
    TEST_EQUAL(c.level(2).sweep_order == SweepOrder::Ascending, true)
    TEST_EQUAL(c.level(3).sweep_order == SweepOrder::Ascending, true)
  }
  {
    Config c(both("\"random\"", ""));   // per level: MS2 random, MS3 left ascending
    TEST_EQUAL(c.level(2).sweep_order == SweepOrder::Random, true)
    TEST_EQUAL(c.level(3).sweep_order == SweepOrder::Ascending, true)
  }
  {
    Config c(both("", "\"random\""));
    TEST_EQUAL(c.level(2).sweep_order == SweepOrder::Ascending, true)
    TEST_EQUAL(c.level(3).sweep_order == SweepOrder::Random, true)
  }
  for (const std::string bad : {"\"Random\"", "\"shuffle\"", "1", "true"})
    TEST_EQUAL(contains(refineMessage(both(bad, "")), "precursor_selection.exploration.order must be \"ascending\" or \"random\""), true)
  TEST_EQUAL(contains(refineMessage(both("", "\"shuffle\"")),
                      "identification.characterization.exploration.order must be \"ascending\" or \"random\""), true)
}
END_SECTION

// ADR-0074: the three annotator metrics are values of exploration.metric, appended to the enum (the number is the
// logged exploration_metric), and reading metrics. A near-miss spelling is refused like every other.
START_SECTION(annotator_metrics_parse)
{
  const std::string ident = R"("identification": { "reference": { "sequence": "PEPTIDEK" } },)";
  auto sweep = [](const std::string& metric) {
    return R"(, "exploration": { "metric": ")" + metric + R"(", "ce_min": 20.0, "ce_max": 40.0, "ce_step": 5.0 })";
  };
  Config raw(cfgJson(sweep("raw_score"), ident));
  TEST_EQUAL(static_cast<int>(raw.level(2).exploration), 5)
  Config coverage(cfgJson(sweep("bond_coverage"), ident));
  TEST_EQUAL(static_cast<int>(coverage.level(2).exploration), 6)
  Config signal(cfgJson(sweep("explained_signal"), ident));
  TEST_EQUAL(static_cast<int>(signal.level(2).exploration), 7)
  for (const Config* c : {&raw, &coverage, &signal})
  {
    TEST_EQUAL(isAnnotatorMetric(c->level(2).exploration), true)
    TEST_EQUAL(isMeasuringMetric(c->level(2).exploration), false)
  }
  TEST_EQUAL(isAnnotatorMetric(ExplorationMetric::FragmentCount), false)
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(sweep("rawscore"), ident)))
  TEST_EXCEPTION(std::invalid_argument, Config(cfgJson(sweep("raw_score"))))   // no identification section (d.8)
}
END_SECTION

END_TEST
