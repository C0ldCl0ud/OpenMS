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

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>

// For the isobaric labelling vocabulary and the channel-name table, so an authored condition
// channel resolves to an ordinal HERE, at load. Quantification.h includes Config.h, not the other
// way round, so this is a one-way dependency and not a cycle.
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Quantification.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <set>
#include <string>
#include <thread>
#include <vector>
#include <nlohmann/json.hpp>

namespace
{
  // ADR-0064 d.3 (as amended by ADR-0067 d.7): iodoTMT6plex on cysteine (Unimod 1342, mono 329.226595), the label a run that
  // reads reporters at MS3 fixes on every C. The one place it is spelled.
  const char* const kQuantMs3Label = "iodoTMT6plex (C)";

  // Strict schema: throw naming every key in `obj` that is not in `allowed`. Dynamic objects
  // (e.g. exploration.overrides) are simply not validated (never passed here).
  void rejectUnknownKeys(const nlohmann::json& obj, const std::set<std::string>& allowed,
                         const std::string& path)
  {
    if (!obj.is_object()) return;
    std::vector<std::string> bad;
    for (auto it = obj.begin(); it != obj.end(); ++it)
      if (allowed.find(it.key()) == allowed.end()) bad.push_back(it.key());
    if (bad.empty()) return;
    std::string joined;
    for (size_t i = 0; i < bad.size(); ++i) { if (i) joined += ", "; joined += bad[i]; }
    throw std::invalid_argument(
        "Config: unknown key(s) in '" + path + "': " + joined +
        ". Keys are case-sensitive snake_case; see FlashIDA/test-data/config_schema_reference.json.");
  }

  // ADR-0069: one MS3 yield gate block (identification.characterization.yield_gate, quantification.ms3_yield_gate).
  // Every key is optional and null-tolerant (ToCppJson emits nulls); a present one must be a finite number, and the
  // threshold above 0. Absent keys keep YieldGateConfig's defaults: threshold 1, the core-5 coefficients.
  OpenMS::YieldGateConfig parseYieldGate(const nlohmann::json& j, const std::string& path)
  {
    if (!j.is_object())
      throw std::invalid_argument("Config: " + path + " must be an object; got " + j.dump() + " (ADR-0069).");
    rejectUnknownKeys(j,
        {"model", "threshold", "intercept", "fragment_intensity", "precursor_intensity", "precursor_charge", "mass_ratio",
         "fragment_iso_cos", "rank_by", "apply"},
        path);
    OpenMS::YieldGateConfig g;
    // ADR-0076: model -- absent or null = bond_yield (ADR-0069 unchanged). Case-sensitive, never defaulted from an
    // unknown value, as rank_by.
    if (j.contains("model") && !j["model"].is_null())
    {
      const std::string m = j["model"].is_string() ? j["model"].get<std::string>() : j["model"].dump();
      if (j["model"].is_string() && m == "bond_yield") g.model = OpenMS::YieldModel::BondYield;
      else if (j["model"].is_string() && m == "w") g.model = OpenMS::YieldModel::W;
      else
        throw std::invalid_argument("Config: " + path + ".model must be \"bond_yield\" or \"w\"; got " + m
                                    + " (values are case-sensitive; ADR-0076).");
    }
    auto read = [&](const char* key, double& into) {
      if (!j.contains(key) || j[key].is_null()) return;
      if (!j[key].is_number() || !std::isfinite(j[key].get<double>()))
        throw std::invalid_argument("Config: " + path + "." + key + " must be a finite number; got " + j[key].dump()
                                    + " (ADR-0069).");
      into = j[key].get<double>();
    };
    read("threshold", g.threshold);
    read("intercept", g.coefficients.intercept);
    read("fragment_intensity", g.coefficients.fragment_intensity);
    read("precursor_intensity", g.coefficients.precursor_intensity);
    read("precursor_charge", g.coefficients.precursor_charge);
    read("mass_ratio", g.coefficients.mass_ratio);
    read("fragment_iso_cos", g.coefficients.fragment_iso_cos);
    if (g.model == OpenMS::YieldModel::W)
    {
      // ADR-0076: W is a probability and the package chose no threshold, so the method must state one, in (0, 1). The
      // C# layer always writes a threshold (default 1, the bond_yield default), which this refuses: a W of 1 is never
      // reached, so a `model: w` block that kept the default would refuse every tested MS3.
      if (!j.contains("threshold") || j["threshold"].is_null())
        throw std::invalid_argument("Config: " + path + ".threshold is required under model \"w\": a witness "
                                    "probability in (0, 1); the model's package tests 0.3, 0.5 and 0.8 and chooses none "
                                    "(ADR-0079).");
      if (!(g.threshold > 0.0 && g.threshold < 1.0))
        throw std::invalid_argument("Config: " + path + ".threshold must be a witness probability in (0, 1) under "
                                    "model \"w\"; got " + j["threshold"].dump() + " (ADR-0076).");
      // ADR-0079: apply -- absent or null = true; false is the shadow mode.
      if (j.contains("apply") && !j["apply"].is_null())
      {
        if (!j["apply"].is_boolean())
          throw std::invalid_argument("Config: " + path + ".apply must be true or false; got " + j["apply"].dump() + " (ADR-0079).");
        g.apply = j["apply"].get<bool>();
      }
    }
    else if (j.contains("apply") && !j["apply"].is_null())
      throw std::invalid_argument("Config: " + path + ".apply is a key of model \"w\" only (the shadow mode of the W gate); "
                                  "it has no meaning under bond_yield (ADR-0079).");
    else if (!(g.threshold > 0.0))
      throw std::invalid_argument("Config: " + path + ".threshold must be > 0 expected bonds; got " + j["threshold"].dump()
                                  + ". Delete the block to switch the gate off (ADR-0069).");
    // rank_by: absent or null = yield. Case-sensitive and never defaulted from an unknown value, as exploration.order.
    if (j.contains("rank_by") && !j["rank_by"].is_null())
    {
      if (!j["rank_by"].is_string())
        throw std::invalid_argument("Config: " + path + ".rank_by must be \"yield\" or \"intensity\"; got "
                                    + j["rank_by"].dump() + " (ADR-0069).");
      const std::string r = j["rank_by"].get<std::string>();
      if (r == "yield") g.rank_by = OpenMS::YieldRank::Yield;
      else if (r == "intensity") g.rank_by = OpenMS::YieldRank::Intensity;
      else
        throw std::invalid_argument("Config: " + path + ".rank_by must be \"yield\" or \"intensity\"; got \"" + r
                                    + "\" (values are case-sensitive; ADR-0069).");
    }
    return g;
  }

  // Shared parse for the two charge-acquisition keys (precursor_selection.precursor_charges and
  // characterization.fragment_charges). One helper because the value sets are identical and must
  // stay identical -- two hand-written if/else chains is how "Coverage" once silently meant
  // ambiguity. Hard-rejected, not defaulted, per ADR-0007.
  OpenMS::ChargeAcquisitionMode parseChargeMode(const nlohmann::json& obj, const std::string& key,
                                                const std::string& path)
  {
    const std::string v = obj.value(key, std::string("single"));
    if (v == "single")      return OpenMS::ChargeAcquisitionMode::Single;
    if (v == "separate")    return OpenMS::ChargeAcquisitionMode::Separate;
    if (v == "multiplexed") return OpenMS::ChargeAcquisitionMode::Multiplexed;
    throw std::invalid_argument(
        "Config: " + path + "." + key + " must be one of \"single\", \"separate\", \"multiplexed\"; "
        "got \"" + v + "\" (values are case-sensitive).");
  }

  // precursor_selection.charge_selection (ADR-0059). Hard-rejected, not defaulted, per ADR-0007.
  OpenMS::ChargeSelection parseChargeSelection(const nlohmann::json& obj)
  {
    const std::string v = obj.value("charge_selection", std::string("snr"));
    if (v == "snr")       return OpenMS::ChargeSelection::Snr;
    if (v == "qscore")    return OpenMS::ChargeSelection::Qscore;
    if (v == "intensity") return OpenMS::ChargeSelection::Intensity;
    if (v == "purity")    return OpenMS::ChargeSelection::Purity;
    throw std::invalid_argument(
        "Config: precursor_selection.charge_selection must be one of \"snr\", \"qscore\", \"intensity\", "
        "\"purity\"; got \"" + v + "\" (values are case-sensitive).");
  }

  // The authored spelling of a characterization mode, for error messages that quote the user's
  // config back at them.
  //
  // A switch over every enumerator with no `default:`, deliberately: this replaced a two-way
  // ternary (`mode == Coverage ? "coverage" : "ambiguity"`) which, the moment a third on-value
  // existed, printed "ambiguity" for an exhaustive config -- a factually wrong mode name inside a
  // message telling the user what their config said. With the switch, the next value is a
  // compiler warning rather than a wrong string.
  const char* characterizationModeName(OpenMS::CharacterizationMode m)
  {
    switch (m)
    {
      case OpenMS::CharacterizationMode::Off: return "off";
      case OpenMS::CharacterizationMode::Ambiguity: return "ambiguity";
      case OpenMS::CharacterizationMode::Coverage: return "coverage";
      case OpenMS::CharacterizationMode::Exhaustive: return "exhaustive";
      case OpenMS::CharacterizationMode::Discriminating: return "discriminating";
      case OpenMS::CharacterizationMode::Fragments: return "fragments";
    }
    return "off";  // unreachable for a valid enumerator; keeps return-path checks quiet
  }

  // The authored spelling of a quantification objective (ADR-0039), for the [CONFIG-WARN] line that
  // quotes the user's config back at them. A switch over every enumerator with NO `default:`, for
  // the same reason as characterizationModeName above: the next value must be a compiler warning
  // rather than a wrong mode name inside a message telling the user what their config said.
  const char* quantIdentifyName(OpenMS::QuantIdentify i)
  {
    switch (i)
    {
      case OpenMS::QuantIdentify::Differential: return "differential";
      case OpenMS::QuantIdentify::Quantified: return "quantified";
      case OpenMS::QuantIdentify::All: return "all";
      case OpenMS::QuantIdentify::None: return "none";
    }
    return "differential";  // unreachable for a valid enumerator; keeps return-path checks quiet
  }

  // ADR-0056. The authored spelling of a quantification test, for the [CONFIG-WARN] lines. No
  // `default:`, as above.
  const char* quantTestName(OpenMS::QuantTest t)
  {
    switch (t)
    {
      case OpenMS::QuantTest::FoldChange: return "fold_change";
      case OpenMS::QuantTest::Welch: return "welch";
      case OpenMS::QuantTest::WelchAndFoldChange: return "welch_and_fold_change";
    }
    return "fold_change";  // unreachable for a valid enumerator
  }

  // ADR-0056. A string key that may be absent or null (the C# serializer emits nulls), returned as
  // its default in both cases -- the `identify` idiom, shared by the three enum keys below.
  std::string nullableString(const nlohmann::json& obj, const char* key, const char* fallback)
  {
    return (obj.contains(key) && !obj[key].is_null()) ? obj[key].get<std::string>()
                                                       : std::string(fallback);
  }

  // One lenient scan-config allowlist for every scan object (ms1/ms2/ms3/additional_ms2): the union
  // of MS1- and MS2/MS3-level keys. Rejects non-schema scan keys such as the removed 'IsolationMode'.
  const std::set<std::string> kScanKeys = {
    "analyzer", "activation", "collision_energy", "resolution", "agc_target", "max_it",
    "first_mass", "last_mass", "microscans", "data_type", "rf_lens", "source_cid",
    "source_cid_scaling", "scan_rate", "reaction_time", "reagent_max_it", "reagent_agc_target"};

  // Read EVERY key kScanKeys admits, so validation and parsing share one source of truth. When the
  // two lists drifted apart, nine keys passed validation and were then silently discarded --
  // notably reaction_time on a follow-up scan, which made an ETD follow-up unconfigurable.
  //
  // A ScanConfig fully determines its scan's instrument parameters (ADR-0009); an unset value means
  // "use the instrument method default", never "inherit from another scan".
  void parseScanConfig(const nlohmann::json& j, OpenMS::ScanConfig& sc,
                       const std::string& path, const std::string& analyzer_default)
  {
    // is_string() guard, not .value(): a present-but-null string (the generated
    // config_schema_reference.json carries "data_type": null) makes .value() throw type_error.302.
    auto str = [&](const char* k, const std::string& d) {
      auto it = j.find(k);
      return (it != j.end() && it->is_string()) ? it->get<std::string>() : d;
    };

    // Closed set (ADR-0045), checked on the RAW value: str() coerces a non-string to the default, which
    // would turn `"analyzer": 5` into "" and load clean. null stays a default -- the generated
    // config_schema_reference.json carries nulls (see the is_string() note above).
    if (auto it = j.find("analyzer"); it != j.end() && !it->is_null())
    {
      if (!it->is_string() || !OpenMS::isKnownAnalyzer(it->get<std::string>()))
        throw std::invalid_argument("Config: " + path + ".analyzer must be \"Orbitrap\", \"IonTrap\" or \"\"; got "
                                    + it->dump() + " (ADR-0045).");
    }

    sc.analyzer           = str("analyzer", analyzer_default);
    sc.activation         = str("activation", "");
    sc.data_type          = str("data_type", "");
    sc.scan_rate          = str("scan_rate", "");
    sc.collision_energy   = j.value("collision_energy", 0);
    sc.resolution         = j.value("resolution", 0);
    sc.agc_target         = j.value("agc_target", 0);
    sc.max_it             = j.value("max_it", 0.0);
    sc.first_mass         = j.value("first_mass", 0.0);
    sc.last_mass          = j.value("last_mass", 0.0);
    sc.microscans         = j.value("microscans", 0);
    sc.rf_lens            = j.value("rf_lens", 0.0);
    sc.source_cid         = j.value("source_cid", 0.0);
    sc.source_cid_scaling = j.value("source_cid_scaling", 0.0);
    sc.reaction_time      = j.value("reaction_time", 0.0);
    sc.reagent_max_it     = j.value("reagent_max_it", 0.0);
    sc.reagent_agc_target = j.value("reagent_agc_target", 0);
  }

  // --- scan-name resolution -------------------------------------------------------------
  // File-local, not members: none of these touches Config state, and their signatures need
  // nlohmann::json -- which Config.h deliberately does not know about, since the public
  // constructor takes raw JSON as a std::string precisely to keep the library an
  // implementation detail. Declaring them in the header broke that and would not compile.
  bool isValidScanName(const std::string& name)
  {
    if (name.empty() || name.size() > 32) return false;
    if (name[0] < 'a' || name[0] > 'z') return false;
    for (char ch : name)
      if (!((ch >= 'a' && ch <= 'z') || (ch >= '0' && ch <= '9') || ch == '_')) return false;
    return true;
  }

  std::string knownScanNames(const std::map<std::string, OpenMS::ScanConfig>& additional_ms2)
  {
    if (additional_ms2.empty())
      return "ms_settings.additional_ms2 defines no scan configs.";
    std::string s = "Defined in ms_settings.additional_ms2:";
    for (const auto& kv : additional_ms2) s += " " + kv.first;
    return s + ".";
  }

}

namespace OpenMS
{

  // Activation-coupled parameters: a parameter that is meaningful only for particular activation
  // types, and must therefore travel with the activation whenever it is set (CONTEXT.md).
  //
  // Declared in Config.h and defined at namespace scope rather than in this file's anonymous
  // namespace, because Exploration::buildVariants_ asks the same question -- which axis of a sweep
  // varies, and which one that activation's baseline zeroes. It used to re-inline these literals,
  // so the answer had two definitions that could disagree without anything noticing.
  bool needsCollisionEnergy(const std::string& act)
  {
    return act == "HCD" || act == "CID" || act == "EThcD" || act == "ETciD";
  }
  bool needsReactionTime(const std::string& act)
  {
    return act == "ETD" || act == "EThcD" || act == "ETciD";
  }

  // ADR-0045 decision 3. Exact set; the engine reads this string to decide whether a pre-scan is
  // deconvolved at all, so a misspelling must fail at load rather than reach the instrument.
  bool isKnownAnalyzer(const std::string& analyzer)
  {
    return analyzer.empty() || analyzer == "Orbitrap" || analyzer == "IonTrap";
  }
  bool isTrapAnalyzer(const std::string& analyzer)
  {
    return analyzer == "IonTrap";
  }

  // Static default level config (selection=None, exploration=None)
  const MSLevelConfig Config::default_level_ = {
    {},                           // scans (empty)
    SelectionMetric::None,        // selection
    10,                           // max_targets
    0,                            // min_charge (no filter)
    ExplorationMetric::None,      // exploration
    SweepOrder::Ascending,        // sweep_order
    20.0, 40.0, 5.0,              // ce_min, ce_max, ce_step
    0.0, 0.0, 1.0,                // rt_min, rt_max, rt_step
    {},                           // activations
    {},                           // overrides
    10.0,                         // tolerance_ppm
    10.0,                         // exploration_tolerance_ppm
    0.1                           // remaining_precursor_target
  };

  const std::set<std::string>& Config::scanKeys()
  {
    return kScanKeys;
  }

  void ScanConfig::applyOverrides(const std::unordered_map<std::string, std::string>& overrides)
  {
    for (const auto& [key, val] : overrides)
    {
      if (key == "analyzer") analyzer = val;
      else if (key == "activation") activation = val;
      else if (key == "collision_energy") collision_energy = static_cast<int>(std::stod(val));
      else if (key == "resolution") resolution = static_cast<int>(std::stod(val));
      else if (key == "agc_target") agc_target = static_cast<int>(std::stod(val));
      else if (key == "first_mass") first_mass = std::stod(val);
      else if (key == "last_mass") last_mass = std::stod(val);
      else if (key == "max_it") max_it = std::stod(val);
      else if (key == "microscans") microscans = static_cast<int>(std::stod(val));
      else if (key == "rf_lens") rf_lens = std::stod(val);
      else if (key == "source_cid") source_cid = std::stod(val);
      else if (key == "source_cid_scaling") source_cid_scaling = std::stod(val);
      else if (key == "data_type") data_type = val;
      else if (key == "scan_rate") scan_rate = val;
      else if (key == "reaction_time") reaction_time = std::stod(val);
      else if (key == "reagent_max_it") reagent_max_it = std::stod(val);
      else if (key == "reagent_agc_target") reagent_agc_target = static_cast<int>(std::stod(val));
    }
  }

  Config::Config(const std::string& json_str)
  {
    // Reject non-JSON input
    if (json_str.empty() || json_str[0] != '{')
    {
      throw std::invalid_argument("Config: input must be JSON (starts with '{')");
    }

    using json = nlohmann::json;
    json config = json::parse(json_str);

    // --- strict schema: reject unknown keys (top-level + every section below) ---
    if (config.contains("ms3"))
      throw std::invalid_argument(
          "Config: 'ms3' is no longer a top-level section. "
          "MS3 is configured under 'identification.characterization' (mode/max_targets) with its "
          "scan parameters in 'ms_settings.ms3'.");
    // Dedicated migration error rather than the generic unknown-key message, which would say only
    // "unknown key 'selection_strategy'" and leave the reader to find all seven destinations.
    if (config.contains("selection_strategy"))
      throw std::invalid_argument(
          "Config: 'selection_strategy' has been removed. Its keys moved to the two decision "
          "sections:\n"
          "  ms1.selection    -> precursor_selection.rank_by\n"
          "  ms1.max_targets  -> precursor_selection.max_precursors   (it is the MS2 count)\n"
          "  ms1.min_charge   -> precursor_selection.min_precursor_charge\n"
          "  ms2.exploration  -> precursor_selection.exploration\n"
          "  ms2.max_targets  -> identification.characterization.max_targets         (it is the MS3 budget)\n"
          "  ms2.min_charge   -> identification.characterization.min_fragment_charge\n"
          "  ms3.exploration  -> identification.characterization.exploration\n"
          "  ms2.selection and ms3.selection are replaced by the presence of identification.characterization "
          "and its mode (ambiguity|coverage|fragments|exhaustive|discriminating); ms3.max_targets and ms3.min_charge were never read and are "
          "deleted.");
    // ADR-0061. The pre-ADR-0061 homes of the identification keys get dedicated messages (the generic
    // unknown-key error would leave the reader to find the new path); the C# loader refuses them first.
    if (config.contains("characterization"))
      throw std::invalid_argument(
          "Config: the top-level 'characterization' section moved into 'identification' (ADR-0061): "
          "characterization.protein_sequence -> identification.reference.sequence, characterization.method "
          "and .refine -> identification.method and identification.refine, and the MS3 keys (mode, "
          "max_targets, min_fragment_charge, min_target_mass, fragment_charges, exploration) -> "
          "identification.characterization. mode \"off\" is gone: no characterization block means no MS3. "
          "FlashIDA/test-scripts/migrate_identification.py rewrites a method file or folder.");
    if (config.contains("flashtnt"))
      throw std::invalid_argument(
          "Config: the top-level 'flashtnt' section moved to identification.flashtnt (ADR-0061), with the "
          "same keys and defaults. FlashIDA/test-scripts/migrate_identification.py rewrites a method file "
          "or folder.");
    rejectUnknownKeys(config,
        {"global", "deconvolution", "precursor_selection", "identification",
         "quantification", "faims", "ms_settings", "scheduling",
         "files", "runtime"},
        "(root)");
    rejectUnknownKeys(config.value("global", json::object()),
        {"method_name", "method_description", "duration"}, "global");
    {
      const json global = config.value("global", json::object());
      if (global.contains("duration") && !global["duration"].is_null())
      {
        // ADR-0076: a duration is now a model input (x_rt_frac), so a present one must be a finite number >= 0 rather
        // than silently ignored. 0 still means "not given".
        if (!global["duration"].is_number() || !std::isfinite(global["duration"].get<double>())
            || global["duration"].get<double>() < 0.0)
          throw std::invalid_argument("Config: global.duration must be a finite number of minutes >= 0; got "
                                      + global["duration"].dump() + " (ADR-0076).");
        global_.duration = global["duration"].get<double>();
      }
    }

    // --- deconvolution section ---
    auto deconv = config.value("deconvolution", json::object());
    rejectUnknownKeys(deconv,
        {"score_threshold", "tqscore_threshold", "min_charge", "max_charge", "min_mass", "max_mass", "tol",
         "ms3_min_cos", "mass_offset_start_ppm"},
        "deconvolution");
    targeting_.qscore_threshold = deconv.value("score_threshold", 0.0);
    targeting_.tqscore_threshold = deconv.value("tqscore_threshold", 0.9);
    deconv_.min_charge = deconv.value("min_charge", 4);
    deconv_.max_charge = deconv.value("max_charge", 50);
    deconv_.min_mass = deconv.value("min_mass", 500.0);
    deconv_.max_mass = deconv.value("max_mass", 50000.0);
    // The MS3 isotope cosine (order 1 of task v20). Refused outside [0.5, 1.0] here, with the key's name, rather than
    // by SpectralDeconvolution's Param check, which would throw at construction naming only "min_cos".
    if (deconv.contains("ms3_min_cos") && !deconv["ms3_min_cos"].is_null())
    {
      if (!deconv["ms3_min_cos"].is_number())
        throw std::invalid_argument("Config: deconvolution.ms3_min_cos must be a number in [0.5, 1.0]; got "
                                    + deconv["ms3_min_cos"].dump() + ".");
      const double c = deconv["ms3_min_cos"].get<double>();
      if (!(c >= 0.5 && c <= 1.0))
        throw std::invalid_argument("Config: deconvolution.ms3_min_cos must be in [0.5, 1.0] (the range the "
                                    "deconvolution accepts); got " + deconv["ms3_min_cos"].dump() + ".");
      deconv_.ms3_min_cos = c;
    }
    // ADR-0081: the start value of each level's run mass offset, {"ms2": ppm, "ms3": ppm}, both optional. An MS3 entry
    // that is present, even 0, arms the MS3 fallback vote; the MS2 level has none.
    if (deconv.contains("mass_offset_start_ppm") && !deconv["mass_offset_start_ppm"].is_null())
    {
      const json& mo = deconv["mass_offset_start_ppm"];
      if (!mo.is_object())
        throw std::invalid_argument("Config: deconvolution.mass_offset_start_ppm must be an object {\"ms2\": ppm, "
                                    "\"ms3\": ppm}; got " + mo.dump() + " (ADR-0081).");
      rejectUnknownKeys(mo, {"ms2", "ms3"}, "deconvolution.mass_offset_start_ppm");
      auto level = [&](const char* key, double& out) {
        if (!mo.contains(key) || mo[key].is_null()) return false;
        if (!mo[key].is_number())
          throw std::invalid_argument(std::string("Config: deconvolution.mass_offset_start_ppm.") + key
                                      + " must be a number (ppm); got " + mo[key].dump() + " (ADR-0081).");
        out = mo[key].get<double>();
        if (!std::isfinite(out))
          throw std::invalid_argument(std::string("Config: deconvolution.mass_offset_start_ppm.") + key
                                      + " must be finite (ADR-0081).");
        return true;
      };
      level("ms2", deconv_.mass_offset_start_ms2_ppm);
      deconv_.mass_offset_start_ms3_authored = level("ms3", deconv_.mass_offset_start_ms3_ppm);
    }

    // Tolerance values: one entry per MS level, indexed by level-1
    std::vector<double> tol_values;
    if (deconv.contains("tol") && deconv["tol"].is_array())
    {
      for (const auto& v : deconv["tol"])
        tol_values.push_back(v.get<double>());
    }
    if (tol_values.empty())
      tol_values = {10.0, 10.0};
    if (tol_values.size() == 1)
      tol_values.push_back(tol_values[0]);

    // --- precursor_selection section: WHICH intact species do we fragment? ---
    // Absorbs what used to be selection_strategy.ms1. Keys are snake_case throughout and named for
    // what they PRODUCE: max_precursors is the MS2 count. rank_by/max_precursors/min_precursor_charge
    // are read into levels_[1] by applyCharacterizationMode_() once every section has been parsed.
    auto ps = config.value("precursor_selection", json::object());
    // Dedicated migration error rather than the generic unknown-key message: the flag's only
    // user-visible effect was a fan-out that is now a named acquisition mode, and a reader hitting
    // "unknown key" would have no way to know that (ADR-0021).
    if (ps.contains("charge_based_exclusion"))
      throw std::invalid_argument(
          "Config: precursor_selection.charge_based_exclusion has been removed (ADR-0021). It was a "
          "developer flag that keyed exclusion per (mass, charge); as a side effect it was also the "
          "only thing that made precursor_charges: \"separate\" fan out, so acquisition geometry "
          "depended on an exclusion flag. Acquiring several charge states of one species is now "
          "requested directly:\n"
          "  precursor_selection.precursor_charges: \"separate\"     one MS2 per charge state\n"
          "  precursor_selection.precursor_charges: \"multiplexed\"  one MS2 co-isolating them\n"
          "Exclusion is mass-keyed. There is no replacement for re-selecting one mass at a "
          "different charge on a LATER survey.");
    // Retired before it shipped (ADR-0059 decision 4 is superseded): re-planning is no longer a switch,
    // so either value is refused rather than accepted and ignored.
    if (ps.contains("reselect_charges"))
      throw std::invalid_argument(
          "precursor_selection.reselect_charges is retired: every survey now re-plans the waiting work of its CV "
          "(ADR-0060). Delete the key.");

    rejectUnknownKeys(ps,
        {"rt_window", "targeting", "consider_all_charges",
         "precursor_charges", "strict_inclusion", "tie_threshold",
         "rank_by", "max_precursors", "min_precursor_charge", "additional_scans", "exploration",
         "snr_threshold", "max_charge_states", "min_charge_states",
         "log_target_rt_window", "log_target_charges", "charge_selection", "max_isolation_width", "charge_check"},
        "precursor_selection");
    // ADR-0078: the charge check. true is the block with its defaults; false and absent are off.
    if (ps.contains("charge_check") && !ps["charge_check"].is_null())
    {
      const auto& cc = ps["charge_check"];
      if (cc.is_boolean())
        targeting_.charge_check = cc.get<bool>();
      else if (cc.is_object())
      {
        rejectUnknownKeys(cc, {"min_score", "max_dz", "min_resolvability"}, "precursor_selection.charge_check");
        targeting_.charge_check = true;
        if (cc.contains("min_score") && !cc["min_score"].is_null())
        {
          const auto& v = cc["min_score"];
          if (!v.is_number() || !std::isfinite(v.get<double>()) || v.get<double>() < 0.0 || v.get<double>() > 1.0)
            throw std::invalid_argument("Config: precursor_selection.charge_check.min_score must be a number in [0, 1] (the comb "
                                        "score a change needs); got " + v.dump() + " (ADR-0078).");
          targeting_.charge_check_min_score = v.get<double>();
        }
        if (cc.contains("max_dz") && !cc["max_dz"].is_null())
        {
          const auto& v = cc["max_dz"];
          if (!v.is_number_integer() || v.get<int>() < 1)
            throw std::invalid_argument("Config: precursor_selection.charge_check.max_dz must be an integer >= 1 (the largest "
                                        "charge change acted on); got " + v.dump() + " (ADR-0078).");
          targeting_.charge_check_max_dz = v.get<int>();
        }
        if (cc.contains("min_resolvability") && !cc["min_resolvability"].is_null())
        {
          const auto& v = cc["min_resolvability"];
          if (!v.is_number() || !std::isfinite(v.get<double>()) || v.get<double>() <= 0.0)
            throw std::invalid_argument("Config: precursor_selection.charge_check.min_resolvability must be a number > 0 "
                                        "(isotope spacing over peak width at the anchor charge); got " + v.dump() + " (ADR-0078).");
          targeting_.charge_check_min_resolvability = v.get<double>();
        }
      }
      else
        throw std::invalid_argument("Config: precursor_selection.charge_check must be true, false or a block {\"min_score\", "
                                    "\"max_dz\", \"min_resolvability\"}; got " + cc.dump() + " (ADR-0078).");
    }
    targeting_.rt_window = ps.value("rt_window", 180.0);
    targeting_.consider_all_charges = ps.value("consider_all_charges", false);
    targeting_.precursor_charges = parseChargeMode(ps, "precursor_charges", "precursor_selection");
    // ADR-0059: one ranking of a species' charges (anchor first, then the set).
    targeting_.charge_selection = parseChargeSelection(ps);
    targeting_.strict_inclusion = ps.value("strict_inclusion", false);
    targeting_.tie_threshold = ps.value("tie_threshold", 0.1);
    targeting_.log_target_rt_window = ps.value("log_target_rt_window", true);
    {
      const std::string c = ps.value("log_target_charges", std::string("any"));
      if (c == "any") targeting_.log_target_reference_charges = false;
      else if (c == "reference") targeting_.log_target_reference_charges = true;
      else
        throw std::invalid_argument("Config: precursor_selection.log_target_charges must be \"any\" (mass targeting) or \"reference\" "
                                    "(only the charges the reference acquired, each used up once); got \"" + c + "\".");
    }

    // The notch ADMISSION gate (NotchSelection.h) and the anchor's own SNR bar. Authorable since
    // ADR-0040. It was assigned a hardcoded 1.0 AFTER this entire parse, so adding this line
    // required DELETING that one -- otherwise the key would have been bound and inert.
    targeting_.snr_threshold = ps.value("snr_threshold", 1.0);
    targeting_.max_charge_states = ps.value("max_charge_states", 0);
    targeting_.min_charge_states = ps.value("min_charge_states", 1);

    // ADR-0077: the widest MS2 isolation window, in Th, for every charge. 0 = no cap.
    targeting_.max_isolation_width = ps.value("max_isolation_width", 0.0);
    if (targeting_.max_isolation_width < 0.0)
      throw std::invalid_argument("Config: precursor_selection.max_isolation_width must be >= 0 Th (0 means no cap); got " +
                                  std::to_string(targeting_.max_isolation_width) + ".");

    // targeting: int -> string enum. Values map to the CODE, not the doc comments -- 2 is in-depth
    // and 3 is exclusion (PrecursorSelection.cpp:136-139 logs exactly that), while MethodConfig.cs,
    // Config.h and PrecursorSelection.cpp:544-546 all had 2 and 3 the wrong way round.
    // Rejected rather than defaulted: an unknown value used to fall through silently.
    {
      const std::string t = ps.value("targeting", std::string("none"));
      if (t == "none") targeting_.mode = 0;
      else if (t == "inclusion") targeting_.mode = 1;
      else if (t == "in_depth") targeting_.mode = 2;
      else if (t == "exclusion_masses") targeting_.mode = 3;
      else
        throw std::invalid_argument(
            "Config: precursor_selection.targeting must be one of \"none\", \"inclusion\", "
            "\"in_depth\", \"exclusion_masses\"; got \"" + t + "\" (values are case-sensitive).");
    }

    if (targeting_.mode == 1)
      EventLog::say(OperatorKind::Info, std::string("Inclusion mode: ") + (targeting_.strict_inclusion ? "strict" : "non-strict"));

    // --- identification section (ADR-0061): WHICH protein every MS2 is matched against, and HOW ---
    // Its PRESENCE is the matching switch, and the presence of its nested `characterization` block is
    // the MS3 switch. Absent and null both mean "unauthored" (ToCppJson's serializer emits nulls).
    json charact = json::object();
    bool has_characterization = false;
    if (config.contains("identification") && !config["identification"].is_null())
    {
      const auto& ident = config["identification"];
      if (!ident.is_object())
        throw std::invalid_argument("Config: identification must be an object.");
      rejectUnknownKeys(ident, {"reference", "method", "flashtnt", "refine", "search_threads", "threshold", "window_scan",
                                "characterization"},
                        "identification");

      // An identification that searches nothing would be an inert block: refused rather than carried.
      if (!ident.contains("reference") || ident["reference"].is_null())
        throw std::invalid_argument(
            "Config: identification.reference is required: the protein every MS2 is matched against, as "
            "{ \"fasta\": \"<path>\" } or { \"sequence\": \"...\" }. Delete the identification section to match "
            "nothing (ADR-0061).");
      const auto& ref = ident["reference"];
      if (!ref.is_object())
        throw std::invalid_argument("Config: identification.reference must be an object.");
      rejectUnknownKeys(ref, {"fasta", "sequence"}, "identification.reference");
      // Exactly one of the two, non-empty. null is unauthored (the C# serializer emits nulls).
      const bool has_fasta = ref.contains("fasta") && !ref["fasta"].is_null();
      const bool has_sequence = ref.contains("sequence") && !ref["sequence"].is_null();
      if (has_fasta && has_sequence)
        throw std::invalid_argument(
            "Config: identification.reference has both 'fasta' and 'sequence'; author exactly one: a FASTA "
            "path or one inline sequence (ADR-0061).");
      if (!has_fasta && !has_sequence)
        throw std::invalid_argument(
            "Config: identification.reference has neither 'fasta' nor 'sequence'; author exactly one: a FASTA "
            "path or one inline sequence. Delete the identification section to match nothing (ADR-0061).");
      identification_.fasta = nullableString(ref, "fasta", "");
      identification_.sequence = nullableString(ref, "sequence", "");
      if (has_fasta && identification_.fasta.empty())
        throw std::invalid_argument(
            "Config: identification.reference.fasta is empty. Every MS2 is matched against the reference, so "
            "it must name a FASTA file; delete the identification section instead (ADR-0061).");
      if (has_sequence && identification_.sequence.empty())
        throw std::invalid_argument(
            "Config: identification.reference.sequence is empty. Every MS2 is matched against it, so an "
            "empty sequence matches nothing; delete the identification section instead (ADR-0061).");

      // ADR-0049. Which annotation method reads the MS2 fragments. Hard-rejected rather than
      // defaulted: a typo'd "Refine" must not silently run FLASHTnT.
      const std::string meth = nullableString(ident, "method", "flashtnt");
      if (meth == "flashtnt")
        identification_.method = AnnotationMethod::FlashTnT;
      else if (meth == "refine")
        identification_.method = AnnotationMethod::Refine;
      else
        throw std::invalid_argument(
            "Config: identification.method must be one of \"flashtnt\", \"refine\"; "
            "got \"" + meth + "\" (values are case-sensitive).");

      // The seven Refine knobs. Bounds are checked in validate(); presence is recorded so a block
      // authored under method "flashtnt" can be refused there rather than carried unread.
      if (ident.contains("refine") && !ident["refine"].is_null())
      {
        const auto& rb = ident["refine"];
        if (!rb.is_object())
          throw std::invalid_argument("Config: identification.refine must be an object.");
        rejectUnknownKeys(rb,
            {"fdr", "shuffles", "grid_da", "max_shift_da", "min_ions", "max_levels", "jump_penalty"},
            "identification.refine");
        identification_.has_refine_block = true;
        RefineSettings& r = identification_.refine;
        r.fdr = rb.value("fdr", r.fdr);
        r.shuffles = rb.value("shuffles", r.shuffles);
        r.grid_da = rb.value("grid_da", r.grid_da);
        r.max_shift_da = rb.value("max_shift_da", r.max_shift_da);
        r.min_ions = rb.value("min_ions", r.min_ions);
        r.max_levels = rb.value("max_levels", r.max_levels);
        r.jump_penalty = rb.value("jump_penalty", r.jump_penalty);
      }

      // FLASHTnT's tuning (ADR-0061 d.13). An unauthored or null key keeps FlashTnTSettings' default,
      // which is FLASHTnT's own (skip_precursor_inference aside); ProteomeSearch::parametersFor maps
      // each knob to its FLASHTnT name.
      const json flashtnt = (ident.contains("flashtnt") && !ident["flashtnt"].is_null()) ? ident["flashtnt"] : json::object();
      if (!flashtnt.is_object())
        throw std::invalid_argument("Config: identification.flashtnt must be an object.");
      // Retired with FDmerge's FLASHTnT (the OpenMS 3.6 merge, 2026-12-16): FLASHTnT dropped tag:allow_gap and tag:max_aa_in_gap,
      // its gapped tags search gaps of any residue count instead. A dedicated message rather than the generic unknown-key one.
      for (const char* retired : {"allow_gap", "max_aa_in_gap"})
      {
        if (flashtnt.contains(retired))
          throw std::invalid_argument(std::string("Config: identification.flashtnt.") + retired
                                      + " is retired: FLASHTnT no longer has mass gaps in sequence tags (its gapped tags, "
                                        "identification.flashtnt.gapped_tags, search gaps of any length). Delete the key; "
                                        "FlashIDA/test-scripts/migrate_identification.py rewrites a method file or folder.");
      }
      rejectUnknownKeys(flashtnt,
          {"min_length", "max_length", "max_blind_mod_count", "max_mod_mass", "fixed_mod",
           "var_mod", "max_var_mod_count", "max_protein_hits", "gapped_tags", "terminal_ladders", "precursor_ladders",
           "skip_precursor_inference"},
          "identification.flashtnt");
      FlashTnTSettings& ft = identification_.flashtnt;
      ft = FlashTnTSettings{};
      auto authored = [&](const char* key) { return flashtnt.contains(key) && !flashtnt[key].is_null(); };
      if (authored("min_length")) ft.min_length = flashtnt["min_length"].get<int>();
      if (authored("max_length")) ft.max_length = flashtnt["max_length"].get<int>();
      if (authored("max_blind_mod_count")) ft.max_blind_mod_count = flashtnt["max_blind_mod_count"].get<int>();
      if (authored("max_mod_mass")) ft.max_mod_mass = flashtnt["max_mod_mass"].get<double>();
      if (authored("var_mod")) ft.var_mod = flashtnt["var_mod"].get<std::vector<std::string>>();
      if (authored("max_var_mod_count")) ft.max_var_mod_count = flashtnt["max_var_mod_count"].get<int>();
      if (authored("max_protein_hits")) ft.max_protein_hits = flashtnt["max_protein_hits"].get<int>();
      if (authored("gapped_tags"))
      {
        ft.gapped_tags = flashtnt["gapped_tags"].get<std::string>();
        if (ft.gapped_tags != "off" && ft.gapped_tags != "fallback")
          throw std::invalid_argument(
              "Config: identification.flashtnt.gapped_tags must be one of \"off\", \"fallback\"; got \"" + ft.gapped_tags +
              "\" (values are case-sensitive; FLASHTnT's \"both\" and \"only\" are not supported in real time).");
      }
      if (authored("terminal_ladders")) ft.terminal_ladders = flashtnt["terminal_ladders"].get<bool>();
      if (authored("precursor_ladders")) ft.precursor_ladders = flashtnt["precursor_ladders"].get<bool>();
      if (authored("skip_precursor_inference")) ft.skip_precursor_inference = flashtnt["skip_precursor_inference"].get<bool>();
      // ADR-0067: fixed modifications, one residue-mass table for the search and every FLASHIda reader. The
      // table applies the rule (name or Unimod accession with its residue, residue anywhere, one per residue).
      identification_.fixed_mods = FixedModifications{};
      if (authored("fixed_mod"))
      {
        const json& fm = flashtnt["fixed_mod"];
        if (!fm.is_array() || !std::all_of(fm.begin(), fm.end(), [](const json& v) { return v.is_string(); }))
          throw std::invalid_argument("Config: identification.flashtnt.fixed_mod must be a list of modification names (ADR-0067).");
        ft.fixed_mod = fm.get<std::vector<std::string>>();
        try
        {
          identification_.fixed_mods = FixedModifications::fromNames(ft.fixed_mod);
        }
        catch (const Exception::BaseException& e)
        {
          // the table's own message ("fixed_mod <name>: ..."), without InvalidValue's "the value '...' was used but is not valid; "
          std::string message = e.what();
          const std::string boilerplate = "was used but is not valid; ";
          const auto at = message.find(boilerplate);
          if (at != std::string::npos) message = message.substr(at + boilerplate.size());
          throw std::invalid_argument("Config: identification.flashtnt." + message);
        }
      }

      // ADR-0062 d.1: the search pool's size. Unauthored = the core count minus two, at least 1. An
      // authored value must be a whole number of threads, at least 1: a pool of zero searches nothing.
      if (ident.contains("search_threads") && !ident["search_threads"].is_null())
      {
        const auto& st = ident["search_threads"];
        if (!st.is_number_integer() || st.get<long long>() < 1)
          throw std::invalid_argument(
              "Config: identification.search_threads must be an integer >= 1 (the number of search workers); "
              "got " + st.dump() + ". Delete the key for the core count minus two (ADR-0062).");
        identification_.search_threads = st.get<int>();
      }
      else
      {
        const int cores = static_cast<int>(std::thread::hardware_concurrency());
        identification_.search_threads = std::max(1, cores - 2);
      }

      // ADR-0061 d.6/d.7: the close-out threshold. Absent = identify and log, never close out. An authored value is a
      // finite number > 0: a threshold at or below zero would close out every species the search proposes at all.
      if (ident.contains("threshold") && !ident["threshold"].is_null())
      {
        const auto& th = ident["threshold"];
        if (!th.is_number() || !std::isfinite(th.get<double>()) || th.get<double>() <= 0.0)
          throw std::invalid_argument(
              "Config: identification.threshold must be a finite number > 0 (the Identification score that closes a "
              "species out, on FLASHTnT's scale); got " + th.dump() + ". Delete the key to identify without closing out "
              "(ADR-0061).");
        identification_.threshold = th.get<double>();
      }

      // ADR-0071: the Window scan. Absent or null = off; true / false; or a block, whose presence is the switch and
      // whose one key is the margin (Th added to each side of the window). Anything else is refused.
      if (ident.contains("window_scan") && !ident["window_scan"].is_null())
      {
        const auto& ws = ident["window_scan"];
        if (ws.is_boolean())
          identification_.window_scan = ws.get<bool>();
        else if (ws.is_object())
        {
          rejectUnknownKeys(ws, {"margin"}, "identification.window_scan");
          identification_.window_scan = true;
          if (ws.contains("margin") && !ws["margin"].is_null())
          {
            const auto& m = ws["margin"];
            if (!m.is_number() || !std::isfinite(m.get<double>()) || m.get<double>() < 0.0)
              throw std::invalid_argument("Config: identification.window_scan.margin must be a number >= 0 (Th added "
                                          "to each side of the window); got " + m.dump() + " (ADR-0071).");
            identification_.window_scan_margin = m.get<double>();
          }
        }
        else
          throw std::invalid_argument("Config: identification.window_scan must be true, false or a block "
                                      "{\"margin\": <Th>}; got " + ws.dump() + " (ADR-0071).");
      }

      if (ident.contains("characterization") && !ident["characterization"].is_null())
      {
        charact = ident["characterization"];
        if (!charact.is_object())
          throw std::invalid_argument("Config: identification.characterization must be an object.");
        has_characterization = true;
      }
    }

    // --- files section (paths only; loading stays in FLASHIda) ---
    // Tag-based targeting, with its `fasta` and `ptm_list` and the root `tagging` and
    // `conditional_ms2`, is retired (ADR-0061). The C# loader refuses those keys with a migration
    // hint before anything reaches here; on this side they fail as ordinary unknown keys.
    auto files = config.value("files", json::object());
    rejectUnknownKeys(files, {"target_logs", "inclusion_list"}, "files");

    if (files.contains("target_logs") && files["target_logs"].is_array())
    {
      for (const auto& f : files["target_logs"])
        targeting_.target_log_files.push_back(f.get<std::string>());
    }
    if (files.contains("inclusion_list") && !files["inclusion_list"].get<std::string>().empty())
      targeting_.inclusion_list_file = files["inclusion_list"].get<std::string>();

    // --- identification.characterization: WHETHER and HOW we characterize (MS3) ---
    // Its presence is the single MS3 switch (ADR-0061); `mode` names the objective and is required,
    // because there is no "off" left to default to. Decisions only -- the MS3 scan's instrument
    // parameters stay in ms_settings.ms3. Absent, mode stays Off and the MS3 keys keep their defaults.
    if (has_characterization)
    {
      // Migration, checked BEFORE the allowlist so the message names the replacement instead of the
      // generic unknown-key error. ms3_all_charges was a bool; its two states are now values of a
      // three-valued mode whose third value (multiplexed) it could not express.
      if (charact.contains("ms3_all_charges"))
        throw std::invalid_argument(
            "Config: characterization.ms3_all_charges was replaced by identification.characterization.fragment_charges "
            "(ADR-0016). Use \"single\" for the old false (the fragment's best-MS2 charge) or "
            "\"separate\" for the old true (one MS3 per observed charge); \"multiplexed\" co-isolates "
            "them into one MS3.");
      // ADR-0061. The keys that moved up a level, named rather than reported as unknown.
      if (charact.contains("protein_sequence"))
        throw std::invalid_argument(
            "Config: identification.characterization.protein_sequence moved to identification.reference.sequence "
            "(ADR-0061).");
      if (charact.contains("method"))
        throw std::invalid_argument(
            "Config: identification.characterization.method moved to identification.method (ADR-0061).");
      if (charact.contains("refine"))
        throw std::invalid_argument(
            "Config: identification.characterization.refine moved to identification.refine (ADR-0061).");
      rejectUnknownKeys(charact,
          {"mode", "max_targets", "min_fragment_charge", "min_target_mass", "fragment_charges", "per_proteoform",
           "exploration", "yield_gate", "order", "proteins"},
          "identification.characterization");

      // Hard-rejected, not defaulted. The old parse was
      //     if (obj_str == "coverage") Coverage; else Ambiguity;
      // so "Coverage", "covrage" or any typo silently selected ambiguity.
      const std::string m = nullableString(charact, "mode", "");
      if (m.empty())
        throw std::invalid_argument(
            "Config: identification.characterization.mode is required: one of \"ambiguity\", \"coverage\", "
            "\"fragments\", \"exhaustive\", \"discriminating\". The block's presence turns MS3 on, so it must "
            "name an objective (ADR-0061).");
      else if (m == "off")
        throw std::invalid_argument(
            "Config: identification.characterization.mode \"off\" is gone (ADR-0061): delete the "
            "characterization block to run no MS3.");
      else if (m == "ambiguity")
      {
        characterization_.mode = CharacterizationMode::Ambiguity;
        characterization_.objective = CharacterizationObjective::Ambiguity;
      }
      else if (m == "coverage")
      {
        characterization_.mode = CharacterizationMode::Coverage;
        characterization_.objective = CharacterizationObjective::Coverage;
      }
      else if (m == "exhaustive")
      {
        characterization_.mode = CharacterizationMode::Exhaustive;
        // The engine branches on `objective` and never reads `mode` -- it has no read site outside
        // this file. Assigning only the mode here would ship a mode byte-identical to "ambiguity":
        // accepted, green, and inert (ADR-0023 D-a).
        characterization_.objective = CharacterizationObjective::Exhaustive;
      }
      else if (m == "discriminating")
      {
        // ADR-0049. Same rule as exhaustive: the objective is what the engine branches on, so the
        // mode without its objective would ship inert. Requires method "refine" (validate()).
        characterization_.mode = CharacterizationMode::Discriminating;
        characterization_.objective = CharacterizationObjective::Discriminating;
      }
      else if (m == "fragments")
      {
        // ADR-0052. Same rule again: without its objective the mode would ship as ambiguity.
        characterization_.mode = CharacterizationMode::Fragments;
        characterization_.objective = CharacterizationObjective::Fragments;
      }
      else
        throw std::invalid_argument(
            "Config: identification.characterization.mode must be one of \"ambiguity\", \"coverage\", "
            "\"fragments\", \"exhaustive\", \"discriminating\"; "
            "got \"" + m + "\" (values are case-sensitive).");

      characterization_.max_targets = charact.value("max_targets", 3);
      characterization_.min_fragment_charge = charact.value("min_fragment_charge", 0);
      // Read beside its sibling floors. Inert unless mode == Exhaustive; no other objective
      // consults it, because no other objective targets a raw deconvolved mass.
      characterization_.min_target_mass = charact.value("min_target_mass", 0.0);
      characterization_.fragment_charges = parseChargeMode(charact, "fragment_charges", "identification.characterization");
      // ADR-0066: per-proteoform MS3 re-planning. Absent or null = false; anything but a boolean is refused.
      if (charact.contains("per_proteoform") && !charact["per_proteoform"].is_null())
      {
        if (!charact["per_proteoform"].is_boolean())
          throw std::invalid_argument("Config: identification.characterization.per_proteoform must be true or false; got "
                                      + charact["per_proteoform"].dump() + " (ADR-0066).");
        characterization_.per_proteoform = charact["per_proteoform"].get<bool>();
      }
      // ADR-0069: the characterization MS3 yield gate. Absent or null = no gate, today's plan exactly.
      if (charact.contains("yield_gate") && !charact["yield_gate"].is_null())
        characterization_.yield_gate = parseYieldGate(charact["yield_gate"], "identification.characterization.yield_gate");
      // order: absent or null = ranked. Case-sensitive, never defaulted from an unknown value.
      if (charact.contains("order") && !charact["order"].is_null())
      {
        if (!charact["order"].is_string())
          throw std::invalid_argument(
              "Config: identification.characterization.order must be \"ranked\", \"random\" or \"interleaved\"; got "
              + charact["order"].dump() + ".");
        const std::string o = charact["order"].get<std::string>();
        if (o == "ranked") characterization_.send_order = Ms3SendOrder::Ranked;
        else if (o == "random") characterization_.send_order = Ms3SendOrder::Random;
        else if (o == "interleaved")
        {
          // ADR-0073 decision 6: refused, not accepted and sent ranked, where the mode has no groups to take turns.
          if (characterization_.objective == CharacterizationObjective::Exhaustive
              || characterization_.objective == CharacterizationObjective::Discriminating)
            throw std::invalid_argument(
                "Config: identification.characterization.order \"interleaved\" takes turns between groups, which only "
                "the modes \"ambiguity\", \"coverage\" and \"fragments\" have; got mode \"" + m + "\" (ADR-0073).");
          characterization_.send_order = Ms3SendOrder::Interleaved;
        }
        else
          throw std::invalid_argument(
              "Config: identification.characterization.order must be \"ranked\", \"random\" or \"interleaved\"; got \""
              + o + "\" (values are case-sensitive).");
      }
      // The protein-level inclusion list. Absent or null = every protein. An empty list or a blank entry is refused: it
      // would silently switch off every MS3. The FLASHIda constructor checks each entry against the loaded reference.
      if (charact.contains("proteins") && !charact["proteins"].is_null())
      {
        const auto& proteins = charact["proteins"];
        if (!proteins.is_array() || proteins.empty())
          throw std::invalid_argument("Config: identification.characterization.proteins must be a non-empty list of protein "
                                      "accessions; got " + proteins.dump() + ". Delete the key to plan MS3 for every protein.");
        for (const auto& entry : proteins)
        {
          if (!entry.is_string() || entry.get<std::string>().empty())
            throw std::invalid_argument("Config: identification.characterization.proteins entries must be non-empty strings; got "
                                        + entry.dump() + ".");
          characterization_.proteins.push_back(entry.get<std::string>());
        }
      }
    }

    // --- quantification (ADR-0038) ---
    auto quant = config.value("quantification", json::object());

    // Two retired keys, both worth their own message: silently rejecting them as "unknown" would
    // send an author looking for a typo when the model underneath changed.
    if (quant.contains("follow_up_scan"))
      throw std::invalid_argument(
          "Config: 'quantification.follow_up_scan' is retired (ADR-0038). The scan it named was "
          "acquired but never measured, while the scan that WAS measured -- the base MS2 -- could "
          "not release the reporter ion. The roles are now explicit: 'ms_settings.ms2_quant' is the "
          "quantification scan (rostered per precursor, measured), and 'ms_settings.ms2' is the "
          "identification scan a differential verdict buys.");
    if (quant.contains("only_one_condition"))
      throw std::invalid_argument(
          "Config: 'quantification.only_one_condition' is retired (ADR-0038). It was never "
          "reachable -- no emit DTO carried it. What a WHOLLY absent condition means is now authored "
          "as 'quantification.empty_condition': 'differential' (the default -- a species present in "
          "one condition and absent in the other is the strongest result the experiment can produce) "
          "or 'incomplete' (ADR-0056).");

    rejectUnknownKeys(quant,
        {"enabled", "labelling", "reporter_mz_tol", "fold_change_threshold",
         "conditions", "correction_matrix",
         "identify", "enriched_in",  // ADR-0039
         "test", "p_value_threshold", "empty_condition", "scan_normalize", "aggregate",
         "min_usable_scans",  // ADR-0056
         "channel_normalization",  // ADR-0057
         "scan", "ms3_targets",  // ADR-0064
         "ms3_yield_gate",  // ADR-0069
         "sps_windows"},  // ADR-0080
        "quantification");
    quant_.enabled = quant.value("enabled", false);
    quant_.labelling = quant.value("labelling", std::string("tmt6plex"));
    quant_.reporter_mz_tol = quant.value("reporter_mz_tol", 0.002);
    quant_.fold_change_threshold = quant.value("fold_change_threshold", 1.4);
    quant_.p_value_threshold = quant.value("p_value_threshold", 0.05);
    quant_.scan_normalize = quant.value("scan_normalize", true);
    quant_.min_usable_scans = quant.value("min_usable_scans", 1);
    // ADR-0064. Null-tolerant like every string below (ToCppJson emits nulls).
    if (quant.contains("ms3_targets") && !quant["ms3_targets"].is_null())
    {
      if (!quant["ms3_targets"].is_number_integer() || quant["ms3_targets"].get<int>() < 1)
        throw std::invalid_argument("Config: quantification.ms3_targets must be an integer >= 1: how many "
                                    "quantification MS3s one identification buys (ADR-0064).");
      quant_.ms3_targets = quant["ms3_targets"].get<int>();
    }
    // ADR-0080. Null-tolerant like ms3_targets. 10 = the anchor plus a stage's MAX_NOTCHES_PER_STAGE (9) notches
    // (ScanCommand.h); the cap is the ABI's, so it is a literal here rather than a configurable bound.
    if (quant.contains("sps_windows") && !quant["sps_windows"].is_null())
    {
      if (!quant["sps_windows"].is_number_integer() || quant["sps_windows"].get<int>() < 1
          || quant["sps_windows"].get<int>() > 10)
        throw std::invalid_argument("Config: quantification.sps_windows must be an integer from 1 to 10: the stage-1 "
                                    "windows of a quantification MS3, its anchor included (10 = the anchor plus a "
                                    "stage's 9 notches; ADR-0080).");
      quant_.sps_windows = quant["sps_windows"].get<int>();
    }
    // ADR-0069: the quantification MS3's own yield gate. Absent or null = no gate.
    if (quant.contains("ms3_yield_gate") && !quant["ms3_yield_gate"].is_null())
      quant_.ms3_yield_gate = parseYieldGate(quant["ms3_yield_gate"], "quantification.ms3_yield_gate");
    {
      const std::string sc = nullableString(quant, "scan", "ms2");
      if (sc == "ms2")       quant_.scan = QuantScan::Ms2;
      else if (sc == "ms3")  quant_.scan = QuantScan::Ms3;
      else if (sc == "both") quant_.scan = QuantScan::Both;
      else
        throw std::invalid_argument(
            "Config: quantification.scan must be one of \"ms2\", \"ms3\", \"both\"; got \"" + sc
            + "\". It says where the reporters are read: the MS2 screen, an MS3 on a labelled fragment that "
              "a live identification buys, or both (ADR-0064).");
    }

    // ADR-0056. Three string enums, hard-rejected rather than defaulted for identify's reason below:
    // a typo must not silently select a different statistic.
    {
      const std::string t = nullableString(quant, "test", "fold_change");
      if (t == "fold_change")                quant_.test = QuantTest::FoldChange;
      else if (t == "welch")                 quant_.test = QuantTest::Welch;
      else if (t == "welch_and_fold_change") quant_.test = QuantTest::WelchAndFoldChange;
      else
        throw std::invalid_argument(
            "Config: quantification.test must be one of \"fold_change\", \"welch\", "
            "\"welch_and_fold_change\"; got \"" + t + "\" (values are case-sensitive). It selects "
            "which test turns the reporter channels into a verdict (ADR-0056).");

      const std::string e = nullableString(quant, "empty_condition", "differential");
      if (e == "differential")    quant_.empty_condition = EmptyCondition::Differential;
      else if (e == "incomplete") quant_.empty_condition = EmptyCondition::Incomplete;
      else
        throw std::invalid_argument(
            "Config: quantification.empty_condition must be \"differential\" or \"incomplete\"; "
            "got \"" + e + "\". It decides what a condition empty in every channel, against one "
            "measured in every channel, means (ADR-0056).");

      const std::string g = nullableString(quant, "aggregate", "median");
      if (g == "median")    quant_.aggregate = QuantAggregate::Median;
      else if (g == "mean") quant_.aggregate = QuantAggregate::Mean;
      else if (g == "sum")  quant_.aggregate = QuantAggregate::Sum;
      else
        throw std::invalid_argument(
            "Config: quantification.aggregate must be one of \"median\", \"mean\", \"sum\"; got \""
            + g + "\". It combines a quantification group's usable members per channel (ADR-0056).");
    }

    // ADR-0039. Which verdicts buy the identification scan. Hard-rejected rather than defaulted,
    // for exactly characterization.mode's reason: a typo'd "Differential" must not silently select
    // a different acquisition policy, and here the wrong branch changes what the run acquires.
    {
      // NOT quant.value("identify", ...). ToCppJson uses the stock JavaScriptSerializer, which
      // EMITS NULLS -- value() on a present-but-null string throws a type_error, which is exactly
      // how `conditions` broke all 41 committed configs once (see the explicit-nulls block below
      // and its regression test). Absent and null must both mean "unauthored".
      const std::string id = (quant.contains("identify") && !quant["identify"].is_null())
                                 ? quant["identify"].get<std::string>()
                                 : "differential";
      if (id == "differential")     quant_.identify = QuantIdentify::Differential;
      else if (id == "quantified")  quant_.identify = QuantIdentify::Quantified;
      else if (id == "all")         quant_.identify = QuantIdentify::All;
      else if (id == "none")        quant_.identify = QuantIdentify::None;
      else
        throw std::invalid_argument(
            "Config: quantification.identify must be one of \"differential\", \"quantified\", "
            "\"all\", \"none\"; got \"" + id + "\" (values are case-sensitive). It selects which "
            "quantification verdicts buy the identification scan ms_settings.ms2 (ADR-0039).");
    }

    const auto& valid_labellings = Quantification::labellingNames();
    if (std::find(valid_labellings.begin(), valid_labellings.end(), quant_.labelling)
        == valid_labellings.end())
    {
      std::string known;
      for (const auto& n : valid_labellings) { if (!known.empty()) known += ", "; known += n; }
      throw std::invalid_argument(
          "Config: unknown 'quantification.labelling' value '" + quant_.labelling
          + "'. Valid: " + known + ". ('none' is deliberately not accepted -- "
            "'quantification.enabled' is the switch.)");
    }

    // NOTE the is_null() arm on both of these, and it is not defensive padding. ToCppJson uses the
    // STOCK JavaScriptSerializer, which EMITS nulls -- so every config that authors neither key
    // sends `"conditions": null, "correction_matrix": null`, and a bare contains() check would
    // throw "must be an ARRAY" for all 41 of them.
    if (quant.contains("correction_matrix") && !quant["correction_matrix"].is_null())
    {
      if (!quant["correction_matrix"].is_array())
        throw std::invalid_argument(
            "Config: 'quantification.correction_matrix' must be an array of strings, one per "
            "channel (Thermo data-sheet spelling, e.g. \"0.0/0.0/5.09/0.0\"). Omit it to use the "
            "method's stock matrix; an all-zero matrix turns correction off.");
      for (const auto& row : quant["correction_matrix"])
        quant_.correction_matrix.push_back(row.get<std::string>());
    }

    // Conditions are an ARRAY, never an object: nlohmann's object_t is a std::map, so an object
    // would sort the two alphabetically and silently decide which is the numerator. The array order
    // IS the ratio direction. Channel NAMES resolve to ordinals here, at load, so an unknown
    // channel fails loudly instead of reading the wrong intensity at acquisition time.
    if (quant.contains("conditions") && !quant["conditions"].is_null())
    {
      if (!quant["conditions"].is_array())
        throw std::invalid_argument(
            "Config: 'quantification.conditions' must be an ARRAY of exactly two objects "
            "{name, channels}. The array order is the ratio direction: "
            "fold_change = gmean(conditions[0]) / gmean(conditions[1]) (geometric means).");

      const std::vector<std::string> channel_names = Quantification::channelNames(quant_.labelling);
      std::string known_channels;
      for (const auto& c : channel_names)
      { if (!known_channels.empty()) known_channels += ", "; known_channels += c; }

      for (const auto& cond : quant["conditions"])
      {
        rejectUnknownKeys(cond, {"name", "channels"}, "quantification.conditions[]");
        QuantConfig::Condition parsed;
        parsed.name = cond.value("name", std::string{});
        // ADR-0039. "either" is quantification.enriched_in's sentinel for "either direction", so a
        // condition may not claim the name -- otherwise `enriched_in: "either"` is ambiguous and
        // whichever reading loses is silently wrong about which way the experiment ran.
        if (parsed.name == "either")
          throw std::invalid_argument(
              "Config: a quantification condition may not be named \"either\". That is the "
              "quantification.enriched_in sentinel meaning 'either direction' (ADR-0039); a "
              "condition of that name would make enriched_in ambiguous. Rename the condition.");
        if (!cond.contains("channels") || !cond["channels"].is_array() || cond["channels"].empty())
          throw std::invalid_argument(
              "Config: quantification condition '" + parsed.name
              + "' must name a non-empty 'channels' array. Valid channels for "
              + quant_.labelling + ": " + known_channels + ".");
        for (const auto& ch : cond["channels"])
        {
          const std::string cname = ch.get<std::string>();
          auto it = std::find(channel_names.begin(), channel_names.end(), cname);
          if (it == channel_names.end())
            throw std::invalid_argument(
                "Config: quantification condition '" + parsed.name + "' names unknown channel '"
                + cname + "'. Valid channels for " + quant_.labelling + ": " + known_channels + ".");
          parsed.channels.push_back(static_cast<size_t>(it - channel_names.begin()));
        }
        quant_.conditions.push_back(std::move(parsed));
      }
    }

    // ADR-0039. Direction, named by CONDITION rather than as up/down, and resolved to an ordinal
    // here -- exactly the treatment channel names get above, and for the same reason: an unknown
    // name fails loudly at load instead of silently reading the wrong side of the ratio.
    //
    // OUTSIDE the conditions block deliberately, so `enriched_in` authored without conditions is
    // rejected rather than ignored. Null-tolerant for the JavaScriptSerializer reason above.
    {
      const std::string ei = (quant.contains("enriched_in") && !quant["enriched_in"].is_null())
                                 ? quant["enriched_in"].get<std::string>()
                                 : "either";
      if (ei != "either")
      {
        for (size_t i = 0; i < quant_.conditions.size(); ++i)
          if (quant_.conditions[i].name == ei) { quant_.enriched_in = static_cast<int>(i); break; }

        if (quant_.enriched_in < 0)
        {
          std::string known;
          for (const auto& c : quant_.conditions)
          { if (!known.empty()) known += ", "; known += "\"" + c.name + "\""; }
          if (known.empty()) known = "(none authored)";
          throw std::invalid_argument(
              "Config: quantification.enriched_in names unknown condition \"" + ei
              + "\". Valid: " + known + ", or \"either\" for either direction. It names the "
                "condition a species must be ENRICHED IN for a differential verdict to buy the "
                "identification scan (ADR-0039).");
        }
      }
    }

    // ADR-0057. Channel normalisation factors: an OBJECT keyed by channel name (unordered, so
    // nlohmann's sorting is harmless here, unlike `conditions`), resolved to ordinals like the
    // condition channels above. Outside `enabled` for the same reason channel resolution is.
    // Null-tolerant for the JavaScriptSerializer reason above; `{}` means off, like absence.
    if (quant.contains("channel_normalization") && !quant["channel_normalization"].is_null())
    {
      const auto& cn = quant["channel_normalization"];
      if (!cn.is_object())
        throw std::invalid_argument(
            "Config: 'quantification.channel_normalization' must be an OBJECT mapping channel name "
            "to a positive divisor, e.g. {\"126\": 0.171, \"127\": 0.158, ...} (ADR-0057).");
      if (!cn.empty())
      {
        const std::vector<std::string> channel_names = Quantification::channelNames(quant_.labelling);
        std::string known_channels;
        for (const auto& c : channel_names)
        { if (!known_channels.empty()) known_channels += ", "; known_channels += c; }

        std::vector<double> factors(channel_names.size(), 1.0);
        std::vector<bool> authored(channel_names.size(), false);
        for (auto it = cn.begin(); it != cn.end(); ++it)
        {
          auto pos = std::find(channel_names.begin(), channel_names.end(), it.key());
          if (pos == channel_names.end())
            throw std::invalid_argument(
                "Config: quantification.channel_normalization names unknown channel '" + it.key()
                + "'. Valid channels for " + quant_.labelling + ": " + known_channels + ".");
          const double f = it.value().is_number() ? it.value().get<double>() : -1.0;
          if (!std::isfinite(f) || f <= 0.0)
            throw std::invalid_argument(
                "Config: quantification.channel_normalization['" + it.key()
                + "'] must be a finite number above 0; a channel is DIVIDED by it (ADR-0057).");
          const size_t idx = static_cast<size_t>(pos - channel_names.begin());
          factors[idx] = f;
          authored[idx] = true;
        }
        // Every ASSIGNED channel must carry a factor: a silent 1.0 would compare a corrected
        // channel against an uncorrected one inside the same condition.
        for (const auto& cond : quant_.conditions)
          for (size_t idx : cond.channels)
            if (!authored[idx])
              throw std::invalid_argument(
                  "Config: quantification.channel_normalization has no factor for channel '"
                  + channel_names[idx] + "', which condition '" + cond.name + "' uses. Once "
                  "authored, it must name every channel the conditions assign (ADR-0057).");
        quant_.channel_normalization = std::move(factors);
      }
    }

    // --- faims ---
    auto faims_section = config.value("faims", json::object());
    rejectUnknownKeys(faims_section, {"cv_values", "max_cv_skip", "cv_precursor_threshold"}, "faims");
    if (faims_section.contains("cv_values") && faims_section["cv_values"].is_array())
    {
      for (const auto& v : faims_section["cv_values"])
        faims_.cv_values.push_back(v.get<double>());
    }
    faims_.max_cv_skip = faims_section.value("max_cv_skip", 0);
    faims_.precursor_threshold = faims_section.value("cv_precursor_threshold", 15);
    // An empty cv_values is the ONLY way to say "no FAIMS" (ADR-0012). This used to be
    // `size() > 1`, which conflated "FAIMS is off" with "there is nothing to cycle between": a
    // single-CV method -- an ordinary fixed-CV FAIMS run -- silently acquired at whatever CV the
    // instrument method carried, and FLASHIda had no way to say so. Cycling is a separate question,
    // answered by FAIMS::isCycling().
    faims_.enabled = !faims_.cv_values.empty();

    // --- ms_settings: a library of scan configs. NOTHING here decides whether a scan happens. ---
    // ms1/ms2/ms3 are bare objects (they were arrays); extra MS2 blocks live in the name-keyed
    // additional_ms2 map and reach the dispatch roster only by being REFERENCED.
    auto ms_settings = config.value("ms_settings", json::object());
    // ms2_quant is a bare slot beside ms1/ms2/ms3, not a name reference (ADR-0038) -- the same
    // shape characterization already uses, where the decision section holds no scan config and
    // ms_settings.ms3 supplies the parameters with no key pointing at it.
    rejectUnknownKeys(ms_settings, {"ms1", "ms2", "ms2_quant", "ms2_rescue", "ms3", "ms3_quant", "additional_ms2", "window_scan"},
                      "ms_settings");

    if (ms_settings.contains("ms2") && ms_settings["ms2"].is_array())
      throw std::invalid_argument(
          "Config: 'ms_settings.ms2' is no longer an array. It is now a single scan object; "
          "additional MS2 configs go in 'ms_settings.additional_ms2' as a name->object map and are "
          "referenced from precursor_selection.additional_scans.");
    if (ms_settings.contains("ms3") && ms_settings["ms3"].is_array())
      throw std::invalid_argument(
          "Config: 'ms_settings.ms3' is no longer an array. It is now a single scan object. "
          "There is no additional_ms3: every level-3 consumer reads scans[0], so a second MS3 "
          "config was never reachable.");

    // levels_ is materialised unconditionally for {1,2,3}. This used to hold only by accident --
    // selection_strategy was required and every config named all three levels. toleranceList() and
    // explorationToleranceList() walk levels_ POSITIONALLY to build the DoubleLists that construct
    // Deconvolution, so a level going missing would silently shift every tols_[ms_level-1] index.
    for (int lvl : {1, 2, 3})
      if (levels_.find(lvl) == levels_.end())
        levels_[lvl] = MSLevelConfig{};

    auto parseNamedScan = [&](const json& node, const std::string& path) {
      rejectUnknownKeys(node, kScanKeys, path);
      ScanConfig sc;
      parseScanConfig(node, sc, path, "");
      return sc;
    };

    auto ms1_json = ms_settings.value("ms1", json::object());
    rejectUnknownKeys(ms1_json, kScanKeys, "ms_settings.ms1");
    ScanConfig ms1_scan;
    parseScanConfig(ms1_json, ms1_scan, "ms_settings.ms1", "");
    levels_[1].scans.push_back(ms1_scan);

    // Definitions first; the roster is assembled afterwards from the reference list.
    ScanConfig primary_ms2;
    bool has_primary_ms2 = false;
    if (ms_settings.contains("ms2") && ms_settings["ms2"].is_object())
    {
      primary_ms2 = parseNamedScan(ms_settings["ms2"], "ms_settings.ms2");
      has_primary_ms2 = true;
    }
    ScanConfig quant_scan;
    bool has_quant_scan = false;
    if (ms_settings.contains("ms2_quant") && ms_settings["ms2_quant"].is_object())
    {
      quant_scan = parseNamedScan(ms_settings["ms2_quant"], "ms_settings.ms2_quant");
      has_quant_scan = true;
    }
    if (ms_settings.contains("ms3") && ms_settings["ms3"].is_object())
      levels_[3].scans.push_back(parseNamedScan(ms_settings["ms3"], "ms_settings.ms3"));
    // ADR-0064: stage 1 of the quantification MS3, a bare slot like ms2_quant; copied unconditionally.
    if (ms_settings.contains("ms3_quant") && ms_settings["ms3_quant"].is_object())
    {
      quant_.ms3_quant_scan = parseNamedScan(ms_settings["ms3_quant"], "ms_settings.ms3_quant");
      quant_.has_ms3_quant_scan = true;
    }
    // ADR-0068/0070: the rescue set, a list of scan configs whose presence is the switch; held on identification_, which
    // decides it. A bare object (ADR-0068's shape), an empty list and two identical entries are refused. ToCppJson emits
    // every key of every entry, so two equal raw objects are two equal scans.
    if (ms_settings.contains("ms2_rescue") && !ms_settings["ms2_rescue"].is_null())
    {
      const auto& rescue = ms_settings["ms2_rescue"];
      if (!rescue.is_array())
        throw std::invalid_argument(
            "Config: ms_settings.ms2_rescue is a list of scan configs: wrap the object in [ ] (ADR-0070). Got "
            + std::string(rescue.type_name()) + ".");
      if (rescue.empty())
        throw std::invalid_argument(
            "Config: ms_settings.ms2_rescue is an empty list. Omit ms2_rescue to switch the rescue off (ADR-0070).");
      for (size_t i = 0; i < rescue.size(); ++i)
      {
        for (size_t k = 0; k < i; ++k)
          if (rescue[k] == rescue[i])
            throw std::invalid_argument("Config: ms_settings.ms2_rescue entries " + std::to_string(k + 1) + " and "
                                        + std::to_string(i + 1) + " are the same scan; a rescue set tries each method "
                                        "once (ADR-0070).");
        identification_.rescue_scans.push_back(
            parseNamedScan(rescue[i], "ms_settings.ms2_rescue[" + std::to_string(i) + "]"));
      }
    }

    // ADR-0071 amendment: the Window scan's own scan config. An MS1, so only the keys an MS1 has; its range is the
    // window's, so an authored first_mass / last_mass is refused (0, what the host emits for an unset one, is unset).
    if (ms_settings.contains("window_scan") && !ms_settings["window_scan"].is_null())
    {
      const auto& ws = ms_settings["window_scan"];
      if (!ws.is_object())
        throw std::invalid_argument("Config: ms_settings.window_scan must be a scan config object; got "
                                    + std::string(ws.type_name()) + " (ADR-0071).");
      rejectUnknownKeys(ws, {"analyzer", "resolution", "agc_target", "max_it", "first_mass", "last_mass", "microscans",
                             "data_type", "rf_lens", "source_cid", "source_cid_scaling", "scan_rate"},
                        "ms_settings.window_scan");
      ScanConfig sc;
      parseScanConfig(ws, sc, "ms_settings.window_scan", "");
      if (sc.first_mass != 0.0 || sc.last_mass != 0.0)
        throw std::invalid_argument("Config: ms_settings.window_scan must not set first_mass / last_mass: a Window "
                                    "scan's range is the window it reads, widened by identification.window_scan.margin "
                                    "(ADR-0071).");
      identification_.window_scan_config = sc;
    }

    // additional_ms2: user-authored KEYS, so they cannot be allowlisted -- validated as identifiers
    // instead. The VALUES go through the normal 17-key scan allowlist.
    std::map<std::string, ScanConfig> additional_ms2;
    // `&& !is_null()` is load-bearing, not defensive noise: JavaScriptSerializer does not omit null
    // properties, so ToCppJson emits `"additional_ms2": null` for the ~30 configs that have no
    // extras. contains() is true for an explicit null while is_object() is false, so checking only
    // contains() rejected almost every real config. Same idiom the exploration parse already uses.
    if (ms_settings.contains("additional_ms2") && !ms_settings["additional_ms2"].is_null())
    {
      const auto& add = ms_settings["additional_ms2"];
      if (!add.is_object())
        throw std::invalid_argument("Config: ms_settings.additional_ms2 must be a name->object map.");
      static const std::set<std::string> kReservedScanNames = {"ms1", "ms2", "ms3", "none", "off", "all"};
      for (auto it = add.begin(); it != add.end(); ++it)
      {
        const std::string& name = it.key();
        if (!isValidScanName(name))
          throw std::invalid_argument(
              "Config: scan-config name '" + name + "' in ms_settings.additional_ms2 is invalid. "
              "Names are snake_case identifiers matching ^[a-z][a-z0-9_]{0,31}$.");
        if (kReservedScanNames.count(name) != 0)
          throw std::invalid_argument(
              "Config: '" + name + "' is a reserved word and cannot be used as a scan-config name. "
              "Reserved: ms1, ms2, ms3, none, off, all.");
        additional_ms2[name] = parseNamedScan(it.value(), "ms_settings.additional_ms2." + name);
      }
    }

    // The DISPATCH ROSTER: ms_settings.ms2 first, then precursor_selection.additional_scans in the
    // order the array gives. Nothing else fires unconditionally -- a block that only backs a
    // follow-up reference is simply absent here. Order comes from the ARRAY, never from map
    // iteration: nlohmann's object_t is a std::map, so iterating additional_ms2 would sort the
    // names alphabetically and silently reorder dispatch.
    // ADR-0038 inverts which of the two MS2 configs is unconditional. With quantification enabled
    // the QUANTIFICATION scan takes the roster's primary slot -- it is the screen, so it must be
    // acquired to decide anything -- and ms_settings.ms2 becomes the IDENTIFICATION scan a
    // differential verdict buys, held on quant_ rather than dispatched. `ms_settings.ms2` therefore
    // means "the identification MS2" in every mode; only WHEN it fires changes.
    // Copy both scan configs unconditionally; only the ROSTER below is conditional.
    quant_.has_quant_scan = has_quant_scan;
    // ADR-0039. Carried onto quant_ because validate() is const and separate from this constructor,
    // and identification_scan cannot answer "was one authored" -- it is default-constructed when
    // ms_settings.ms2 is absent, which is precisely the state validate() has to reject.
    quant_.has_identification_scan = has_primary_ms2;
    if (has_quant_scan)  quant_.quantification_scan = quant_scan;
    if (has_primary_ms2) quant_.identification_scan = primary_ms2;

    // ADR-0064: under scan ms3 there is no screen, so ms_settings.ms2 keeps the primary slot.
    if (quant_.screensAtMs2() && has_quant_scan)
    {
      levels_[2].scans.push_back(quant_scan);
    }
    else if (has_primary_ms2)
    {
      levels_[2].scans.push_back(primary_ms2);
    }
    {
      std::set<std::string> seen;
      const auto& add_scans = ps.value("additional_scans", json::array());
      if (!add_scans.is_array())
        throw std::invalid_argument("Config: precursor_selection.additional_scans must be an array of names.");
      for (const auto& n : add_scans)
      {
        const std::string name = n.get<std::string>();
        if (!seen.insert(name).second)
          throw std::invalid_argument(
              "Config: precursor_selection.additional_scans lists '" + name + "' more than once.");
        auto found = additional_ms2.find(name);
        if (found == additional_ms2.end())
          throw std::invalid_argument(
              "Config: precursor_selection.additional_scans references unknown MS2 scan config '"
              + name + "'. " + knownScanNames(additional_ms2));
        levels_[2].scans.push_back(found->second);
      }
      additional_scan_names_ = seen;
    }

    // No follow-up names an additional_ms2 entry any more: tagging's went with ADR-0061, and
    // quantification's with ADR-0038 (its bought scan is the bare ms_settings.ms2 slot). So
    // additional_scans is the only reference, and the double-duty check that guarded a name used
    // both ways went with the second role.

    // A definition nobody references never fires. That is legal but almost always a mistake, and it
    // is the only check that catches a typo on the DEFINITION side (a typo on the reference side is
    // caught above). Warn rather than throw -- commenting a scan out of the roster while tuning is
    // a normal thing to do.
    // Quantification no longer appears here: its two scans are the bare ms_settings.ms2_quant and
    // ms_settings.ms2 slots, so neither is an additional_ms2 definition that could go unreferenced.
    for (const auto& kv : additional_ms2)
      if (additional_scan_names_.count(kv.first) == 0)
        EventLine(EventLevel::Warn) << "[CONFIG-WARN] ms_settings.additional_ms2." << kv.first
                  << " is defined but never referenced; it will never be acquired.";

    // --- scheduling ---
    auto sched = config.value("scheduling", json::object());
    // target_depth is ACCEPTED AND UNUSED, deliberately. It sizes the instrument's custom-scan
    // queue, which only the host can do -- Flash.cs:ProcessSpectrum is the sole submitter, and the
    // engine has no visibility into how many commands the instrument is holding (docs/adr/0033).
    // It is listed here because the schema is strict on both sides (ADR-0007) and
    // test-data/config_schema_reference.json is generated from the C# model, so a host-only key
    // that C++ rejected would fail ConfigSchemaParity_test rather than any real config error.
    // Do not "wire it up" engine-side; there is nothing here for it to control.
    rejectUnknownKeys(sched, {"cycle_time", "scan_timeout", "agc_interval_seconds", "target_depth"}, "scheduling");
    auto ct = sched.value("cycle_time", json::object());
    rejectUnknownKeys(ct, {"enabled", "value_ms"}, "scheduling.cycle_time");
    scheduling_.cycle_time_enabled = ct.value("enabled", false);
    scheduling_.cycle_time_ms = ct.value("value_ms", 60000.0);
    auto to = sched.value("scan_timeout", json::object());
    rejectUnknownKeys(to, {"enabled", "value_ms"}, "scheduling.scan_timeout");
    scheduling_.timeout_enabled = to.value("enabled", false);
    scheduling_.timeout_ms = to.value("value_ms", 30000.0);
    double agc_interval_sec = sched.value("agc_interval_seconds", 1.0);
    scheduling_.agc_interval_ms = static_cast<uint64_t>(agc_interval_sec * 1000.0);

    // --- exploration: one block per decision section, each sweeping the scans that section
    //     dispatches. precursor_selection.exploration -> level 2, characterization.exploration ->
    //     level 3. They must stay separate: a single config legitimately sweeps different ranges at
    //     the two levels (method_exploration_ms3_followup sweeps HCD 20-40 at MS2, CID 15-35 at MS3).
    //     There is no level-1 exploration: it was parsed nowhere and discarded on both sides.
    auto parseExploration = [&](const json& parent, const std::string& path, int level) {
      if (!parent.contains("exploration") || parent["exploration"].is_null())
        return;
      const auto& e = parent["exploration"];
      if (!e.is_object())
        throw std::invalid_argument("Config: " + path + ".exploration must be an object.");
      rejectUnknownKeys(e,
          {"metric", "ce_min", "ce_max", "ce_step", "overrides", "remaining_precursor_target",
           "reaction_time_min", "reaction_time_max", "reaction_time_step", "activations",
           "tolerance_ppm", "monitor_ms1", "kinetic_model", "order"},
          path + ".exploration");

      MSLevelConfig& cfg = levels_[level];

      // Hard-rejected. The old parse fell through to None, so a typo silently collapsed an
      // N-variant sweep to a single scan -- the exact opposite direction from the selection typo,
      // which silently ENABLED a level. Neither should guess.
      const std::string m = e.value("metric", std::string("none"));
      if (m == "none") cfg.exploration = ExplorationMetric::None;
      else if (m == "mass_count") cfg.exploration = ExplorationMetric::MassCount;
      else if (m == "remaining_precursor") cfg.exploration = ExplorationMetric::RemainingPrecursor;
      else if (m == "fragment_count") cfg.exploration = ExplorationMetric::FragmentCount;
      else if (m == "kinetic_model") cfg.exploration = ExplorationMetric::KineticModel;
      else if (m == "raw_score") cfg.exploration = ExplorationMetric::RawScore;
      else if (m == "bond_coverage") cfg.exploration = ExplorationMetric::BondCoverage;
      else if (m == "explained_signal") cfg.exploration = ExplorationMetric::ExplainedSignal;
      else
        throw std::invalid_argument(
            "Config: " + path + ".exploration.metric must be one of \"none\", \"mass_count\", "
            "\"remaining_precursor\", \"fragment_count\", \"kinetic_model\", \"raw_score\", \"bond_coverage\", "
            "\"explained_signal\"; got \"" + m + "\".");

      // exploration.order: absent or null = ascending (every method before the key). Case-sensitive, never defaulted
      // from an unknown value: a typo must not silently keep the confound the key exists to remove.
      if (e.contains("order") && !e["order"].is_null())
      {
        if (!e["order"].is_string())
          throw std::invalid_argument("Config: " + path + ".exploration.order must be \"ascending\" or \"random\"; got "
                                      + e["order"].dump() + ".");
        const std::string o = e["order"].get<std::string>();
        if (o == "ascending") cfg.sweep_order = SweepOrder::Ascending;
        else if (o == "random") cfg.sweep_order = SweepOrder::Random;
        else
          throw std::invalid_argument("Config: " + path + ".exploration.order must be \"ascending\" or \"random\"; got \""
                                      + o + "\" (values are case-sensitive).");
      }

      // ADR-0047 decision 6. The kinetic_model object is required iff the metric is kinetic_model. An
      // authored k2 nobody reads is the stomped-key shape (ADR-0040's snr_threshold), so the object
      // without the metric is refused too, and there is NO default: k2 differs by an order of magnitude
      // between activations and is unmeasured at MS3 and on the ion trap.
      const bool has_kin = e.contains("kinetic_model") && !e["kinetic_model"].is_null();
      if (cfg.exploration == ExplorationMetric::KineticModel && !has_kin)
        throw std::invalid_argument(
            "Config: " + path + ".exploration.metric is \"kinetic_model\" but " + path
            + ".exploration.kinetic_model is absent. It must carry k2 (the overfragmentation rate per NCE) "
              "for every swept activation, e.g. {\"k2\": {\"HCD\": 0.0388}}. There is no default (ADR-0047).");
      if (has_kin && cfg.exploration != ExplorationMetric::KineticModel)
        throw std::invalid_argument(
            "Config: " + path + ".exploration.kinetic_model is authored but " + path
            + ".exploration.metric is not \"kinetic_model\"; nothing would read it. Remove it or set the "
              "metric (ADR-0047).");
      if (has_kin)
      {
        const auto& k = e["kinetic_model"];
        if (!k.is_object())
          throw std::invalid_argument("Config: " + path + ".exploration.kinetic_model must be an object.");
        rejectUnknownKeys(k, {"k2"}, path + ".exploration.kinetic_model");
        if (!k.contains("k2") || !k["k2"].is_object())
          throw std::invalid_argument(
              "Config: " + path + ".exploration.kinetic_model.k2 must be an object of activation -> rate per NCE.");
        for (auto it = k["k2"].begin(); it != k["k2"].end(); ++it)
        {
          if (!it.value().is_number() || !(it.value().get<double>() > 0.0))
            throw std::invalid_argument(
                "Config: " + path + ".exploration.kinetic_model.k2." + it.key()
                + " must be a number > 0 (per NCE); got " + it.value().dump() + ".");
          cfg.kinetic_k2[it.key()] = it.value().get<double>();
        }
      }

      cfg.ce_min = e.value("ce_min", 20.0);
      cfg.ce_max = e.value("ce_max", 40.0);
      cfg.ce_step = e.value("ce_step", 5.0);
      cfg.remaining_precursor_target = e.value("remaining_precursor_target", 0.1);
      cfg.rt_min = e.value("reaction_time_min", 0.0);
      cfg.rt_max = e.value("reaction_time_max", 0.0);
      cfg.rt_step = e.value("reaction_time_step", 1.0);
      // First-class now. It used to be smuggled through the overrides map and then ERASED from it
      // at this point -- before Exploration.cpp:749 tested that same map for emptiness to decide
      // whether to acquire the production scan, so a tolerance-only map silently suppressed a scan.
      // 0 means "use deconvolution.tol for this level"; resolved just below.
      cfg.exploration_tolerance_ppm = e.value("tolerance_ppm", 0.0);

      // Monitor scan (ADR-0042). Nested object, mirroring scheduling.cycle_time's {enabled, value}
      // shape: the enabled flag carries the off-state so the interval never has to encode it, which
      // is what lets validate() reject a non-positive interval outright instead of overloading 0.
      if (e.contains("monitor_ms1") && !e["monitor_ms1"].is_null())
      {
        const auto& m = e["monitor_ms1"];
        if (!m.is_object())
          throw std::invalid_argument("Config: " + path + ".exploration.monitor_ms1 must be an object.");
        rejectUnknownKeys(m, {"enabled", "interval_ms"}, path + ".exploration.monitor_ms1");
        cfg.monitor_ms1_enabled     = m.value("enabled", false);
        cfg.monitor_ms1_interval_ms = m.value("interval_ms", 30000.0);
      }

      if (e.contains("activations") && e["activations"].is_array())
        for (const auto& a : e["activations"])
          cfg.activations.push_back(a.get<std::string>());

      if (e.contains("overrides") && e["overrides"].is_object())
      {
        const auto& ov = e["overrides"];
        for (auto ov_it = ov.begin(); ov_it != ov.end(); ++ov_it)
        {
          if (ov_it.key() == "tolerance_ppm")
            throw std::invalid_argument(
                "Config: " + path + ".exploration.overrides no longer carries 'tolerance_ppm'. "
                "It is a first-class key: move it to " + path + ".exploration.tolerance_ppm. "
                "(applyOverrides has no branch for it, so leaving it here would drop it silently.)");
          if (ov_it.key() == "analyzer"
              && !(ov_it.value().is_string() && isKnownAnalyzer(ov_it.value().get<std::string>())))
            throw std::invalid_argument("Config: " + path + ".exploration.overrides.analyzer must be \"Orbitrap\", "
                                        "\"IonTrap\" or \"\"; got " + ov_it.value().dump() + " (ADR-0045).");
          cfg.overrides[ov_it.key()] = ov_it.value().get<std::string>();
        }
      }
    };
    parseExploration(ps, "precursor_selection", 2);
    parseExploration(charact, "identification.characterization", 3);

    // --- THE PROJECTION: derive every level's selection state from characterization.mode ---
    // Runs after all sections are parsed and BEFORE the tol loop below, which sizes itself from
    // levels_. This is what makes `mode` the single MS3 switch.
    applyCharacterizationMode_(ps.value("rank_by", std::string("qscore")),
                               ps.value("max_precursors", 10),
                               ps.value("min_precursor_charge", 0));

    // Validate tol array length covers all configured MS levels. levels_ is now always {1,2,3}, so
    // this is effectively a fixed ">= 3" -- kept level-derived so it stays correct if that changes.
    int max_level = 0;
    for (const auto& [lvl, unused_cfg] : levels_)
      max_level = std::max(max_level, lvl);
    if (static_cast<int>(tol_values.size()) < max_level)
      throw std::invalid_argument("deconvolution.tol must have at least "
        + std::to_string(max_level) + " entries (one per MS level), got "
        + std::to_string(tol_values.size()));

    // Per-level tolerances. An unset exploration tolerance falls back to the level's base tol --
    // the same value the old overrides path produced, so this is value-preserving.
    for (auto& [lvl, cfg] : levels_)
    {
      cfg.tolerance_ppm = tol_values[lvl - 1];
      if (cfg.exploration_tolerance_ppm <= 0.0)
        cfg.exploration_tolerance_ppm = tol_values[lvl - 1];
    }

    // ADR-0049. Refine matches MS2 fragments, so it matches at the MS2 level's tolerance -- not an
    // authored refine key, so the two can never disagree.
    identification_.refine.tolerance_ppm = levels_[2].tolerance_ppm;

    // Compute convenience boolean
    exploration_enabled_ = false;
    for (const auto& [lvl, cfg] : levels_)
    {
      if (cfg.exploration != ExplorationMetric::None)
      {
        exploration_enabled_ = true;
        break;
      }
    }

    // --- runtime section (log folder, optional) ---
    // The json::object() default is what makes an absent section and "runtime": {} both mean
    // "open nothing" -- do not replace it with a required section.
    auto rt_section = config.value("runtime", json::object());
    // Dedicated migration error: the generic unknown-key message would name the offending key
    // without saying that ALL FIVE collapsed into one, or that the value is now a folder rather
    // than a file path.
    for (const char* dead : {"ida_log_path", "scan_commands_path", "scan_results_path",
                             "identification_log_path", "pooled_identification_log_path"})
    {
      if (rt_section.contains(dead))
        throw std::invalid_argument(
            std::string("Config: runtime.") + dead + " has been removed. The five per-stream log "
            "paths are replaced by a single 'runtime.log_dir' naming the FOLDER that receives all "
            "of them, under their fixed basenames (ida.log, scan_commands.tsv, scan_results.tsv, "
            "identification.tsv, pooled_identification.tsv).");
    }
    rejectUnknownKeys(rt_section, {"log_dir"}, "runtime");
    runtime_.log_dir = rt_section.value("log_dir", std::string{});

    // ADR-0064 d.3 as amended by ADR-0067 d.7: reading reporters at MS3 fixes iodoTMT6plex on every C, as an entry of the
    // fixed-modification table (so the search, every ladder, the MS3 matching, Refine and the logged ProForma all carry it).
    // An authored fixed modification of C would be a second one on C, and is refused. Without identification, validate()
    // refuses the run below.
    if (quant_.readsAtMs3() && identification_.enabled())
    {
      if (identification_.fixed_mods.delta('C') != 0.0)
        throw std::invalid_argument(
            std::string("Config: identification.flashtnt.fixed_mod: a fixed modification of C cannot be combined with "
                        "quantification.scan \"") + (quant_.scan == QuantScan::Ms3 ? "ms3" : "both")
            + "\", which already fixes iodoTMT6plex on every C (ADR-0064, ADR-0067).");
      identification_.flashtnt.fixed_mod.push_back(kQuantMs3Label);
      identification_.fixed_mods = FixedModifications::fromNames(identification_.flashtnt.fixed_mod);
    }

    validate();
  }

  void Config::applyCharacterizationMode_(const std::string& rank_by, int max_precursors,
                                          int min_precursor_charge)
  {
    // ---- LEVEL 1 ----
    // Do not remove. MSLevelConfig::selection defaults to None, so if level 1 is left unassigned
    // FLASHIda.cpp:169-170 short-circuits before MS1 selection and the run acquires NOTHING at all,
    // silently. This is the only level whose selection VALUE is read (PrecursorSelection.cpp:246
    // picks sortByIntensity vs sortByQscore); at levels 2 and 3 only None-vs-non-None matters.
    if (rank_by == "qscore") levels_[1].selection = SelectionMetric::QScore;
    else if (rank_by == "intensity") levels_[1].selection = SelectionMetric::Intensity;
    else if (rank_by == "none") levels_[1].selection = SelectionMetric::None;
    else
      throw std::invalid_argument(
          "Config: precursor_selection.rank_by must be one of \"qscore\", \"intensity\", \"none\"; "
          "got \"" + rank_by + "\" (values are case-sensitive).");
    levels_[1].max_targets = max_precursors;   // the MS2 count
    levels_[1].min_charge = min_precursor_charge;

    // ---- LEVELS 2 AND 3 ----
    // MS3 requires BOTH gates non-None: FLASHIda.cpp:368 and Exploration.cpp:903 test level 2,
    // Exploration.cpp:905 tests level 3. Driving both from one enum is what makes the incoherent
    // states (MS3 on with MS2 off) unrepresentable rather than merely discouraged.
    //
    // Intensity is the value used when on: intensity and qscore share a case in
    // ProteoformTracker::selectNextLevelTargets, and every MS3-enabled config in the corpus used
    // intensity, so this reproduces today's matcher exactly.
    // Keep this an INEQUALITY rather than an enumeration of the on-values: it is what makes every
    // future mode project levels 2 and 3 correctly without touching this function. Level 1 is
    // assigned from rank_by above, unconditionally, for the reason stated there.
    const bool on = characterization_.mode != CharacterizationMode::Off;
    levels_[2].selection = on ? SelectionMetric::Intensity : SelectionMetric::None;
    levels_[3].selection = on ? SelectionMetric::Intensity : SelectionMetric::None;

    // The MS3 budget and fragment-charge floor are read off level 2
    // (ProteoformTracker.cpp:455, Exploration.cpp:908/:981) because level-2 selection is what
    // produces level-3 targets. They are AUTHORED in characterization, where they belong.
    levels_[2].max_targets = characterization_.max_targets;
    levels_[2].min_charge = characterization_.min_fragment_charge;
  }

  void Config::validate() const
  {
    // --- the W gate (ADR-0079) ------------------------------------------------------------------
    // W was fitted on MS3 of a b or y target after an HCD first stage and a CID MS3 stage, one charge state each, from the
    // mapped planner of the fragments, coverage and ambiguity objectives (package 17, SPEC 1). Every method that can
    // produce any other MS3 under model w is refused, never evaluated (owner, 2026-11-18).
    {
      if (quant_.ms3_yield_gate && quant_.ms3_yield_gate->model == YieldModel::W)
        throw std::invalid_argument(
            "Config: quantification.ms3_yield_gate cannot use model \"w\": W predicts that an MS3 shows a bond of its "
            "target fragment, not reporter quality; use model \"bond_yield\" or no gate (ADR-0079).");
      const bool w_gate = characterization_.yield_gate && characterization_.yield_gate->model == YieldModel::W;
      auto refuse = [](const std::string& what) {
        throw std::invalid_argument("Config: a yield gate with model \"w\" cannot run with " + what + " (ADR-0079).");
      };
      auto upper = [](std::string a) {
        for (char& ch : a) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        return a;
      };
      if (w_gate)
      {
        if (targeting_.precursor_charges == ChargeAcquisitionMode::Multiplexed)
          refuse("precursor_selection.precursor_charges \"multiplexed\": W was fitted on MS2 that isolate one charge state");
        if (characterization_.fragment_charges == ChargeAcquisitionMode::Multiplexed)
          refuse("identification.characterization.fragment_charges \"multiplexed\": W was fitted on MS3 that isolate one "
                 "fragment charge state");
        if (characterization_.fragment_charges == ChargeAcquisitionMode::Separate)
          refuse("identification.characterization.fragment_charges \"separate\": every MS3 W was fitted on is the only "
                 "charge of its target");
        if (characterization_.objective == CharacterizationObjective::Exhaustive
            || characterization_.objective == CharacterizationObjective::Discriminating)
          refuse("identification.characterization.mode \"exhaustive\" or \"discriminating\": their raw-mass targets and "
                 "unidentified models cannot fill W's inputs");
        if (characterization_.send_order != Ms3SendOrder::Ranked)
          throw std::invalid_argument(
              "Config: identification.characterization.order must be \"ranked\" under a yield gate with model \"w\": the "
              "plan is sent in the order W ranks it, and \"random\" and \"interleaved\" send it in another (ADR-0079).");
        for (const ScanConfig& sc : level(2).scans)
          if (upper(sc.activation) != "HCD") refuse("an MS2 activation other than HCD (" + sc.activation + ")");
        for (const std::string& a : level(2).activations)
          if (upper(a) != "HCD") refuse("an MS2 exploration activation other than HCD (" + a + ")");
        for (const ScanConfig& sc : level(3).scans)
          if (upper(sc.activation) != "CID") refuse("an MS3 activation other than CID (" + sc.activation + ")");
        for (const std::string& a : level(3).activations)
          if (upper(a) != "CID") refuse("an MS3 exploration activation other than CID (" + a + ")");
      }
    }

    // --- charge-set bounds (ADR-0040) -----------------------------------------------------------
    // Unsatisfiable rather than merely odd: the cap truncates the acquisition charge set BELOW the
    // floor, so admitCandidate refuses every species and the run acquires nothing -- silently, with
    // no wrong value anywhere to notice. Both keys are inert at their defaults (1 and 0), so this
    // can only fire on a config that authored both.
    if (targeting_.max_charge_states > 0
        && targeting_.min_charge_states > targeting_.max_charge_states)
      throw std::invalid_argument(
          "Config: precursor_selection.min_charge_states ("
          + std::to_string(targeting_.min_charge_states)
          + ") exceeds max_charge_states (" + std::to_string(targeting_.max_charge_states)
          + "). The cap truncates the acquisition charge set below the floor, so EVERY species "
            "would be refused and the run would acquire nothing. Lower min_charge_states, raise "
            "max_charge_states, or set max_charge_states to 0 for no cap.");

    // --- monitor scan (ADR-0042) ----------------------------------------------------------------
    // One THROW and one WARN, and the split is deliberate.
    //
    // THROW on a non-positive interval: Step 2b would then find a monitor scan due on EVERY drain,
    // mint another priority-0 MS1 ahead of the sweep, and the sweep would never progress. That is a
    // hang, not a degraded run, so it must not load.
    //
    // WARN, never throw, when the level does not sweep: the key is inert, not invalid. Turning
    // exploration off must never invalidate a config -- the same call ADR-0039 made for an
    // enriched_in that no objective reads (see the [CONFIG-WARN] below).
    for (int lvl : {2, 3})
    {
      auto it = levels_.find(lvl);
      if (it == levels_.end() || !it->second.monitor_ms1_enabled) continue;
      const std::string path = (lvl == 2) ? "precursor_selection" : "identification.characterization";
      if (it->second.monitor_ms1_interval_ms <= 0.0)
        throw std::invalid_argument(
            "Config: " + path + ".exploration.monitor_ms1.interval_ms must be > 0 when enabled "
            "(got " + std::to_string(it->second.monitor_ms1_interval_ms) + "). At or below zero a "
            "monitor scan is due on every drain, so the engine would mint one ahead of the sweep "
            "indefinitely and the sweep would never progress. Set enabled to false to turn the "
            "feature off.");
      if (it->second.exploration == ExplorationMetric::None)
        EventLine(EventLevel::Warn) << "[CONFIG-WARN] " << path << ".exploration.monitor_ms1 is enabled but "
                  << path << ".exploration.metric is \"none\", so no sweep ever runs at this level "
                     "and no monitor scan will be acquired. The key is inert, not invalid.";
    }

    // --- quantification (ADR-0038) --------------------------------------------------------------
    // Three structural rejections. These are NOT chemistry judgements -- there is deliberately no
    // guard that the quantification scan's activation can release a reporter ion, and none that
    // reporter_mz_tol is narrower than half the scheme's channel spacing. The user is trusted on
    // both, which is exactly why quant_verdict is a four-way enum: it is now the only route by
    // which a misconfigured screen is discovered.
    // ADR-0068: a rescue scan is bought by an identification that falls short of the close-out threshold, so it
    // needs identification with a reference and a threshold.
    if (identification_.hasRescue() && (!identification_.enabled() || !identification_.threshold.has_value()))
      throw std::invalid_argument(
          "Config: ms_settings.ms2_rescue is set but identification.threshold is not set. A rescue scan is bought when "
          "an identification scan finds no proteoform or one scoring below the close-out threshold, so it needs "
          "identification with a reference and a threshold (ADR-0068).");
    // ADR-0071 amendment: a Window scan config with the Window scan off is inert, not invalid (as monitor_ms1 is).
    if (identification_.window_scan_config.has_value() && !identification_.window_scan)
      EventLine(EventLevel::Warn) << "[CONFIG-WARN] ms_settings.window_scan is set but identification.window_scan is "
                                     "off: no Window scan will be acquired. The key is inert, not invalid.";
    // ADR-0070 d.5: several rescues of one precursor each plan their own MS3 unless per_proteoform folds them into one
    // live plan. Allowed, and said once at load.
    if (identification_.rescue_scans.size() > 1 && characterization_.mode != CharacterizationMode::Off
        && !characterization_.per_proteoform)
      EventLine(EventLevel::Warn) << "[CONFIG-WARN] ms_settings.ms2_rescue lists " << identification_.rescue_scans.size()
                                  << " rescue scans and identification.characterization.per_proteoform is off: each "
                                     "rescue's identification plans its own MS3, so one precursor can plan up to "
                                  << identification_.rescue_scans.size() + 1 << " MS3 batches (ADR-0070).";

    if (quant_.enabled)
    {
      // ADR-0064. Reading at MS3 needs the live identification that buys it, the label it targets, and stage 1.
      if (quant_.readsAtMs3())
      {
        const char* sc = quant_.scan == QuantScan::Ms3 ? "ms3" : "both";
        if (!identification_.enabled() || !identification_.threshold.has_value())
          throw std::invalid_argument(
              std::string("Config: quantification.scan is \"") + sc + "\" but identification.threshold is not set. "
              "A quantification MS3 is bought by the identification that closes a cysteine proteoform out, so it needs "
              "identification with a reference and a threshold (ADR-0064).");
        if (!quant_.has_ms3_quant_scan)
          throw std::invalid_argument(
              std::string("Config: quantification.scan is \"") + sc + "\" but ms_settings.ms3_quant is not set. "
              "ms3_quant is stage 1 of the quantification MS3: the activation that releases the reporters from the "
              "labelled fragment, and the scan that reads them (ADR-0064).");
        if (quant_.labelling != "tmt6plex")
          throw std::invalid_argument(
              std::string("Config: quantification.scan is \"") + sc + "\" but quantification.labelling is \""
              + quant_.labelling + "\". The quantification MS3 targets iodoTMT on cysteine, a 6-plex reagent: labelling "
              "must be \"tmt6plex\" (ADR-0064).");
      }
      if (quant_.scan == QuantScan::Ms3)
      {
        // Non-default is the only authored-ness visible here: the C# side emits every key with its default.
        if (quant_.identify != QuantIdentify::Differential || quant_.enriched_in >= 0)
          throw std::invalid_argument(
              "Config: quantification.identify / enriched_in are set but quantification.scan is \"ms3\". With no MS2 "
              "screen nothing is bought by a verdict: the identification scan fires on every selected precursor and "
              "the identification buys the quantification MS3 (ADR-0064). Use scan \"both\" to keep the screen.");
      }
      if (quant_.scan == QuantScan::Both && quant_.identify == QuantIdentify::None)
        throw std::invalid_argument(
            "Config: quantification.scan is \"both\" but quantification.identify is \"none\": the screen would buy "
            "no identification scan, so no identification could ever buy a quantification MS3 (ADR-0064).");
    }
    if (quant_.enabled && quant_.scan == QuantScan::Ms2
        && (quant_.ms3_targets != 1 || quant_.has_ms3_quant_scan || quant_.sps_windows != 1))
      EventLine(EventLevel::Warn) << "[CONFIG-WARN] quantification.ms3_targets / quantification.sps_windows / "
                                     "ms_settings.ms3_quant are set but quantification.scan is \"ms2\", which reads "
                                     "none of them (ADR-0064, ADR-0080).";
    if (quant_.enabled && quant_.scan == QuantScan::Ms2 && quant_.ms3_yield_gate)
      EventLine(EventLevel::Warn) << "[CONFIG-WARN] quantification.ms3_yield_gate is set but quantification.scan is "
                                     "\"ms2\", which acquires no quantification MS3 for it to gate (ADR-0069).";

    if (quant_.enabled)
    {
      // 1. No quantification scan => nothing is rostered, ms_settings.ms2 stays unconditional, and
      //    the run is plain DDA that silently quantifies nothing. ADR-0064: scan ms3 has no screen to roster.
      if (quant_.screensAtMs2() && !quant_.has_quant_scan)
        throw std::invalid_argument(
            "Config: quantification.enabled is true but ms_settings.ms2_quant is not set. "
            "ms2_quant is the quantification scan -- the one rostered per precursor and actually "
            "measured (ADR-0038); ms_settings.ms2 is the identification scan a differential verdict "
            "buys. Without ms2_quant nothing is measured and no identification scan is ever bought.");

      // 2. No ratio without exactly two conditions. There is deliberately nothing behind this: the
      //    positional 3-vs-3 split it replaces was correct only for six-plex and silently wrong for
      //    every other scheme this ADR enables.
      if (quant_.conditions.size() != 2)
        throw std::invalid_argument(
            "Config: quantification.conditions must name EXACTLY TWO conditions (got "
            + std::to_string(quant_.conditions.size())
            + "). fold_change = gmean(conditions[0]) / gmean(conditions[1]) is a two-group ratio; a "
              "time course or dose series needs a different statistic, not a ratio of the first "
              "two groups.");

      // 3. Exploration at level 2 dispatches CE-sweep variants INSTEAD of the roster, so the
      //    quantification scan is never acquired and every variant is labelled 'E' -- never
      //    measured, never buying anything. The feature dies completely, and the one guard that
      //    might have caught it (exactly-one-scan-config at a swept level) is SATISFIED here,
      //    because the inverted roster has exactly one entry. Incompatible by construction.
      if (hasExploration(2))
        throw std::invalid_argument(
            "Config: quantification.enabled and precursor_selection.exploration are incompatible. "
            "Exploration replaces the level-2 roster with CE-sweep variants, so the quantification "
            "scan would never be dispatched and nothing would ever be measured. Turn one off.");

      // 4. ADR-0039. ms_settings.ms2 is the scan the screen buys. Without it, identification_scan is
      //    DEFAULT-CONSTRUCTED and buildFollowUp builds the bought scan out of defaults. That was
      //    latent while only a Differential verdict reached it; `identify: "all"` fires it on EVERY
      //    precursor, so the gap gets a guard in the same change that widens it.
      //
      //    Required whenever enabled, INERT under identify: "none" rather than optional -- so all
      //    four identify values stay interchangeable and flipping the objective can never invalidate
      //    a config. That is ADR-0013's ms_settings.ms3 rule, and the same reason the enriched_in
      //    mismatch below warns instead of throwing.
      if (!quant_.has_identification_scan)
        throw std::invalid_argument(
            "Config: quantification.enabled is true but ms_settings.ms2 is not set. ms2 is the "
            "IDENTIFICATION scan the quantification screen buys (ADR-0038); ms2_quant is the scan "
            "that does the measuring. It is required whenever quantification is enabled -- inert "
            "under quantification.identify: \"none\", so the objective stays a one-word edit.");

      // ADR-0039. A WARNING, not a throw. enriched_in is live under `differential` and merely inert
      // under the other three -- that is ms_settings.ms3-under-mode-off, NOT only_one_condition,
      // which was unreachable in every possible config. Throwing would force a second edit every
      // time `identify` is flipped and would invalidate a template that sets enriched_in once, so
      // the inertness is announced instead -- the same [CONFIG-WARN] treatment an unreferenced
      // ms_settings.additional_ms2 block gets in the constructor above.
      // ADR-0056 5. A Welch test computes a variance per condition, which needs two values.
      if (quant_.test != QuantTest::FoldChange)
      {
        for (const auto& cond : quant_.conditions)
        {
          if (cond.channels.size() < 2)
            throw std::invalid_argument(
                "Config: quantification.test \"" + std::string(quantTestName(quant_.test))
                + "\" needs at least two channels per condition (a Welch test computes a variance "
                  "per condition); condition '" + cond.name + "' names "
                + std::to_string(cond.channels.size()) + ". Use test \"fold_change\" or assign a "
                  "second channel (ADR-0056).");
        }
      }

      // ADR-0056 6. single and multiplexed put ONE member in every quantification group, so a floor
      // above one could never be met and every group would end incomplete_channels, silently.
      if (quant_.min_usable_scans > 1 && targeting_.precursor_charges != ChargeAcquisitionMode::Separate)
        throw std::invalid_argument(
            "Config: quantification.min_usable_scans is " + std::to_string(quant_.min_usable_scans)
            + " but precursor_selection.precursor_charges is not \"separate\". A quantification "
              "group has one member under single and multiplexed, so it could never reach the floor "
              "(ADR-0056).");

      // ADR-0056 7. The floor against the acquisition charge set: above the cap no group can ever hold
      // enough members (a throw, the min > max shape); above the admission floor only species that
      // resolve more charges than admission requires can reach it (a warning).
      if (targeting_.max_charge_states > 0 && quant_.min_usable_scans > targeting_.max_charge_states)
        throw std::invalid_argument(
            "Config: quantification.min_usable_scans (" + std::to_string(quant_.min_usable_scans)
            + ") exceeds precursor_selection.max_charge_states ("
            + std::to_string(targeting_.max_charge_states) + "): no quantification group can ever "
              "hold that many members, so none would ever decide (ADR-0056).");
      if (quant_.min_usable_scans > 1 && quant_.min_usable_scans > targeting_.min_charge_states)
        EventLine(EventLevel::Warn) << "[CONFIG-WARN] quantification.min_usable_scans (" << quant_.min_usable_scans
                  << ") exceeds precursor_selection.min_charge_states (" << targeting_.min_charge_states
                  << "): only species that resolve more charge states than admission requires can "
                     "reach it; every other group ends incomplete_channels.";

      // ADR-0056 1. A threshold the authored test does not read. Warned, never thrown, so flipping
      // `test` never invalidates a template. Non-default is the only authored-ness visible here: the
      // C# side emits every key, with these same defaults.
      if (quant_.test == QuantTest::FoldChange && quant_.p_value_threshold != 0.05)
        EventLine(EventLevel::Warn) << "[CONFIG-WARN] quantification.p_value_threshold is " << quant_.p_value_threshold
                  << " but quantification.test is \"fold_change\", which does not read it; the p-value "
                     "is still computed and logged.";
      if (quant_.test == QuantTest::Welch && quant_.fold_change_threshold != 1.4)
        EventLine(EventLevel::Warn) << "[CONFIG-WARN] quantification.fold_change_threshold is " << quant_.fold_change_threshold
                  << " but quantification.test is \"welch\", which does not read it; the fold change "
                     "is still computed and logged.";

      if (quant_.enriched_in >= 0 && quant_.identify != QuantIdentify::Differential)
        EventLine(EventLevel::Warn) << "[CONFIG-WARN] quantification.enriched_in is set but quantification.identify "
                     "is \""
                  << quantIdentifyName(quant_.identify)
                  << "\", so direction is not applied; it restricts only the \"differential\" "
                     "objective.";
    }

    // NO ACTIVATION-COUPLING THROW HERE, deliberately (ADR-0030). This used to reject an authored
    // scan config pairing ETD with reaction_time <= 0, or HCD/CID with collision_energy <= 0. Its
    // stated purpose was to stop a SILENT failure: ScanFactory dropped a zero reaction_time
    // entirely, so the instrument fell back to its own method default and nothing anywhere said so.
    //
    // ScanFactory now gates that key on the stage's ACTIVATION rather than on its value, so a zero
    // reaction time is commanded as a real 0 and the logged value equals the commanded one. The
    // silence the guard existed to prevent is gone, and with it the guard -- on both branches, so
    // ETD and HCD stay symmetric. A zero on either axis is now simply "do not fragment", which is
    // exactly what an exploration baseline asks for.

    // Restated on the ROSTER, not the definition map: a CE/RT sweep varies one base scan config, so
    // the level it sweeps must dispatch exactly one.
    for (const auto& [lvl, cfg] : levels_)
    {
      if (cfg.exploration != ExplorationMetric::None && cfg.scans.size() != 1)
        throw std::invalid_argument(
            std::string(lvl == 2 ? "precursor_selection" : "identification.characterization")
            + ".exploration is enabled, so level " + std::to_string(lvl)
            + " must dispatch exactly one scan config; it dispatches "
            + std::to_string(cfg.scans.size())
            + ". Remove entries from precursor_selection.additional_scans.");
    }

    for (const auto& [lvl, cfg] : levels_)
    {
      if (cfg.exploration == ExplorationMetric::FragmentCount && !identification_.enabled())
        throw std::invalid_argument(
            "ExplorationMetric::FragmentCount at level " + std::to_string(lvl) +
            " requires an identification section with a reference (ADR-0061).");
      // ADR-0074 d.8: an annotator metric scores a pre-scan on a PrSM, so it needs the reference too
      if (isAnnotatorMetric(cfg.exploration) && !identification_.enabled())
        throw std::invalid_argument(
            "Exploration metric \"raw_score\", \"bond_coverage\" or \"explained_signal\" at level " + std::to_string(lvl) +
            " requires an identification section with a reference (ADR-0061, ADR-0074).");
    }

    // --- identification.method / refine (ADR-0049) ----------------------------------------------
    // Two cross-key refusals, both "an authored value nobody reads": a refine block under FLASHTnT,
    // and the discriminating mode, whose targets only Refine's candidate paths can supply.
    if (identification_.method != AnnotationMethod::Refine)
    {
      if (identification_.has_refine_block)
        throw std::invalid_argument(
            "identification.refine is set but identification.method is \"flashtnt\". The refine "
            "block is read only under identification.method \"refine\"; set the method or remove "
            "the block.");
      if (characterization_.mode == CharacterizationMode::Discriminating)
        throw std::invalid_argument(
            "identification.characterization.mode \"discriminating\" requires identification.method \"refine\" "
            "(ADR-0049): its targets are the fragments that tell Refine's candidate paths apart.");
    }
    // The discriminating round pools MS3 evidence only on the REGULAR MS3 return path; an MS3 exploration variant
    // returns on the exploration branch, never reaches recordDiscriminatingScan, and the round could never complete.
    // Refused at load rather than wired untested.
    if (characterization_.mode == CharacterizationMode::Discriminating && hasExploration(3))
      throw std::invalid_argument(
          "identification.characterization.mode \"discriminating\" does not yet pool MS3 exploration variants; disable "
          "identification.characterization.exploration or choose another mode (ADR-0049).");
    {
      const RefineSettings& r = identification_.refine;
      auto bound = [](bool ok, const std::string& key, const std::string& rule, const std::string& got) {
        if (!ok)
          throw std::invalid_argument("identification.refine." + key + " must be " + rule + "; got " + got + ".");
      };
      bound(r.fdr > 0.0 && r.fdr <= 1.0, "fdr", "in (0, 1]", std::to_string(r.fdr));
      bound(r.shuffles >= 1, "shuffles", ">= 1", std::to_string(r.shuffles));
      bound(r.grid_da > 0.0, "grid_da", "> 0", std::to_string(r.grid_da));
      bound(r.max_shift_da > 0.0, "max_shift_da", "> 0", std::to_string(r.max_shift_da));
      bound(r.min_ions >= 1, "min_ions", ">= 1", std::to_string(r.min_ions));
      bound(r.max_levels >= 1, "max_levels", ">= 1", std::to_string(r.max_levels));
      bound(r.jump_penalty >= 1, "jump_penalty", ">= 1", std::to_string(r.jump_penalty));
    }

    // ADR-0045 decision 2: a trap sweep must use remaining_precursor. A pre-scan read out by the ion
    // trap is measured, never identified -- Exploration skips deconvolution, matching and pooling for
    // it -- so a metric that COUNTS deconvolved masses or matched fragments scores every trap variant
    // 0, and winner selection (seeded at -1.0, strictly greater) crowns ce_min every time: N scans per
    // precursor to pick the first grid point, with no wrong value anywhere to notice. remaining_precursor
    // scores from the raw window sum and is the one metric that can read such a scan.
    //
    // This loop shell used to carry ADR-0026's "remaining_precursor requires non-empty overrides"
    // rejection, the interlock for a scan-range binding that ADR-0044 withdrew. Overrides are optional
    // under every metric again; an empty-overrides remaining_precursor sweep behaves exactly as an
    // empty-overrides mass_count sweep always has (at MS3, ADR-0020 gate #2 re-acquires the winner).
    for (const auto& [lvl, cfg] : levels_)
    {
      // levels_ always holds {1,2,3} (Config.cpp:755), but an exploration block is parsed for levels 2
      // and 3 only (Config.cpp:686, :745-746), so level 1 is structurally None today. Skipped rather
      // than left to fall through, because `sect` below resolves everything that is not level 2 to
      // "characterization": a future level-1 sweep would be told to edit a key that does not govern
      // it. A guard, not dead code.
      if (lvl < 2) continue;

      // The level-3 arm applies only when MS3 actually runs. parseExploration returns early when a
      // section carries no "exploration" key, so levels_[3].exploration is written whenever that block
      // is PRESENT (Config.cpp:746) -- and nothing afterwards clears it, because
      // applyCharacterizationMode_ resets only `selection`. A leftover characterization.exploration
      // block therefore outlives characterization.mode == "off". Rejecting on it would make that
      // leftover a LOAD ERROR for a run that emits no MS3 pre-scan at all, breaking ADR-0013's
      // promise that toggling MS3 off stays a one-word edit -- under "off" the MS3 keys are carried and
      // never read. Level 2 is deliberately not guarded: an MS2 sweep runs whatever
      // characterization.mode says.
      //
      // That promise is NOT upheld tree-wide, and the asymmetry is known rather than an oversight: the
      // FragmentCount / protein_sequence rejection a few loops above carries no such guard, so
      // `characterization: { mode: "off", exploration: { metric: "fragment_count" } }` with an empty
      // protein_sequence still throws at load. The guard is applied HERE because this rejection (and the
      // ADR-0026 one before it) got to be born correct; the FragmentCount check predates both, and
      // widening an existing rejection's guard is a behaviour change to configs that load today -- out
      // of scope, not a claim that it is right.
      if (lvl == 3 && characterization_.mode == CharacterizationMode::Off) continue;

      const std::string sect = (lvl == 2 ? "precursor_selection" : "identification.characterization");
      const auto ov = cfg.overrides.find("analyzer");
      if (ov != cfg.overrides.end() && isTrapAnalyzer(ov->second)
          && cfg.exploration != ExplorationMetric::None
          && cfg.exploration != ExplorationMetric::RemainingPrecursor
          && cfg.exploration != ExplorationMetric::KineticModel)
        throw std::invalid_argument(
            sect + ".exploration.overrides.analyzer is \"IonTrap\" but " + sect + ".exploration.metric is not "
            "a share-based metric (\"remaining_precursor\" or \"kinetic_model\"). A trap pre-scan is measured, "
            "never identified -- it is not deconvolved or matched -- so a metric that counts masses or fragments "
            "scores every variant 0 and the first grid point always wins, and a metric read from the annotator "
            "(\"raw_score\", \"bond_coverage\", \"explained_signal\") scores none. Use a share-based metric, or an "
            "Orbitrap override (ADR-0045, ADR-0047, ADR-0074).");
    }

    // Level-matched multiplexing (ADR-0026 decision 4, re-grounded by ADR-0044, extended to the Kinetic
    // Model by ADR-0048). The precursor share sums the ANCHOR's isolation window and nothing else
    // (Exploration::precursorShare_), so under co-isolation it reports one charge state's depletion while
    // the same collision energy depletes its siblings at other rates -- a target met by the anchor decides
    // nothing about the rest. The engine already RECORDS that anchor-only number for every multiplexed
    // variant (precursor_share in scan_results.tsv); this stops it being DECIDED on. Two shapes stay LEGAL and
    // are deliberately not caught here:
    //   - `separate` at BOTH levels: it fans out to one anchor per scan (buildMS2's notch guard at
    //     ScanCommandQueue.cpp:314 tests `== Multiplexed` only), so the anchor window IS the whole
    //     isolation and the ratio reads everything that was isolated.
    //   - the CROSS-LEVEL case -- an MS3 remaining_precursor sweep under
    //     precursor_selection.precursor_charges == multiplexed -- because stage-0 notches change
    //     WHICH precursors are fragmented, not what the stage-1 window isolates. Hence two
    //     pair-specific checks rather than one "multiplexed anywhere" check.
    auto shareBased = [](ExplorationMetric m) {
      return m == ExplorationMetric::RemainingPrecursor || m == ExplorationMetric::KineticModel;
    };
    if (shareBased(level(2).exploration)
        && targeting_.precursor_charges == ChargeAcquisitionMode::Multiplexed)
      throw std::invalid_argument(
          "precursor_selection.exploration.metric is a share-based metric (\"remaining_precursor\" or "
          "\"kinetic_model\") but precursor_selection.precursor_charges is \"multiplexed\". The precursor "
          "share sums the ANCHOR's isolation window only, so under co-isolation it reports one charge state's "
          "depletion while the same collision energy depletes its siblings at other rates -- a reading of the "
          "anchor decides nothing about the rest. Set precursor_charges to \"single\" or \"separate\", or "
          "pick a different exploration metric (ADR-0044 decision 4, ADR-0048).");

    // ADR-0059 decision 3. Every notch of a multiplexed scan fires into ONE fill, so what decides that
    // scan is the combined purity of all its windows -- a quantity that is not defined. Ranking notches
    // by their own purity would mean something else under the same name.
    if (targeting_.charge_selection == ChargeSelection::Purity
        && targeting_.precursor_charges == ChargeAcquisitionMode::Multiplexed)
      throw std::invalid_argument(
          "precursor_selection.charge_selection is \"purity\" but precursor_selection.precursor_charges is "
          "\"multiplexed\". Every notch of a multiplexed scan shares one fill, so ranking notches by their own "
          "isolation purity does not rank what the scan transmits. Use \"snr\", \"qscore\" or \"intensity\", or "
          "acquire \"single\" / \"separate\" (ADR-0059).");

    // Guarded on `mode` for the reason spelled out at the level-3 arm above: levels_[3].exploration
    // outlives characterization.mode == "off" (applyCharacterizationMode_ resets only `selection`),
    // and under "off" no MS3 pre-scan is ever emitted, so there is no sweep for a multiplexed fragment
    // isolation to mislead (ADR-0013).
    if (characterization_.mode != CharacterizationMode::Off
        && shareBased(level(3).exploration)
        && characterization_.fragment_charges == ChargeAcquisitionMode::Multiplexed)
      throw std::invalid_argument(
          "identification.characterization.exploration.metric is a share-based metric (\"remaining_precursor\" or "
          "\"kinetic_model\") but identification.characterization.fragment_charges is \"multiplexed\". The precursor share "
          "sums the ANCHOR's isolation window only, so under co-isolation it reports one charge state's "
          "depletion while the same collision energy depletes its siblings at other rates -- a reading of the "
          "anchor decides nothing about the rest. Set fragment_charges to \"single\" or \"separate\", or "
          "pick a different exploration metric (ADR-0044 decision 4, ADR-0048).");

    // Re-keyed onto `mode`. It used to fire off the UPSTREAM gate (any level >= 2 selecting), which
    // is why 17 test configs that run no MS3 at all had to carry a placeholder "SEQUENCE": their
    // ms2.selection defaulted to intensity and nothing downstream ever read the sequence. Now the
    // requirement tracks the thing that actually consumes it, and those 17 placeholders are blanked --
    // an empty sequence is the honest encoding of "no protein was supplied", and a non-empty one is
    // load-bearing rather than decorative.
    // ADR-0061 made "MS3 with no sequence" unrepresentable: the characterization block lives inside
    // identification, whose reference (fasta XOR sequence) is refused empty at parse. Kept as an invariant.
    if (characterization_.mode != CharacterizationMode::Off && !identification_.enabled())
      throw std::invalid_argument(
          "identification.characterization is set but identification has no reference. "
          "MS3 characterization matches fragments against the protein the reference search chose.");


    // The converse of "mode: off does not forbid ms_settings.ms3" -- and the direction that
    // segfaults. Exploration::initiateNextLevel reads next_cfg.scans[0] unguarded, so MS3 being
    // reachable with no level-3 scan config is an OOB read, not a no-op.
    if (characterization_.mode != CharacterizationMode::Off && level(3).scans.empty())
      throw std::invalid_argument(
          "identification.characterization.mode is \"" +
          std::string(characterizationModeName(characterization_.mode))
          + "\" but ms_settings.ms3 is not defined. An MS3 scan config is required to build the "
            "MS3 command into.");

    // MS2 needs somewhere to dispatch into whenever MS1 selects at all.
    if (level(1).selection != SelectionMetric::None && level(2).scans.empty())
      throw std::invalid_argument(
          "precursor_selection.rank_by is not \"none\" but ms_settings.ms2 is not defined.");

    // Validate that each exploration activation type has its required sweep range
    for (const auto& [lvl, cfg] : levels_)
    {
      if (cfg.exploration == ExplorationMetric::None) continue;

      // If activations is empty, default to base scan config activation
      std::vector<std::string> acts = cfg.activations;
      if (acts.empty() && !cfg.scans.empty())
        acts.push_back(cfg.scans[0].activation);

      // Step guards. These were validated on NEITHER side, and a non-positive step is not a
      // no-op: Exploration.cpp's `for (ce = ce_min; ce <= ce_max + 1e-9; ce += ce_step)` never
      // advances, so it spins forever INSIDE processScan -- on the C# TPL ActionBlock thread, with
      // the instrument still waiting for commands. A hang, not an error.
      const std::string sect = (lvl == 2 ? "precursor_selection" : "identification.characterization");
      if (cfg.ce_step <= 0.0)
        throw std::invalid_argument(
            sect + ".exploration.ce_step must be > 0; got " + std::to_string(cfg.ce_step)
            + ". A non-positive step never terminates the sweep loop.");
      if (cfg.rt_max > cfg.rt_min && cfg.rt_step <= 0.0)
        throw std::invalid_argument(
            sect + ".exploration.reaction_time_step must be > 0 when a reaction-time range is set; got "
            + std::to_string(cfg.rt_step) + ". A non-positive step never terminates the sweep loop.");

      // ADR-0047. The Kinetic Model is a one-dimensional model of collision energy and one k2 feeds one
      // pool, so a kinetic_model sweep names exactly one activation, and that activation must be CE-ONLY
      // (HCD, CID): an ETD sweep varies reaction time and has no CE axis to fit, and an EThcD sweep has
      // BOTH axes -- validate requires a reaction-time range for it, buildVariants_ then emits the CE x RT
      // cross product (duplicate CEs at different reaction times, which the Gompertz does not model) and
      // the follow-up would carry a reaction time nobody decided. (Plan-level constraints, not grilled;
      // lifting them later is additive and needs an ADR for the second axis.)
      if (cfg.exploration == ExplorationMetric::KineticModel)
      {
        if (acts.size() != 1)
          throw std::invalid_argument(
              sect + ".exploration.metric is \"kinetic_model\" but " + std::to_string(acts.size())
              + " activations are swept. One k2 feeds one pool, so a kinetic sweep names exactly one activation; "
                "author one exploration block per activation instead (ADR-0047).");
        if (!needsCollisionEnergy(acts[0]) || needsReactionTime(acts[0]))
          throw std::invalid_argument(
              sect + ".exploration.metric is \"kinetic_model\" but the swept activation '" + acts[0]
              + "' is not a collision-energy-only activation (HCD or CID). The model is one-dimensional in collision "
                "energy: an ETD-family sweep varies reaction time, which it cannot fit, and EThcD would sweep both axes "
                "and leave the follow-up's reaction time undecided (ADR-0047).");
        for (const auto& [a, v] : cfg.kinetic_k2)
          if (std::find(acts.begin(), acts.end(), a) == acts.end())
            EventLine(EventLevel::Warn) << "[CONFIG-WARN] " << sect << ".exploration.kinetic_model.k2." << a
                      << " names an activation this level does not sweep; the entry is inert, not invalid.";
      }

      for (const auto& act : acts)
      {
        bool needs_ce = needsCollisionEnergy(act);
        bool needs_rt = needsReactionTime(act);

        // ADR-0047 decision 6: k2 is never defaulted.
        if (cfg.exploration == ExplorationMetric::KineticModel && cfg.kinetic_k2.find(act) == cfg.kinetic_k2.end())
          throw std::invalid_argument(
              sect + ".exploration.kinetic_model.k2 has no entry for the swept activation '" + act + "' at level "
              + std::to_string(lvl) + ". k2 is never defaulted; author it, e.g. {\"k2\": {\"" + act
              + "\": 0.0388}} (ADR-0047 decision 6).");

        if (needs_ce && cfg.ce_max <= cfg.ce_min)
          throw std::invalid_argument(
              "Exploration activation '" + act + "' at level " + std::to_string(lvl) +
              " requires ce_min < ce_max for CE sweep.");

        if (needs_rt && cfg.rt_max <= cfg.rt_min)
          throw std::invalid_argument(
              "Exploration activation '" + act + "' at level " + std::to_string(lvl) +
              " requires rt_min < rt_max for RT sweep.");

        // The sweep GRID is authored, not floored (ADR-0029). Exploration raises only its own
        // synthesized baseline to MIN_REACTION_TIME_MS, so a grid that starts below the floor would
        // put a scan the instrument REJECTS into every sweep -- and, because the baseline would no
        // longer coincide with the grid's first point, would also resurrect the duplicate reference
        // scan the suppression rule exists to remove. One wrong scan per group, visible only on the
        // hardware. Reject it at load instead, and name the value that works.
        //
        // Gated on needs_rt: a CE-only sweep leaves reaction_time_min at its 0 default and must not
        // be rejected for it, which is every committed config except the ETD one.
        if (needs_rt && cfg.rt_min < MIN_REACTION_TIME_MS)
          throw std::invalid_argument(
              sect + ".exploration.reaction_time_min must be >= 0.03 when an ETD-family activation "
              "is swept ('" + act + "' at level " + std::to_string(lvl) + "); got "
              + std::to_string(cfg.rt_min) + ". The instrument rejects a reaction time of 0 -- use "
              "0.03 for a near-zero sweep point.");
      }
    }
  }

  const MSLevelConfig& Config::level(int msn_level) const
  {
    auto it = levels_.find(msn_level);
    return (it != levels_.end()) ? it->second : default_level_;
  }

  bool Config::hasExploration(int msn_level) const
  {
    auto it = levels_.find(msn_level);
    if (it == levels_.end()) return false;
    return it->second.exploration != ExplorationMetric::None;
  }

  DoubleList Config::toleranceList() const
  {
    DoubleList tol;
    for (const auto& [lvl, cfg] : levels_)
      tol.push_back(cfg.tolerance_ppm);
    return tol;
  }

  DoubleList Config::explorationToleranceList() const
  {
    DoubleList tol;
    for (const auto& [lvl, cfg] : levels_)
      tol.push_back(cfg.exploration_tolerance_ppm);
    return tol;
  }

} // namespace OpenMS
