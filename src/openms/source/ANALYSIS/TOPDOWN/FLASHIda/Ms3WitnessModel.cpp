// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessModel.h>

#include <OpenMS/SYSTEM/File.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Sha256.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <nlohmann/json.hpp>

namespace OpenMS
{
  namespace
  {
    /// log10(max(v, 1)) of the logged 64-bit value, rounded to 32 bits (db27's log inputs); NaN stays NaN.
    float log10Floor1(double v)
    {
      if (std::isnan(v)) return std::numeric_limits<float>::quiet_NaN();
      return toFloat32(std::log10(std::max(v, 1.0)));
    }

    [[noreturn]] void refuse(const std::string& origin, const std::string& what)
    {
      throw std::invalid_argument("FLASHIda: the W model " + origin + " is not usable: " + what
                                  + " (ADR-0082; share/OpenMS/FLASHIDA/ms3_w_gate.json is a byte copy of W8, k160_W8.json).");
    }

    /// The member @p key of the object @p j; refuses when @p j is not an object or has no such member.
    const nlohmann::json& child(const nlohmann::json& j, const char* key, const std::string& origin)
    {
      if (!j.is_object() || !j.contains(key)) refuse(origin, std::string("no ") + key);
      return j.at(key);
    }

    /// An integer the XGBoost JSON writes as a decimal string ("36").
    long stringInt(const nlohmann::json& j, const std::string& origin, const char* what)
    {
      if (!j.is_string()) refuse(origin, std::string(what) + " is not a string");
      const std::string s = j.get<std::string>();
      long v = 0;
      bool ok = false;
      try
      {
        size_t used = 0;
        v = std::stol(s, &used);
        ok = (used == s.size());
      }
      catch (const std::exception&)
      {
        ok = false;
      }
      if (!ok) refuse(origin, std::string(what) + " is not an integer: " + s);
      return v;
    }
  } // namespace

  float toFloat32(double v)
  {
    if (std::isnan(v)) return std::numeric_limits<float>::quiet_NaN();
    if (std::fabs(v) > static_cast<double>(std::numeric_limits<float>::max()))
    {
      // Round-to-nearest still maps values just past FLT_MAX (below the halfway point to 2^128) onto FLT_MAX; anything
      // beyond overflows, as struct.pack('<f') does in w_gate.py. No input of the fit comes near.
      const double halfway = static_cast<double>(std::numeric_limits<float>::max())
                             + std::ldexp(1.0, std::numeric_limits<float>::max_exponent - std::numeric_limits<float>::digits - 1);
      if (std::fabs(v) < halfway) return v < 0 ? -std::numeric_limits<float>::max() : std::numeric_limits<float>::max();
      return v < 0 ? -std::numeric_limits<float>::infinity() : std::numeric_limits<float>::infinity();
    }
    return static_cast<float>(v);
  }

  namespace
  {
    // k160_W8_spec.json "inputs", in model order.
    const char* const kW8InputNames[kWitnessInputCount] = {
        "frag_N", "z_ms2", "z_ms3", "z_ms3_per_res", "ce1", "cid3", "log10_intensity", "L", "id_score", "iso_cos", "qscore", "snr",
        "has_shift", "mass_ms2", "mass_ms3", "x_prec_intensity", "x_prec_qscore", "x_prec_iso_cos", "x_prec_snr", "x_ms1_plan",
        "x_charge_snr", "x_charge_cos", "x_charge_score", "x_ppm_error", "x_ms2_mass_count", "x_ms2_tic_coverage",
        "x_ms2_precursor_share", "x_ms2_fragment_count", "x_ms2_tag_count", "x_ms2_ions", "pk3_since_start@send",
        "pk3_since_apex@send", "pk3_since_last@send", "pk3_missed@send", "pk3_rel_max@send", "pk3_log_max@send",
        "pk3_trend@send", "pk3_n_seen@send", "wait_s", "plan_pos", "surveys_since_plan", "since_last_survey_s"};
    const char* const kW8RawNames[kW8RawCount] = {
        "frag_N", "z_ms2", "z_ms3", "ce1", "cid3", "intensity", "L", "id_score", "iso_cos", "qscore", "snr", "has_shift", "mass_ms2",
        "mass_ms3", "x_prec_intensity", "x_prec_qscore", "x_prec_iso_cos", "x_prec_snr", "x_ms1_plan", "x_charge_snr", "x_charge_cos",
        "x_charge_score", "x_ppm_error", "x_ms2_mass_count", "x_ms2_tic_coverage", "x_ms2_precursor_share", "x_ms2_fragment_count",
        "x_ms2_tag_count", "x_ms2_ions"};
  } // namespace

  const char* w8InputName(int index) { return (index >= 0 && index < kWitnessInputCount) ? kW8InputNames[index] : "?"; }
  const char* w8RawName(int index) { return (index >= 0 && index < kW8RawCount) ? kW8RawNames[index] : "?"; }

  std::array<float, kWitnessInputCount> w8ModelInputs(const std::array<double, kW8RawCount>& raw,
                                                      const std::array<double, kW8PeakInputCount>& pk3,
                                                      const std::array<double, kW8QueueInputCount>& queue)
  {
    std::array<float, kWitnessInputCount> x{};
    const double z3 = raw[kW8ZMs3];
    const double L = raw[kW8L];
    x[0] = toFloat32(raw[kW8FragN]);
    x[1] = toFloat32(raw[kW8ZMs2]);
    x[2] = toFloat32(z3);
    x[3] = (!std::isnan(L) && L != 0.0) ? toFloat32(z3 / L) : std::numeric_limits<float>::quiet_NaN();   // 64 bits, then 32
    x[4] = toFloat32(raw[kW8Ce1]);
    x[5] = toFloat32(raw[kW8Cid3]);
    x[6] = log10Floor1(raw[kW8Intensity]);
    x[7] = toFloat32(L);
    // Raw slots kW8IdScore .. kW8Ms2Ions are model columns 8 .. 29, in the same order. db27: the log10 of the logged
    // 64-bit value, then float32 (package 17 rounded to 32 bits first; W8 was fitted on db27).
    for (int r = kW8IdScore; r < kW8RawCount; ++r)
    {
      const bool log10_input = (r == kW8IdScore || r == kW8PrecIntensity || r == kW8Ms1Plan || r == kW8Ms2MassCount);
      x[static_cast<size_t>(r + 1)] = log10_input ? log10Floor1(raw[static_cast<size_t>(r)]) : toFloat32(raw[static_cast<size_t>(r)]);
    }
    for (size_t k = 0; k < static_cast<size_t>(kW8PeakInputCount); ++k) x[kW8PlanInputCount + k] = toFloat32(pk3[k]);
    for (size_t k = 0; k < static_cast<size_t>(kW8QueueInputCount); ++k)
      x[kW8PlanInputCount + kW8PeakInputCount + k] = toFloat32(queue[k]);
    return x;
  }

  WitnessModel WitnessModel::loadShipped()
  {
    std::string path;
    try
    {
      path = File::find("FLASHIDA/ms3_w_gate.json");
    }
    catch (const std::exception&)
    {
      refuse("FLASHIDA/ms3_w_gate.json", "not found under OPENMS_DATA_PATH (" + File::getOpenMSDataPath() + ")");
    }
    std::ifstream in(path, std::ios::binary);
    if (!in) refuse(path, "the file cannot be opened");
    std::ostringstream buf;
    buf << in.rdbuf();
    return parseChecked(buf.str(), path);
  }

  WitnessModel WitnessModel::parseChecked(const std::string& bytes, const std::string& origin)
  {
    WitnessModel m = parse(bytes, origin, kWitnessInputCount);
    if (m.sha256() != kWitnessModelSha256)
      refuse(origin, "its SHA-256 is " + m.sha256() + ", not " + std::string(kWitnessModelSha256)
                         + " (W8, k160_W8.json)");
    return m;
  }

  WitnessModel WitnessModel::load(const std::string& path) { return load(path, kWitnessInputCount); }

  WitnessModel WitnessModel::load(const std::string& path, int num_features)
  {
    std::ifstream in(path, std::ios::binary);
    if (!in) refuse(path, "the file cannot be opened");
    std::ostringstream buf;
    buf << in.rdbuf();
    return parse(buf.str(), path, num_features);
  }

  WitnessModel WitnessModel::parse(const std::string& bytes, const std::string& origin, int num_features)
  {
    nlohmann::json j;
    try
    {
      j = nlohmann::json::parse(bytes);
    }
    catch (const std::exception& e)
    {
      refuse(origin, std::string("not JSON: ") + e.what());
    }
    const nlohmann::json& learner = child(j, "learner", origin);

    // The structure checks; the shipped loader also checks the file's SHA-256 (ADR-0082).
    const nlohmann::json& objective_name = child(child(learner, "objective", origin), "name", origin);
    if (!objective_name.is_string() || objective_name.get<std::string>() != "binary:logistic")
      refuse(origin, "the objective is not binary:logistic");
    const nlohmann::json& lmp = child(learner, "learner_model_param", origin);
    if (stringInt(child(lmp, "num_feature", origin), origin, "num_feature") != num_features)
      refuse(origin, "num_feature is not " + std::to_string(num_features));
    const nlohmann::json& base_json = child(lmp, "base_score", origin);
    if (!base_json.is_string()) refuse(origin, "base_score is not a string");
    std::string base_text = base_json.get<std::string>();   // "[4.1593963E-1]" in XGBoost 3
    base_text.erase(std::remove(base_text.begin(), base_text.end(), '['), base_text.end());
    base_text.erase(std::remove(base_text.begin(), base_text.end(), ']'), base_text.end());
    double base = 0.0;
    try
    {
      base = std::stod(base_text);
    }
    catch (const std::exception&)
    {
      refuse(origin, "base_score is not a number: " + base_text);
    }
    if (!(base > 0.0 && base < 1.0)) refuse(origin, "base_score is not in (0, 1)");
    // Feature names, when the file carries them, must be W8's inputs in model order (k160_W8.json carries none).
    if (learner.contains("feature_names") && learner.at("feature_names").is_array() && !learner.at("feature_names").empty())
    {
      const nlohmann::json& names = learner.at("feature_names");
      if (static_cast<int>(names.size()) != num_features) refuse(origin, "feature_names does not hold " + std::to_string(num_features) + " names");
      if (num_features == kWitnessInputCount)
        for (int i = 0; i < num_features; ++i)
          if (!names[static_cast<size_t>(i)].is_string() || names[static_cast<size_t>(i)].get<std::string>() != w8InputName(i))
            refuse(origin, "feature name " + std::to_string(i) + " is not " + w8InputName(i));
    }

    const nlohmann::json& booster = child(learner, "gradient_booster", origin);
    const nlohmann::json& booster_name = child(booster, "name", origin);
    if (!booster_name.is_string() || booster_name.get<std::string>() != "gbtree") refuse(origin, "the booster is not gbtree");
    const nlohmann::json& model = child(booster, "model", origin);
    const nlohmann::json& trees = child(model, "trees", origin);
    if (!trees.is_array()) refuse(origin, "trees is not an array");
    const long num_trees = stringInt(child(child(model, "gbtree_model_param", origin), "num_trees", origin), origin, "num_trees");
    if (num_trees != static_cast<long>(trees.size()) || trees.empty())
      refuse(origin, "num_trees " + std::to_string(num_trees) + " does not match the " + std::to_string(trees.size())
                         + " trees in the file");

    WitnessModel m;
    m.origin_ = origin;
    m.num_features_ = num_features;
    // XGBoost's base margin in float32: -log(1 / b - 1), b the base score rounded to 32 bits.
    {
      const float b = toFloat32(base);
      m.base_margin_ = toFloat32(-std::log(static_cast<double>(toFloat32(static_cast<double>(toFloat32(1.0 / static_cast<double>(b))) - 1.0))));
    }
    m.trees_.reserve(trees.size());
    for (size_t t = 0; t < trees.size(); ++t)
    {
      const nlohmann::json& tj = trees[t];
      const std::string where = "tree " + std::to_string(t) + ": ";
      if (!tj.is_object()) refuse(origin, where + "not an object");
      if (tj.contains("categories_nodes") && !tj.at("categories_nodes").empty())
        refuse(origin, where + "categorical splits are not supported");
      Tree tr;
      try
      {
        tr.left = tj.at("left_children").get<std::vector<int32_t>>();
        tr.right = tj.at("right_children").get<std::vector<int32_t>>();
        tr.feature = tj.at("split_indices").get<std::vector<int32_t>>();
        tr.default_left = tj.at("default_left").get<std::vector<uint8_t>>();
        // Thresholds and leaf values as 32-bit floats: the file prints each in its shortest decimal form, which reads
        // back to the same float (ENGINE.md section 4).
        for (double c : tj.at("split_conditions").get<std::vector<double>>()) tr.value.push_back(toFloat32(c));
      }
      catch (const std::exception& e)
      {
        refuse(origin, where + "malformed: " + e.what());
      }
      const size_t n = tr.left.size();
      if (n == 0 || tr.right.size() != n || tr.feature.size() != n || tr.value.size() != n || tr.default_left.size() != n)
        refuse(origin, where + "the node arrays differ in length");
      for (size_t i = 0; i < n; ++i)
      {
        const bool leaf = tr.left[i] == -1;
        if (leaf != (tr.right[i] == -1)) refuse(origin, where + "node " + std::to_string(i) + " has one child");
        if (leaf) continue;
        if (tr.left[i] <= static_cast<int32_t>(i) || tr.right[i] <= static_cast<int32_t>(i)
            || tr.left[i] >= static_cast<int32_t>(n) || tr.right[i] >= static_cast<int32_t>(n))
          refuse(origin, where + "node " + std::to_string(i) + " has a child out of order or out of range");
        if (tr.feature[i] < 0 || tr.feature[i] >= num_features)
          refuse(origin, where + "node " + std::to_string(i) + " splits on input " + std::to_string(tr.feature[i])
                             + ", not one of the " + std::to_string(num_features));
      }
      m.trees_.push_back(std::move(tr));
    }

    m.sha256_ = Sha256::hex(bytes);
    m.sha8_ = m.sha256_.substr(0, 8);
    return m;
  }

  float WitnessModel::marginOf(const float* x) const
  {
    // XGBoost's CPU predictor: the base margin, then each tree's leaf in tree order, every sum rounded to float32. A sum
    // of two floats is exact in 64 bits up to one rounding, so rounding the 64-bit sum is the float addition.
    float sum = base_margin_;
    for (const Tree& t : trees_)
    {
      size_t i = 0;
      while (t.left[i] != -1)
      {
        const float v = x[static_cast<size_t>(t.feature[i])];
        if (std::isnan(v))
          i = static_cast<size_t>(t.default_left[i] ? t.left[i] : t.right[i]);
        else
          i = static_cast<size_t>(v < t.value[i] ? t.left[i] : t.right[i]);
      }
      sum = toFloat32(static_cast<double>(sum) + static_cast<double>(t.value[i]));
    }
    return sum;
  }

  double WitnessModel::wOf(const float* x) const
  {
    const float z = marginOf(x);
    const float e = toFloat32(std::exp(-static_cast<double>(z)));
    const float den = toFloat32(static_cast<double>(e) + 1.0);
    return static_cast<double>(toFloat32(1.0 / static_cast<double>(den)));
  }
} // namespace OpenMS
