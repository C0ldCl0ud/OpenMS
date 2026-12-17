// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace OpenMS
{
  /**
    @brief The witness probability W of an MS3 (ADR-0082): the chance that the MS3 shows at least one assigned fragment ion,
    from W8, an XGBoost binary:logistic model of 1,144 trees over 42 inputs (k160_W8.json).

    The trees are read at runtime from share/OpenMS/FLASHIDA/ms3_w_gate.json, a byte copy of k160_W8.json, whose SHA-256
    the shipped loader checks. Every input, split threshold and leaf value is a 32-bit float; a node goes left iff
    input < threshold (strictly), a missing input (NaN) goes where the node's default_left says. The margin is summed as
    XGBoost's CPU predictor sums it: the base margin logit(base_score) in float32, then each tree's leaf added in tree
    order, every sum rounded to float32; W = 1 / (1 + exp(-margin)) in float32. The contract package's level A holds the
    margin exactly and W to within one float32 step (XGBoost's vectorised expf rounds differently on a few rows).
  */

  /// The number of model inputs (columns of the trees) of W8.
  constexpr int kWitnessInputCount = 42;
  /// The SHA-256 of the shipped model file (W8, k160_W8.json).
  constexpr const char* kWitnessModelSha256 = "ac54a0ddd58055bedf4fe301b3379e45bd0feed30abed49b5dad1e716fc8dfc4";

  /// @p v rounded to the nearest 32-bit float; NaN stays NaN, a value past the float range becomes +-infinity.
  OPENMS_DLLAPI float toFloat32(double v);

  /// The 29 plan-time raw values of one MS3, as its logs print them, in the order of W8's inputs 0-29 with z_ms3_per_res
  /// (derived) left out. Slot 0 is frag_N (1 for an a, b or c ion, 0 for x, y or z). NaN = missing.
  enum W8Raw : int
  {
    kW8FragN = 0,
    kW8ZMs2,
    kW8ZMs3,
    kW8Ce1,
    kW8Cid3,
    kW8Intensity,
    kW8L,
    kW8IdScore,
    kW8IsoCos,
    kW8Qscore,
    kW8Snr,
    kW8HasShift,
    kW8MassMs2,
    kW8MassMs3,
    kW8PrecIntensity,
    kW8PrecQscore,
    kW8PrecIsoCos,
    kW8PrecSnr,
    kW8Ms1Plan,
    kW8ChargeSnr,
    kW8ChargeCos,
    kW8ChargeScore,
    kW8PpmError,
    kW8Ms2MassCount,
    kW8Ms2TicCoverage,
    kW8Ms2PrecursorShare,
    kW8Ms2FragmentCount,
    kW8Ms2TagCount,
    kW8Ms2Ions,
    kW8RawCount   ///< 29
  };
  /// Inputs 0-29: known when the MS3 is planned (the 29 raw values with z_ms3_per_res derived).
  constexpr int kW8PlanInputCount = 30;
  /// Inputs 30-37: the eight peak features of the precursor at send; 38-41: the four queue inputs at send.
  constexpr int kW8PeakInputCount = 8;
  constexpr int kW8QueueInputCount = 4;
  /// The queue inputs, in model order (inputs 38-41).
  enum W8Queue : int
  {
    kW8WaitS = 0,          ///< dequeue - enqueue, s
    kW8PlanPos,            ///< position among the parent MS2's characterization MS3, in planning order, 1 = first
    kW8SurveysSincePlan,   ///< MS1 (every kind) resolved after the plan and at or before the dequeue
    kW8SinceLastSurveyS    ///< dequeue - the newest MS1 resolve, s; NaN before the first MS1
  };

  /// W8's name of model input @p index (k160_W8_spec.json "inputs"), "?" out of range. The peak features carry "@send".
  OPENMS_DLLAPI const char* w8InputName(int index);
  /// The name of raw value @p index (frag_N for slot 0), "?" out of range.
  OPENMS_DLLAPI const char* w8RawName(int index);

  /// The 42 model inputs, as db27 builds them (the table W8 was fitted on): frag_N; z_ms3_per_res = z_ms3 / L in 64 bits;
  /// log10_intensity, id_score, x_prec_intensity, x_ms1_plan and x_ms2_mass_count are log10(max(v, 1)) of the logged
  /// 64-bit value; every input rounded to float32 at the end. A missing value stays NaN (missing in the trees).
  OPENMS_DLLAPI std::array<float, kWitnessInputCount> w8ModelInputs(const std::array<double, kW8RawCount>& raw,
                                                                    const std::array<double, kW8PeakInputCount>& peak_features,
                                                                    const std::array<double, kW8QueueInputCount>& queue);

  class OPENMS_DLLAPI WitnessModel
  {
  public:
    /// The shipped model: File::find("FLASHIDA/ms3_w_gate.json") through OPENMS_DATA_PATH, refused unless its SHA-256
    /// is kWitnessModelSha256. Throws std::invalid_argument naming the path and the failed check.
    static WitnessModel loadShipped();

    /// parse(), then the SHA-256 of @p bytes against kWitnessModelSha256 (what loadShipped reads with).
    static WitnessModel parseChecked(const std::string& bytes, const std::string& origin);

    /// Read and check the model file at @p path. Throws std::invalid_argument naming @p path and the failed check.
    static WitnessModel load(const std::string& path);

    /// Check and build a model from the bytes of an XGBoost JSON model file; @p origin names it in an error.
    /// @p num_features: the inputs the file must declare (42 for W8). When the file carries feature names, they must
    /// be W8's input names in model order.
    static WitnessModel parse(const std::string& bytes, const std::string& origin, int num_features = kWitnessInputCount);

    /// Read and check the model file at @p path with @p num_features inputs.
    static WitnessModel load(const std::string& path, int num_features);

    /// The margin (log-odds) for the numFeatures() model inputs at @p x: XGBoost's CPU order in float32.
    float marginOf(const float* x) const;
    /// W for the numFeatures() model inputs at @p x: 1 / (1 + exp(-margin)) in float32.
    double wOf(const float* x) const;
    /// W for W8's 42 inputs (the model must have 42 features).
    double w(const std::array<float, kWitnessInputCount>& x) const { return wOf(x.data()); }

    int numFeatures() const { return num_features_; }
    /// The SHA-256 of the bytes the model was built from, 64 hex digits.
    const std::string& sha256() const { return sha256_; }

    size_t treeCount() const { return trees_.size(); }
    /// The first eight hex digits of the SHA-256 of the bytes the model was built from (ms3_gate.tsv's model_sha8).
    const std::string& sha8() const { return sha8_; }
    /// Where the model came from (its path), for errors.
    const std::string& origin() const { return origin_; }

  private:
    struct Tree
    {
      std::vector<int32_t> left;
      std::vector<int32_t> right;
      std::vector<int32_t> feature;
      std::vector<float> value;          ///< split threshold at an inner node, leaf value at a leaf
      std::vector<uint8_t> default_left;
    };
    std::vector<Tree> trees_;
    float base_margin_ = 0.0f;           ///< -log(1 / b - 1) in float32, b = base_score
    int num_features_ = kWitnessInputCount;
    std::string sha256_;
    std::string sha8_;
    std::string origin_;
  };
} // namespace OpenMS
