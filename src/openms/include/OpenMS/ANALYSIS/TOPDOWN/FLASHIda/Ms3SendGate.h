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
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessGate.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessModel.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommand.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/YieldGateSettings.h>

#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <mutex>
#include <string>
#include <vector>

namespace OpenMS
{
  /**
    @brief What a gated MS3 was planned with (ADR-0082 d.3): registered per scan id in ScanCommandQueue's side map when
    the MS3 is planned, read by the drain when the MS3 reaches the head of the queue.
  */
  struct OPENMS_DLLAPI Ms3GatePlan
  {
    std::array<double, kW8RawCount> raw{};      ///< the 29 plan-time raw values (witnessPlanRaw); NaN = missing
    uint64_t plan_ts = 0;                        ///< EngineClock ms when the MS3 was planned
    uint64_t ms1_resolved_at_plan = 0;           ///< the gate's MS1 counter at planning (every MS1 kind)
    Ms1Buffer::KindRef kind;                     ///< the survey kind the send-time peak features read, fixed at planning
    double mass = std::numeric_limits<double>::quiet_NaN();   ///< the precursor mass (stage 0 of mono_mass as logged)
    int precursor_id = 0;                        ///< the unit without per_proteoform
    std::string parent_id;                       ///< the parent MS2's tracking id (plan_pos counts per parent)
    std::string survey_id;                       ///< the survey the parent MS2 was picked from
    std::string last_ms1_id;                     ///< the MS1 x_ms1_plan read
    uint64_t last_ms1_ts = 0;
    std::string ms3_proteoform;                  ///< the target fragment's ProForma, as scan_commands.tsv prints it
    int sweep_group_id = 0;                      ///< the CE sweep (Exploration group) the MS3 is a variant of; 0 = none
    int variant = -1;                            ///< its position in the sweep's push order; -1 = a single MS3
    int plan_pos = 0;                            ///< queue-owned: assigned at registration
    // Queue-owned, set when the sweep's first variant was sent: the later variants follow it.
    bool sweep_head_sent = false;
    double sweep_threshold = std::numeric_limits<double>::quiet_NaN();
    int sweep_sent_before = 0;
  };

  /// What the gate computes for one MS3 at its dequeue: the 12 send-time inputs, the 42 model inputs, W and the buffer
  /// selection the peak features read.
  struct OPENMS_DLLAPI Ms3GateEvaluation
  {
    uint64_t send_ts = 0;                        ///< EngineClock ms at the dequeue
    int64_t eval_us = 0;                         ///< the evaluation's duration (logged, never enforced)
    std::array<double, kW8PeakInputCount> pk3{};  ///< the eight peak features at send, 64-bit
    std::array<double, kW8QueueInputCount> queue{};   ///< wait_s, plan_pos, surveys_since_plan, since_last_survey_s
    std::array<float, kWitnessInputCount> x{};    ///< the 42 model inputs
    double w_static = std::numeric_limits<double>::quiet_NaN();
    double d = 0.0;                               ///< the live logit offset (0 in this push)
    double w_live = std::numeric_limits<double>::quiet_NaN();
    std::string missing_inputs;                   ///< the names of the inputs that went into the trees missing, ','-joined
    // The send buffer selection.
    uint64_t buffer_surveys = 0, buffer_centroids = 0;
    uint64_t buffer_first_resolve_ts = 0, buffer_last_resolve_ts = 0;
    std::string buffer_last_survey_id;
    uint64_t ms1_resolved_at_send = 0;
    uint64_t last_ms1_ts_at_send = 0;             ///< 0 = no MS1 resolved yet
  };

  /// The decision of the threshold list (ADR-0082 d.4) for one MS3.
  enum class Ms3SendDecision
  {
    Sent,
    BelowThreshold,
    MaxSentReached,
    WNotFinite
  };
  /// sent | below_threshold | max_sent_reached | w_not_finite
  OPENMS_DLLAPI const char* ms3SendDecisionName(Ms3SendDecision d);

  /// One ms3_gate.tsv row: a gate decision at an MS3's dequeue (every variant of a sweep), handed by the queue to the
  /// drain, which writes it outside queue_mutex_.
  struct OPENMS_DLLAPI Ms3GateRecord
  {
    ScanCommand cmd{};                           ///< the command as planned (its tracking id is the planned one)
    Ms3GatePlan plan;
    Ms3GateEvaluation eval;
    std::string unit_kind = "precursor";         ///< proteoform (an ADR-0066 registry entry) | precursor (a precursor id)
    int unit = 0;
    int sent_before = 0;                         ///< MS3 the unit sent before this decision
    double threshold = std::numeric_limits<double>::quiet_NaN();   ///< the threshold applied; NaN past the list
    int list_length = 0;
    std::string decision;                        ///< ms3SendDecisionName, or decided_by_sweep_head on a later variant
    bool sent = false;
    std::string model_sha8;
  };

  /**
    @brief The MS3 send gate (ADR-0082): W8's live witness probability of an MS3, decided at its dequeue against its
    unit's threshold list.

    Owned by FLASHIda when the method has a `yield_gate`. Its state -- the MS1 buffer, the last MS1, a monotonic counter of
    resolved MS1 (every kind) and the live offset d -- sits behind its own LEAF mutex: written on the analysis thread
    (onMs1, under analysis_mutex_), read by the analysis thread at planning (planView) and by the drain inside
    ScanCommandQueue::dequeue_, under queue_mutex_ (evaluate). The lock order gains one edge, queue_mutex_ -> this mutex;
    no method takes another lock. The drain never takes analysis_mutex_ for the gate (ADR-0025).
  */
  class OPENMS_DLLAPI Ms3SendGate
  {
  public:
    /// @p model: the W trees (owned by the caller; null only in a test that sets a W of its own). @p cfg: the method's
    /// yield_gate.
    Ms3SendGate(const WitnessModel* model, YieldGateConfig cfg);

    /// An MS1 row was written (any kind: a survey, a Monitor or a Window MS1, any CV): it becomes the last MS1 and counts;
    /// with @p survey (its centroids and kind) it enters the buffer at its resolve_ts. Analysis thread.
    void onMs1(const WitnessLastMs1& last, const BufferedSurvey* survey);

    /// What a plan at @p t reads from the gate's state: the survey kind of @p parent_survey_id (else the last survey at
    /// @p t), the MS1 count, and x_ms1_plan of @p mass in the last MS1 resolved at or before @p t (NaN when none).
    struct PlanView
    {
      Ms1Buffer::KindRef kind;
      uint64_t ms1_resolved = 0;
      double x_ms1_plan = std::numeric_limits<double>::quiet_NaN();
      std::string last_ms1_id;
      uint64_t last_ms1_ts = 0;
    };
    PlanView planView(const std::string& parent_survey_id, double mass, uint64_t t) const;

    /// The 12 send-time inputs of @p plan at @p t_send and the send buffer selection (no W). Takes the gate's mutex.
    Ms3GateEvaluation sendInputs(const Ms3GatePlan& plan, uint64_t t_send) const;

    /// sendInputs at EngineClock::nowMs(), the 42 inputs, W (static), d and W_live of the MS3 @p scan_id. Takes the
    /// gate's mutex; called by the drain under queue_mutex_.
    Ms3GateEvaluation evaluate(const Ms3GatePlan& plan, int scan_id) const;

    /// The threshold list rule (ADR-0082 d.4): the i-th MS3 a unit sends needs W_live >= thresholds[i]; none after
    /// thresholds.size() sent. A W that is not finite refuses.
    static Ms3SendDecision decide(double w_live, const std::vector<double>& thresholds, int sent_before);

    /// W_live of @p w_static at offset @p d: logit W_live = logit W + d, W clipped to [1e-6, 1 - 1e-6] before the logit;
    /// at d = 0 it is W itself.
    static double liveW(double w_static, double d);

    const std::vector<double>& thresholds() const { return cfg_.thresholds; }
    const YieldGateConfig& config() const { return cfg_; }
    /// The live offset d (0 until push 2 adds its update).
    double offset() const;
    /// The model's SHA-256 prefix; empty without a model.
    std::string modelSha8() const { return model_ != nullptr ? model_->sha8() : std::string(); }

  private:
    friend struct FLASHIdaTestAccess;

    Ms3GateEvaluation sendInputsLocked_(const Ms3GatePlan& plan, uint64_t t_send) const;

    const WitnessModel* model_ = nullptr;
    YieldGateConfig cfg_;

    /// The leaf lock of everything below.
    mutable std::mutex mutex_;
    Ms1Buffer buffer_;
    WitnessLastMs1 last_ms1_;
    uint64_t ms1_count_ = 0;
    double d_ = 0.0;

    /// Test only (FLASHIda_TestAccess.h): W of the MS3 @p scan_id in place of the trees' (@p w_static is the trees' W,
    /// NaN without a model). Empty in production.
    std::function<double(int scan_id, double w_static)> w_for_test_;
  };
} // namespace OpenMS
