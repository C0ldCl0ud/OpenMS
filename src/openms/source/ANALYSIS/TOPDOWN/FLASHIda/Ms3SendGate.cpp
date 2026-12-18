// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3SendGate.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EngineClock.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <utility>

namespace OpenMS
{
  const char* ms3SendDecisionName(Ms3SendDecision d)
  {
    switch (d)
    {
      case Ms3SendDecision::Sent: return "sent";
      case Ms3SendDecision::BelowThreshold: return "below_threshold";
      case Ms3SendDecision::MaxSentReached: return "max_sent_reached";
      case Ms3SendDecision::WNotFinite: return "w_not_finite";
    }
    return "?";
  }

  Ms3SendGate::Ms3SendGate(const WitnessModel* model, YieldGateConfig cfg) : model_(model), cfg_(std::move(cfg)) {}

  void Ms3SendGate::onMs1(const WitnessLastMs1& last, const BufferedSurvey* survey)
  {
    std::lock_guard<std::mutex> lock(mutex_);
    last_ms1_ = last;
    ++ms1_count_;
    if (survey != nullptr) buffer_.add(*survey);
  }

  Ms3SendGate::PlanView Ms3SendGate::planView(const std::string& parent_survey_id, double mass, uint64_t t) const
  {
    std::lock_guard<std::mutex> lock(mutex_);
    PlanView v;
    v.kind = buffer_.kindAt(parent_survey_id, t);
    v.ms1_resolved = ms1_count_;
    // x_ms1_plan: the last MS1 row (any kind) resolved at or before t; missing before the first one.
    if (last_ms1_.resolve_ts > 0 && last_ms1_.resolve_ts <= t)
    {
      v.x_ms1_plan = std::isnan(mass) ? std::numeric_limits<double>::quiet_NaN() : witnessMs1Plan(last_ms1_, mass);
      v.last_ms1_id = last_ms1_.tracking_id;
      v.last_ms1_ts = last_ms1_.resolve_ts;
    }
    return v;
  }

  Ms3GateEvaluation Ms3SendGate::sendInputs(const Ms3GatePlan& plan, uint64_t t_send) const
  {
    std::lock_guard<std::mutex> lock(mutex_);
    return sendInputsLocked_(plan, t_send);
  }

  Ms3GateEvaluation Ms3SendGate::sendInputsLocked_(const Ms3GatePlan& plan, uint64_t t_send) const
  {
    Ms3GateEvaluation e;
    e.send_ts = t_send;
    // The eight peak features of the precursor over the surveys of the kind fixed at planning in [t_send - 180 s, t_send].
    const Ms1Buffer::Selection sel = buffer_.selectKind(plan.kind, t_send);
    e.buffer_surveys = sel.surveys.size();
    e.buffer_centroids = sel.centroids;
    if (!sel.surveys.empty())
    {
      e.buffer_first_resolve_ts = sel.surveys.front()->resolve_ts;
      e.buffer_last_resolve_ts = sel.surveys.back()->resolve_ts;
      e.buffer_last_survey_id = sel.surveys.back()->tracking_id;
    }
    e.pk3 = std::isnan(plan.mass) ? PeakFeatures{180.0, 180.0, 180.0, static_cast<double>(sel.surveys.size()), 0.0, 0.0, 0.0, 0.0}
                                  : planPeakFeatures(sel, plan.mass, t_send);
    // The four queue inputs (db27's definitions): the wait, the planning position, the MS1 (every kind) resolved since
    // the plan, and the time since the newest MS1 (NaN before the first).
    e.ms1_resolved_at_send = ms1_count_;
    e.last_ms1_ts_at_send = ms1_count_ > 0 ? last_ms1_.resolve_ts : 0;
    e.queue[kW8WaitS] = (static_cast<double>(t_send) - static_cast<double>(plan.plan_ts)) / 1000.0;
    e.queue[kW8PlanPos] = static_cast<double>(plan.plan_pos);
    e.queue[kW8SurveysSincePlan] = static_cast<double>(ms1_count_ - std::min(ms1_count_, plan.ms1_resolved_at_plan));
    e.queue[kW8SinceLastSurveyS] = ms1_count_ > 0
                                       ? (static_cast<double>(t_send) - static_cast<double>(last_ms1_.resolve_ts)) / 1000.0
                                       : std::numeric_limits<double>::quiet_NaN();
    return e;
  }

  Ms3GateEvaluation Ms3SendGate::evaluate(const Ms3GatePlan& plan, int scan_id) const
  {
    const auto start = std::chrono::steady_clock::now();
    std::lock_guard<std::mutex> lock(mutex_);
    Ms3GateEvaluation e = sendInputsLocked_(plan, EngineClock::nowMs());
    e.x = w8ModelInputs(plan.raw, e.pk3, e.queue);
    for (int i = 0; i < kWitnessInputCount; ++i)
    {
      if (!std::isnan(e.x[static_cast<size_t>(i)])) continue;
      if (!e.missing_inputs.empty()) e.missing_inputs += ',';
      e.missing_inputs += w8InputName(i);
    }
    e.w_static = model_ != nullptr ? model_->w(e.x) : std::numeric_limits<double>::quiet_NaN();
    if (w_for_test_) e.w_static = w_for_test_(scan_id, e.w_static);
    e.d = d_;
    e.w_live = liveW(e.w_static, e.d);
    e.eval_us = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now() - start).count();
    return e;
  }

  Ms3SendDecision Ms3SendGate::decide(double w_live, const std::vector<double>& thresholds, int sent_before)
  {
    if (sent_before < 0 || static_cast<size_t>(sent_before) >= thresholds.size()) return Ms3SendDecision::MaxSentReached;
    if (!std::isfinite(w_live)) return Ms3SendDecision::WNotFinite;
    return w_live >= thresholds[static_cast<size_t>(sent_before)] ? Ms3SendDecision::Sent : Ms3SendDecision::BelowThreshold;
  }

  double Ms3SendGate::liveW(double w_static, double d)
  {
    if (d == 0.0 || !std::isfinite(w_static)) return w_static;
    const double w = std::min(std::max(w_static, 1e-6), 1.0 - 1e-6);
    const double z = std::log(w / (1.0 - w)) + d;
    return 1.0 / (1.0 + std::exp(-z));
  }

  double Ms3SendGate::offsetStep(double& d, double& precision, double w_static, double y)
  {
    // offset_w8.py replay(): x = logit(W clipped), q at the CURRENT d, one Laplace step.
    const double w = std::min(std::max(w_static, 1e-6), 1.0 - 1e-6);
    const double x = std::log(w / (1.0 - w));
    const double q = 1.0 / (1.0 + std::exp(-(x + d)));
    precision += q * (1.0 - q);
    d += (y - q) / precision;
    return q;
  }

  void Ms3SendGate::onSent(int scan_id, double w_static, int sweep_group_id)
  {
    if (!cfg_.live_calibration || !std::isfinite(w_static)) return;   // d stays 0; a W not finite feeds nothing
    std::lock_guard<std::mutex> lock(mutex_);
    if (pending_.emplace(scan_id, PendingOutcome{w_static, sweep_group_id, 0}).second)
    {
      pending_order_.push_back(scan_id);
      while (pending_order_.size() > kMaxPendingOutcomes)
      {
        pending_.erase(pending_order_.front());
        pending_order_.pop_front();
      }
    }
  }

  void Ms3SendGate::onVariantArrived(int scan_id)
  {
    std::lock_guard<std::mutex> lock(mutex_);
    const auto it = pending_.find(scan_id);
    if (it != pending_.end() && it->second.arrived == 0) it->second.arrived = ++arrival_seq_;
  }

  Ms3OffsetUpdate Ms3SendGate::feedLocked_(int scan_id, double w_static, bool y)
  {
    Ms3OffsetUpdate u;
    u.scan_id = scan_id;
    u.y = y ? 1 : 0;
    u.w_static = w_static;
    u.q = offsetStep(d_, precision_, w_static, static_cast<double>(u.y));
    u.d = d_;
    u.n = ++outcomes_;
    return u;
  }

  std::optional<Ms3OffsetUpdate> Ms3SendGate::onOutcome(int scan_id, bool y)
  {
    std::lock_guard<std::mutex> lock(mutex_);
    const auto it = pending_.find(scan_id);
    if (it == pending_.end()) return std::nullopt;   // not sent through the gate, or live_calibration off
    const double w = it->second.w_static;
    pending_.erase(it);   // its pending_order_ entry is skipped when it reaches the front
    return feedLocked_(scan_id, w, y);
  }

  std::vector<Ms3OffsetUpdate> Ms3SendGate::onSweepComplete(int sweep_group_id, const std::function<bool(int)>& y_of)
  {
    std::vector<Ms3OffsetUpdate> out;
    if (sweep_group_id <= 0) return out;
    std::lock_guard<std::mutex> lock(mutex_);
    // The group's sent variants: the arrived ones in arrival order (a variant that never arrived is lost, feeds nothing).
    std::vector<std::pair<uint64_t, std::pair<int, double>>> arrived;   // (arrival sequence, (scan id, W))
    for (auto it = pending_.begin(); it != pending_.end();)
    {
      if (it->second.sweep_group_id != sweep_group_id)
      {
        ++it;
        continue;
      }
      if (it->second.arrived > 0) arrived.push_back({it->second.arrived, {it->first, it->second.w_static}});
      it = pending_.erase(it);
    }
    std::sort(arrived.begin(), arrived.end());
    for (const auto& a : arrived) out.push_back(feedLocked_(a.second.first, a.second.second, y_of(a.second.first)));
    return out;
  }

  double Ms3SendGate::offset() const
  {
    std::lock_guard<std::mutex> lock(mutex_);
    return d_;
  }

  size_t Ms3SendGate::pendingOutcomes() const
  {
    std::lock_guard<std::mutex> lock(mutex_);
    return pending_.size();
  }
} // namespace OpenMS
