// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------
//
// ADR-0082: the MS3 send gate (Ms3SendGate.h, the drain's decision in ScanCommandQueue::dequeue_) against the W8 contract
// package test-data-private/ms3_w_gate_w8 (PRIVATE; build scripts and reference implementations in the package):
//   level A  the trees: the engine's margin on every row of level_a/trees_full.tsv.gz equals XGBoost's CPU margin exactly
//            (float32), W within one float32 step of XGBoost's CPU W (its vectorised expf);
//   level B  the send-time inputs: the eight peak features at each recorded dequeue, from the engine's Ms1Buffer fed the
//            pruned surveys of test-data-private/ms3_w_gate_v17 (and the package's send-window supplement) at their
//            recorded resolve times, and the four queue inputs from the gate's MS1 counter and the queue's plan_pos, against
//            db27's values in level_b/send_inputs.tsv.gz (12,440 MS3 of 14 LC runs);
//   level C  the live offset: the gate's d at every decision of level_c/offset_sequences.tsv.gz (23 runs, both outcome
//            columns), fed through onSent / onOutcome in decision and resolve order, equals k195's d and p_live;
//   level D  the rule: the gate's threshold-list decision on the W_live sequences of level_d/rule_*.tsv.gz reproduces the
//            grid rows of the two operating points (level_d/expected.tsv);
// and the decider's unit cases in the queue (refusal and the next head, the list length, the sweep unit, the governed
// give-back). A missing file FAILS, never skips. Reads (cwd OpenMS/build): ../../test-data-private/ms3_w_gate_w8,
// ../../test-data-private/ms3_w_gate_v17/pruned_surveys, ../share/OpenMS/FLASHIDA/ms3_w_gate.json. Writes nothing.

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/LogCell.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms1Buffer.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3SendGate.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessModel.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>
#include <OpenMS/FORMAT/GzipIfstream.h>

#include "FLASHIda_TestAccess.h"   // the gate's W hook, the queue's gate records

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace OpenMS;

namespace
{
  const std::string kPkg = "../../test-data-private/ms3_w_gate_w8/";
  const std::string kV17 = "../../test-data-private/ms3_w_gate_v17/";
  const double kNaN = std::numeric_limits<double>::quiet_NaN();

  std::string readAll(const std::string& path)
  {
    if (path.size() > 3 && path.compare(path.size() - 3, 3, ".gz") == 0)
    {
      GzipIfstream gz(path.c_str());
      if (!gz.isOpen()) return std::string();
      std::string out;
      std::vector<char> buf(1 << 20);
      while (!gz.streamEnd())
      {
        const size_t n = gz.read(buf.data(), buf.size());
        out.append(buf.data(), n);
        if (n == 0) break;
      }
      return out;
    }
    std::ifstream in(path, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  /// A tab-separated table with a header; CSV-quoted cells (tracking ids that begin with a quote) unquoted.
  struct Table
  {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    std::unordered_map<std::string, size_t> col;

    static Table read(const std::string& path)
    {
      Table t;
      const std::string text = readAll(path);
      size_t pos = 0;
      bool first = true;
      while (pos < text.size())
      {
        size_t eol = text.find('\n', pos);
        if (eol == std::string::npos) eol = text.size();
        std::string line = text.substr(pos, eol - pos);
        pos = eol + 1;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::vector<std::string> cells;
        size_t s = 0;
        while (true)
        {
          const size_t tab = line.find('\t', s);
          cells.push_back(unquoteLogCell(line.substr(s, tab == std::string::npos ? std::string::npos : tab - s)));
          if (tab == std::string::npos) break;
          s = tab + 1;
        }
        if (first)
        {
          t.header = cells;
          for (size_t i = 0; i < cells.size(); ++i) t.col[cells[i]] = i;
          first = false;
        }
        else
          t.rows.push_back(std::move(cells));
      }
      return t;
    }
    bool has(const std::string& name) const { return col.count(name) > 0; }
    const std::string& at(const std::vector<std::string>& r, const std::string& name) const
    {
      static const std::string empty;
      auto it = col.find(name);
      if (it == col.end() || it->second >= r.size()) return empty;
      return r[it->second];
    }
    double num(const std::vector<std::string>& r, const std::string& name) const
    {
      const std::string& c = at(r, name);
      if (c.empty()) return kNaN;
      try
      {
        return std::stod(c);
      }
      catch (const std::exception&)
      {
        return kNaN;
      }
    }
  };

  /// A float32 cell: empty or "nan" is missing.
  float cellF32(const std::string& c)
  {
    if (c.empty() || c == "nan" || c == "NaN") return std::numeric_limits<float>::quiet_NaN();
    return toFloat32(std::stod(c));
  }

  /// a and b equal as 32-bit floats (both NaN counts as equal).
  bool f32Equal(float a, float b)
  {
    if (std::isnan(a) || std::isnan(b)) return std::isnan(a) && std::isnan(b);
    return a == b;
  }

  /// The distance of two float32 values in representable steps (w8_trees.ulp_steps).
  long long ulpSteps(float a, float b)
  {
    int32_t ia, ib;
    std::memcpy(&ia, &a, 4);
    std::memcpy(&ib, &b, 4);
    const long long la = ia >= 0 ? ia : -static_cast<long long>(ia & 0x7FFFFFFF);
    const long long lb = ib >= 0 ? ib : -static_cast<long long>(ib & 0x7FFFFFFF);
    return la > lb ? la - lb : lb - la;
  }

  bool near(double a, double b, double tol)
  {
    if (std::isnan(a) || std::isnan(b)) return std::isnan(a) && std::isnan(b);
    return std::fabs(a - b) <= tol;
  }

  const WitnessModel& model()
  {
    static const WitnessModel m = WitnessModel::load(kPkg + "model/k160_W8.json");
    return m;
  }

  /// The minimal method a standalone ScanCommandQueue reads (no yield gate: the queue reads its thresholds off the gate).
  const char* kMinimalConfig = R"({
  "deconvolution": { "min_charge": 4, "max_charge": 50, "min_mass": 500, "max_mass": 50000, "tol": [10, 10, 10] },
  "faims": { "cv_values": [] },
  "scheduling": { "cycle_time": { "enabled": false }, "scan_timeout": { "enabled": false, "value_ms": 30000 },
                  "agc_interval_seconds": 30 },
  "files": {},
  "precursor_selection": { "rt_window": 180, "targeting": "none", "rank_by": "qscore", "max_precursors": 10 },
  "ms_settings": {
    "ms1": { "analyzer": "Orbitrap", "first_mass": 500, "last_mass": 2000, "resolution": 120000, "agc_target": 800000,
             "max_it": 246 },
    "ms2": { "analyzer": "Orbitrap", "activation": "HCD", "collision_energy": 29, "resolution": 120000 }
  },
  "quantification": { "enabled": false }
}
)";

  /// A gate with no trees: every W comes from @p w (by scan id).
  YieldGateConfig gateConfig(std::vector<double> thresholds)
  {
    YieldGateConfig g;
    g.thresholds = std::move(thresholds);
    return g;
  }

  /// An MS3 command (priority 1) with @p scan_id.
  ScanCommand ms3Cmd(int scan_id)
  {
    ScanCommand c{};
    c.scan_id = scan_id;
    c.msn_level = 3;
    c.priority = 1;
    c.num_stages = 2;
    c.stages[0].charge_state = 12;
    c.stages[0].precursor_mz = 1030.0;
    c.stages[1].charge_state = 4;
    c.stages[1].precursor_mz = 700.0 + scan_id;
    return c;
  }

  /// A plan record of parent @p parent and precursor @p precursor_id, a sweep's variant when @p group > 0.
  Ms3GatePlan planOf(const std::string& parent, int precursor_id, int group = 0, int variant = -1)
  {
    Ms3GatePlan p;
    p.raw.fill(kNaN);
    p.parent_id = parent;
    p.precursor_id = precursor_id;
    p.sweep_group_id = group;
    p.variant = variant;
    return p;
  }

  std::map<int, const Ms3GateRecord*> byId(const std::vector<Ms3GateRecord>& recs)
  {
    std::map<int, const Ms3GateRecord*> m;
    for (const auto& r : recs) m[r.cmd.scan_id] = &r;
    return m;
  }

  // ---- level B: the pruned surveys (ms3_w_gate_v17's loader, with the send-window supplement) ----------------------

  struct SurveyRow
  {
    std::string tracking_id;
    uint64_t resolve_ts = 0;
    SurveyKind kind;
    double ion_current = 0.0;
    uint64_t centroids_full = 0;
    size_t survey_index = 0;
  };

  /// surveys.tsv.gz of the v17 package, by run, in file order.
  std::map<std::string, std::vector<SurveyRow>> loadSurveyRows()
  {
    std::map<std::string, std::vector<SurveyRow>> out;
    const Table s = Table::read(kV17 + "pruned_surveys/surveys.tsv.gz");
    for (const auto& r : s.rows)
    {
      SurveyRow b;
      b.tracking_id = s.at(r, "tracking_id");
      b.resolve_ts = static_cast<uint64_t>(std::stoull(s.at(r, "resolve_ts")));
      b.kind = SurveyKind{s.at(r, "scan_type"), s.at(r, "faims_cv"), s.at(r, "faims_enabled"), s.at(r, "first_mass"), s.at(r, "last_mass")};
      b.ion_current = std::stod(s.at(r, "ion_current"));
      b.centroids_full = static_cast<uint64_t>(std::stoull(s.at(r, "centroids_full")));
      b.survey_index = static_cast<size_t>(std::stoul(s.at(r, "survey_index")));
      out[s.at(r, "run")].push_back(std::move(b));
    }
    return out;
  }

  /// Append the centroids of one file (survey_index, mz, intensity) to the surveys by index.
  void appendCentroids(const std::string& path, std::vector<BufferedSurvey>& by_index)
  {
    const std::string text = readAll(path);
    std::istringstream in(text);
    std::string line;
    std::getline(in, line);   // header
    while (std::getline(in, line))
    {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty()) continue;
      const size_t t1 = line.find('\t'), t2 = line.find('\t', t1 + 1);
      const size_t idx = static_cast<size_t>(std::stoul(line.substr(0, t1)));
      if (idx >= by_index.size()) continue;
      by_index[idx].mz.push_back(std::stod(line.substr(t1 + 1, t2 - t1 - 1)));
      by_index[idx].intensity.push_back(std::stod(line.substr(t2 + 1)));
    }
  }

  /// One run's surveys as the send buffer holds them: v17's pruned centroids together with the package's send-window
  /// supplement (sorted by m/z, stably), the ion current and centroid count of the full scan, in resolve order.
  std::vector<BufferedSurvey> runSurveys(const std::string& run, const std::vector<SurveyRow>& rows)
  {
    size_t n = 0;
    for (const auto& r : rows) n = std::max(n, r.survey_index + 1);
    std::vector<BufferedSurvey> by_index(n);
    for (const auto& r : rows)
    {
      BufferedSurvey& b = by_index[r.survey_index];
      b.tracking_id = r.tracking_id;
      b.resolve_ts = r.resolve_ts;
      b.kind = r.kind;
      b.ion_current = r.ion_current;
      b.centroid_count = r.centroids_full;
    }
    appendCentroids(kV17 + "pruned_surveys/centroids_" + run + ".tsv.gz", by_index);
    appendCentroids(kPkg + "level_b/centroids_send_" + run + ".tsv.gz", by_index);
    for (BufferedSurvey& b : by_index)
    {
      std::vector<size_t> o(b.mz.size());
      for (size_t i = 0; i < o.size(); ++i) o[i] = i;
      std::stable_sort(o.begin(), o.end(), [&b](size_t x, size_t y) { return b.mz[x] < b.mz[y]; });
      std::vector<double> mz(o.size()), it(o.size());
      for (size_t i = 0; i < o.size(); ++i)
      {
        mz[i] = b.mz[o[i]];
        it[i] = b.intensity[o[i]];
      }
      b.mz.swap(mz);
      b.intensity.swap(it);
    }
    std::stable_sort(by_index.begin(), by_index.end(),
                     [](const BufferedSurvey& a, const BufferedSurvey& b) { return a.resolve_ts < b.resolve_ts; });
    return by_index;
  }

  const char* const kPk3[8] = {"pk3_since_start", "pk3_since_apex", "pk3_since_last", "pk3_missed",
                               "pk3_rel_max",     "pk3_log_max",    "pk3_trend",      "pk3_n_seen"};
  const char* const kQueue[4] = {"wait_s", "plan_pos", "surveys_since_plan", "since_last_survey_s"};

  // ---- level D: the threshold-list rule (reference/threshold_list.py) ------------------------------------------------

  struct UnitMs3
  {
    double t_send = 0.0;
    std::string ms3_key;
    double p_live = 0.0;
    std::set<int> ids;   ///< new bonds (coverage) or window ids (ambiguity)
  };
  struct Unit
  {
    std::string run;
    int b0 = 0;
    std::vector<UnitMs3> ms3;
  };

  std::set<int> idSet(const std::string& cell)
  {
    std::set<int> out;
    size_t s = 0;
    while (s <= cell.size())
    {
      const size_t semi = cell.find(';', s);
      const std::string tok = cell.substr(s, semi == std::string::npos ? std::string::npos : semi - s);
      if (!tok.empty()) out.insert(std::stoi(tok));
      if (semi == std::string::npos) break;
      s = semi + 1;
    }
    return out;
  }

  /// The units of a rule table, each in send order ((t_send, ms3_key) ascending).
  std::vector<Unit> loadUnits(const std::string& path, const std::string& ids_column)
  {
    const Table t = Table::read(path);
    std::map<std::pair<std::string, std::string>, size_t> index;
    std::vector<Unit> units;
    for (const auto& r : t.rows)
    {
      const auto key = std::make_pair(t.at(r, "run"), t.at(r, "unit"));
      auto it = index.find(key);
      if (it == index.end())
      {
        it = index.emplace(key, units.size()).first;
        units.emplace_back();
        units.back().run = key.first;
        units.back().b0 = t.has("b0") ? std::stoi(t.at(r, "b0")) : 0;
      }
      UnitMs3 m;
      m.t_send = t.num(r, "t_send");
      m.ms3_key = t.at(r, "ms3_key");
      m.p_live = t.num(r, "p_live");
      m.ids = idSet(t.at(r, ids_column));
      units[it->second].ms3.push_back(std::move(m));
    }
    for (Unit& u : units)
      std::stable_sort(u.ms3.begin(), u.ms3.end(), [](const UnitMs3& a, const UnitMs3& b) {
        if (a.t_send != b.t_send) return a.t_send < b.t_send;
        return a.ms3_key < b.ms3_key;
      });
    return units;
  }

  /// The MS3 of @p u the gate sends with @p thresholds: each offered in send order with the unit's sent count so far.
  std::vector<size_t> gateSends(const Unit& u, const std::vector<double>& thresholds)
  {
    std::vector<size_t> sent;
    for (size_t i = 0; i < u.ms3.size(); ++i)
    {
      const Ms3SendDecision d = Ms3SendGate::decide(u.ms3[i].p_live, thresholds, static_cast<int>(sent.size()));
      if (d == Ms3SendDecision::MaxSentReached) break;
      if (d == Ms3SendDecision::Sent) sent.push_back(i);
    }
    return sent;
  }
} // namespace

START_TEST(FLASHIda_Ms3SendGate, "$Id$")

START_SECTION(model_is_w8_and_its_inputs_are_the_spec)
{
  TEST_STRING_EQUAL(model().sha256(), std::string(kWitnessModelSha256))
  TEST_EQUAL(model().treeCount(), 1144)
  TEST_EQUAL(model().numFeatures(), 42)
  const nlohmann::json spec = nlohmann::json::parse(readAll(kPkg + "model/k160_W8_spec.json"));
  const auto& inputs = spec.at("inputs");
  TEST_EQUAL(inputs.size(), 42)
  int names_off = 0;
  for (size_t i = 0; i < inputs.size(); ++i)
    if (inputs[i].get<std::string>() != w8InputName(static_cast<int>(i))) ++names_off;
  TEST_EQUAL(names_off, 0)
  TEST_EQUAL(spec.at("rounds").get<int>(), 1144)
  // The shipped asset is a byte copy of the package's model.
  const std::string shipped = readAll("../share/OpenMS/FLASHIDA/ms3_w_gate.json");
  TEST_EQUAL(shipped.empty(), false)
  TEST_EQUAL(shipped == readAll(kPkg + "model/k160_W8.json"), true)
}
END_SECTION

// Level A: every row of the 25 runs' MS3 (db27's 42 inputs), the engine's margin against XGBoost's CPU margin, exact as
// float32, and its W within one float32 step of XGBoost's CPU W.
START_SECTION(level_a_trees_equal_xgboost_cpu)
{
  const Table t = Table::read(kPkg + "level_a/trees_full.tsv.gz");
  TEST_EQUAL(t.rows.size(), 24851)
  std::vector<std::string> cols;
  for (int i = 0; i < kWitnessInputCount; ++i) cols.push_back(std::string("x::") + w8InputName(i));
  int missing_cols = 0;
  for (const auto& c : cols) missing_cols += t.has(c) ? 0 : 1;
  TEST_EQUAL(missing_cols, 0)
  ABORT_IF(missing_cols != 0)
  int margin_off = 0, w_off = 0, w_one_step = 0;
  for (const auto& r : t.rows)
  {
    std::array<float, kWitnessInputCount> x{};
    for (int i = 0; i < kWitnessInputCount; ++i) x[static_cast<size_t>(i)] = cellF32(t.at(r, cols[static_cast<size_t>(i)]));
    const float z = model().marginOf(x.data());
    if (!f32Equal(z, cellF32(t.at(r, "margin_static"))))
    {
      if (margin_off < 10)
        std::cout << "[W8] margin off " << t.at(r, "run") << " " << t.at(r, "ms3_key") << ": " << z << " vs " << t.at(r, "margin_static") << std::endl;
      ++margin_off;
    }
    const long long steps = ulpSteps(toFloat32(model().w(x)), cellF32(t.at(r, "w_static")));
    if (steps > 1) ++w_off;
    if (steps == 1) ++w_one_step;
  }
  std::cout << "[W8] level A on " << t.rows.size() << " rows: margins off " << margin_off << ", W more than one float32 step off "
            << w_off << ", W one step off " << w_one_step << " (XGBoost's vectorised expf; the package: 5 of 24,851)" << std::endl;
  TEST_EQUAL(margin_off, 0)
  TEST_EQUAL(w_off, 0)
}
END_SECTION

// Level B: the send-time inputs of all 12,440 recorded MS3 of the 14 LC runs. Per run, the pruned surveys are fed into the
// gate at their recorded resolve times; each MS3 is planned at its recorded enqueue time (the survey kind and the MS1 count
// are fixed then, its plan_pos assigned by the queue in the planner's order -- (enqueue_ts, tracking id)), and sent at its
// recorded dequeue time, where the gate computes its eight peak features and four queue inputs.
START_SECTION(level_b_send_inputs_equal_db27)
{
  const Table t = Table::read(kPkg + "level_b/send_inputs.tsv.gz");
  TEST_EQUAL(t.rows.size(), 12440)
  const auto survey_rows = loadSurveyRows();
  TEST_EQUAL(survey_rows.size(), 14)
  const Config cfg{std::string(kMinimalConfig)};

  std::map<std::string, std::vector<size_t>> by_run;
  for (size_t i = 0; i < t.rows.size(); ++i) by_run[t.at(t.rows[i], "run")].push_back(i);
  int rows_seen = 0, kind_off = 0, descriptor_off = 0, feature_off = 0, queue_off = 0;
  double worst_feature = 0.0;
  std::vector<double> eval_ms;
  for (const auto& [run, idx] : by_run)
  {
    const auto sr = survey_rows.find(run);
    if (sr == survey_rows.end())
    {
      std::cout << "[W8] no surveys for " << run << std::endl;
      kind_off += static_cast<int>(idx.size());
      continue;
    }
    const std::vector<BufferedSurvey> surveys = runSurveys(run, sr->second);
    ScanCommandQueue q(cfg);
    Ms3SendGate gate(nullptr, gateConfig({0.0}));
    q.setSendGate(&gate);

    // Events: a plan at t_plan (in the planner's order: enqueue time, then tracking id), a send at t_send. A plan precedes
    // a send at the same time; every survey resolved at or before an event's time is fed first.
    struct Event
    {
      double t;
      int kind;   // 0 plan, 1 send
      std::string tie;
      size_t row;
    };
    std::vector<Event> ev;
    for (size_t i : idx)
    {
      const auto& r = t.rows[i];
      ev.push_back({t.num(r, "t_plan"), 0, t.at(r, "tracking_id"), i});
      ev.push_back({t.num(r, "t_send"), 1, t.at(r, "tracking_id"), i});
    }
    std::stable_sort(ev.begin(), ev.end(), [](const Event& a, const Event& b) {
      if (a.t != b.t) return a.t < b.t;
      if (a.kind != b.kind) return a.kind < b.kind;
      return a.tie < b.tie;
    });
    size_t next = 0;
    for (const Event& e : ev)
    {
      const uint64_t te = static_cast<uint64_t>(e.t);
      while (next < surveys.size() && surveys[next].resolve_ts <= te)
      {
        WitnessLastMs1 last;
        last.resolve_ts = surveys[next].resolve_ts;
        last.tracking_id = surveys[next].tracking_id;
        gate.onMs1(last, &surveys[next]);
        ++next;
      }
      const auto& r = t.rows[e.row];
      const int scan_id = static_cast<int>(e.row) + 1;
      if (e.kind == 0)
      {
        const Ms3SendGate::PlanView v = gate.planView(t.at(r, "survey_tracking_id"), t.num(r, "mass"), te);
        const bool kind_ok = v.kind.kind_from == t.at(r, "buffer_kind_from") && v.kind.lo == t.num(r, "scan_range_lo")
                             && v.kind.hi == t.num(r, "scan_range_hi") && v.kind.kind.scan_type == t.at(r, "kind_scan_type")
                             && v.kind.kind.faims_cv == t.at(r, "kind_faims_cv")
                             && v.kind.kind.faims_enabled == t.at(r, "kind_faims_enabled");
        if (!kind_ok)
        {
          if (kind_off < 10)
            std::cout << "[W8] kind off " << run << " " << t.at(r, "tracking_id") << ": " << v.kind.kind_from << " vs "
                      << t.at(r, "buffer_kind_from") << std::endl;
          ++kind_off;
        }
        Ms3GatePlan plan = planOf(t.at(r, "parent_tracking_id"), 1);
        plan.kind = v.kind;
        plan.ms1_resolved_at_plan = v.ms1_resolved;
        plan.plan_ts = te;
        plan.mass = t.num(r, "mass");
        q.registerMs3Gate(scan_id, std::move(plan));
        continue;
      }
      ++rows_seen;
      const std::optional<Ms3GatePlan> plan = FLASHIdaTestAccess::gatePlan(q, scan_id);
      if (!plan)
      {
        ++queue_off;
        continue;
      }
      const auto t0 = std::chrono::steady_clock::now();
      const Ms3GateEvaluation g = gate.sendInputs(*plan, te);
      eval_ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
      const double n_send = t.num(r, "send_buffer_surveys");
      const bool desc_ok = static_cast<double>(g.buffer_surveys) == n_send
                           && static_cast<double>(g.buffer_centroids) == t.num(r, "send_buffer_centroids")
                           && (g.buffer_surveys == 0
                               || (static_cast<double>(g.buffer_first_resolve_ts) == t.num(r, "send_buffer_first_resolve_ts")
                                   && static_cast<double>(g.buffer_last_resolve_ts) == t.num(r, "send_buffer_last_resolve_ts")
                                   && g.buffer_last_survey_id == t.at(r, "send_buffer_last_survey_id")));
      if (!desc_ok)
      {
        if (descriptor_off < 10)
          std::cout << "[W8] send buffer off " << run << " " << t.at(r, "tracking_id") << ": " << g.buffer_surveys << " surveys vs "
                    << t.at(r, "send_buffer_surveys") << std::endl;
        ++descriptor_off;
      }
      for (size_t k = 0; k < 8; ++k)
      {
        const double e64 = t.num(r, std::string(kPk3[k]) + "@send_f64");
        const float e32 = cellF32(t.at(r, std::string(kPk3[k]) + "@send"));
        if (!std::isnan(e64)) worst_feature = std::max(worst_feature, std::fabs(g.pk3[k] - e64));
        if (!near(g.pk3[k], e64, 1e-9) || !f32Equal(toFloat32(g.pk3[k]), e32))
        {
          if (feature_off < 10)
            std::cout << "[W8] feature off " << run << " " << t.at(r, "tracking_id") << " " << kPk3[k] << ": " << g.pk3[k] << " vs " << e64
                      << std::endl;
          ++feature_off;
        }
      }
      for (size_t k = 0; k < 4; ++k)
      {
        if (!f32Equal(toFloat32(g.queue[k]), cellF32(t.at(r, kQueue[k]))))
        {
          if (queue_off < 10)
            std::cout << "[W8] queue input off " << run << " " << t.at(r, "tracking_id") << " " << kQueue[k] << ": " << g.queue[k] << " vs "
                      << t.at(r, kQueue[k]) << std::endl;
          ++queue_off;
        }
      }
    }
  }
  std::sort(eval_ms.begin(), eval_ms.end());
  const auto pct = [&eval_ms](double p) {
    return eval_ms.empty() ? 0.0 : eval_ms[static_cast<size_t>(std::floor(p * static_cast<double>(eval_ms.size() - 1) + 0.5))];
  };
  std::cout << "[W8] level B on " << rows_seen << " MS3: kinds off " << kind_off << ", send buffers off " << descriptor_off
            << ", features off " << feature_off << " (largest |difference| " << worst_feature << "), queue inputs off " << queue_off
            << "; send inputs per MS3, ms: median " << pct(0.5) << ", p99 " << pct(0.99) << ", max " << pct(1.0) << std::endl;
  TEST_EQUAL(rows_seen, 12440)
  TEST_EQUAL(kind_off, 0)
  TEST_EQUAL(descriptor_off, 0)
  TEST_EQUAL(feature_off, 0)
  TEST_EQUAL(queue_off, 0)
}
END_SECTION

// Level C: the live offset. The gate is driven through its own API as the engine drives it -- onSent at each MS3's decision
// (t_dec, in decision order), onOutcome at each resolve (t_res, in resolve order, strictly before the next decision) -- on
// every run of level_c/offset_sequences.tsv.gz, for both outcome columns (y: labels C, the coverage grid; y_r9: rule A, the
// ambiguity grid). The d it holds at each decision, and p_live = liveW(W, d), equal the analysis's (k195_p_live) within
// 1e-12 (offset_w8.py: the stored values are 16-decimal text).
START_SECTION(level_c_offset_equals_k195)
{
  const Table t = Table::read(kPkg + "level_c/offset_sequences.tsv.gz");
  TEST_EQUAL(t.rows.empty(), false)
  std::map<std::string, std::vector<const std::vector<std::string>*>> runs;
  std::vector<std::string> run_order;
  for (const auto& r : t.rows)
  {
    const std::string run = t.at(r, "run");
    if (runs.find(run) == runs.end()) run_order.push_back(run);
    runs[run].push_back(&r);
  }
  for (const std::string tag : {std::string(), std::string("_r9")})
  {
    double worst_d = 0.0, worst_p = 0.0;
    size_t rows = 0, fed = 0, seq_off = 0;
    for (const std::string& run : run_order)
    {
      const auto& rs = runs[run];
      const size_t n = rs.size();
      std::vector<double> t_dec(n), t_res(n), p(n), y(n);
      for (size_t k = 0; k < n; ++k)
      {
        if (std::stoll(t.at(*rs[k], "seq")) != static_cast<long long>(k)) ++seq_off;
        t_dec[k] = t.num(*rs[k], "t_dec");
        t_res[k] = t.num(*rs[k], "t_res");
        p[k] = t.num(*rs[k], "p_static");
        y[k] = t.num(*rs[k], "y" + tag);
      }
      std::vector<size_t> order(n), by_res(n), rank(n);
      for (size_t k = 0; k < n; ++k) order[k] = by_res[k] = k;
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return t_dec[a] < t_dec[b]; });
      const auto res_key = [&](size_t k) { return std::isnan(t_res[k]) ? std::numeric_limits<double>::infinity() : t_res[k]; };
      std::stable_sort(by_res.begin(), by_res.end(), [&](size_t a, size_t b) { return res_key(a) < res_key(b); });
      for (size_t i = 0; i < n; ++i) rank[order[i]] = i;

      Ms3SendGate gate(nullptr, gateConfig({0.0}));   // live_calibration: its default, true
      size_t j = 0;
      for (const size_t k : order)
      {
        while (j < n && res_key(by_res[j]) < t_dec[k])
        {
          const size_t r = by_res[j++];
          if (rank[r] >= rank[k] || std::isnan(y[r])) continue;   // not decided before this MS3; no outcome
          if (gate.onOutcome(static_cast<int>(r) + 1, y[r] == 1.0)) ++fed;
        }
        const double d = gate.offset();
        worst_d = std::max(worst_d, std::fabs(d - t.num(*rs[k], "d" + tag)));
        worst_p = std::max(worst_p, std::fabs(Ms3SendGate::liveW(p[k], d) - t.num(*rs[k], "p_live" + tag)));
        gate.onSent(static_cast<int>(k) + 1, p[k], 0);
        ++rows;
      }
    }
    std::cout << "[W8] level C y" << tag << ": " << rows << " decisions of " << run_order.size() << " runs, " << fed
              << " outcomes fed; max |d - k195| " << worst_d << ", max |p_live - k195| " << worst_p << std::endl;
    TEST_EQUAL(seq_off, 0)
    TEST_EQUAL(rows, t.rows.size())
    TEST_EQUAL(fed > 0, true)
    TEST_EQUAL(worst_d <= 1e-12, true)
    TEST_EQUAL(worst_p <= 1e-12, true)
  }
}
END_SECTION

// The live offset's bookkeeping: only a sent MS3 waits for its outcome; an outcome feeds d once; a sweep's arrived variants
// resolve at its completion in arrival order (a variant that never arrived feeds nothing); live_calibration false keeps
// d = 0. The drain registers what it sends, with the static W.
START_SECTION(live_offset_feeds_sent_outcomes)
{
  // The step itself: the prior P = 1 / 0.36, q at the current d.
  {
    double d = 0.0, prec = 1.0 / 0.36;
    const double q = Ms3SendGate::offsetStep(d, prec, 0.25, 1.0);
    TEST_REAL_SIMILAR(q, 0.25)
    TEST_REAL_SIMILAR(prec, 1.0 / 0.36 + 0.1875)
    TEST_REAL_SIMILAR(d, 0.75 / (1.0 / 0.36 + 0.1875))
    const double d1 = d;
    const double q2 = Ms3SendGate::offsetStep(d, prec, 0.25, 0.0);   // q at the moved d, not at 0
    TEST_REAL_SIMILAR(q2, Ms3SendGate::liveW(0.25, d1))
  }
  // Regular MS3 and a sweep.
  {
    Ms3SendGate gate(nullptr, gateConfig({0.0}));
    gate.onSent(1, 0.5, 0);
    gate.onSent(2, 0.5, 0);
    TEST_EQUAL(gate.onOutcome(99, true).has_value(), false)    // never sent through the gate (a production or Q MS3)
    const auto u1 = gate.onOutcome(2, true);
    ABORT_IF(!u1.has_value())
    TEST_EQUAL(u1->scan_id, 2)
    TEST_EQUAL(u1->y, 1)
    TEST_REAL_SIMILAR(u1->q, 0.5)
    TEST_EQUAL(u1->n, 1)
    TEST_EQUAL(gate.offset() > 0.0, true)
    TEST_EQUAL(gate.onOutcome(2, true).has_value(), false)     // once
    const auto u2 = gate.onOutcome(1, false);
    ABORT_IF(!u2.has_value())
    TEST_REAL_SIMILAR(u2->q, Ms3SendGate::liveW(0.5, u1->d))   // the current d
    TEST_EQUAL(u2->n, 2)

    gate.onSent(11, 0.2, 7);
    gate.onSent(12, 0.3, 7);
    gate.onSent(13, 0.4, 7);
    gate.onSent(21, 0.4, 8);
    gate.onVariantArrived(13);
    gate.onVariantArrived(11);   // 12 never arrives
    std::vector<int> asked;
    const auto ups = gate.onSweepComplete(7, [&asked](int id) {
      asked.push_back(id);
      return id == 11;
    });
    TEST_EQUAL(ups.size(), 2)
    ABORT_IF(ups.size() != 2)
    TEST_EQUAL(ups[0].scan_id, 13)   // arrival order
    TEST_EQUAL(ups[0].y, 0)
    TEST_EQUAL(ups[1].scan_id, 11)
    TEST_EQUAL(ups[1].y, 1)
    TEST_EQUAL(asked == std::vector<int>({13, 11}), true)
    TEST_EQUAL(gate.pendingOutcomes(), 1)   // 12 forgotten with its group; 21 (group 8) still waits
  }
  // live_calibration false: nothing waits, d stays 0.
  {
    YieldGateConfig cfg = gateConfig({0.0});
    cfg.live_calibration = false;
    Ms3SendGate gate(nullptr, cfg);
    gate.onSent(1, 0.5, 0);
    TEST_EQUAL(gate.onOutcome(1, true).has_value(), false)
    TEST_EQUAL(gate.offset(), 0.0)
  }
  // The drain: a sent MS3 waits with its static W, a refused one does not; W_live carries d.
  {
    const Config cfg{std::string(kMinimalConfig)};
    ScanCommandQueue q(cfg);
    Ms3SendGate gate(nullptr, gateConfig({0.5}));
    q.setSendGate(&gate);
    const std::map<int, double> w = {{41, 0.2}, {42, 0.8}};
    FLASHIdaTestAccess::setGateW(gate, [w](int id, double) { return w.at(id); });
    q.registerMs3Gate(41, planOf("!!(", 3));
    q.registerMs3Gate(42, planOf("!!)", 4));
    q.pushAll({ms3Cmd(41), ms3Cmd(42)});
    const auto c = q.dequeue();
    ABORT_IF(!c.has_value())
    TEST_EQUAL(c->scan_id, 42)
    TEST_EQUAL(gate.pendingOutcomes(), 1)
    TEST_EQUAL(gate.onOutcome(41, true).has_value(), false)   // refused: feeds nothing
    const auto u = gate.onOutcome(42, false);
    ABORT_IF(!u.has_value())
    TEST_REAL_SIMILAR(u->w_static, 0.8)
    TEST_EQUAL(gate.offset() < 0.0, true)
    q.registerMs3Gate(43, planOf("!!*", 5));
    q.pushAll({ms3Cmd(43)});
    FLASHIdaTestAccess::setGateW(gate, [](int, double) { return 0.6; });
    const auto c2 = q.dequeue();
    ABORT_IF(!c2.has_value())
    TEST_REAL_SIMILAR(c2->witness_probability, Ms3SendGate::liveW(0.6, gate.offset()))   // W_live = W shifted by d
    (void)q.takeMs3GateRecords();
    (void)q.takeMs3Refused();
  }
}
END_SECTION

// Level D: the gate's decision (Ms3SendGate::decide, the one the drain calls), offered each unit's MS3 in send order with
// the unit's sent count, reproduces sent and kept of both grid rows at both operating points on every run.
START_SECTION(level_d_threshold_lists_equal_the_grids)
{
  const std::vector<Unit> cov = loadUnits(kPkg + "level_d/rule_coverage.tsv.gz", "new_bonds");
  const std::vector<Unit> amb = loadUnits(kPkg + "level_d/rule_ambiguity.tsv.gz", "window_ids");
  const Table wv = Table::read(kPkg + "level_d/window_verdicts.tsv.gz");
  std::map<int, bool> verdict;
  for (const auto& r : wv.rows) verdict[std::stoi(wv.at(r, "window_id"))] = wv.at(r, "verdict") == "1";
  TEST_EQUAL(cov.empty(), false)
  TEST_EQUAL(amb.empty(), false)
  TEST_EQUAL(verdict.empty(), false)

  const Table ex = Table::read(kPkg + "level_d/expected.tsv");
  TEST_EQUAL(ex.rows.empty(), false)
  int rows = 0, off = 0, coverage_rows = 0, ambiguity_rows = 0;
  for (const auto& r : ex.rows)
  {
    std::vector<double> th;
    {
      const std::string cell = ex.at(r, "thresholds");
      size_t s = 0;
      while (s <= cell.size())
      {
        const size_t comma = cell.find(',', s);
        th.push_back(std::stod(cell.substr(s, comma == std::string::npos ? std::string::npos : comma - s)));
        if (comma == std::string::npos) break;
        s = comma + 1;
      }
    }
    const std::string mode = ex.at(r, "mode");
    const std::string run = ex.at(r, "run");
    long long sent = 0, kept = 0;
    if (mode == "coverage")
    {
      ++coverage_rows;
      for (const Unit& u : cov)
      {
        if (u.run != run || u.b0 == 0) continue;   // k256: units with MS2 bonds only
        const std::vector<size_t> ch = gateSends(u, th);
        std::set<int> bonds;
        for (size_t i : ch) bonds.insert(u.ms3[i].ids.begin(), u.ms3[i].ids.end());
        sent += static_cast<long long>(ch.size());
        kept += static_cast<long long>(bonds.size());
      }
    }
    else
    {
      ++ambiguity_rows;
      for (const Unit& u : amb)
      {
        if (u.run != run) continue;
        const std::vector<size_t> ch = gateSends(u, th);
        std::set<int> windows;
        for (size_t i : ch) windows.insert(u.ms3[i].ids.begin(), u.ms3[i].ids.end());
        for (int w : windows) kept += verdict[w] ? 1 : 0;
        sent += static_cast<long long>(ch.size());
      }
    }
    ++rows;
    if (sent != std::llround(ex.num(r, "sent")) || kept != std::llround(ex.num(r, "kept")))
    {
      std::cout << "[W8] level D off: " << mode << " " << ex.at(r, "thresholds") << " " << run << ": sent " << sent << " kept " << kept
                << ", the grid " << ex.at(r, "sent") << " " << ex.at(r, "kept") << std::endl;
      ++off;
    }
  }
  std::cout << "[W8] level D: " << rows - off << " / " << rows << " grid rows equal (" << coverage_rows << " coverage, "
            << ambiguity_rows << " ambiguity)" << std::endl;
  TEST_EQUAL(coverage_rows > 0, true)
  TEST_EQUAL(ambiguity_rows > 0, true)
  TEST_EQUAL(off, 0)
}
END_SECTION

// The decision rule and the live W, as pure functions.
START_SECTION(decider_rule_and_live_w)
{
  const std::vector<double> th = {0.0, 0.4, 0.4};
  TEST_EQUAL(Ms3SendGate::decide(0.0, th, 0) == Ms3SendDecision::Sent, true)          // the first at >= 0.0
  TEST_EQUAL(Ms3SendGate::decide(0.39, th, 1) == Ms3SendDecision::BelowThreshold, true)
  TEST_EQUAL(Ms3SendGate::decide(0.4, th, 1) == Ms3SendDecision::Sent, true)          // >=, not >
  TEST_EQUAL(Ms3SendGate::decide(0.99, th, 3) == Ms3SendDecision::MaxSentReached, true)   // the list's length sent
  TEST_EQUAL(Ms3SendGate::decide(kNaN, th, 0) == Ms3SendDecision::WNotFinite, true)
  TEST_EQUAL(Ms3SendGate::decide(std::numeric_limits<double>::infinity(), th, 0) == Ms3SendDecision::WNotFinite, true)
  TEST_STRING_EQUAL(ms3SendDecisionName(Ms3SendDecision::Sent), "sent")
  TEST_STRING_EQUAL(ms3SendDecisionName(Ms3SendDecision::BelowThreshold), "below_threshold")
  TEST_STRING_EQUAL(ms3SendDecisionName(Ms3SendDecision::MaxSentReached), "max_sent_reached")
  TEST_STRING_EQUAL(ms3SendDecisionName(Ms3SendDecision::WNotFinite), "w_not_finite")
  // d = 0: W_live is W itself; otherwise logit W_live = logit W + d, W clipped to [1e-6, 1 - 1e-6].
  TEST_EQUAL(Ms3SendGate::liveW(0.3125, 0.0), 0.3125)
  TEST_REAL_SIMILAR(Ms3SendGate::liveW(0.5, std::log(3.0)), 0.75)
  TEST_REAL_SIMILAR(Ms3SendGate::liveW(0.0, std::log(2.0)), 2e-6 / (1.0 + 1e-6))
  TEST_EQUAL(std::isnan(Ms3SendGate::liveW(kNaN, 0.5)), true)
}
END_SECTION

// The drain refuses a gated MS3 below its threshold and takes the next head in the same dequeue; the refused one keeps its
// planned id on its record and reaches the analysis thread through the refusal inbox. An unregistered MS3 goes out
// untouched. plan_pos counts the parent's MS3 in registration order.
START_SECTION(refusal_takes_the_next_head)
{
  const Config cfg{std::string(kMinimalConfig)};
  ScanCommandQueue q(cfg);
  Ms3SendGate gate(nullptr, gateConfig({0.5, 0.5, 0.5}));
  q.setSendGate(&gate);
  const std::map<int, double> w = {{11, 0.2}, {12, 0.8}};
  FLASHIdaTestAccess::setGateW(gate, [w](int id, double) { return w.at(id); });
  q.registerMs3Gate(11, planOf("!!#", 5));
  q.registerMs3Gate(12, planOf("!!#", 5));
  q.pushAll({ms3Cmd(11), ms3Cmd(12), ms3Cmd(13)});
  TEST_EQUAL(FLASHIdaTestAccess::gatePlan(q, 11)->plan_pos, 1)
  TEST_EQUAL(FLASHIdaTestAccess::gatePlan(q, 12)->plan_pos, 2)

  const auto first = q.dequeue();
  ABORT_IF(!first.has_value())
  TEST_EQUAL(first->scan_id, 12)                       // 11 was refused, 12 taken in the same dequeue
  TEST_REAL_SIMILAR(first->witness_probability, 0.8)   // the W_live that sent it
  const std::vector<Ms3GateRecord> recs = q.takeMs3GateRecords();
  TEST_EQUAL(recs.size(), 2)
  ABORT_IF(recs.size() != 2)
  TEST_EQUAL(recs[0].cmd.scan_id, 11)                  // the refused MS3 keeps its planned id
  TEST_EQUAL(recs[0].decision, "below_threshold")
  TEST_EQUAL(recs[0].sent, false)
  TEST_EQUAL(recs[0].unit_kind, "precursor")
  TEST_EQUAL(recs[0].unit, 5)
  TEST_EQUAL(recs[0].sent_before, 0)
  TEST_REAL_SIMILAR(recs[0].threshold, 0.5)
  TEST_EQUAL(recs[0].list_length, 3)
  TEST_EQUAL(recs[1].decision, "sent")
  TEST_EQUAL(recs[1].plan.plan_pos, 2)
  TEST_EQUAL(recs[1].eval.queue[kW8PlanPos], 2.0)
  TEST_EQUAL(std::isnan(recs[1].eval.queue[kW8SinceLastSurveyS]), true)   // no MS1 resolved yet
  TEST_EQUAL(recs[1].eval.missing_inputs.find("since_last_survey_s") != std::string::npos, true)
  const std::vector<Ms3Refused> refused = q.takeMs3Refused();
  TEST_EQUAL(refused.size(), 1)
  ABORT_IF(refused.empty())
  TEST_EQUAL(refused[0].scan_ids == std::vector<int>({11}), true)
  TEST_EQUAL(refused[0].sweep_group_id, 0)

  const auto second = q.dequeue();
  ABORT_IF(!second.has_value())
  TEST_EQUAL(second->scan_id, 13)                      // not registered: not gated
  TEST_EQUAL(second->witness_probability, -1.0)
  TEST_EQUAL(q.takeMs3GateRecords().empty(), true)
  TEST_EQUAL(q.dequeue().has_value(), false)
  TEST_EQUAL(FLASHIdaTestAccess::gatePlanCount(q), 0)
}
END_SECTION

// The list counts per unit (a precursor id without per_proteoform): the i-th sent needs thresholds[i], none after the
// list's length; another precursor starts its own list. A sweep is one unit decided at its first variant: sent, every
// variant follows (decided_by_sweep_head) and counts once; refused, every variant leaves the queue.
START_SECTION(list_length_and_the_sweep_unit)
{
  const Config cfg{std::string(kMinimalConfig)};
  ScanCommandQueue q(cfg);
  Ms3SendGate gate(nullptr, gateConfig({0.5, 0.5}));
  q.setSendGate(&gate);
  const std::map<int, double> w = {{21, 0.9}, {22, 0.1}, {23, 0.1}, {24, 0.6}, {25, 0.9}, {26, 0.9},
                                   {31, 0.1}, {32, 0.9}, {33, 0.9}};
  FLASHIdaTestAccess::setGateW(gate, [w](int id, double) { return w.at(id); });
  // Precursor 7: a sweep (group 4: 21..23), then 24 and 25. Precursor 8: 26. Precursor 9: a sweep (group 9: 31..33).
  for (int k = 0; k < 3; ++k) q.registerMs3Gate(21 + k, planOf("!!$", 7, 4, k));
  q.registerMs3Gate(24, planOf("!!$", 7));
  q.registerMs3Gate(25, planOf("!!$", 7));
  q.registerMs3Gate(26, planOf("!!%", 8));
  for (int k = 0; k < 3; ++k) q.registerMs3Gate(31 + k, planOf("!!&", 9, 9, k));
  q.pushAll({ms3Cmd(21), ms3Cmd(22), ms3Cmd(23), ms3Cmd(24), ms3Cmd(25), ms3Cmd(26), ms3Cmd(31), ms3Cmd(32), ms3Cmd(33)});

  std::vector<int> out;
  while (auto c = q.dequeue()) out.push_back(c->scan_id);
  TEST_EQUAL(out == std::vector<int>({21, 22, 23, 24, 26}), true)
  const std::vector<Ms3GateRecord> recs = q.takeMs3GateRecords();
  const auto rec = byId(recs);
  TEST_EQUAL(recs.size(), 7)   // 21..26 and 31; 32 and 33 left with their head, undecided
  TEST_EQUAL(rec.at(21)->decision, "sent")
  TEST_EQUAL(rec.at(22)->decision, "decided_by_sweep_head")
  TEST_EQUAL(rec.at(23)->decision, "decided_by_sweep_head")
  TEST_REAL_SIMILAR(rec.at(22)->eval.w_live, 0.1)   // each variant logged with its own W
  TEST_EQUAL(rec.at(22)->sent_before, 0)            // the head's
  TEST_EQUAL(rec.at(24)->decision, "sent")
  TEST_EQUAL(rec.at(24)->sent_before, 1)            // the sweep counted once
  TEST_EQUAL(rec.at(25)->decision, "max_sent_reached")
  TEST_EQUAL(rec.at(25)->sent_before, 2)
  TEST_EQUAL(std::isnan(rec.at(25)->threshold), true)
  TEST_EQUAL(rec.at(26)->decision, "sent")          // precursor 8: its own list
  TEST_EQUAL(rec.at(26)->sent_before, 0)
  TEST_EQUAL(rec.at(31)->decision, "below_threshold")
  TEST_EQUAL(rec.count(32), 0)
  TEST_EQUAL(rec.at(23)->plan.variant, 2)
  TEST_EQUAL(rec.at(23)->plan.sweep_group_id, 4)
  const std::vector<Ms3Refused> refused = q.takeMs3Refused();
  TEST_EQUAL(refused.size(), 2)   // 25 (alone) and the sweep 31..33 (whole)
  std::set<int> refused_ids;
  int sweep_refusals = 0;
  for (const Ms3Refused& r : refused)
  {
    refused_ids.insert(r.scan_ids.begin(), r.scan_ids.end());
    if (r.sweep_group_id == 9)
    {
      ++sweep_refusals;
      TEST_EQUAL(r.scan_ids.size(), 3)
    }
  }
  TEST_EQUAL(sweep_refusals, 1)
  TEST_EQUAL(refused_ids == std::set<int>({25, 31, 32, 33}), true)
  TEST_EQUAL(FLASHIdaTestAccess::gatePlanCount(q), 0)
}
END_SECTION

// Under per_proteoform the unit is the proteoform's registry entry, and a refusal gives back what the plan took: the
// refused item goes to the expiry inbox (its cleavage never committed), so a later plan of the proteoform is admitted
// for the same cleavage even at a cap of one new cleavage left.
START_SECTION(governed_refusal_gives_back)
{
  const Config cfg{std::string(kMinimalConfig)};
  ScanCommandQueue q(cfg);
  Ms3SendGate gate(nullptr, gateConfig({0.5, 0.5, 0.5}));
  q.setSendGate(&gate);
  const std::map<int, double> w = {{41, 0.1}, {42, 0.9}, {43, 0.9}};
  FLASHIdaTestAccess::setGateW(gate, [w](int id, double) { return w.at(id); });
  Ms3ProteoformKey key;
  key.accession = "P1";
  key.region_start = 0;
  key.region_end = 104;
  key.commanded_mass = 12351.39;
  auto item = [](int id, const std::string& type, int index) {
    Ms3PlanItem it;
    it.cleavage = {type, index};
    it.charges = {{4, 1000.0}};
    it.commands = {ms3Cmd(id)};
    it.owner_precursor_id = 3;
    return it;
  };
  q.registerMs3Gate(41, planOf("!!'", 3));
  q.registerMs3Gate(42, planOf("!!'", 3));
  const Ms3ReplanResult r1 = q.replaceMs3Plan(key, {item(41, "b", 10), item(42, "y", 5)}, 0, 2);
  TEST_EQUAL(r1.inserted_scan_ids.size(), 2)
  const auto sent = q.dequeue();
  ABORT_IF(!sent.has_value())
  TEST_EQUAL(sent->scan_id, 42)
  const std::vector<Ms3GateRecord> recs = q.takeMs3GateRecords();
  TEST_EQUAL(recs.size(), 2)
  ABORT_IF(recs.size() != 2)
  TEST_EQUAL(recs[0].cmd.scan_id, 41)
  TEST_EQUAL(recs[0].unit_kind, "proteoform")
  TEST_EQUAL(recs[0].unit, r1.entry_id)
  TEST_EQUAL(recs[1].unit_kind, "proteoform")
  TEST_EQUAL(q.takeMs3Refused().empty(), true)          // a governed refusal goes the expiry way
  const Ms3Expired gone = q.takeMs3Expired();
  TEST_EQUAL(gone.items.size(), 1)
  ABORT_IF(gone.items.empty())
  TEST_EQUAL(gone.items[0].cleavage.first, "b")
  TEST_EQUAL(gone.items[0].cleavage.second, 10)
  const Ms3RegistrySnapshot snap = q.ms3Snapshot(key);
  TEST_EQUAL(snap.sent.size(), 1)                       // only y5 went out
  TEST_EQUAL(snap.sent.count({"b", 10}), 0)
  // The cleavage slot came back: at a cap of two cleavages, y5 sent, b10 is admitted again.
  q.registerMs3Gate(43, planOf("!!(", 4));
  const Ms3ReplanResult r2 = q.replaceMs3Plan(key, {item(43, "b", 10)}, snap.generation, 2);
  TEST_EQUAL(r2.inserted_scan_ids == std::vector<int>({43}), true)
  const auto again = q.dequeue();
  ABORT_IF(!again.has_value())
  TEST_EQUAL(again->scan_id, 43)
  const std::vector<Ms3GateRecord> recs2 = q.takeMs3GateRecords();
  TEST_EQUAL(recs2.size(), 1)
  ABORT_IF(recs2.empty())
  TEST_EQUAL(recs2[0].sent_before, 1)                   // the proteoform's list: y5 counted, b10's refusal did not
  TEST_EQUAL(recs2[0].unit, r1.entry_id)
}
END_SECTION

// The kind of a plan and the window of a send (Ms1Buffer::kindAt / selectKind): the parent survey's kind, else the last
// survey at the plan; the window [t - 180 s, t] at send, both ends included.
START_SECTION(buffer_kind_at_plan_window_at_send)
{
  const SurveyKind a{"survey", "0", "0", "500.0000", "1800.0000"};
  const SurveyKind b{"survey", "-45", "1", "400.0000", "2000.0000"};
  auto survey = [](const std::string& id, uint64_t ts, const SurveyKind& k) {
    BufferedSurvey s;
    s.tracking_id = id;
    s.resolve_ts = ts;
    s.kind = k;
    s.mz = {600.0};
    s.intensity = {1.0};
    s.ion_current = 1.0;
    s.centroid_count = 7;
    return s;
  };
  Ms1Buffer buf;
  TEST_EQUAL(buf.kindAt("!!#", 1000).found, false)   // nothing resolved: no kind, an empty selection, (500, 1800)
  TEST_EQUAL(buf.selectKind(buf.kindAt("!!#", 1000), 5000).surveys.size(), 0)
  buf.add(survey("!!#", 100000, a));
  buf.add(survey("!!$", 150000, b));
  const Ms1Buffer::KindRef ka = buf.kindAt("!!#", 150000);
  TEST_EQUAL(ka.kind_from, "parent survey")
  TEST_EQUAL(ka.kind == a, true)
  const Ms1Buffer::KindRef kl = buf.kindAt("zzz", 149999);
  TEST_EQUAL(kl.kind_from, "last survey")
  TEST_EQUAL(kl.kind == a, true)                      // the last at or before 149999 is !!#
  TEST_REAL_SIMILAR(buf.kindAt("!!$", 150000).lo, 400.0)
  buf.add(survey("!!%", 280000, a));
  // At send (280000): the kind fixed at the plan, the window [100000, 280000], both ends.
  Ms1Buffer::Selection s = buf.selectKind(ka, 280000);
  TEST_EQUAL(s.surveys.size(), 2)
  TEST_EQUAL(s.centroids, 14)
  s = buf.selectKind(ka, 280001);
  TEST_EQUAL(s.surveys.size(), 1)                     // !!# is 180001 ms old
  // A Gate's send inputs with no MS1 resolved: since_last_survey_s missing, no surveys since the plan.
  Ms3SendGate gate(nullptr, gateConfig({0.0}));
  Ms3GatePlan p = planOf("!!#", 1);
  p.plan_ts = 1000;
  const Ms3GateEvaluation e = gate.sendInputs(p, 1354);
  TEST_REAL_SIMILAR(e.queue[kW8WaitS], 0.354)
  TEST_EQUAL(e.queue[kW8SurveysSincePlan], 0.0)
  TEST_EQUAL(std::isnan(e.queue[kW8SinceLastSurveyS]), true)
  TEST_EQUAL(e.pk3[0], 180.0)                         // no mass, no sighting
}
END_SECTION

END_TEST
