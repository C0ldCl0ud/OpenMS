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
// $Maintainer: Tom David Müller$
// $Authors: Kyowon Jeong, Tom David Müller $
// --------------------------------------------------------------------------


#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/BuildInfo.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/LogFormat.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EngineClock.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/AnnotatorMetrics.h>   // the worker's own annotation under explained_signal (ADR-0074)
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/KineticModel.h>   // precursorShare on the regular MSn rows (ADR-0048)
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/CandidateAdmission.h>   // sameSpeciesMass (ADR-0061 d.8)
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/NotchSelection.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Refine.h>          // RefineCandidates for the identification refine columns (ADR-0049)
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanRole.h>
#include <OpenMS/CONCEPT/LogStream.h>                          // getGlobalLogInfo: FLASHTnT's per-MS2 INFO lines (ADR-0061 push 4c)
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/FASTAFile.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>   // std::strncpy, a Window scan's parent_scan_id (ADR-0071)
#include <deque>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#ifdef _OPENMP
  #include <omp.h>
#endif

namespace OpenMS
{
  namespace
  {
    /// Does this quantification verdict buy the identification scan, under the authored objective?
    /// (ADR-0039, amending ADR-0038's hardcoded `verdict == Differential`.)
    ///
    /// This is the WHOLE of the acquisition decision quantification makes. It deliberately does not
    /// touch the verdict itself: quant_verdict reports the MEASUREMENT, this decides the PURCHASE.
    /// Keeping those apart is what lets the objective change without moving a single log column.
    bool quantBuysIdentification(const Quantification::Result& q, const QuantConfig& cfg)
    {
      using V = Quantification::Result::Verdict;
      switch (cfg.identify)
      {
        case QuantIdentify::None:
          return false;
        case QuantIdentify::All:
          return true;
        case QuantIdentify::Quantified:
          return q.verdict == V::Differential || q.verdict == V::NotDifferential;
        case QuantIdentify::Differential:
          if (q.verdict != V::Differential) { return false; }
          if (cfg.enriched_in < 0) { return true; }  // "either" -- ADR-0038's symmetric behaviour
          // condition_means, NEVER fold_change. A wholly-absent condition is Differential with
          // fold_change == -1.0 (Quantification.cpp) -- a SENTINEL, not a ratio -- so a
          // `fold_change > threshold` test here would silently drop every species present in one
          // condition and absent in the other, which is the strongest result the experiment can
          // produce. Pinned by processScan_enriched_in_survives_a_wholly_absent_condition.
          //
          // A plain `>` is sufficient and correct: this line is reached only when the verdict is
          // already Differential, so the threshold is satisfied in one direction and the larger
          // mean is the enriched condition.
          return q.condition_means[cfg.enriched_in] > q.condition_means[1 - cfg.enriched_in];
      }
      return false;  // unreachable for a valid enumerator
    }

    /// group_charges: the charges of the members the group was decided on (ADR-0056), ';'-joined
    /// like every other list column. No stars: there is no vote, so nothing dissents.
    std::string formatGroupCharges_(const Quantification::GroupDecision& g)
    {
      std::string out;
      for (int z : g.usable_charges)
      {
        if (!out.empty()) out += ";";
        out += std::to_string(z);
      }
      return out;
    }

    /// ADR-0049: fill identification.tsv's seven refine columns from the row's own match. A match Refine did not
    /// decide (match.refine null: flashtnt, or no candidate record) leaves the descriptor at refine == false, so the
    /// writer emits the sentinels. best = assemble.candidates[0], second = [1] when Assemble built more than one.
    void fillRefineColumns(IdaLogger::IdRowDescriptor& row)
    {
      const auto& rec = row.match.refine;
      if (!rec || rec->assemble.candidates.empty()) return;
      const Refine::Path& best = rec->assemble.candidates[0];
      row.refine = true;
      row.annotation_score = best.score;
      row.total_shift = best.total;
      row.has_second = rec->assemble.candidates.size() > 1;
      if (row.has_second)
      {
        row.second_total_shift = rec->assemble.candidates[1].total;
        row.second_score = rec->assemble.candidates[1].score;
      }
      row.cut = rec->cut;
      row.n_levels = rec->n_levels;
      row.precursor_mass_difference = rec->precursor_mass_difference;
    }
    /// Search-pool backlog: waiting jobs per worker (ADR-0062 d.5). Provisional until measured.
    constexpr int kSearchBacklogPerThread = 4;

    /// This search thread's Workers, one over each of its engine's prepared searches and keyed by the same ion-type set
    /// (ADR-0061 push 4c): built by the pool's on_thread_start before the thread's first job, destroyed when the thread
    /// exits inside SearchPool::stop(). One set per pool thread, so a Worker (its FLASHTnTAlgorithm, Tagger, Extender,
    /// Annotator) is never shared.
    thread_local std::map<std::vector<std::string>, std::unique_ptr<ProteomeSearch::Worker>> t_search_workers;

    /// This search thread's annotators for exploration.metric explained_signal (ADR-0074 d.2), one per ion-type set,
    /// built at first use with the Param FLASHTnT hands its own annotator. Never shared: annotate() caches its isotope table.
    thread_local std::map<std::vector<std::string>, std::unique_ptr<FLASHAnnotatorAlgorithm>> t_annotators;

    /// FLASHTnT's per-process INFO stream loses std::cout once (ADR-0061 push 4c): run() prints about 15 INFO lines
    /// per MS2. The engine itself logs nothing per scan through INFO.
    std::once_flag g_info_silenced;

    /// The best PrSM by FLASHTnT's rank (FLASHTnTAlgorithm.cpp; FLASHIda_ProteomeSearch_test's bestOf): the higher
    /// score, then the higher coverage; the earlier one on a tie. nullptr for none.
    const ProteinHit* bestPrSM(const std::vector<ProteinHit>& hits)
    {
      const ProteinHit* best = nullptr;
      for (const auto& h : hits)
      {
        if (best == nullptr || h.getScore() > best->getScore() || (h.getScore() == best->getScore() && h.getCoverage() > best->getCoverage()))
          best = &h;
      }
      return best;
    }

    /// One MS2 searched against the Protein reference by this thread's Worker for the ion types of @p activation (ADR-0061
    /// d.3; FragmentAnalysis::getIonTypesForFragmentationMethod, the set today's matcher used): its raw peaks are the
    /// spectrum's own original, @p scan names it (<= 0, "not supplied", becomes 0). The best PrSM's protein is taken from
    /// the reference entry -- by FastaIndex, checked against the accession, else by accession -- never from the hit,
    /// whose sequence run() rewrites. Runs on a pool thread with no lock held.
    FragmentAnalysis::SearchedPrSM searchProteome(const std::map<std::vector<std::string>, std::unique_ptr<ProteomeSearch>>& proteomes,
                                                  const std::string& activation, const DeconvolvedSpectrum& ms2, double tol_ppm, int scan)
    {
      const std::vector<std::string> ion_types = FragmentAnalysis::getIonTypesForFragmentationMethod(activation);
      const auto proteome_it = proteomes.find(ion_types);
      const auto worker_it = t_search_workers.find(ion_types);
      if (proteome_it == proteomes.end() || worker_it == t_search_workers.end() || !worker_it->second)
        throw std::logic_error("FLASHIda: activation '" + activation
                               + "' has no prepared proteome search on this thread (its ion types were not collected at construction)");
      const ProteomeSearch& proteome = *proteome_it->second;
      FragmentAnalysis::SearchedPrSM out;
      int tags = 0;
      const std::vector<ProteinHit> hits = worker_it->second->search(ms2, tol_ppm, ms2.getOriginalSpectrum(), scan > 0 ? scan : 0, &tags);
      out.tag_count = tags;  // every tag the search produced, PrSM or not
      const ProteinHit* best = bestPrSM(hits);
      if (best == nullptr) return out;

      const auto& reference = proteome.reference();
      const FASTAFile::FASTAEntry* entry = nullptr;
      if (best->metaValueExists("FastaIndex"))
      {
        const int i = static_cast<int>(best->getMetaValue("FastaIndex"));
        if (i >= 0 && static_cast<Size>(i) < reference.size() && reference[i].identifier == best->getAccession()) entry = &reference[i];
      }
      for (Size i = 0; entry == nullptr && i < reference.size(); ++i)
      {
        if (reference[i].identifier == best->getAccession()) entry = &reference[i];
      }
      if (entry == nullptr)
      {
        EventLine(EventLevel::Error) << "[SEARCH-ERROR] PrSM accession " << best->getAccession() << " is not in the reference; the MS2 identifies nothing";
        return out;
      }
      out.found = true;
      out.hit = *best;
      out.protein_sequence = entry->sequence;
      out.accession = entry->identifier;
      // ADR-0075: the E-value's multiplicity, the proteins searched and, with a blind shift, the windows it opened: FLASHTnT's
      // own count with the arguments its raw-score penalty used (the full protein, the hit's mass, its shift bound, its table)
      out.reference_size = reference.size();
      if (FLASHTnTAlgorithm::blindModCount_(*best) > 0)
      {
        const double mass = best->metaValueExists("Mass") ? static_cast<double>(best->getMetaValue("Mass")) : -1.0;
        out.shifted_windows = FLASHTnTAlgorithm::shiftedCandidateCount(out.protein_sequence, mass, worker_it->second->maxTotalModificationMass(),
                                                                       proteome.fixedModifications());
      }
      return out;
    }

    /// ADR-0065: the operator's ID line for one searched MS2, from the values its identification row and close-out use.
    void sayIdentification(const std::string& id, const FragmentAnalysis::ProteoformMatch& m, double commanded_mass,
                           bool closed_out, const std::optional<double>& threshold, double rt_window_s)
    {
      std::ostringstream op;
      op << '#' << id << "  " << SpectralDeconvolution::getNominalMass(commanded_mass) << "  ";
      if (m.proteoform_sequence.empty() || m.fragments.empty())
      {
        op << "no ID";
      }
      else
      {
        op << "score " << std::fixed << std::setprecision(0) << m.search_identification_score;
        if (closed_out) op << "  closed out " << rt_window_s << " s";
        else if (threshold.has_value()) op << "  below " << *threshold;
        if (!m.matched_protein.empty()) op << "  " << m.matched_protein;
      }
      EventLog::say(OperatorKind::Id, op.str());
    }
  } // namespace

/// constructor
FLASHIda::FLASHIda(char* arg) :
    config_(std::string(arg)),
    logger_(config_),
    queue_(config_),
    deconv_(config_, config_.toleranceList()),
    fragments_(config_),
    selection_(config_, deconv_),
    quant_(config_),
    faims_(config_),
    exploration_(config_, fragments_),
    tracker_(config_, logger_)
{
  #ifdef _OPENMP
    omp_set_num_threads(4);
  #endif

    engine_start_time_ = std::chrono::steady_clock::now();

    // Engine build 1: which engine runs, with the settings a run's labels depend on, as the first line of events.log.
    {
      const DeconvolutionConfig& dc = config_.deconvolution();
      const std::string sha = FLASHIdaBuildInfo::commit();
      EventLine() << "[ENGINE] openms_commit=" << (sha.empty() ? std::string("unknown") : sha)
                  << " ci_run=" << FLASHIdaBuildInfo::ciRun() << " ms3_level=3 ms3_min_cos=" << dc.ms3_min_cos
                  << " tol_ms3_ppm=" << config_.level(3).tolerance_ppm
                  << " mass_offset_start_ms2_ppm=" << dc.mass_offset_start_ms2_ppm
                  << " mass_offset_start_ms3_ppm=" << dc.mass_offset_start_ms3_ppm
                  << " ms3_vote=" << (dc.mass_offset_start_ms3_authored ? "armed" : "off");
    }

    // The monitor scan's own deconvolution engine, built only if a level asks for one (ADR-0042).
    // In the ctor BODY rather than the init list deliberately: it is conditional, and a null pointer
    // is what makes the feature free when off. Same toleranceList() as deconv_, so a monitor reading
    // is numerically comparable with a survey's.
    // ADR-0071: a Window scan returns down the same observing arm, so it needs the same deconvolver.
    if (config_.level(2).monitor_ms1_enabled || config_.level(3).monitor_ms1_enabled || config_.identification().window_scan)
      monitor_deconv_ = std::make_unique<Deconvolution>(config_, config_.toleranceList());

    // The W trees, read once from share/OpenMS/FLASHIDA/ms3_w_gate.json when the method has a yield gate (ADR-0082: its
    // presence is the gate). A missing, unusable or other file (its SHA-256 is checked) refuses here
    // (std::invalid_argument naming the path and the check): the run does not start with a gate the method asked for and
    // the engine cannot evaluate. The send gate that reads them is attached to the queue before any thread runs: the
    // drain decides every gated MS3 at its dequeue.
    {
      if (config_.characterization().yield_gate)
      {
        witness_model_ = std::make_unique<WitnessModel>(WitnessModel::loadShipped());
        send_gate_ = std::make_unique<Ms3SendGate>(witness_model_.get(), *config_.characterization().yield_gate);
        queue_.setSendGate(send_gate_.get());
        // An MS2-sweep winner's MS3 plan reads its plan-level context here (called under analysis_mutex_).
        exploration_.setWitnessContextProvider([this](const ScanCommand& winner) { return witnessWinnerContext_(winner); });
      }
    }

    // ADR-0081: the run's mass offset of each MS level, started from the method; the MS3 vote armed only by an authored
    // MS3 start value. An MS3 sweep scores and feeds through Exploration.
    {
      const DeconvolutionConfig& dc = config_.deconvolution();
      mass_offsets_ = MassOffsets(dc.mass_offset_start_ms2_ppm, dc.mass_offset_start_ms3_ppm, dc.mass_offset_start_ms3_authored);
      exploration_.setMassOffsets(&mass_offsets_);
      mass_offsets_.logStart();
    }

    // The search pool (ADR-0062), only when MS2s are matched at all. Each worker sets OpenMP's team size
    // as above (the setting is per thread and a new thread does not inherit it), so the Tagger's and the
    // Extender's parallel regions run as they did on the analysis thread. The backlog bound is provisional
    // (ADR-0062 d.5 sets it from measurement, once search_ms / search_wait_ms are logged).
    if (config_.identification().enabled())
    {
      // The Protein reference (ADR-0061 d.1, push 4c), loaded and prepared once, before any worker starts: a FASTA
      // read as authored (a relative path is the process working directory's), or the inline sequence as one entry
      // whose accession is "sequence". Decoys are dropped by ProteomeSearch; a reference left with no target refuses.
      const IdentificationConfig& ident = config_.identification();
      std::vector<FASTAFile::FASTAEntry> reference;
      if (!ident.fasta.empty())
      {
        try
        {
          FASTAFile().load(ident.fasta, reference);
        }
        catch (const std::exception& e)
        {
          throw std::invalid_argument("Config: identification.reference.fasta '" + ident.fasta + "' cannot be read: " + e.what());
        }
      }
      else
      {
        reference.emplace_back(IdentificationConfig::kSequenceAccession, "", ident.sequence);
      }
      // ProteomeSearch's decoy rule (FLASHTnT's DECOY prefix), checked before the database is prepared on nothing
      const bool any_target = std::any_of(reference.begin(), reference.end(),
                                          [](const FASTAFile::FASTAEntry& e) { return !StringUtils::hasPrefix(e.identifier, "DECOY"); });
      if (!any_target)
        throw std::invalid_argument("Config: identification.reference" + (ident.fasta.empty() ? std::string() : " '" + ident.fasta + "'")
                                    + " has no target entry (" + std::to_string(reference.size())
                                    + " entries, every one a DECOY); nothing could be identified (ADR-0061).");
      // A listed protein the reference does not hold could never be planned: a typo would silently switch off its MS3.
      for (const std::string& listed : config_.characterization().proteins)
      {
        const bool named = std::any_of(reference.begin(), reference.end(), [&listed](const FASTAFile::FASTAEntry& e) {
          return !StringUtils::hasPrefix(e.identifier, "DECOY") && CharacterizationConfig::proteinEntryNames(listed, e.identifier);
        });
        if (!named)
          throw std::invalid_argument("Config: identification.characterization.proteins entry '" + listed
                                      + "' names no target entry of identification.reference (accessions are case-sensitive).");
      }
      // One prepared search per ion-type set (ADR-0061 push 4c): FLASHTnT builds its mass ladders from ion_type when it
      // prepares, so an ETD MS2 searched on a b/y database would find nothing a c/z ladder holds. The sets are those of
      // every activation the method can acquire at MS2 -- the dispatch roster (additional_scans included), the sweep's
      // activations and an exploration override -- mapped as today's matcher maps them; b/y always. An activation no
      // source named throws at its search (searchProteome) instead of being searched with the wrong ion types.
      std::set<std::vector<std::string>> ion_sets{FragmentAnalysis::getIonTypesForFragmentationMethod("HCD")};
      const MSLevelConfig& ms2_cfg = config_.level(2);
      for (const ScanConfig& sc : ms2_cfg.scans) ion_sets.insert(FragmentAnalysis::getIonTypesForFragmentationMethod(sc.activation));
      for (const std::string& a : ms2_cfg.activations) ion_sets.insert(FragmentAnalysis::getIonTypesForFragmentationMethod(a));
      if (const auto ov = ms2_cfg.overrides.find("activation"); ov != ms2_cfg.overrides.end())
        ion_sets.insert(FragmentAnalysis::getIonTypesForFragmentationMethod(ov->second));
      // The identification scan a quantification screen buys is held on quant_, not on the roster, so its activation
      // needs its own database (owner 2026-11-08, ADR-0064): an ETD 'R' bought by a 'Q' would otherwise find none.
      // ADR-0068/0070: the rescue set is held on identification_, not on the roster; an ETD rescue searched on b/y finds none.
      for (const ScanConfig& rescue_sc : ident.rescue_scans)
        ion_sets.insert(FragmentAnalysis::getIonTypesForFragmentationMethod(rescue_sc.activation));
      if (config_.quantification().screensAtMs2() && config_.quantification().has_identification_scan)
        ion_sets.insert(FragmentAnalysis::getIonTypesForFragmentationMethod(config_.quantification().identification_scan.activation));
      // FLASHTnT prints INFO lines through OPENMS_LOG_INFO when it prepares and in run() per MS2; silenced before the first
      // prepare. OpenMS 3.6 gives each thread its own log stream, which copies the global stream's targets when the thread
      // first logs: the global stream is silenced once per process (before any search worker logs), and this thread's own
      // stream every time, since it may have logged before (a test drives several engines on one thread).
      std::call_once(g_info_silenced, [] { getGlobalLogInfo().remove(std::cout); });
      getThreadLocalLogInfo().remove(std::cout);
      for (const std::vector<std::string>& ions : ion_sets)
      {
        const auto prepare_start = std::chrono::steady_clock::now();
        Param params = ProteomeSearch::parametersFor(ident.flashtnt);
        params.setValue("ion_type", ions);
        // ADR-0064 d.3 / ADR-0067 d.7: a run that reads reporters at MS3 searches every cysteine as iodoTMT-labelled, an
        // entry of identification.fixed_mods that Config added and parametersFor passed on.
        auto proteome = std::make_unique<ProteomeSearch>(reference, params);
        if (proteome->reference().empty())
          throw std::invalid_argument("Config: identification.reference has no target entry; nothing could be identified (ADR-0061).");
        const auto prepare_ms = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - prepare_start).count();
        EventLine() << "[SEARCH-PREPARE] ion_types=" << ListUtils::concatenate(ions, ",") << " entries=" << proteome->reference().size()
                  << " ms=" << prepare_ms;
        EventLog::say(OperatorKind::Info, "Reference: " + std::to_string(proteome->reference().size()) + " entries, ion types "
                                              + std::string(ListUtils::concatenate(ions, ",")) + " (prepared in " + std::to_string(prepare_ms) + " ms)");
        proteomes_.emplace(ions, std::move(proteome));
      }
      const int threads = ident.search_threads;
      search_pool_ = std::make_unique<SearchPool>(threads, static_cast<size_t>(kSearchBacklogPerThread * threads), [this]
      {
  #ifdef _OPENMP
        omp_set_num_threads(4);
  #endif
        // this thread's Workers, one per prepared search (ADR-0061 push 4c), destroyed at thread exit inside stop()
        for (const auto& [ions, proteome] : proteomes_)
          t_search_workers[ions] = std::make_unique<ProteomeSearch::Worker>(*proteome);
      });
    }

    // Initialize FAIMS CV atomic for getNextScanCommand reads.
    // relaxed is safe: no other thread can observe this object before construction completes.
    current_faims_cv_.store(faims_.isEnabled() ? faims_.currentCV() : 0.0, std::memory_order_relaxed);

    // ADR-0065 push 2: the operator view, only on a console that takes VT sequences (null on a pipe or a file).
    board_.setLogDir(config_.runtime().log_dir);
    // The board's coverage is the pooled rows' coverage_pct, and an MS3 that raises it says so (ADR-0065).
    tracker_.setPooledObserver([this](const ProteoformTracker::PooledUpdate& u) {
      if (auto line = board_.onPooled(u.precursor_id, u.nominal_mass, u.trigger, u.trigger_scan_id, u.coverage))
        EventLog::say(OperatorKind::Ms3, *line);
    });
    view_ = ConsoleView::start([this] { return boardSnapshot_(); });
  }

  BoardSnapshot FLASHIda::boardSnapshot_() const
  {
    return board_.snapshot(config_.targeting().rt_window, config_.global().duration,
                           search_pool_ ? search_pool_->waiting() : 0, search_pool_ ? search_pool_->backlog() : 0);
  }

  // Stop the pool FIRST: a running apply touches the tracker, the queue and the logger, and members are
  // destroyed only after this body returns. Waiting jobs are discarded; a running one finishes.
  FLASHIda::~FLASHIda()
  {
    if (view_) view_->stop();   // ADR-0065: the render thread reads the pool's backlog, so it stops first
    if (search_pool_) search_pool_->stop();
    // The run summary, in every mode: on the console as plain lines, in events.log as [OP-SUMMARY].
    try { ConsoleView::printSummary(boardSnapshot_(), view_ && view_->utf8()); }
    catch (...) {}   // a summary is never worth an exception out of a destructor
    view_.reset();   // restores the console's mode and code page
  }

  /**
   * @brief The MS1 SURVEY arm: deconvolve -> select top-N -> push MS2 (or CE sweep) -> FAIMS cycle.
   *
   * Extracted VERBATIM from processScan's `ms_level == 1` branch (ADR-0042). Nothing here changed;
   * the extraction exists so that the branch can fork into a deciding arm and an observing one with
   * NOTHING AFTER THE FORK -- which is what makes a side effect added to this function unreachable
   * from a monitor scan by construction rather than by a guard someone has to remember.
   *
   * The `selection == None` early return deliberately stays in processScan rather than moving here:
   * it returns without writing a scan_results row, and that asymmetry is documented at the bottom
   * of processScan.
   *
   * @return the number of commands pushed, which becomes processScan's return_code.
   */
  void FLASHIda::observeMonitoringMS1_(Deconvolution& d, const Config& cfg,
                                       const double* mzs, const double* ints, int length,
                                       double rt, double faims_cv,
                                       IdaLogger::ScanRowDescriptor& results_row)
  {
    // The WHOLE observing arm. Read the `static` note on the declaration before adding a line here:
    // nothing in this function can reach an acquisition decision, and that is enforced by the
    // absence of `this` rather than by anyone remembering.
    d.deconvolveMS1(mzs, ints, length, rt, faims_cv);

    // Order the masses the way a survey's row orders them, so a monitor row and a survey row can be
    // read down the same column. This is the RANKING sort only -- the inclusion-priority pass that
    // follows it in PrecursorSelection is a selection decision and is deliberately not called.
    sortByLevelMetric(d.deconvolvedMS1(), cfg, 1);

    results_row.mass_count      = static_cast<int>(d.deconvolvedMS1().size());
    // Engine-owned and outlives processScan (monitor_deconv_ is a FLASHIda member), which is the
    // invariant ScanRowDescriptor::deconv_spectrum documents.
    results_row.deconv_spectrum = &d.deconvolvedMS1();

    // commands_pushed stays 0, child_ids stays empty, and every other field keeps its sentinel --
    // all of which is the truth about a scan that decided nothing.
    //
    // NO ida.log entry, deliberately. That file is the record of acquisition DECISIONS; a monitor
    // scan makes none. Its entry would read "- 0 targets", which BOTH readers
    // (IdaLogger::parseFLASHIdaLog and PrecursorSelection's target_log_files loader) skip by design
    // -- so it would carry nothing to any reader while adding noise to the decision record.
    // (FLASHDeconv no longer reads ida.log at all -- ADR-0046.)
  }

  int FLASHIda::runSurveyMS1_(const double* mzs, const double* ints, int length, double rt,
                              double faims_cv, int parent_tracking_id, const ScanCommand& parent_ctx,
                              int instrument_scan_number,
                              IdaLogger::ScanRowDescriptor& results_row,
                              std::vector<std::string>& child_ids)
  {
    // Survey re-planning, the fold: what the drain committed since the last survey, and that survey's own
    // survey-level stamps, enter acquisition memory BEFORE this survey reads it. Memory holds committed
    // decisions only; a decision still waiting in the queue is in no one's memory but its plan unit's.
    selection_.applyStamps(queue_.takeCommitted());
    selection_.applyStamps(survey_level_stamps_);

    int n = selection_.filterAndRank(mzs, ints, length, rt, 1, faims_cv, parent_ctx.orbitrap_resolution);   // ADR-0078: the charge check's R
    // filterAndRank writes this survey's decisions in place, because admission reads them back within the
    // survey; undo them now that it is done. They live on as the journal: per species in that species' plan
    // unit (applied when the drain commits it), the survey-level rest held for the next survey's fold.
    // The ONLY rollback call, and it follows an MS1 filterAndRank by construction.
    selection_.rollbackAcquisitionMemory();
    const SelectionJournal& journal = selection_.journal();
    survey_level_stamps_ = journal.survey_level;

    const auto& selected = selection_.selectedPeakGroups();
    const auto& sel_charges = selection_.triggerCharges();
    std::vector<ScanCommand> ms2_commands;
    // Index-parallel to ms2_commands; points into selection_.selectedPeakGroups(), a member vector
    // that outlives the writeIDALogEntry call below.
    std::vector<const PeakGroup*> ms2_sources;
    const MSSpectrum& raw_ms1 = selection_.deconvolvedMS1().getOriginalSpectrum();

    // The plan: one unit per SPECIES, keyed by nominal mass -- the key the journal keeps its stamps under, so
    // ADR-0036 siblings (two PeakGroups of one species) fall into one unit and commit once. Units are in
    // order of first appearance and keep their commands in build order, which is the order they are queued in.
    std::vector<PlanUnit> units;
    std::map<int, size_t> unit_index_by_nominal;
    auto unitFor = [&](int nominal, UnitRole role) -> PlanUnit& {
      // The species key: selection's (PrecursorSelection::triggerNominal), the relabelled mass of a remeasured trigger.
      auto it = unit_index_by_nominal.find(nominal);
      if (it == unit_index_by_nominal.end())
      {
        PlanUnit unit;
        unit.faims_cv = faims_cv;
        unit.nominal_mass = nominal;
        unit.decision_survey_id = parent_tracking_id;
        unit.role = role;
        unit.separate = config_.targeting().precursor_charges == ChargeAcquisitionMode::Separate && role != UnitRole::Quant;
        const auto js = journal.species.find(nominal);
        if (js != journal.species.end()) unit.stamps = js->second;
        unit.stamps.nominal_mass = nominal;
        it = unit_index_by_nominal.emplace(nominal, units.size()).first;
        units.push_back(std::move(unit));
      }
      return units[it->second];
    };

    // ADR-0078: trigger i's charge-check record (empty with the check off), and the record of a command no survey
    // checked -- a re-planned remainder or a bought R -- under the check (NotChecked) and without it (empty).
    auto checkOf = [&](int i) -> std::optional<ChargeCheck::Record> {
      return i < (int)selection_.triggerChargeChecks().size() ? selection_.triggerChargeChecks()[i]
                                                              : std::optional<ChargeCheck::Record>();
    };
    const std::optional<ChargeCheck::Record> not_checked =
        config_.targeting().charge_check ? std::optional<ChargeCheck::Record>(ChargeCheck::Record{}) : std::optional<ChargeCheck::Record>();
    // The source ida.log's ChargeRange reads for trigger i: its PeakGroup, or for a remeasured trigger a copy whose charge
    // range is scaled by the measured over the anchor charge -- the PeakGroup's own range is in the charge space the check
    // refuted. Copies live in a deque so the pointers ms2_sources keeps stay valid to writeIDALogEntry.
    std::deque<PeakGroup> remeasured_sources;
    auto sourceOf = [&](int i) -> const PeakGroup& {
      const auto& rl = selection_.triggerRelabels();
      const std::optional<ChargeCheck::Record> rec = checkOf(i);
      if (i >= (int)rl.size() || !rl[i].has_value() || !rec || rec->checked_charge <= 0) return selected[i];
      PeakGroup scaled = selected[i];
      auto [lo, hi] = scaled.getAbsChargeRange();
      const double f = static_cast<double>(rec->z_meas) / rec->checked_charge;
      scaled.setAbsChargeRange(static_cast<int>(std::lround(lo * f)), static_cast<int>(std::lround(hi * f)));
      remeasured_sources.push_back(scaled);
      return remeasured_sources.back();
    };

    // Shared MS2 planning: stamp the precursor_id, measure the window's purity on this survey, and put the
    // command in its species' unit and in the IDA-log record.
    // The precursor_id is stamped BEFORE replacePlan inserts the command: replacePlan releases queue_mutex_
    // and the drain's dequeue acquires it, which is the happens-before edge stampAndPush_ relies on.
    // @p src is the PeakGroup this command was built from. Recorded index-parallel to
    // ms2_commands so ida.log's ChargeRange can report the species' real charge envelope without
    // looking the mass back up in the deconvolved spectrum -- several PeakGroups routinely share
    // one mass in a survey (ADR-0036) and each carries a different charge subset, so a lookup
    // would pick one of them arbitrarily. See ADR-0035 decision 6.
    auto plan_ms2_command = [&](PlanUnit& unit, const ScanCommand& c, int precursor_id, const PeakGroup& src,
                                const std::optional<ChargeCheck::Record>& check)
    {
      setPrecursorForTracking_(c.scan_id, precursor_id);
      double purity = -1.0;
      if (c.num_stages > 0)
      {
        const double half = c.stages[0].isolation_width / 2.0;
        purity = FragmentAnalysis::windowPurity(raw_ms1, c.stages[0].precursor_mz - half, c.stages[0].precursor_mz + half,
                                                c.precursor_intensity);
      }
      unit.commands.push_back(c);
      unit.purity.push_back(purity);
      unit.charge_check.push_back(check);
      ms2_commands.push_back(c);
      ms2_sources.push_back(&src);
    };

    if (config_.hasExploration(2))
    {
      // Exploration path: initiate CE sweep variants INSTEAD of regular MS2
      for (int i = 0; i < n; i++)
      {
        // One precursor_id per MS1-selected precursor; every CE-sweep variant of this precursor
        // shares it (they are the same MS1 selection -> same charge -> same model).
        const int precursor_id = allocPrecursorId_();
        ScanCommand ms1_ctx{};
        ms1_ctx.scan_id  = parent_tracking_id;
        ms1_ctx.faims_cv = parent_ctx.faims_cv;  // CV travels via the resolved MS1 context
        // Same index i as the production dispatch below, so a species' CE-sweep variants isolate
        // the acquisition charge set its production scan would.
        const std::vector<int>* allowed_i =
            i < (int)selection_.triggerAcquisitionSets().size() ? &selection_.triggerAcquisitionSets()[i] : nullptr;
        auto cmds = exploration_.initiate(2, selected[i], sel_charges[i], queue_, &raw_ms1, &ms1_ctx,
                                          '\0', 0, {}, {}, nullptr, nullptr, allowed_i);
        // An empty initiate returns before it mints a group (Exploration.cpp), so lastGroupId() would name the
        // previous one: only a sweep that produced commands owns a group.
        if (cmds.empty()) continue;
        PlanUnit& unit = unitFor(selection_.triggerNominal(i), UnitRole::Sweep);
        unit.sweep_group_ids.push_back(exploration_.lastGroupId());
        for (const auto& c : cmds)
          plan_ms2_command(unit, c, precursor_id, selected[i], checkOf(i));
      }
    }
    else
    {
      // Normal path: push MS2 for each precursor, for each scan config
      //
      // ADR-0040: the QUANTIFICATION GROUP is minted here, one per SPECIES per survey, and keyed
      // on NOMINAL MASS rather than on loop adjacency. Adjacency happens to hold today -- the emit
      // loop pushes a species' charges consecutively -- but ADR-0036 siblings put two PeakGroups
      // of one species in this list at slightly different masses (12351.39 / 12351.33 in the
      // committed fixtures), and those are ONE reporter population. Nominal mass is the ~1 Da bin
      // every other acquisition map already keys on, so it groups them and adjacency would not.
      std::map<int, int> quant_group_by_nominal;   // survey-local: nominal mass -> group_id
      // With quantification on, Config puts the quantification scan in the roster's PRIMARY
      // slot and holds ms_settings.ms2 back as the scan a differential verdict buys, so
      // scans[0] is the 'Q' (ADR-0038). Everything else on the roster is an ordinary 'R'.
      const bool quant_owns_primary =   // ADR-0064: scan ms3 has no screen; ms_settings.ms2 is primary
          config_.quantification().screensAtMs2() && config_.quantification().has_quant_scan;
      for (int i = 0; i < n; i++)
      {
        // One precursor_id per MS1-selected precursor; all of its MS2 scan-config commands share it.
        const int precursor_id = allocPrecursorId_();
        const auto& roster = config_.level(2).scans;
        for (size_t si = 0; si < roster.size(); ++si)
        {
          ScanConfig ms2_config = roster[si];
          const char marker = (quant_owns_primary && si == 0) ? 'Q' : 'R';
          const std::vector<int>* allowed_i =
              i < (int)selection_.triggerAcquisitionSets().size() ? &selection_.triggerAcquisitionSets()[i] : nullptr;
          ScanCommand cmd = queue_.buildMS2(selected[i], sel_charges[i], ms2_config, 2, parent_tracking_id, allowed_i, marker);
          // MS2 inherits the parent MS1's *processing* CV (the faims_cv arg), NOT parent_ctx.faims_cv:
          // in a FAIMS-skip run the MS1 command's stored CV differs from the CV it was processed at.
          cmd.faims_cv = faims_cv;
          // ADR-0078: a remeasured trigger was built at its geometry charge (the window its PeakGroup resolved) and is
          // acquired at the charge the charge check measured, its mass re-read there.
          if (i < (int)selection_.triggerRelabels().size() && selection_.triggerRelabels()[i].has_value())
            ScanCommandQueue::relabelMS2(cmd, selection_.triggerRelabels()[i]->mass, selection_.triggerRelabels()[i]->charge, marker);
          if (cmd.num_stages > 0)
          {
            const double half = cmd.stages[0].isolation_width / 2.0;
            cmd.window_snr = FragmentAnalysis::windowSnr(raw_ms1, cmd.stages[0].precursor_mz - half,
                                                         cmd.stages[0].precursor_mz + half, cmd.precursor_intensity);
          }
          PlanUnit& unit = unitFor(selection_.triggerNominal(i), quant_owns_primary ? UnitRole::Quant : UnitRole::Plain);
          plan_ms2_command(unit, cmd, precursor_id, sourceOf(i), checkOf(i));

          // Register the 'Q' with its species' group. addMember indexes on cmd.scan_id and reads the
          // window_snr/intensity set above -- both final here. It runs before replacePlan inserts the
          // command, so a unit the swap reconciles away has its group closed again below.
          if (marker == 'Q')
          {
            const int nominal = selection_.triggerNominal(i);
            auto git = quant_group_by_nominal.find(nominal);
            if (git == quant_group_by_nominal.end())
            {
              git = quant_group_by_nominal.emplace(nominal, allocQuantGroupId_()).first;
              unit.quant_group_ids.push_back(git->second);
            }
            quant_.addMember(git->second, cmd, precursor_id, parent_tracking_id);
          }
        }
      }
    }

    // What a committed species still has waiting at this CV stays adjustable in exactly two shapes: a
    // non-quant `separate` remainder (its unsent charges) and a bought R. Both are re-chosen on THIS survey.
    std::vector<int> replace_remainder_of;
    std::vector<AdjustRequest> adjust;
    {
      const ScanCommandQueue::Waiting waiting = queue_.waitingAt(faims_cv);
      // The same cap admission applied (max_charge_states, at most the 10 charges one stage isolates).
      const int cap = maxAcquisitionSetSize(config_.targeting().max_charge_states);

      // A `separate` remainder is re-derived, not fixed at its original count: the species' charges are
      // re-ranked on this survey, the ones already sent are excluded, and the remainder is what is left of
      // min(max_charge_states, |admissible here|). Nothing admissible here keeps it as decided. The new
      // remainder replaces the old one's queued commands at the swap, which re-syncs sent_charges then.
      for (const PlanUnit& old : waiting.committed_units)
      {
        if (!old.separate || old.role != UnitRole::Plain) continue;
        // An authored charge set restricts and never extends (ADR-0028): such a species is re-chosen only
        // among the authored charges it still holds stamps for.
        std::vector<int> authored;
        for (const auto& [z, stamps] : old.stamps.per_charge)
        {
          if (std::any_of(stamps.begin(), stamps.end(),
                          [](const MemoryStamp& s) { return s.kind == MemoryStamp::Kind::AuthoredAcquired; }))
            authored.push_back(z);
        }
        const int admissible = static_cast<int>(selection_.rechooseCharges(old.nominal_mass, {}, {}, std::numeric_limits<int>::max()).size());
        const int count = std::min(cap, admissible) - static_cast<int>(old.sent_charges.size());
        const auto picks = selection_.rechooseCharges(old.nominal_mass, old.sent_charges, authored, count);
        if (picks.empty()) continue;

        PlanUnit rem;
        rem.faims_cv = faims_cv;
        rem.nominal_mass = old.nominal_mass;
        rem.decision_survey_id = parent_tracking_id;
        rem.role = UnitRole::Plain;
        rem.separate = true;
        rem.committed = true; // the species committed with its first charge
        rem.sent_charges = old.sent_charges;
        rem.stamps.nominal_mass = old.nominal_mass;
        for (const auto& [z, pg] : picks)
        {
          const auto pc = old.stamps.per_charge.find(z);
          if (pc != old.stamps.per_charge.end()) rem.stamps.per_charge[z] = pc->second;
        }
        // A remainder is a new decision of this survey, so this survey is its parent; one precursor_id per
        // charge, as `separate` mints for its own selection entries.
        for (const auto& [z, pg] : picks)
        {
          const int precursor_id = allocPrecursorId_();
          for (const ScanConfig& ms2_config : config_.level(2).scans)
          {
            ScanCommand cmd = queue_.buildMS2(*pg, z, ms2_config, 2, parent_tracking_id);
            cmd.faims_cv = faims_cv;
            if (cmd.num_stages > 0)
            {
              const double half = cmd.stages[0].isolation_width / 2.0;
              cmd.window_snr = FragmentAnalysis::windowSnr(raw_ms1, cmd.stages[0].precursor_mz - half,
                                                           cmd.stages[0].precursor_mz + half, cmd.precursor_intensity);
            }
            plan_ms2_command(rem, cmd, precursor_id, *pg, not_checked);   // ADR-0078: a re-plan is never checked
          }
        }
        replace_remainder_of.push_back(old.unit_id);
        units.push_back(std::move(rem));
      }

      // A bought R (ADR-0038/0039) is re-chosen on this survey by charge_selection, but only among the charges
      // its group's Q scans covered (owner 2026-10-23); a multiplexed one re-chooses its whole set, and keeps it
      // when fewer than min_charge_states of those resolve here (ADR-0040's floor). Re-confirming the same charge
      // counts as re-chosen: the decision survey and the queue time move to this survey all the same. Otherwise
      // it goes out as decided, still attributed to the Q's survey. The species is the one it was bought for --
      // the nominal mass registered then, never the R's own mono_mass, which a rewrite moves.
      const int min_set = std::max(1, config_.targeting().min_charge_states);
      for (const auto& [r, covered, nominal] : waiting.adjustable)
      {
        if (std::abs(r.faims_cv - faims_cv) >= 1e-6) continue; // only a survey at its own CV re-plans it
        if (covered.empty()) continue;                       // never "unrestricted"; registration refuses it too
        const bool multiplexed = r.stage0_notch_count > 0;
        const auto picks = selection_.rechooseCharges(nominal, {}, covered, multiplexed ? cap : 1);
        if (picks.empty()) continue;
        if (multiplexed && static_cast<int>(picks.size()) < min_set) continue;
        ScanCommand rewritten = ScanCommandQueue::reisolate(r, picks, config_.targeting().max_isolation_width, 'R');
        const double half = rewritten.stages[0].isolation_width / 2.0;
        const double lo = rewritten.stages[0].precursor_mz - half;
        const double hi = rewritten.stages[0].precursor_mz + half;
        rewritten.window_snr = FragmentAnalysis::windowSnr(raw_ms1, lo, hi, rewritten.precursor_intensity);
        adjust.push_back({r.scan_id, rewritten, parent_tracking_id,
                          FragmentAnalysis::windowPurity(raw_ms1, lo, hi, rewritten.precursor_intensity),
                          config_.targeting().charge_check ? std::optional<ChargeCheck::Record>(ChargeCheck::Record{}) : std::optional<ChargeCheck::Record>()});   // ADR-0078: a re-plan is never checked
      }
    }

    // The swap: this survey's plan replaces the still-uncommitted work of its CV in one queue_mutex_ hold.
    // Committed units stay; a unit whose species the drain committed since the fold is reconciled away.
    beforeReplan_();
    const ReplanResult replan = queue_.replacePlan(faims_cv, std::move(units), adjust, replace_remainder_of);

    // Outside the queue lock: what left the queue -- dropped from an older plan, or reconciled out of this
    // one -- undoes its side effects. Groups were opened and precursor ids stamped when it was planned.
    for (int g : replan.dropped_quant_groups) quant_.closeGroup(g);
    for (int g : replan.reconciled_quant_groups) quant_.closeGroup(g);
    for (int g : replan.dropped_sweep_groups) exploration_.dropGroup(g);
    for (int g : replan.reconciled_sweep_groups) exploration_.dropGroup(g);
    forgetTracking_(replan.dropped_scan_ids);
    forgetTracking_(replan.reconciled_scan_ids);
    EventLine() << "[REPLAN] cv=" << faims_cv << " survey=" << ScanCommandQueue::encode(parent_tracking_id) << " kept=" << replan.kept
              << " dropped=" << replan.dropped_scan_ids.size() << " added=" << replan.added << " adjusted=" << replan.adjusted;
    {
      // ADR-0065: the operator's line for this decision survey, from the counts the [REPLAN] event logs.
      std::ostringstream op;
      op << '#' << ScanCommandQueue::encode(parent_tracking_id);
      if (faims_.isEnabled()) op << "  cv " << faims_cv;
      op << "  " << selection_.deconvolvedMS1().size() << " species, selected " << selected.size() << ", plan kept "
         << replan.kept << " added " << replan.added << " dropped " << replan.dropped_scan_ids.size();
      EventLog::say(OperatorKind::Ms1, op.str());
      board_.onPlanned(replan.kept + replan.added);
    }

    // The survey's record covers the commands it actually queued: a reconciled one never was.
    if (!replan.reconciled_scan_ids.empty())
    {
      const std::set<int> reconciled(replan.reconciled_scan_ids.begin(), replan.reconciled_scan_ids.end());
      std::vector<ScanCommand> inserted;
      std::vector<const PeakGroup*> inserted_sources;
      for (size_t k = 0; k < ms2_commands.size(); ++k)
      {
        if (reconciled.count(ms2_commands[k].scan_id) > 0) continue;
        inserted.push_back(ms2_commands[k]);
        inserted_sources.push_back(ms2_sources[k]);
      }
      ms2_commands = std::move(inserted);
      ms2_sources = std::move(inserted_sources);
    }
    const int commands_pushed = static_cast<int>(ms2_commands.size());

    // IDA log entry (MS1 only).
    // ida.log keeps the instrument's minutes: the target-log loader reads it back as minutes
    // (ADR-0035, ADR-0051).
    logger_.writeIDALogEntry(rt / 60.0, parent_tracking_id, instrument_scan_number,
                             ms2_commands, ms2_sources, selection_.deconvolvedMS1(), replan.dropped_scan_ids);

    for (const auto& c : ms2_commands)
      child_ids.push_back(ScanCommandQueue::encode(c.scan_id));
    int ms1_mass_count = static_cast<int>(selection_.deconvolvedMS1().size());
    results_row.mass_count      = ms1_mass_count;
    results_row.commands_pushed = commands_pushed;
    results_row.child_ids       = child_ids;
    results_row.deconv_spectrum = &selection_.deconvolvedMS1();

    // FAIMS CV cycling: update skip policy, advance to next CV, push MS1.
    // isCycling(), not isEnabled(): with a single configured CV the "next" CV is always the
    // current one, so this would push a redundant priority-0 MS1 after every MS1 and double the
    // survey rate for no gain. A fixed-CV run still gets its CV -- it travels on every command
    // via current_faims_cv_, it just never transitions (ADR-0012).
    if (faims_.isCycling())
    {
      double current_cv = faims_.currentCV();
      faims_.updateSkip(current_cv, commands_pushed);

      double next_cv = faims_.advanceToNextCV();
      ScanCommand ms1 = queue_.makeMS1();
      ms1.faims_cv = next_cv;
      ms1.scan_id = queue_.nextTrackingId();
      ms1.priority = 0;  // priority 0 to send before pending MS2s

      std::string next_ms1_id = ScanCommandQueue::encode(ms1.scan_id);
      ScanCommandQueue::writeMs1Description(ms1, ScanRole::Survey);

      queue_.push(ms1);
      EventLine() << "[TRACK-CREATE] id=" << next_ms1_id << " ms_level=1 type=cv_transition cv=" << next_cv;
    }

    // Update atomics for lock-free reads by getNextScanCommand
    publishExplorationState_();
    current_faims_cv_.store(faims_.isEnabled() ? faims_.currentCV() : 0.0, std::memory_order_release);

    return commands_pushed;
  }

  namespace
  {
    /// ADR-0047 d.9: copy the Kinetic Model's decision onto the scan_results row, verbatim. Called on
    /// both exploration arms; KineticInfo is sentinel-valued except on the group-completing row, so the
    /// copy is unconditional and the row shows exactly what the engine decided on.
    void fillKineticColumns(IdaLogger::ScanRowDescriptor& row, const Exploration::FeedResultInfo::KineticInfo& k)
    {
      row.fit_p0        = k.p0;
      row.fit_ce_max_s  = k.ce_max_s;
      row.fit_width     = k.width;
      row.k2            = k.k2;
      row.modeled_ce    = k.modeled_ce;
      row.modeled_b     = k.modeled_b;
      row.fit_points    = k.fit_points;
      row.fit_rss       = k.rss;
      row.energy_source = k.energy_source;
    }

    /// ADR-0061 push 4b: a row whose MS2 went through the search pool -- "searched", the wait from submit to
    /// search start and the search itself, in whole milliseconds. Called by the two applies only.
    void fillSearchColumns(IdaLogger::ScanRowDescriptor& row, std::chrono::steady_clock::time_point submitted,
                           std::chrono::steady_clock::time_point started, std::chrono::steady_clock::time_point finished)
    {
      row.search         = "searched";
      row.search_wait_ms = std::chrono::duration_cast<std::chrono::milliseconds>(started - submitted).count();
      row.search_ms      = std::chrono::duration_cast<std::chrono::milliseconds>(finished - started).count();
    }

    /// ADR-0048 d.4: the share the returning scan carries in the window its command isolated LAST
    /// (stage 0 of an MS2, stage 1 of an MS3) -- the same window Exploration reads for a pre-scan, so
    /// a regular row and an exploration row of the same scan are comparable. -1 when the command has no
    /// stage (never the case past the context gate) or the scan carries no signal.
    double regularRowShare(const ScanCommand& ctx, const double* mzs, const double* ints, int length)
    {
      if (ctx.num_stages <= 0) return -1.0;
      const auto& st = ctx.stages[ctx.num_stages - 1];
      return KineticModel::precursorShare(mzs, ints, length,
                                          st.precursor_mz - st.isolation_width / 2.0,
                                          st.precursor_mz + st.isolation_width / 2.0);
    }
  }

  int FLASHIda::refineRoundClose_(int precursor_id, const ScanCommand& parent_ctx, std::vector<std::string>& child_ids,
                                  IdaLogger::ScanRowDescriptor& results_row)
  {
    // Decide, then re-dispatch from the decided model through the same tail initiateNextLevel uses (planNextScans now
    // plans the decided windows as under ambiguity).
    tracker_.decideRefine(precursor_id);
    const ProteoformModel* mdl = tracker_.getModel(precursor_id);
    if (mdl == nullptr || !mdl->winner_spectrum || !mdl->winner_cmd)
    {
      // Never fall back to mdl->ms2_ctx: it is the FIRST fed scan's context, not the winner's.
      EventLine() << "[MS3-REDISPATCH] precursor_id=" << precursor_id
                << " skipped reason=" << (mdl == nullptr ? "no_model" : !mdl->winner_spectrum ? "no_winner_spectrum" : "no_winner_command");
      return 0;
    }
    // No publishExplorationState_() after this dispatch, unlike the other dispatch sites: dispatchFromModel opens an
    // exploration group only when hasExploration(3), and Config::validate refuses level-3 exploration under
    // discriminating (the only objective that reaches this close), so the re-dispatch can never open a group. Whoever
    // lifts that refusal must add the call here, or the drain never learns a group opened.
    // Local copies: planNextScans runs inside the dispatch and mutates the model these would point into.
    // config_.level(3).scans is non-empty: validate requires ms_settings.ms3 whenever mode != off.
    const std::shared_ptr<const DeconvolvedSpectrum> winner_spectrum = mdl->winner_spectrum;
    const std::shared_ptr<const ScanCommand> winner_cmd = mdl->winner_cmd;
    // The decided model's whole protein (ADR-0061 push 4b), stamped onto every re-dispatched MS2Context.
    const std::string protein = config_.identification().proteinOr(mdl->proteoform_sequence);
    auto next = exploration_.dispatchFromModel(precursor_id, *winner_spectrum, parent_ctx.faims_cv, queue_,
                                               winner_cmd.get(), &tracker_, tracker_.buildWinnerProteoformContext(precursor_id),
                                               config_.level(3).scans[0], config_.level(2).min_charge, 3,
                                               protein);
    int pushed = 0;
    stampAndPushAll_(next.commands, precursor_id);  // the re-dispatched MS3 keep the precursor's id, in one queue hold
    for (const auto& c : next.commands)
    {
      child_ids.push_back(ScanCommandQueue::encode(c.scan_id));
      pushed++;
    }
    // Cache the MS2 context of each new MS3 command, as the MS2 branch does, so it is identified on return.
    for (size_t ci = 0; ci < next.commands.size(); ++ci)
    {
      if (next.commands[ci].msn_level >= 3 && ci < next.ms3_contexts.size())
      {
        ms2_context_cache_[next.commands[ci].scan_id] = next.ms3_contexts[ci];
      }
    }
    // ADR-0066: a governed re-dispatch is swapped in as the proteoform's live plan (its contexts cached there).
    if (next.governed) pushed += pushGovernedMs3_(*next.governed, precursor_id, child_ids);
    results_row.commands_pushed = pushed;
    results_row.child_ids       = child_ids;
    return pushed;
  }

  int FLASHIda::pushGovernedMs3_(Exploration::GovernedMs3& gov, int precursor_id, std::vector<std::string>& child_ids)
  {
    // 1. Every new id carries its precursor id BEFORE the swap pushes it: the drain may dequeue it at once, and dequeue
    //    acquires the queue_mutex_ the swap releases (stampAndPush_'s rule). A reconciled id is forgotten below.
    std::map<int, std::pair<int, int>> owner_nominal_of;   // scan id -> (owner, nominal), for the sibling rule below
    std::map<int, std::string> activation_of;               // scan id -> "<activation> <CE>", for the operator line
    for (const Ms3PlanItem& item : gov.items)
    {
      for (const ScanCommand& c : item.commands)
      {
        setPrecursorForTracking_(c.scan_id, precursor_id);
        owner_nominal_of[c.scan_id] = {item.owner_precursor_id, item.nominal};
        if (c.num_stages >= 2)
        {
          std::ostringstream act;
          act << c.stages[1].activation_type << ' ' << c.stages[1].collision_energy;
          activation_of[c.scan_id] = act.str();
        }
      }
    }
    // 2. The test seam between the plan and the swap.
    beforeMs3Replan_();
    // 3. The swap, in one queue_mutex_ hold: withdraw the proteoform's unsent items, insert the new ones re-checked
    //    against what is sent now and the per-run cleavage cap.
    const int max_targets = config_.characterization().max_targets;
    const Ms3ReplanResult r = queue_.replaceMs3Plan(gov.key, std::move(gov.items), gov.snapshot_generation, max_targets);

    // 4. Outside the queue lock. Withdrawn and reconciled ids never go out: no precursor id, no MS2 context (a
    //    reconciled id never had one). Only an inserted id is cached, so it is identified when it returns.
    std::vector<int> gone(r.withdrawn_scan_ids);
    gone.insert(gone.end(), r.reconciled_scan_ids.begin(), r.reconciled_scan_ids.end());
    forgetTracking_(gone);
    for (int id : r.withdrawn_scan_ids) ms2_context_cache_.erase(id);
    const std::set<int> inserted(r.inserted_scan_ids.begin(), r.inserted_scan_ids.end());
    for (const auto& [id, ctx] : gov.contexts)
      if (inserted.count(id) > 0) ms2_context_cache_[id] = ctx;
    // A withdrawn or reconciled item keeps its stamp when a sibling of the same owner and nominal went out or is now
    // queued (separate: another charge of the mass).
    std::set<std::pair<int, int>> kept = r.committed_owner_nominals;
    for (int id : r.inserted_scan_ids)
    {
      const auto o = owner_nominal_of.find(id);
      if (o != owner_nominal_of.end() && o->second.second > 0) kept.insert(o->second);
    }
    undoMs3Items_(r.withdrawn, kept);
    undoMs3Items_(r.reconciled, kept);
    for (int id : r.inserted_scan_ids) child_ids.push_back(ScanCommandQueue::encode(id));

    // 5. An event (ADR-0065), no log column, no ida.log line (ISSUE 8).
    EventLine() << std::fixed << std::setprecision(4) << "[MS3-REPLAN] key="
                << (gov.key.accession.empty() ? std::string("-") : gov.key.accession) << ':' << gov.key.region_start << '-'
                << gov.key.region_end << '@' << gov.key.commanded_mass << " entry=" << r.entry_id << " owner=" << precursor_id
                << " withdrawn=" << r.withdrawn_scan_ids.size() << " inserted=" << r.inserted_scan_ids.size()
                << " reconciled=" << r.reconciled_scan_ids.size() << " committed_in_gap=" << r.committed_in_gap.size();

    // 6. The operator's line for this MS3 batch (ADR-0065), from what the swap actually queued: a batch the swap
    //    withdrew or refused whole shows none, and the console never names a scan that will not be acquired.
    if (!r.inserted_scan_ids.empty())
    {
      std::vector<std::string> ions;
      for (const auto& [id, ctx] : gov.contexts)
      {
        if (inserted.count(id) == 0) continue;
        const std::string ion = std::string(1, ctx.fragment_ion_type) + std::to_string(ctx.fragment_ion_index);
        if (std::find(ions.begin(), ions.end(), ion) == ions.end()) ions.push_back(ion);
      }
      std::ostringstream op;
      op << '#' << ScanCommandQueue::encode(gov.ms2_scan_id) << "  " << ions.size() << " targets ";
      for (const std::string& ion : ions) op << ' ' << ion;
      const auto act = activation_of.find(r.inserted_scan_ids.front());
      if (act != activation_of.end()) op << "  " << act->second;
      op << "  (" << r.inserted_scan_ids.size() << " scans)";
      EventLog::say(OperatorKind::Ms3, op.str());
    }
    return static_cast<int>(r.inserted_scan_ids.size());
  }

  void FLASHIda::undoMs3Items_(const std::vector<Ms3PlanItem>& items, const std::set<std::pair<int, int>>& committed_owner_nominals)
  {
    if (items.empty()) return;
    std::map<int, std::vector<Ms3PlanItem>> by_owner;
    for (const Ms3PlanItem& item : items) by_owner[item.owner_precursor_id].push_back(item);
    for (const auto& [owner, owned] : by_owner)
    {
      // ISSUE 5: a discriminating round the withdrawal completes is decided, not re-dispatched.
      if (tracker_.withdrawMs3(owner, owned, committed_owner_nominals) == ProteoformTracker::Ms3Withdrawal::RoundComplete)
        tracker_.decideRefine(owner);
    }
    // An unsent item's sweep group was never received, so it is forgotten whole.
    for (const Ms3PlanItem& item : items)
    {
      if (item.sweep_group_id <= 0) continue;
      if (!exploration_.dropGroup(item.sweep_group_id))
        EventLine(EventLevel::Warn) << "[MS3-REPLAN-INVARIANT] group=" << item.sweep_group_id
                                    << " owner=" << item.owner_precursor_id
                                    << " not dropped (unknown, or a variant was received)";
    }
    // A dropped group must not leave exploration_active_ set: it would suppress the cycle-time MS1.
    publishExplorationState_();
  }

  void FLASHIda::undoRefusedMs3_()
  {
    if (!send_gate_) return;
    const std::vector<Ms3Refused> refused = queue_.takeMs3Refused();
    if (refused.empty()) return;
    for (const Ms3Refused& r : refused)
    {
      forgetTracking_(r.scan_ids);
      for (int id : r.scan_ids) ms2_context_cache_.erase(id);
      // A refused sweep was never received (it was decided at its first variant's dequeue): its group is forgotten whole.
      if (r.sweep_group_id > 0 && !exploration_.dropGroup(r.sweep_group_id))
        EventLine(EventLevel::Warn) << "[MS3-W-INVARIANT] group=" << r.sweep_group_id
                                    << " not dropped (unknown, or a variant was received)";
    }
    // A dropped group must not leave exploration_active_ set: it would suppress the cycle-time MS1.
    publishExplorationState_();
  }

  /// ADR-0082 d.9: one update of the send gate's live offset, its numbers round-trip (17 digits; W, a float32, 9), so the
  /// CI's log check replays the sequence exactly.
  static void logOffsetUpdate(const Ms3OffsetUpdate& u)
  {
    std::ostringstream s;
    s << "[W-OFFSET] id=" << ScanCommandQueue::encode(u.scan_id) << " y=" << u.y << std::setprecision(9) << " w=" << u.w_static
      << std::setprecision(17) << " q=" << u.q << " d=" << u.d << " n=" << u.n;
    EventLine() << s.str();
  }

  /// ADR-0082 d.9: the outcome of an MS3 -- whether it has an identification row, i.e. >= 1 matched fragment.
  static bool hasMs3Row(const std::vector<IdaLogger::IdRowDescriptor>& id_rows, const std::string& tracking_id)
  {
    return std::any_of(id_rows.begin(), id_rows.end(), [&tracking_id](const IdaLogger::IdRowDescriptor& r) {
      return r.ms_level == 3 && r.tracking_id == tracking_id;
    });
  }

  void FLASHIda::writeMs3GateRecords_(const std::vector<Ms3GateRecord>& records)
  {
    for (const Ms3GateRecord& r : records)
    {
      logger_.writeMs3GateRow(r);
      if (r.sent) continue;
      EventLine ev(r.decision == ms3SendDecisionName(Ms3SendDecision::WNotFinite) ? EventLevel::Warn : EventLevel::Info);
      ev << "[MS3-W] id=" << ScanCommandQueue::encode(r.cmd.scan_id) << " parent=" << r.plan.parent_id
         << " unit=" << r.unit_kind << ':' << r.unit << " sent_before=" << r.sent_before << '/' << r.list_length
         << " w_live=" << r.eval.w_live << " threshold=" << r.threshold << " reason=" << r.decision;
      if (r.plan.sweep_group_id > 0) ev << " sweep=" << r.plan.sweep_group_id;
    }
  }

  void FLASHIda::undoExpiredMs3_()
  {
    undoRefusedMs3_();   // ADR-0082: the ungoverned MS3 the send gate refused
    if (!config_.characterization().per_proteoform) return;   // the inbox is only ever filled by governed items
    const Ms3Expired expired = queue_.takeMs3Expired();
    if (expired.items.empty()) return;
    std::vector<int> ids;
    for (const Ms3PlanItem& item : expired.items)
      for (const ScanCommand& c : item.commands) ids.push_back(c.scan_id);
    forgetTracking_(ids);
    for (int id : ids) ms2_context_cache_.erase(id);
    undoMs3Items_(expired.items, expired.committed_owner_nominals);
  }

  void FLASHIda::writeRows_(const IdaLogger::ScanRowDescriptor& row, const std::vector<IdaLogger::IdRowDescriptor>& id_rows,
                            const Ms1ForBuffer* ms1)
  {
    const uint64_t resolve_ts = logger_.writeScanResultRow(row);
    for (const auto& r : id_rows) logger_.writeIdentificationRow(r);
    if (!send_gate_) return;   // the state below is the send gate's only (ADR-0082)

    if (row.ms_level == 2)
    {
      // The parent side of a later MS3 plan of this MS2 (a sweep winner's): its rows as printed -- scan_results'
      // counts, share and coverage, the first identification row the writer writes (one with a proteoform and fragments).
      WitnessParentRow p;
      p.mass_count = static_cast<double>(row.mass_count);
      p.precursor_share = asLoggedSig6(row.precursor_share);
      p.tic_coverage = asLoggedSig6(row.tic_coverage);
      p.fragment_count = static_cast<double>(row.fragment_count);
      p.tag_count = static_cast<double>(row.tag_count);
      for (const auto& r : id_rows)
      {
        if (r.ms_level != 2 || r.tracking_id != row.tracking_id) continue;
        if (r.match.proteoform_sequence.empty() || r.match.fragments.empty()) continue;   // the writer skips it too
        p.id_score = asLoggedFixed4(r.match.identification_score);
        p.ms2_ions = static_cast<double>(std::max<size_t>(r.match.fragments.size(), 1));
        break;
      }
      if (witness_parent_rows_.emplace(row.tracking_id, p).second)
      {
        witness_parent_order_.push_back(row.tracking_id);
        while (witness_parent_order_.size() > 20000)
        {
          witness_parent_rows_.erase(witness_parent_order_.front());
          witness_parent_order_.pop_front();
        }
      }
    }

    // The last MS1: any MS1 row (a survey, a Monitor or a Window MS1, any CV), its masses and summed per-charge
    // intensities as the row prints them, stamped with the row's resolve_ts; it counts for the queue inputs. With its
    // centroids, it enters the send gate's buffer.
    if (row.ms_level == 1)
    {
      WitnessLastMs1 last;
      last.resolve_ts = resolve_ts;
      last.tracking_id = row.tracking_id;
      if (row.deconv_spectrum != nullptr)
        for (size_t i = 0; i < row.deconv_spectrum->size(); ++i)
        {
          const PeakGroup& pg = (*row.deconv_spectrum)[i];
          const auto [lo, hi] = pg.getAbsChargeRange();
          double sum = 0.0;
          for (int z = lo; z <= hi; ++z)
            if (pg.getChargeIntensity(z) > 0) sum += asLoggedSig6(pg.getChargeIntensity(z));
          last.masses.emplace_back(asLoggedSig6(pg.getMonoMass()), sum);
        }
      if (ms1 == nullptr)
      {
        send_gate_->onMs1(last, nullptr);
        return;
      }
      // SPEC 3: every centroid as received with intensity > 0, m/z ascending, 64-bit; the ion current their sum.
      BufferedSurvey s;
      s.tracking_id = row.tracking_id;
      s.resolve_ts = resolve_ts;
      s.kind = ms1->kind;
      s.mz.reserve(static_cast<size_t>(std::max(ms1->length, 0)));
      s.intensity.reserve(static_cast<size_t>(std::max(ms1->length, 0)));
      bool sorted = true;
      for (int i = 0; i < ms1->length; ++i)
      {
        if (!(ms1->intensity[i] > 0)) continue;
        if (!s.mz.empty() && ms1->mz[i] < s.mz.back()) sorted = false;
        s.mz.push_back(ms1->mz[i]);
        s.intensity.push_back(ms1->intensity[i]);
        s.ion_current += ms1->intensity[i];
      }
      if (!sorted)
      {
        std::vector<size_t> o(s.mz.size());
        for (size_t i = 0; i < o.size(); ++i) o[i] = i;
        std::stable_sort(o.begin(), o.end(), [&s](size_t a, size_t b) { return s.mz[a] < s.mz[b]; });
        std::vector<double> mz(o.size()), it(o.size());
        for (size_t i = 0; i < o.size(); ++i)
        {
          mz[i] = s.mz[o[i]];
          it[i] = s.intensity[o[i]];
        }
        s.mz.swap(mz);
        s.intensity.swap(it);
      }
      s.centroid_count = s.mz.size();
      send_gate_->onMs1(last, &s);
    }
  }

  void FLASHIda::fillWitnessPlan_(WitnessPlanContext& ctx, const ScanCommand& parent_ms2)
  {
    ctx.plan_ts = EngineClock::nowMs();
    ctx.survey_id = std::string(parent_ms2.parent_scan_id);
    ctx.mass_ms2 = parent_ms2.num_stages > 0 ? asLoggedFixed4(parent_ms2.mono_mass) : std::numeric_limits<double>::quiet_NaN();
    // x_ms1_plan from the last MS1 row (any kind) resolved at or before t (missing before the first one); the survey kind
    // the send-time peak features will read, fixed now (ADR-0082 d.3); the MS1 count surveys_since_plan starts from.
    const Ms3SendGate::PlanView v = send_gate_->planView(ctx.survey_id, ctx.mass_ms2, ctx.plan_ts);
    ctx.x_ms1_plan = v.x_ms1_plan;
    ctx.last_ms1_id = v.last_ms1_id;
    ctx.last_ms1_ts = v.last_ms1_ts;
    ctx.buffer_kind = v.kind;
    ctx.ms1_resolved_at_plan = v.ms1_resolved;
  }

  std::unique_ptr<WitnessPlanContext> FLASHIda::witnessContext_(const ScanCommand& parent_ctx,
                                                                const DeconvolvedSpectrum* row_spec,
                                                                const IdaLogger::ScanRowDescriptor& results_row,
                                                                const std::string& parent_id_str)
  {
    if (!send_gate_) return nullptr;
    auto ctx = std::make_unique<WitnessPlanContext>();
    ctx->parent_id = parent_id_str;
    ctx->parent_path = "regular";
    // The parent MS2's scan_results row: its mass count and precursor share (both known before its search); the rest
    // of its row and its identification row are completed from the search (Exploration::completeWitnessContext).
    ctx->parent.mass_count = static_cast<double>(row_spec != nullptr ? row_spec->size() : 0);
    ctx->parent.precursor_share = asLoggedSig6(results_row.precursor_share);
    fillWitnessPlan_(*ctx, parent_ctx);
    return ctx;
  }

  std::unique_ptr<WitnessPlanContext> FLASHIda::witnessWinnerContext_(const ScanCommand& winner_ms2)
  {
    if (!send_gate_) return nullptr;
    auto ctx = std::make_unique<WitnessPlanContext>();
    ctx->parent_id = ScanCommandQueue::encode(winner_ms2.scan_id);
    ctx->parent_path = "sweep_winner";
    const auto it = witness_parent_rows_.find(ctx->parent_id);
    if (it != witness_parent_rows_.end()) ctx->parent = it->second;   // not found: every parent input missing -> failed
    fillWitnessPlan_(*ctx, winner_ms2);
    return ctx;
  }

  int FLASHIda::waitForSearchIdle()
  {
    return search_pool_ ? search_pool_->waitIdle() : 0;
  }

  void FLASHIda::submitSearch_(std::unique_ptr<SearchPool::Job> job)
  {
    std::unique_ptr<SearchPool::Job> dropped = search_pool_->submit(std::move(job));
    if (dropped && dropped->drop) dropped->drop();
  }

  // A worker's apply step: the engine's second analysis_mutex_ acquisition site (ADR-0062). Exactly what
  // processScan did after the match, then the shared tail's writes -- scan_results row, identification rows.
  int FLASHIda::applyRegularSearch_(RegularSearch& job)
  {
    std::lock_guard<std::mutex> lock(analysis_mutex_);
    undoExpiredMs3_();   // ADR-0066: before planning, give back what expired governed MS3s took
    if (job.result.ran && reachesThreshold_(job.result.frag_result, job.parent_ctx.mono_mass))
      feedMs2Offset_(job.result.frag_result, job.parent_id_str, job.ms2_offset_ppm);
    std::vector<IdaLogger::IdRowDescriptor> id_rows;
    const int pushed = finishRegularMS2_(&job.result, false, job.spectrum, job.has_spectrum ? &job.spectrum : nullptr,
                                         job.parent_ctx, job.precursor_id, job.parent_id_str, job.rt,
                                         job.instrument_scan_number, false, job.commands_pushed, job.child_ids,
                                         job.results_row, id_rows);
    fillSearchColumns(job.results_row, job.timing.submitted, job.timing.started, job.timing.finished);
    board_.onSearchWait(static_cast<int>(job.results_row.search_wait_ms));
    board_.onSearchTime(static_cast<int>(job.results_row.search_ms));
    writeRows_(job.results_row, id_rows);
    return pushed;
  }

  int FLASHIda::applyVariantSearch_(VariantSearch& job)
  {
    std::lock_guard<std::mutex> lock(analysis_mutex_);
    undoExpiredMs3_();   // ADR-0066: before planning, give back what expired governed MS3s took
    if (reachesThreshold_(job.match, 1.0))   // a variant's PrSM at the threshold feeds the MS2 offset like any MS2
      feedMs2Offset_(job.match, job.parent_id_str, job.ms2_offset_ppm);
    Exploration::FeedResultInfo expl_result =
        exploration_.applyVariant(job.input, &job.match, false, queue_, &tracker_, job.precursor_id);
    std::vector<IdaLogger::IdRowDescriptor> id_rows;
    const int pushed = finishVariantMS2_(expl_result, static_cast<int>(job.input.deconv.size()), &job.input.deconv,
                                         job.precursor_id, job.parent_id_str, false, job.results_row, id_rows);
    fillSearchColumns(job.results_row, job.timing.submitted, job.timing.started, job.timing.finished);
    board_.onSearchWait(static_cast<int>(job.results_row.search_wait_ms));
    board_.onSearchTime(static_cast<int>(job.results_row.search_ms));
    writeRows_(job.results_row, id_rows);
    return pushed;
  }

  int FLASHIda::finishRegularMS2_(const Exploration::NextLevelSearch* searched, bool dropped,
                                   const DeconvolvedSpectrum& match_spec, const DeconvolvedSpectrum* row_spec,
                                   const ScanCommand& parent_ctx, int precursor_id, const std::string& parent_id_str,
                                   double rt, int instrument_scan_number, bool is_quant_scan, int commands_pushed,
                                   std::vector<std::string>& child_ids, IdaLogger::ScanRowDescriptor& results_row,
                                   std::vector<IdaLogger::IdRowDescriptor>& id_rows)
  {
    // Identification + MS3 targeting, gated by the SEQUENCE rather than by characterization.mode.
    // initiateNextLevel owns both, and it decides internally which of the two it performs: with mode
    // off it matches fragments and returns no commands, with mode on it also dispatches MS3. Gating
    // the CALL on level(2).selection (i.e. on mode) meant an MS2 in a mode: off run was never
    // identified at all -- no sequence tags, no fragments, no identification.tsv row.
    // The identification-row write below sits OUTSIDE this block deliberately and reads
    // ms3_targeting, which stays default-constructed when the call is skipped.
    // Also skipped on a quantification scan (ADR-0038): MS3 targets picked off a reporter-release
    // spectrum would be selected from a spectrum optimised for something else. Identification and
    // MS3 both belong to the 'R' identification scan, which is the one chosen to fragment
    // informatively -- and which this Q scan may be about to buy.
    Exploration::NextLevelResult ms3_targeting;
    std::string quant_ms3_outcome = "none";   // ADR-0064: identification.tsv quant_ms3
    if (config_.identification().enabled() && !is_quant_scan && !dropped)
    {
      // initiateNextLevel stamps each command's parent with the MS2 id (parent_ctx.scan_id) at creation.
      // It serves BOTH MS3 shapes, chosen by config_.hasExploration(3): with MS3 exploration off it
      // builds one fixed-CE MS3 per target straight from ms_settings.ms3; with it on it builds a CE
      // sweep. The `exploration_` receiver names the owning object, not a precondition on the scan.
      // Refine prints its [LEVELS]/[CANDIDATES] block inside the match below with scan=0 (the stored MS2 carries no
      // scan number), so one attribution line precedes it naming the precursor, the scan's tracking id and number.
      // ADR-0062: a search worker already ran the measuring half (searchNextLevel) on a copy of this
      // spectrum; only the acquiring half runs here. Inline (no pool) it is today's single call.
      // The plan-level inputs of the send gate, when the method has a yield gate (completed from the search's match
      // inside); every MS3 the dispatch builds is registered with the queue's gate before it is pushed (ADR-0082).
      std::unique_ptr<WitnessPlanContext> wctx = witnessContext_(parent_ctx, row_spec, results_row, parent_id_str);
      if (searched != nullptr)
      {
        ms3_targeting = exploration_.applyNextLevel(*searched, 2, match_spec, parent_ctx.faims_cv, queue_, &parent_ctx,
                                                    &tracker_, precursor_id, wctx.get());
      }
      else
      {
        if (config_.identification().method == AnnotationMethod::Refine)
          EventLine() << "[REFINE] precursor_id=" << precursor_id << " tracking_id=" << parent_id_str
                    << " scan=" << instrument_scan_number;
        ms3_targeting = exploration_.initiateNextLevel(2, match_spec, parent_ctx.faims_cv, queue_, &parent_ctx,
                                                       &tracker_, precursor_id, nullptr, wctx.get());
      }
      // ADR-0064: an identification that closes out its species buys its quantification MS3s, pushed BEFORE the
      // characterization MS3s so they go first within MS3 priority (d.6). Decided on the close-out's own predicate,
      // read before the close-out below records the species: once per close-out, never again by its later scans.
      // Never entered in ms2_context_cache_: a quantification MS3 is read for reporters, never annotated.
      if (config_.quantification().readsAtMs3() && parent_ctx.num_stages > 0
          && reachesThreshold_(ms3_targeting.proteoform_match, parent_ctx.mono_mass)
          && !selection_.hasAuthoredCharges(parent_ctx.mono_mass) && !speciesClosedOut_(parent_ctx.mono_mass, rt))
      {
        Exploration::QuantDispatch quant_ms3 = exploration_.dispatchQuant(
            precursor_id, ms3_targeting.proteoform_match, match_spec, parent_ctx.faims_cv, queue_, parent_ctx, tracker_,
            config_.quantification().ms3_quant_scan, config_.quantification().ms3_targets,
            config_.quantification().sps_windows);   // ADR-0080
        for (auto& c : quant_ms3.commands)
        {
          stampAndPush_(c, precursor_id);
          child_ids.push_back(ScanCommandQueue::encode(c.scan_id));
          commands_pushed++;
        }
        quant_ms3_outcome = quant_ms3.outcome;
        // ADR-0080: the pool of a dispatch that bought, after its commands are pushed (their ids are minted by then).
        if (!quant_ms3.commands.empty()) logger_.writeQuantMs3Rows(parent_id_str, precursor_id, quant_ms3.pool_rows);
      }
      // P5: MS3 children inherit the parent MS2's precursor_id. ADR-0082 d.6: the plan in one queue hold.
      stampAndPushAll_(ms3_targeting.commands, precursor_id);
      for (const auto& c : ms3_targeting.commands)
      {
        child_ids.push_back(ScanCommandQueue::encode(c.scan_id));
        commands_pushed++;
      }

      // Cache MS2 context for each MS3 command (for non-exploration identification.tsv)
      for (size_t ci = 0; ci < ms3_targeting.commands.size(); ++ci)
      {
        if (ms3_targeting.commands[ci].msn_level >= 3 && ci < ms3_targeting.ms3_contexts.size())
        {
          ms2_context_cache_[ms3_targeting.commands[ci].scan_id] = ms3_targeting.ms3_contexts[ci];
        }
      }
      // ADR-0066: a governed MS3 plan is swapped in as the proteoform's live plan (its contexts cached there).
      if (ms3_targeting.governed) commands_pushed += pushGovernedMs3_(*ms3_targeting.governed, precursor_id, child_ids);
    }

    // ADR-0061 d.7: a searched MS2 whose FLASHTnT number reaches the threshold closes its species out, keyed on the
    // command that isolated it. Decided before the row is pushed, which carries the verdict.
    const bool closed_out = !dropped && !is_quant_scan && parent_ctx.num_stages > 0
        && closeOutIfIdentified_(ms3_targeting.proteoform_match, parent_ctx.mono_mass, parent_ctx.stages[0].precursor_mz, rt,
                                 precursor_id);
    if (config_.identification().enabled() && !is_quant_scan && !dropped && parent_ctx.num_stages > 0)
    {
      sayIdentification(parent_id_str, ms3_targeting.proteoform_match, parent_ctx.mono_mass, closed_out,
                        config_.identification().threshold, config_.targeting().rt_window);
      board_.onResult(parent_ctx.mono_mass, parent_ctx.stages[0].charge_state, precursor_id, ms3_targeting.proteoform_match,
                      closed_out, config_.identification().threshold);
    }

    // ADR-0068: an identification scan that was searched and fell short of the close-out threshold (no proteoform, or a
    // score below it) buys its rescue set, one rescue scan per ms_settings.ms2_rescue entry in order, once per precursor
    // id (ADR-0070, rescuePrecursorFree_). Short is the complement of reachesThreshold_, so an inclusion target whose row
    // names charges -- it reaches the score but is never closed out -- buys none. The species is tested with no
    // closing-Precursor exemption: a sibling charge may have closed it out while this scan was being searched. Each
    // rescue carries this scan's precursor id, so its own return buys nothing.
    if (config_.identification().hasRescue() && !dropped && !is_quant_scan && !closed_out && parent_ctx.num_stages > 0
        && parent_ctx.mono_mass > 0.0 && !reachesThreshold_(ms3_targeting.proteoform_match, parent_ctx.mono_mass)
        && !speciesClosedOut_(parent_ctx.mono_mass, rt) && rescuePrecursorFree_(precursor_id))
    {
      const FragmentAnalysis::ProteoformMatch& m = ms3_targeting.proteoform_match;
      const bool unidentified = m.proteoform_sequence.empty() || m.fragments.empty();
      const int nominal = SpectralDeconvolution::getNominalMass(parent_ctx.mono_mass);
      std::string ids;   // the set's ids, space-separated: the id alphabet contains ';'
      for (const ScanConfig& entry : config_.identification().rescue_scans)
      {
        ScanCommand rescue = queue_.buildFollowUp(parent_ctx, entry, 'R');
        // Registered BEFORE the push: once pushed, the drain may dequeue it at once, and a registration after that
        // would leave an entry no dequeue ever erases.
        queue_.registerRescue(rescue.scan_id, nominal);
        stampAndPush_(rescue, precursor_id);
        child_ids.push_back(ScanCommandQueue::encode(rescue.scan_id));
        commands_pushed++;
        if (!ids.empty()) ids += ' ';
        ids += ScanCommandQueue::encode(rescue.scan_id);
      }
      EventLine() << "[RESCUE] precursor_id=" << precursor_id << " nominal=" << nominal
                  << " score=" << m.search_identification_score
                  << " reason=" << (unidentified ? "unidentified" : "below_threshold")
                  << " n=" << config_.identification().rescue_scans.size() << " ids=" << ids << " trigger=" << parent_id_str;
    }

    // ADR-0071: a searched identification scan whose search found a proteoform, at any score, buys one Window scan per
    // window it isolated at stage 0 -- the anchor and each notch (buyWindowScans_). "Found a proteoform" is the
    // identification row's own test, below. A completed MS2 sweep buys in finishVariantMS2_.
    if (config_.identification().window_scan && !dropped && !is_quant_scan && parent_ctx.num_stages > 0
        && !ms3_targeting.proteoform_match.proteoform_sequence.empty() && !ms3_targeting.proteoform_match.fragments.empty())
      commands_pushed += buyWindowScans_(parent_ctx, precursor_id, ScanCommandQueue::encode(parent_ctx.scan_id), child_ids);

    // Write MS2 identification row if proteoform was matched.
    // Gate on the actual match (proteoform_match), NOT on ms3_targeting.proteoform_sequence — the
    // latter is only set when found>0 (MS3 targets were selected), so an unambiguous ID that yields
    // zero MS3 targets would otherwise be dropped from identification.tsv.
    if (!ms3_targeting.proteoform_match.proteoform_sequence.empty() && !ms3_targeting.proteoform_match.fragments.empty())
    {
      Exploration::MS2Context ms2_ctx;
      ms2_ctx.proteoform_sequence = ms3_targeting.proteoform_match.proteoform_sequence;
      ms2_ctx.start_pos = ms3_targeting.proteoform_match.region_start;
      ms2_ctx.end_pos = ms3_targeting.proteoform_match.region_end;
      ms2_ctx.ptm_sites = ms3_targeting.proteoform_match.ptm_sites;
      ms2_ctx.protein_sequence = ms3_targeting.proteoform_match.proteoform_sequence;   // an MS2 match: the whole protein
      ms2_ctx.protein_accession = ms3_targeting.proteoform_match.matched_protein;
      ms2_ctx.ms1_precursor_mass = parent_ctx.mono_mass;
      ms2_ctx.ms1_precursor_mz = parent_ctx.stages[0].precursor_mz;
      ms2_ctx.ms1_precursor_charge = parent_ctx.stages[0].charge_state;
      // MS2 isolation-window reporting from the resolved command (window-SNR was recorded at MS1
      // time, keyed by this scan_id). The MS3 triplet stays 0 on MS2 rows.
      if (parent_ctx.num_stages > 0)
      {
        ms2_ctx.ms2_isolation_width = parent_ctx.stages[0].isolation_width;
        ms2_ctx.ms2_charge_intensity = parent_ctx.precursor_intensity;
        ms2_ctx.ms2_window_snr = parent_ctx.window_snr;  // Item 2: SNR travels on the command (was the queue map)
      }
      id_rows.push_back({parent_id_str, 2, 'R', ms2_ctx, ms3_targeting.proteoform_match, precursor_id, ms3_targeting.tic_coverage, ms3_targeting.proteoform_match.score});  // copy by value (ms2_ctx is local)
      id_rows.back().closed_out = closed_out;
      id_rows.back().quant_ms3 = quant_ms3_outcome;
      // ADR-0049: an MS2 row whose match Refine decided carries its record (here and on the exploration MS2
      // rows); MS3 rows never run Refine and keep the sentinels.
      fillRefineColumns(id_rows.back());
    }

    int ms2_mass_count = row_spec != nullptr ? static_cast<int>(row_spec->size()) : 0;
    const DeconvolvedSpectrum* ms2_spec = row_spec;
    std::string parent_id(parent_ctx.parent_scan_id);

    // Log the actual MS2 scan-config CE/activation/reaction (single stage) the engine used.
    std::string ms2_collision_energy = parent_ctx.num_stages > 0 ? std::to_string(parent_ctx.stages[0].collision_energy) : "0";
    std::string ms2_activation_type = parent_ctx.num_stages > 0
        ? std::string(parent_ctx.stages[0].activation_type)
        : config_.level(2).scans[0].activation;
    std::string ms2_reaction_time = parent_ctx.num_stages > 0 ? std::to_string(parent_ctx.stages[0].reaction_time) : "0";
    // Identification yield. The DISTINCTION the sentinels exist for: -1 means the tagger never ran
    // on this spectrum, 0 means it ran and read nothing. Identification runs exactly when a protein
    // sequence is configured, so that is the condition -- NOT whether it happened to match anything,
    // which is the reading 0 carries. ms3_targeting.tic_coverage is written only inside its own
    // found>0 guard and otherwise stays 0.0f, so it needs the same treatment or a spectrum that
    // matched nothing would be indistinguishable from one never examined.
    if (config_.identification().enabled() && !dropped)
    {
      results_row.tag_count      = ms3_targeting.proteoform_match.tag_count;
      results_row.fragment_count = ms3_targeting.proteoform_match.total_match_count;
      results_row.tic_coverage   = ms3_targeting.tic_coverage;
    }
    // Fill scan_results row; exploration fields stay at their sentinel defaults.
    results_row.mass_count         = ms2_mass_count;
    results_row.commands_pushed    = commands_pushed;
    results_row.child_ids          = child_ids;
    results_row.deconv_spectrum    = ms2_spec;
    results_row.parent_tracking_id = parent_id;
    results_row.collision_energy   = ms2_collision_energy;
    results_row.activation_type    = ms2_activation_type;
    results_row.reaction_time      = ms2_reaction_time;

    EventLine() << "[TRACK-RESOLVE] id=" << parent_id_str
              << " rt=" << rt
              << " commands=" << commands_pushed;

    // Update atomic for lock-free reads by getNextScanCommand
    publishExplorationState_();

    return commands_pushed;
  }

  // ADR-0071. A Window scan is an ordinary full MS1 whose scan range is one window's commanded bounds, widened by the
  // authored margin: a tribrid's quadrupole transmits only a full MS1's range, so the trap fills from that range alone.
  // Its parameters are ms_settings.window_scan's when authored, else ms_settings.ms1's. It observes and decides nothing
  // (its role does not decide, so its return takes ADR-0042's observing arm), it is not registered anywhere, so neither
  // a survey nor a close-out withdraws it, and it is uncapped.
  int FLASHIda::buyWindowScans_(const ScanCommand& ctx, int precursor_id, const std::string& trigger,
                                std::vector<std::string>& child_ids)
  {
    if (ctx.num_stages <= 0) return 0;
    struct Window { double centre; double width; int charge; };
    std::vector<Window> windows;   // the anchor, then the notches
    windows.push_back({ctx.stages[0].precursor_mz, ctx.stages[0].isolation_width, ctx.stages[0].charge_state});
    const auto notches = notchesForStage(ctx, 0);
    for (int k = 0; k < notches.second; ++k)
      windows.push_back({notches.first[k].precursor_mz, notches.first[k].isolation_width, notches.first[k].charge_state});
    const auto& own = config_.identification().window_scan_config;
    const double margin = config_.identification().window_scan_margin;
    int bought = 0;
    for (const auto& [centre, width, charge] : windows)
    {
      if (centre <= 0.0 || width <= 0.0) continue;
      ScanCommand ws = own.has_value() ? queue_.makeMS1(*own) : queue_.makeMS1();
      ws.scan_id = queue_.nextTrackingId();
      ws.first_mass = centre - width / 2.0 - margin;
      ws.last_mass = centre + width / 2.0 + margin;
      ws.priority = 0;
      ws.faims_cv = ctx.faims_cv;
      std::strncpy(ws.parent_scan_id, trigger.c_str(), sizeof(ws.parent_scan_id) - 1);
      ws.parent_scan_id[sizeof(ws.parent_scan_id) - 1] = '\0';
      ScanCommandQueue::writeWindowDescription(ws, ctx.mono_mass, charge);   // the species and this window's charge
      stampAndPush_(ws, precursor_id);
      child_ids.push_back(ScanCommandQueue::encode(ws.scan_id));
      ++bought;
    }
    if (bought > 0)
      EventLine() << "[WINDOW-SCAN] precursor_id=" << precursor_id << " trigger=" << trigger << " windows=" << bought;
    return bought;
  }

  int FLASHIda::finishVariantMS2_(Exploration::FeedResultInfo& expl_result, int mass_count,
                                   const DeconvolvedSpectrum* spectrum, int precursor_id, const std::string& parent_id_str,
                                   bool dropped, IdaLogger::ScanRowDescriptor& results_row,
                                   std::vector<IdaLogger::IdRowDescriptor>& id_rows)
  {
    stampAndPushAll_(expl_result.commands, precursor_id);   // ADR-0082 d.6: one queue hold (a cascaded MS3 plan whole)
    // Seed the parent-MS2 context of every MS3 this group dispatched, so each one identifies when it
    // returns on the regular MS3 path. Empty unless the group cascaded to MS3.
    for (const auto& [ms3_scan_id, parent_ms2_context] : expl_result.ms2_context_cache)
      ms2_context_cache_[ms3_scan_id] = parent_ms2_context;
    // ADR-0066: the group's governed next-level plan, swapped in; its inserted ids join the group's children.
    int governed_pushed = 0;
    if (expl_result.governed) governed_pushed = pushGovernedMs3_(*expl_result.governed, precursor_id, expl_result.child_ids);
    // ADR-0071 amendment: a completed MS2 sweep one of whose pre-scans found a proteoform, and which sends no
    // production scan (that scan buys as any 'R' does), buys its Window scans once, here, on the completing pre-scan.
    int window_bought = 0;
    if (config_.identification().window_scan && expl_result.window_ctx.has_value())
      window_bought = buyWindowScans_(*expl_result.window_ctx, precursor_id, parent_id_str, expl_result.child_ids);

    int expl_mass_count = mass_count;
    const DeconvolvedSpectrum* expl_spec = spectrum;
    std::string parent_id(expl_result.parent_scan_id);

    // Identification yield for an MS2 exploration VARIANT. Every MS2 variant is identified under
    // every metric (computeFragmentMatch_'s whole-protein matcher is correct at MS2), so these are
    // real readings, gated only on a sequence being configured.
    if (config_.identification().enabled() && !dropped)
    {
      results_row.tag_count      = expl_result.identification.result.tag_count;
      results_row.fragment_count = expl_result.identification.result.total_match_count;
      results_row.tic_coverage   = expl_result.metric.tic_coverage;
    }
    // Fill scan_results row in canonical order (copy expl_result.* by value — it dies at block end).
    results_row.mass_count          = expl_mass_count;
    results_row.commands_pushed     = static_cast<int>(expl_result.commands.size()) + governed_pushed + window_bought;
    results_row.child_ids           = expl_result.child_ids;
    results_row.deconv_spectrum     = expl_spec;
    results_row.parent_tracking_id  = parent_id;
    results_row.exploration_group_id = expl_result.group.group_id;
    results_row.exploration_metric  = expl_result.metric.exploration_metric;
    results_row.variant_index       = expl_result.group.variant_index;
    results_row.total_variants      = expl_result.group.total_variants;
    results_row.collision_energy    = std::to_string(expl_result.fragmentation.collision_energy);
    results_row.exploration_score   = expl_result.metric.score;
    results_row.precursor_share     = expl_result.metric.precursor_share;   // ADR-0048: every variant, every metric
    fillKineticColumns(results_row, expl_result.kinetic);                    // ADR-0047: the completing row's fit
    results_row.activation_type     = expl_result.fragmentation.activation_type;
    results_row.reaction_time       = std::to_string(expl_result.fragmentation.reaction_time);
    results_row.winner_tracking_id  = expl_result.group.winner_tracking_id;  // "" except the group-completing row

    // ADR-0061 d.7: a searched variant closes its species out like any MS2. Its commanded precursor is the group's,
    // carried on the variant's MS2 context; the row's rt is in minutes (ADR-0051), the bars in seconds.
    const Exploration::MS2Context& vctx = expl_result.identification.ms2_context;
    const bool closed_out = !dropped && !expl_result.identification.proteoform_sequence.empty()
        && closeOutIfIdentified_(expl_result.identification.result, vctx.ms1_precursor_mass, vctx.ms1_precursor_mz,
                                 results_row.rt * 60.0, precursor_id);
    if (config_.identification().enabled() && !dropped)
    {
      sayIdentification(parent_id_str, expl_result.identification.result, vctx.ms1_precursor_mass, closed_out,
                        config_.identification().threshold, config_.targeting().rt_window);
      board_.onResult(vctx.ms1_precursor_mass, vctx.ms1_precursor_charge, precursor_id, expl_result.identification.result,
                      closed_out, config_.identification().threshold);
    }

    // MS2 identification row (copy by value before expl_result goes out of scope).
    if (!expl_result.identification.proteoform_sequence.empty() && !expl_result.identification.result.fragments.empty())
    {
      id_rows.push_back({parent_id_str, 2, 'E', expl_result.identification.ms2_context, expl_result.identification.result, precursor_id, expl_result.metric.tic_coverage, expl_result.identification.result.score});
      id_rows.back().closed_out = closed_out;
      fillRefineColumns(id_rows.back());   // ADR-0049: under method refine the variant's own match is a Refine match
    }
    // C: winner-re-matched non-winner identification rows (MS2 'E'), each rendering the winner proteoform;
    // flash_extender_score = -1 marks "no own ID". Populated by Exploration after MS2 finalize.
    for (const auto& row : expl_result.identification.additional_rows)
      if (!row.identification_result.fragments.empty())
      {
        id_rows.push_back({row.tracking_id, 2, 'E', row.ms2_context, row.identification_result, precursor_id, row.tic_coverage, row.flash_extender_score});
        // ADR-0049: another variant's self-ID row carries its own Refine record; a winner-re-matched row's match
        // is built fresh by the tracker with refine null, so it stays at the sentinels.
        fillRefineColumns(id_rows.back());
      }

    publishExplorationState_();
    return static_cast<int>(expl_result.commands.size()) + governed_pushed + window_bought;
  }

  bool FLASHIda::isClosedOut_(double mass, double rt, int precursor_id)
  {
    if (closed_out_.empty()) return false;
    auto it = closed_out_.find(SpectralDeconvolution::getNominalMass(mass));
    if (it == closed_out_.end()) return false;
    if (rt - it->second.rt > config_.targeting().rt_window)
    {
      closed_out_.erase(it);   // the bar has expired with it
      return false;
    }
    return it->second.closing_precursor_ids.count(precursor_id) == 0;   // the closing Precursor finishes its own work
  }

  bool FLASHIda::reachesThreshold_(const FragmentAnalysis::ProteoformMatch& match, double commanded_mass) const
  {
    const auto& threshold = config_.identification().threshold;
    if (!threshold.has_value() || match.search_identification_score < 0.0 || match.search_identification_score < *threshold)
      return false;
    return commanded_mass > 0.0;
  }

  void FLASHIda::feedMs2Offset_(const FragmentAnalysis::ProteoformMatch& match, const std::string& tracking_id, double used_ppm)
  {
    std::vector<double> raw_errors;
    raw_errors.reserve(match.fragments.size());
    for (const auto& fm : match.fragments) raw_errors.push_back(fm.diff_ppm);   // MS2: the measured mass against theory
    mass_offsets_.onMs2(tracking_id, used_ppm, static_cast<int>(match.fragments.size()), raw_errors);
  }

  bool FLASHIda::rescuePrecursorFree_(int precursor_id)
  {
    return rescued_precursors_.insert(precursor_id).second;
  }

  bool FLASHIda::speciesClosedOut_(double mass, double rt) const
  {
    auto it = closed_out_.find(SpectralDeconvolution::getNominalMass(mass));
    return it != closed_out_.end() && rt - it->second.rt <= config_.targeting().rt_window;
  }

  bool FLASHIda::closeOutIfIdentified_(const FragmentAnalysis::ProteoformMatch& match, double commanded_mass,
                                       double isolation_mz, double rt, int precursor_id)
  {
    if (!reachesThreshold_(match, commanded_mass)) return false;
    // ADR-0061 d.10 (owner 2026-11-08): a species whose inclusion row names charges keeps walking them.
    if (selection_.hasAuthoredCharges(commanded_mass))
    {
      EventLine() << "[CLOSE-OUT-REFUSED] mass=" << commanded_mass << " reason=authored_charges";
      return false;
    }

    const int nominal = SpectralDeconvolution::getNominalMass(commanded_mass);
    std::vector<MemoryStamp> stamps;
    MemoryStamp s;
    s.value = rt;
    s.kind = MemoryStamp::Kind::CloseOutMassRt;
    s.key = nominal;
    stamps.push_back(s);
    const int integer_mz = static_cast<int>(std::round(isolation_mz));
    if (isolation_mz > 0.0)
    {
      s.kind = MemoryStamp::Kind::CloseOutMzRt;
      s.key = integer_mz;
      stamps.push_back(s);
    }
    // d.8: an inferred mass is barred on its mass bar only, and only when it is the same species seen twice.
    int inferred_nominal = 0;
    if (match.inferred_precursor_mass > 0.0)
    {
      const int n = SpectralDeconvolution::getNominalMass(match.inferred_precursor_mass);
      if (n != nominal && sameSpeciesMass(commanded_mass, match.inferred_precursor_mass, config_.level(1).tolerance_ppm))
      {
        inferred_nominal = n;
        s.kind = MemoryStamp::Kind::CloseOutMassRt;
        s.key = n;
        stamps.push_back(s);
      }
    }

    // One queue_mutex_ step: stamps into the inbox, the species' unsent units withdrawn at every CV.
    const ReplanResult r = queue_.closeOut(nominal, stamps);
    for (int g : r.dropped_quant_groups) quant_.closeGroup(g);
    for (int g : r.dropped_sweep_groups) exploration_.dropGroup(g);
    forgetTracking_(r.dropped_scan_ids);
    for (int id : r.withdrawn_rescue_ids)   // ADR-0068: bought because the identification was not enough; now it is
      EventLine() << "[RESCUE-WITHDRAWN] id=" << ScanCommandQueue::encode(id) << " nominal=" << nominal;

    ClosedOut& co = closed_out_[nominal];
    co.rt = co.closing_precursor_ids.empty() ? rt : std::max(co.rt, rt);   // a close-out only extends
    co.closing_precursor_ids.insert(precursor_id);

    {
      EventLine ev;
      ev << "[CLOSE-OUT] nominal=" << nominal << " mz=" << integer_mz << " rt=" << rt
         << " score=" << match.search_identification_score << " withdrawn=" << r.dropped_scan_ids.size()
         << " kept=" << r.kept;
      if (inferred_nominal != 0) ev << " inferred_nominal=" << inferred_nominal;
    }
    return true;
  }

  int FLASHIda::processScan(const double* mzs, const double* ints, int length,
                             double rt, int ms_level, const char* scan_description,
                             double faims_cv, int instrument_scan_number)
  {
    std::lock_guard<std::mutex> lock(analysis_mutex_);
    EventLog::setRt(rt);   // ADR-0065: the events.log prefix carries the last retention time seen
    board_.setRt(rt);
    undoExpiredMs3_();   // ADR-0066: before planning, give back what expired governed MS3s took

    // Tracking ID extraction (perspective: scan processed is parent of potential children)
    std::string parent_desc_str = scan_description ? std::string(scan_description) : "";
    if (parent_desc_str.size() < 3) return 0;
    std::string parent_id_str = parent_desc_str.substr(0, 3);
    int parent_tracking_id = queue_.decode(parent_id_str);

    // THE ECHO's role, and the ONLY gate entitled to read it (ADR-0042).
    //
    // Two copies of the role exist and they are not interchangeable. This one is decoded from the
    // description the INSTRUMENT handed back, because this gate has to run before resolvePending()
    // below and there is no engine record to consult yet. Every DECISION gate reads `cmd_role`,
    // decoded from the engine's own queued command, because that copy cannot be truncated, spoofed
    // or lost by the trailer round trip. ADR-0008/0035 separate the identity channels but never said
    // which copy of the ROLE wins; it is the engine's, everywhere except right here.
    const std::optional<ScanRole> echo_role =
        roleFromDescription(parent_desc_str.c_str(), parent_desc_str.size());

    // Skip AGC scans — calibration-only, no data to process.
    // `Agc` is the only row in kScanRoleTraits with observes == false, and an undecodable
    // description resolves as observing, so this is byte-identical to the `desc[3] == 'A'` test it
    // replaces — while also being correct for any future peakless role.
    if (!roleObserves(echo_role))
    {
      queue_.resolvePending(parent_tracking_id);
      return 0;
    }

    // Retrieve timestamps from pending map
    uint64_t enqueue_ts = 0;
    uint64_t dequeue_ts = 0;
    {
      auto peeked = queue_.peekPending(parent_tracking_id);
      if (peeked.has_value())
      {
        enqueue_ts = peeked->enqueue_timestamp_ms;
        dequeue_ts = peeked->dequeue_timestamp_ms;
      }
      else
      {
        EventLine() << "[TRACK-RESOLVE] id=" << parent_id_str << " status=not_found";
        return 0;
      }
    }

    // Stamp received timestamp (instrument → C++ handoff)
    uint64_t received_ts = static_cast<uint64_t>(
      std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now().time_since_epoch()
      ).count()
    );

    auto resolved = queue_.resolvePending(parent_tracking_id);
    if (!resolved.has_value())
    {
      // peekPending above normally guarantees this; reaching here means an upstream race.
      EventLine() << "[TRACK-RESOLVE] id=" << parent_id_str << " status=context_lost_race";
      return 0;
    }
    ScanCommand parent_ctx = resolved.value();

    // Context-support gate, validated once before branching. required_stages = the stage count this
    // level needs in its queued command; ms_level>3 is unsupported (returns 0).
    const int required_stages = (ms_level == 1) ? 0 : (ms_level == 2) ? 1 : (ms_level == 3) ? 2 : -1;
    if (required_stages < 0 || parent_ctx.msn_level != ms_level || parent_ctx.num_stages < required_stages)
    {
      EventLine() << "[TRACK-RESOLVE] id=" << parent_id_str << " status=context_unsupported"
                << " ms_level=" << ms_level << " ctx_msn=" << parent_ctx.msn_level
                << " num_stages=" << parent_ctx.num_stages;
      return 0;
    }

    // Locals shared by all levels: the scan-role flag and the child-id accumulator.
    //
    // 'F' is gone with ADR-0038, and 'C' (the tagging follow-up) with ADR-0061. What remains is
    //   'Q'  the QUANTIFICATION scan -- rostered, primary, and the only scan ever measured
    // The identification scan a differential verdict buys is an ordinary 'R', which is what keeps
    // 'R' meaning "identification MS2" in every mode. It is safe for it to be indistinguishable
    // from a rostered MS2 precisely because the screen gate below keys on 'Q' rather than on
    // "is not a follow-up": an 'R' is never re-screened, so it can never buy a second scan.
    // THE ENGINE RECORD's role -- the copy every DECISION gate reads, and the one the MS1 fork below
    // dispatches on. Not `echo_role`: see the note at its declaration. Comparing an engaged optional
    // to a ScanRole is exactly a `len >= 4 && desc[3] == ...` test, since an undecodable
    // description yields nullopt and nullopt equals no role.
    const std::optional<ScanRole> cmd_role = roleOf(parent_ctx);
    const bool is_quant_scan = (cmd_role == ScanRole::Quantification);
    std::vector<std::string> child_ids;

    // Carriers for the file-backed TSV rows (scan_results + identification): each branch fills these,
    // and they are written once after the branch dispatch below. The IDA log, the [TRACK-*] stdout
    // lines, and all side effects (queue pushes, atomics, cache erase) stay inline in each branch.
    int return_code = 0;
    IdaLogger::ScanRowDescriptor results_row{};
    std::vector<IdaLogger::IdRowDescriptor> id_rows;

    // scan_results fields that are identical in every branch — set once here. Each branch fills its
    // own branch-specific fields; the rest keep their results_row{} sentinel defaults.
    results_row.tracking_id = parent_id_str;
    results_row.ms_level    = ms_level;   // gate guarantees ms_level in {1,2,3}
    results_row.rt          = rt / 60.0;  // scan_results keeps the instrument's minutes (ADR-0051)
    results_row.enqueue_ts  = enqueue_ts;
    results_row.dequeue_ts  = dequeue_ts;
    results_row.received_ts = received_ts;

    if (ms_level == 1)
    {
      // ===== THE FORK (ADR-0042) =====
      // An MS1 either DECIDES or it OBSERVES, and the two arms share nothing below this point.
      //
      // The observing arm is tested FIRST and deliberately sits above the selection == None gate:
      // observation is not gated on a selection metric, and that gate returns before any row is
      // written. It reads cmd_role -- the ENGINE's record of what it asked for -- not the atomic, so
      // a monitor scan that returns after its sweep has already ended is still recognised as one.
      // Re-reading exploration_active_ here would make behaviour depend on when the instrument got
      // round to answering.
      if (!roleDecides(cmd_role))
      {
        // ADR-0071: a Window scan's row names the identification scan whose window it read.
        if (cmd_role == ScanRole::Window) results_row.parent_tracking_id = std::string(parent_ctx.parent_scan_id);
        if (monitor_deconv_)
          observeMonitoringMS1_(*monitor_deconv_, config_, mzs, ints, length, rt, faims_cv,
                                results_row);
        // return_code stays 0, which the host already treats as an ordinary gate rejection. No
        // bridge or C# contract moves.
      }
      // ===== MS1 SURVEY: deconvolve -> select top-N -> push MS2 (or CE sweep) -> FAIMS cycle =====
      // Selection=none: skip MS1 precursor selection entirely
      else if (config_.level(1).selection == SelectionMetric::None)
      {
        return 0;
      }
      else
      {
        return_code = runSurveyMS1_(mzs, ints, length, rt, faims_cv,
                                    parent_tracking_id, parent_ctx, instrument_scan_number,
                                    results_row, child_ids);
      }
      // NOTHING BELOW THIS LINE, and that is the seam. A monitor scan cannot acquire a decision by
      // someone adding one here, because there is no here -- any new MS1 side effect has to go
      // inside one arm or the other, which forces the author to say which. The shared tail below
      // (writeScanResultRow) runs for both arms and is the only thing they have in common.
    }
    else if (ms_level == 2)
    {
      int commands_pushed = 0;

      // Precursor ID for grounding protoeoform model
      const int precursor_id = precursorIdForTracking_(parent_tracking_id);

      // ===== MS2 (exploration variant): score variant -> push children -> fill row =====
      if (exploration_.isExplorationVariant(parent_tracking_id))
      {
        // ADR-0062: the variant is routed and deconvolved here (exploration_deconv_ is analysis state); a
        // variant with something to search is then SEARCHED on the pool, and its group completes when that
        // search returns, not when the scan did. A trap, MS3, reference-less or empty variant is never
        // matched and is applied inline, exactly as before.
        Exploration::VariantInput variant_in = exploration_.prepareVariant(parent_tracking_id, mzs, ints, length, rt);
        // ADR-0062 d.6: a closed-out species' later scans are not searched; the variant is received unscored, as a
        // dropped one is, so its group still completes.
        const bool needs_search = search_pool_ != nullptr && exploration_.variantNeedsSearch(variant_in);
        const bool skip_search = needs_search && isClosedOut_(parent_ctx.mono_mass, rt, precursor_id);
        if (skip_search) EventLine() << "[SEARCH-SKIPPED] id=" << parent_id_str << " reason=closed_out";
        if (!skip_search) board_.onReturned(parent_ctx.mono_mass, needs_search);   // ADR-0065
        if (needs_search && !skip_search)
        {
          const double board_mass = parent_ctx.mono_mass;
          auto job = std::make_shared<VariantSearch>();
          job->precursor_id = precursor_id;
          job->parent_id_str = parent_id_str;
          job->instrument_scan_number = instrument_scan_number;
          job->input = std::move(variant_in);
          job->results_row = results_row;
          job->ms2_offset_ppm = mass_offsets_.ms2.estimate();   // ADR-0081: under the submitting processScan's lock

          auto pj = std::make_unique<SearchPool::Job>();
          pj->search = [this, job]
          {
            if (before_search_) before_search_();
            job->timing.started = std::chrono::steady_clock::now();
            // The proteome search (ADR-0061 push 4c) at the variant's own tolerance and with its own activation's ion
            // types, as its match always was; the variant keeps the PrSM (input.prsm), which its group's cascade plans
            // from without searching again.
            job->input.prsm = searchProteome(proteomes_, job->input.activation_type, job->input.deconv,
                                             config_.level(2).exploration_tolerance_ppm, job->instrument_scan_number);
            if (job->input.prsm) job->input.prsm->ms2_offset_ppm = job->ms2_offset_ppm;   // FLASHIda's own match only
            // ADR-0074 d.2: FLASHTnT exposes no envelopes on its hit, so under explained_signal the worker annotates the
            // variant's best PrSM itself, on the same raw peaks, with no lock held. raw_score and bond_coverage stay the
            // search's own values.
            if (config_.level(2).exploration == ExplorationMetric::ExplainedSignal && job->input.prsm && job->input.prsm->found)
            {
              const std::vector<std::string> ions = FragmentAnalysis::getIonTypesForFragmentationMethod(job->input.activation_type);
              std::unique_ptr<FLASHAnnotatorAlgorithm>& annotator = t_annotators[ions];
              if (!annotator)
              {
                annotator = std::make_unique<FLASHAnnotatorAlgorithm>();
                annotator->setParameters(AnnotatorMetrics::parameters(ions, config_.identification().flashtnt.fixed_mod));
              }
              job->input.prsm->explained_signal =
                AnnotatorMetrics::annotateSearched(*annotator, job->input.deconv.getOriginalSpectrum(), *job->input.prsm).explained_signal;
            }
            job->match = exploration_.searchVariant(job->input);
            job->timing.finished = std::chrono::steady_clock::now();
          };
          pj->apply = [this, job] { return applyVariantSearch_(*job); };
          pj->drop = [this, job, board_mass]
          {
            // Run by submitSearch_, under the submitting processScan's analysis_mutex_.
            EventLine() << "[SEARCH-DROPPED] id=" << job->parent_id_str;
            board_.onDropped(board_mass);
            auto r = exploration_.applyVariant(job->input, nullptr, true, queue_, &tracker_, job->precursor_id);
            std::vector<IdaLogger::IdRowDescriptor> rows;
            finishVariantMS2_(r, static_cast<int>(job->input.deconv.size()), &job->input.deconv, job->precursor_id,
                              job->parent_id_str, true, job->results_row, rows);
            job->results_row.search = "dropped_backlog";   // ADR-0061 push 4b; no timing: it never searched
            writeRows_(job->results_row, rows);
          };
          job->timing.submitted = std::chrono::steady_clock::now();
          submitSearch_(std::move(pj));
          return 0;   // the row is written by the apply
        }
        Exploration::FeedResultInfo expl_result =
            variant_in.known ? exploration_.applyVariant(variant_in, nullptr, skip_search, queue_, &tracker_, precursor_id)
                             : Exploration::FeedResultInfo{};
        return_code = finishVariantMS2_(expl_result, exploration_.explorationDeconvMassCount(),
                                        exploration_.explorationDeconvSpectrum(), precursor_id, parent_id_str, skip_search,
                                        results_row, id_rows);
        if (skip_search) results_row.search = "closed_out_skip";
      }
      else
      {
        // ===== MS2 (regular): deconvolve -> quantification -> MS3 targeting -> row =====
        double precursor_mass = parent_ctx.mono_mass;
        // The HIGHEST charge this scan actually isolated, not the anchor's (ADR-0016). With a
        // co-isolated charge set every member is genuinely present in the isolation, so a fragment of
        // the highest member may itself carry that charge; capping at the anchor would discard real
        // fragments. Identical to stages[0].charge_state whenever there are no notches.
        int precursor_charge = maxIsolatedCharge(parent_ctx, 0);
        deconv_.deconvolveMSn(mzs, ints, length, rt, precursor_mass, precursor_charge, /*ms_level=*/2);

        // --- Quantification: measure THIS scan, and buy the identification scan (ADR-0038) -------
        // Gated on the scan's own mark, not on "is not a follow-up". Only a 'Q' is measured, so the
        // identification scan it buys -- an ordinary 'R' -- is never re-screened and depth stays one
        // without the marker having to distinguish a follow-up from a primary.
        if (is_quant_scan && config_.quantification().screensAtMs2())
        {
          const auto q = quant_.measure(mzs, ints, length, rt, 2, "ms2_quant");

          // Every field is logged, so what scan_results reports IS what the engine decided on.
          results_row.quant_verdict = Quantification::verdictName(q.verdict);
          results_row.quant_fold_change = q.fold_change;
          results_row.quant_p_value = q.p_value;
          results_row.quant_channels = q.channels;
          results_row.quant_condition_means = {q.condition_means[0], q.condition_means[1]};

          // ADR-0040. The buy moved from PER-SCAN to PER-GROUP. Under precursor_charges "single"
          // the group has one member, completes on this first return, and the consensus of one
          // measurement IS that measurement -- so this path is byte-identical to ADR-0039's.
          const int gid = quant_.deposit(parent_tracking_id, q);
          if (gid > 0 && quant_.isComplete(gid))
          {
            const auto cons = quant_.decide(gid);

            // The group's decision belongs to the GROUP, not to any one scan, so it is written on
            // whichever 'Q' completed it and left empty everywhere else (ADR-0056 decision 8).
            results_row.group_verdict     = Quantification::verdictName(cons.result.verdict);
            results_row.group_fold_change = cons.result.fold_change;
            results_row.group_p_value     = cons.result.p_value;
            // Empty unless an aggregate was tested: the absence and undecided paths have none.
            if (cons.result.complete) results_row.group_channels = cons.result.channels;
            results_row.group_usable      = std::to_string(cons.usable) + "/" + std::to_string(cons.members);
            results_row.group_charges     = formatGroupCharges_(cons);

            // ADR-0039's predicate, UNCHANGED: it receives the group's Result, so `identify` and
            // `enriched_in` keep working -- including the condition_means-not-fold_change trap,
            // because the aggregate carries real (geometric) means.
            if (cons.has_winner && quantBuysIdentification(cons.result, config_.quantification()))
            {
              // BOTH the geometry and the precursor_id come from the WINNER, never from the scan
              // currently returning. The group completes on its LAST member, which may well be a
              // dissenter: building from the winner's command while stamping the dissenter's
              // precursor_id would fragment one charge and file the identification -- and every MS3
              // target downstream of it -- under another charge's proteoform model.
              auto ident = queue_.buildFollowUp(cons.winner_cmd,
                                                config_.quantification().identification_scan, 'R');
              // Adjustable, never droppable: while it waits, each newer survey at its CV may re-choose its
              // charge among those the group's Q scans covered; until one does, the winner Q's survey decided
              // it. Keyed on the species' nominal mass now, before any rewrite moves the R's mono_mass. With no
              // covered charge there is nothing to move to, and it is not registered. Registered BEFORE the
              // push: once pushed, the drain may dequeue it at once, and a registration after that would leave
              // an entry no dequeue ever erases.
              if (!cons.q_covered_charges.empty())
              {
                queue_.registerAdjustable(ident.scan_id, cons.q_covered_charges, cons.winner_survey_id,
                                          SpectralDeconvolution::getNominalMass(cons.winner_cmd.mono_mass));
              }
              stampAndPush_(ident, cons.winner_precursor_id);
              child_ids.push_back(ScanCommandQueue::encode(ident.scan_id));
              commands_pushed++;
              // Only here, so "0 = nothing bought" is true (ADR-0056 decision 8); ADR-0040's column
              // wrote the winner's charge whether or not anything was bought.
              results_row.group_id_charge = cons.winner_charge;
            }
            quant_.closeGroup(gid);
          }
        }

        // ADR-0048 d.4: the share on a regular MS2 too -- the follow-up a sweep buys, a quantification
        // scan, a plain DDA MS2 -- read in stage 0's window, so a dense run is a share dataset by itself.
        // Read here, where the raw arrays still exist; nothing below depends on when it is written.
        results_row.precursor_share    = regularRowShare(parent_ctx, mzs, ints, length);

        // ADR-0062: a matched MS2 is SEARCHED on the pool. Copy what the search and its apply need -- the
        // spectrum outlives this call only as a copy, since the next MS2 overwrites deconv_ -- and return. The
        // worker matches with no lock held, then finishes the scan and writes its rows under analysis_mutex_.
        // A Q scan is never matched (ADR-0038), so it never gets here; without an identification section
        // there is no pool and nothing to match.
        // ADR-0062 d.6: a closed-out species' later scans are not searched; the scan is finished as a dropped one.
        const bool skip_search = search_pool_ != nullptr && config_.identification().enabled() && !is_quant_scan
            && isClosedOut_(parent_ctx.mono_mass, rt, precursor_id);
        if (skip_search) EventLine() << "[SEARCH-SKIPPED] id=" << parent_id_str << " reason=closed_out";
        if (!skip_search)   // ADR-0065: searched, or returned to nothing that searches it
          board_.onReturned(parent_ctx.mono_mass, search_pool_ != nullptr && config_.identification().enabled() && !is_quant_scan);
        if (search_pool_ != nullptr && config_.identification().enabled() && !is_quant_scan && !skip_search)
        {
          auto job = std::make_shared<RegularSearch>();
          job->precursor_id = precursor_id;
          job->parent_id_str = parent_id_str;
          job->parent_ctx = parent_ctx;
          job->rt = rt;
          job->instrument_scan_number = instrument_scan_number;
          job->has_spectrum = deconv_.hasStoredMS2();
          job->spectrum = deconv_.storedMS2();
          job->results_row = results_row;
          job->child_ids = child_ids;
          job->commands_pushed = commands_pushed;
          job->ms2_offset_ppm = mass_offsets_.ms2.estimate();   // ADR-0081: under processScan's lock

          auto pj = std::make_unique<SearchPool::Job>();
          pj->search = [this, job]
          {
            if (before_search_) before_search_();
            if (config_.identification().method == AnnotationMethod::Refine)
              EventLine() << "[REFINE] precursor_id=" << job->precursor_id << " tracking_id=" << job->parent_id_str
                        << " scan=" << job->instrument_scan_number;
            job->timing.started = std::chrono::steady_clock::now();
            // The proteome search (ADR-0061 push 4c) at the MS2 tolerance, as the match always was, with the ion types
            // of the activation searchNextLevel matches with (stage 0's, else the level's first scan's); its PrSM, not a
            // configured sequence, is what the match converts and the MS3 targets are chosen from.
            const std::string activation = (job->parent_ctx.num_stages > 0)
                ? std::string(job->parent_ctx.stages[0].activation_type)
                : (config_.level(2).scans.empty() ? std::string() : config_.level(2).scans[0].activation);
            FragmentAnalysis::SearchedPrSM prsm =
                searchProteome(proteomes_, activation, job->spectrum, config_.level(2).tolerance_ppm, job->instrument_scan_number);
            prsm.ms2_offset_ppm = job->ms2_offset_ppm;   // ADR-0081: FLASHIda's own match of the PrSM; the search stays raw
            job->result = exploration_.searchNextLevel(2, job->spectrum, &job->parent_ctx, &prsm);
            job->timing.finished = std::chrono::steady_clock::now();
          };
          pj->apply = [this, job] { return applyRegularSearch_(*job); };
          pj->drop = [this, job]
          {
            // Run by submitSearch_, under the submitting processScan's analysis_mutex_.
            EventLine() << "[SEARCH-DROPPED] id=" << job->parent_id_str;
            board_.onDropped(job->parent_ctx.mono_mass);
            std::vector<IdaLogger::IdRowDescriptor> no_rows;
            finishRegularMS2_(nullptr, true, job->spectrum, job->has_spectrum ? &job->spectrum : nullptr, job->parent_ctx,
                              job->precursor_id, job->parent_id_str, job->rt, job->instrument_scan_number, false,
                              job->commands_pushed, job->child_ids, job->results_row, no_rows);
            job->results_row.search = "dropped_backlog";   // ADR-0061 push 4b; no timing: it never searched
            writeRows_(job->results_row, no_rows);
          };
          job->timing.submitted = std::chrono::steady_clock::now();
          submitSearch_(std::move(pj));
          return commands_pushed;   // the row is written by the apply
        }

        return_code = finishRegularMS2_(nullptr, skip_search, deconv_.storedMS2(),
                                        deconv_.hasStoredMS2() ? &deconv_.storedMS2() : nullptr, parent_ctx, precursor_id,
                                        parent_id_str, rt, instrument_scan_number, is_quant_scan, commands_pushed,
                                        child_ids, results_row, id_rows);
        if (skip_search) results_row.search = "closed_out_skip";
      }
    }
    else if (ms_level == 3)
    {
      // Precursor ID for grounding protoeoform model
      const int precursor_id = precursorIdForTracking_(parent_tracking_id);

      // ===== MS3 (exploration variant): score variant -> push children -> fill row =====
      if (exploration_.isExplorationVariant(parent_tracking_id))
      {
        auto expl_result = exploration_.feedResult(parent_tracking_id, mzs, ints, length, rt, queue_, &tracker_, precursor_id);
        stampAndPushAll_(expl_result.commands, precursor_id);   // ADR-0082 d.6: one queue hold
        // ADR-0066: a governed plan, swapped in (an MS3 group's completion makes none today; kept with the other sites).
        int governed_pushed = 0;
        if (expl_result.governed) governed_pushed = pushGovernedMs3_(*expl_result.governed, precursor_id, expl_result.child_ids);
        // Seed the parent-MS2 context of the production MS3 a completed MS3 group re-acquires (overrides
        // set); that scan is not a variant, so it returns on the regular MS3 path and needs the lookup.
        for (const auto& [ms3_scan_id, parent_ms2_context] : expl_result.ms2_context_cache)
          ms2_context_cache_[ms3_scan_id] = parent_ms2_context;

        // Retire this variant's own cache entry (a different key from the ones just seeded above, which
        // belong to newly built commands). An MS3 exploration variant is dispatched through the same
        // initiateNextLevel path as a regular MS3, so it was given a parent-MS2 context — but it returns
        // HERE, and this branch never reads the cache. Without the erase the entry lives for the rest of
        // the run: nothing else is keyed on it and only the regular MS3 branch erases. Matches the
        // established one-shot policy (a context is consumed by the scan it was minted for, so a
        // duplicate or late MS3 yields no row).
        ms2_context_cache_.erase(parent_tracking_id);

        int expl_mass_count = exploration_.explorationDeconvMassCount();
        const DeconvolvedSpectrum* expl_spec = exploration_.explorationDeconvSpectrum();
        std::string parent_id(expl_result.parent_scan_id);

        // MS3 exploration variant. tag_count/fragment_count stay at -1: an MS3 spectrum is scored against
        // a known ladder rather than re-tagged for identity, so a count here would describe the
        // sub-fragment spectrum, not the precursor. tic_coverage IS real on MS3 and is reported.
        results_row.tic_coverage        = expl_result.metric.tic_coverage;
        // Logging
        results_row.mass_count          = expl_mass_count;
        results_row.commands_pushed     = static_cast<int>(expl_result.commands.size()) + governed_pushed;
        results_row.child_ids           = expl_result.child_ids;
        results_row.deconv_spectrum     = expl_spec;
        results_row.parent_tracking_id  = parent_id;
        results_row.exploration_group_id = expl_result.group.group_id;
        results_row.exploration_metric  = expl_result.metric.exploration_metric;
        results_row.variant_index       = expl_result.group.variant_index;
        results_row.total_variants      = expl_result.group.total_variants;
        // MS3-exploration rows always log the 2-stage "ms2;ms3" CE/activation/reaction (stage[0] MS2
        // isolation ; stage[1] MS3 fragmentation). stage0_* is always populated on the MS3 branch
        // (buildMS3 emits 2 stages with the real MS2 params), so the single-stage form is unreachable.
        results_row.collision_energy = std::to_string(expl_result.fragmentation.stage0_collision_energy) + ";" + std::to_string(expl_result.fragmentation.collision_energy);
        results_row.activation_type  = expl_result.fragmentation.stage0_activation_type + ";" + expl_result.fragmentation.activation_type;
        results_row.reaction_time    = std::to_string(expl_result.fragmentation.stage0_reaction_time) + ";" + std::to_string(expl_result.fragmentation.reaction_time);
        results_row.exploration_score   = expl_result.metric.score;
        results_row.precursor_share     = expl_result.metric.precursor_share;   // ADR-0048: stage 1's window
        fillKineticColumns(results_row, expl_result.kinetic);                    // ADR-0047: the completing row's fit
        results_row.winner_tracking_id  = expl_result.group.winner_tracking_id;

        // Identification rows
        if (!expl_result.identification.result.fragments.empty())
          id_rows.push_back({parent_id_str, 3, 'E', expl_result.identification.ms2_context, expl_result.identification.result, precursor_id, expl_result.metric.tic_coverage, expl_result.identification.result.score});
        for (const auto& row : expl_result.identification.additional_rows)
        {
          // Winner-batch rows carry each variant's OWN tic (row.tic_coverage), not the group-completing
          // scan's, so every MS3-'E' identification row reports the tic of the scan it describes.
          if (!row.identification_result.fragments.empty())
            id_rows.push_back({row.tracking_id, 3, 'E', row.ms2_context, row.identification_result, precursor_id, row.tic_coverage, row.flash_extender_score});
        }

        // ADR-0082 d.9: a sent sweep's variants resolve at its group's completion, in arrival order, each with its own
        // outcome (its identification row; the group's rows are all known here).
        if (send_gate_)
        {
          send_gate_->onVariantArrived(parent_tracking_id);
          if (expl_result.group.completed)
            for (const Ms3OffsetUpdate& u : send_gate_->onSweepComplete(expl_result.group.group_id, [&id_rows](int id) {
                   return hasMs3Row(id_rows, ScanCommandQueue::encode(id));
                 }))
              logOffsetUpdate(u);
        }

        publishExplorationState_();
        return_code = static_cast<int>(expl_result.commands.size()) + governed_pushed;
      }
      else
      {
        // ===== MS3 (regular): reuse parent_ctx -> deconvolve -> fragment-match -> row =====
        // Reuse the resolved parent_ctx from the top (gate guarantees num_stages >= 2).
        // Do NOT re-resolve here — the pending entry is already gone.
        // The context-support gate (top of processScan) guarantees parent_ctx.num_stages >= 2 here.
        // Highest charge isolated at the MS3 stage, so a co-isolated fragment charge set keeps its
        // sub-fragments rather than having them capped at the anchor (ADR-0016). Equals
        // stages[1].charge_state when there are no notches.
        const int precursor_charge = maxIsolatedCharge(parent_ctx, 1);
        // Pair the fragment charge with the fragment mass (mono_mass_s1), not the MS2-precursor mass.
        // A consistent (mass,charge) precursor caps MS3 sub-fragment charges to the parent (fragZ <= parentZ).
        const double precursor_mass = parent_ctx.mono_mass_s1;

        int ms3_mass_count = 0;
        if (mzs != nullptr && ints != nullptr && length > 0)
        {
          deconv_.deconvolveMSn(mzs, ints, length, rt, precursor_mass, precursor_charge, /*ms_level=*/3);
          ms3_mass_count = deconv_.hasStoredMS2()
              ? static_cast<int>(deconv_.storedMS2().size()) : 0;
        }
        else
        {
          // An MS3 that arrives with no peaks must not read back the PREVIOUS MSn deconvolution: deconvolveMSn
          // clears the stored spectrum on entry (the MS2 branch calls it unconditionally), but this guard skipped
          // it, so an empty MS3 was identified, folded and logged with the last scan's masses. Clear explicitly.
          deconv_.clearStoredMS2();
        }

        const DeconvolvedSpectrum* ms3_spec = deconv_.hasStoredMS2() ? &deconv_.storedMS2() : nullptr;

        // ms3_tic must outlive the inner identification block (ms3_matches is scoped there, cache_it is erased
        // below); it feeds the identification row (moved from scan_results).
        float ms3_tic = 0.0f;
        // Commands the refine round close pushed (0 everywhere else); becomes this branch's return_code.
        int refine_pushed = 0;

        // Identification: look up MS2 context from cache and run fragment matching
        {
          auto cache_it = ms2_context_cache_.find(parent_tracking_id);
          // identification.method refine, objective discriminating (ADR-0049): every MS3 that ARRIVES returns its
          // discriminating record -- with its pieces when it deconvolved to something, with no evidence when it did
          // not (decision 9: the round completes when every MS3 has been received). true only under refine.
          const bool refine_discriminating = config_.identification().method == AnnotationMethod::Refine
              && config_.characterization().objective == CharacterizationObjective::Discriminating;
          bool refine_round_complete = false;
          if (cache_it != ms2_context_cache_.end() && ms3_spec != nullptr && !ms3_spec->empty())
          {
            const auto& cached_ms2_ctx = cache_it->second;
            // A precursor with a frame but no correct sub-ion chemistry (c/z/a/x, ADR-0054): the scoring below matches
            // nothing for it, so the scan is acquired and logged, never annotated. Say so, once per scan. 'u' and '\0'
            // have no frame at all and were never annotated (ADR-0023), so they stay silent.
            const char ion = cached_ms2_ctx.fragment_ion_type;
            if (MS3FragmentMatcher::isKnownIonClass(ion) && !MS3FragmentMatcher::isAnnotatableMs3Precursor(ion))
            {
              EventLine() << "[MS3-UNANNOTATED] precursor_id=" << precursor_id << " ion=" << ion << cached_ms2_ctx.fragment_ion_index
                        << " scan=" << parent_id_str;
            }
            // Score the returning MS3 against the LIVE WINNER proteoform held by the tracker
            // (ADR-0002), not this triggering MS2 scan's cached context. fragment_ion_type/index still
            // come from cached_ms2_ctx below. Empty context (no finalized winner) => MS3 matches nothing.
            MS3FragmentMatcher::ProteoformContext proto_ctx = tracker_.buildWinnerProteoformContext(precursor_id);

            std::vector<const DeconvolvedSpectrum*> spectra = {ms3_spec};
            std::vector<FragmentAnalysis::ProteoformMatch> ms3_matches;
            // ADR-0081: matched at the run's MS3 mass offset, which this MS3 then feeds (and the vote steps on)
            const double ms3_offset_used = mass_offsets_.ms3.estimate();
            std::vector<MS3FragmentMatcher::OffsetEvidence> ms3_evidence;
            ProteoformTracker::scoreCalibratedVariants(
              spectra,
              config_.identification().proteinOr(proto_ctx.protein_sequence),
              proto_ctx,
              cached_ms2_ctx.fragment_ion_type,
              cached_ms2_ctx.fragment_ion_index,
              ms3_offset_used,
              config_.level(3).tolerance_ppm,
              &ms3_matches,
              config_.identification().fixed_mods,
              &ms3_evidence);
            if (!ms3_evidence.empty())
            {
              const MS3FragmentMatcher::OffsetEvidence& ev = ms3_evidence[0];
              mass_offsets_.onMs3(parent_id_str, ms3_offset_used, ev.n_masses, ev.matched, ev.bonds, ev.raw_errors,
                                  ev.wide_errors);
            }
            
            // logging if fragment ions are found.
            if (!ms3_matches.empty() && !ms3_matches[0].fragments.empty())
            {
              if (ms3_mass_count > 0)
              {
                float r = static_cast<float>(ms3_matches[0].total_match_count) / static_cast<float>(ms3_mass_count);
                ms3_tic = r > 1.0f ? 1.0f : r;
              }
              id_rows.push_back({parent_id_str, 3, 'R', cached_ms2_ctx, ms3_matches[0], precursor_id, ms3_tic, ms3_matches[0].score});
              // parent_ctx, not resolved-> : `resolved` is unconditionally non-empty here (the top of
              // processScan returns on an empty resolve) and parent_ctx is its value. num_stages >= 2 is
              // likewise guaranteed by the context-support gate for ms_level 3, and ms3_spec != nullptr by
              // the enclosing if. Those three guards were always true, and reading them the other way --
              // as if a stage-less MS3 could reach this point -- is what they cost.
              {
                Ms2Params parent_ms2_params{parent_ctx.stages[0].collision_energy,
                                            std::string(parent_ctx.stages[0].activation_type),
                                            parent_ctx.stages[0].reaction_time};
                tracker_.feedScan(precursor_id, 3, parent_ms2_params, parent_tracking_id, *ms3_spec,
                                  ms3_matches[0], ms3_matches[0].score, parent_ctx);
                if (cached_ms2_ctx.fragment_ion_type != '\0')
                {
                  const std::string trig = std::string(1, cached_ms2_ctx.fragment_ion_type)
                                         + std::to_string(cached_ms2_ctx.fragment_ion_index);
                  tracker_.foldMs3(precursor_id, trig, parent_id_str);
                }
              }
            }

            // Refine/discriminating: pool this MS3's evidence on the record of its fragment mass -- whether or not
            // the winner-context match above found anything, since a scan whose pieces fit neither path still
            // returns its record.
            if (refine_discriminating)
              refine_round_complete = tracker_.recordDiscriminatingScan(precursor_id, cached_ms2_ctx.fragment_mass, *ms3_spec,
                                                                        mass_offsets_.ms3.estimate(),
                                                                        config_.level(3).tolerance_ppm);

            ms2_context_cache_.erase(cache_it);
          }
          else if (cache_it != ms2_context_cache_.end() && refine_discriminating)
          {
            // Refine/discriminating: the MS3 arrived but deconvolved to nothing. It is received with no evidence --
            // its record returns with neither path fitting -- and its context is consumed like any other's.
            const DeconvolvedSpectrum no_evidence(0);
            refine_round_complete = tracker_.recordDiscriminatingScan(precursor_id, cache_it->second.fragment_mass, no_evidence,
                                                                      mass_offsets_.ms3.estimate(),
                                                                      config_.level(3).tolerance_ppm);
            ms2_context_cache_.erase(cache_it);
          }

          // The round is complete: decide and re-dispatch (refineRoundClose_). AFTER the erase above: the re-dispatch
          // inserts into ms2_context_cache_, which may rehash and invalidate cache_it.
          if (refine_round_complete)
            refine_pushed = refineRoundClose_(precursor_id, parent_ctx, child_ids, results_row);
        }

        // ADR-0082 d.9: a gated MS3 the drain sent resolves here; its outcome feeds the live offset (a production or Q MS3
        // was not sent through the gate and feeds nothing).
        if (send_gate_)
          if (const auto u = send_gate_->onOutcome(parent_tracking_id, hasMs3Row(id_rows, parent_id_str))) logOffsetUpdate(*u);

        std::string parent_id(parent_ctx.parent_scan_id);

        // 2-stage CE/activation/reaction = MS2 isolation stage ; MS3 fragmentation stage. Always the
        // two-stage form: the context-support gate rejects an ms_level-3 scan whose command carries
        // fewer than 2 stages, so the single-stage "0"/""/"0" fallback this used to keep was dead.
        std::string ms3_collision_energy = std::to_string(parent_ctx.stages[0].collision_energy) + ";" + std::to_string(parent_ctx.stages[1].collision_energy);
        std::string ms3_activation_type  = std::string(parent_ctx.stages[0].activation_type) + ";" + std::string(parent_ctx.stages[1].activation_type);
        std::string ms3_reaction_time    = std::to_string(parent_ctx.stages[0].reaction_time) + ";" + std::to_string(parent_ctx.stages[1].reaction_time);
        // Fill scan_results row (pure acquisition event): identification payload moved off scan_results —
        // the MS3 fragment proteoform is on scan_commands.ms3_proteoform; matched_protein/tic on identification.
        // Regular MS3. tag_count/fragment_count stay at -1 for the same reason as the exploration MS3
        // row above: no tagger runs on an MS3 spectrum. ms3_tic is this scan's real matched-fragment
        // ratio and is declared outside the identification block precisely so it can be read here.
        results_row.tic_coverage       = ms3_tic;
        // commands_pushed and child_ids keep their 0/empty defaults, except after a refine round close, which writes
        // both (refineRoundClose_); exploration fields at defaults.
        results_row.mass_count         = ms3_mass_count;
        results_row.deconv_spectrum    = ms3_spec;
        results_row.parent_tracking_id = parent_id;
        results_row.collision_energy   = ms3_collision_energy;
        results_row.activation_type    = ms3_activation_type;
        results_row.reaction_time      = ms3_reaction_time;
        // ADR-0048 d.4: the share in STAGE 1's window (the fragment the MS3 isolated), never stage 0's,
        // which would measure the intact precursor and sit flat across stage-1 energies. A dense Orbitrap
        // MS3 run therefore yields the first MS3 share dataset an MS3 k2 can be fitted on.
        results_row.precursor_share    = regularRowShare(parent_ctx, mzs, ints, length);

        // ADR-0064: a quantification MS3 is read for its reporters, one verdict per scan: no group, buys nothing. It was
        // never cached for annotation, so the identification block above left it alone.
        if (is_quant_scan && config_.quantification().readsAtMs3())
        {
          // Level 2 on purpose (owner 2026-11-08): measure() builds a one-spectrum experiment, and at level 3 OpenMS's
          // IsobaricChannelExtractor looks for the MS3's parent MS2 in it and throws. The level only steers that walk,
          // as the fabricated HCD precursor steers its activation filter; the reading is the reporters either way.
          const auto q = quant_.measure(mzs, ints, length, rt, 2, "ms3_quant");
          results_row.quant_verdict = Quantification::verdictName(q.verdict);
          results_row.quant_fold_change = q.fold_change;
          results_row.quant_p_value = q.p_value;
          results_row.quant_channels = q.channels;
          results_row.quant_condition_means = {q.condition_means[0], q.condition_means[1]};
        }

        return_code = refine_pushed;
      }
    }

    // ===== Write the file-backed TSV rows once: scan_results row, then identification rows. =====
    // (IDA log + [TRACK-*] stdout stay inline in their branches.) Per-file row order is observable;
    // cross-file scan<->id order is NOT (separate TSVs, per-file golden compare in LogGoldenComparer).
    // Do not add a cross-file interleaving assertion without revisiting this.
    // Every scan that reaches here was dispatched into a branch that filled results_row; the only
    // level that leaves without a row (MS1 selection==None) returned above, so write unconditionally.
    // An MS1 row hands the send gate's buffer its centroids and its kind, the five cells scan_commands.tsv logs for its
    // command (ADR-0082: the eight peak features of an MS3 are read from it at the MS3's dequeue).
    if (ms_level == 1 && send_gate_)
    {
      Ms1ForBuffer ms1;
      ms1.mz = mzs;
      ms1.intensity = ints;
      ms1.length = length;
      ms1.kind.scan_type = roleNameOf(parent_ctx);
      ms1.kind.faims_cv = formatSig6(parent_ctx.faims_cv);
      ms1.kind.faims_enabled = std::to_string(parent_ctx.faims_enabled);
      ms1.kind.first_mass = formatFixed4(parent_ctx.first_mass);
      ms1.kind.last_mass = formatFixed4(parent_ctx.last_mass);
      writeRows_(results_row, id_rows, &ms1);
    }
    else
      writeRows_(results_row, id_rows);
    return return_code;
  }

  int FLASHIda::getNextScanCommand(ScanCommand& out)
  {
    // This runs on the INSTRUMENT EVENT THREAD and acquires analysis_mutex_ nowhere. That is the
    // contract, not an accident: processScan holds that lock across a whole MS1 deconvolution, so any
    // acquisition on this path parks the instrument for the duration. Pinned by
    // FLASHIda_ProcessScan_test::drain_completes_while_analysis_mutex_held, which covers all three
    // emitting paths separately because each used to take the lock at its own site.
    //
    // How each piece of cross-thread state is reached instead:
    //   queue_                    -- ScanCommandQueue locks queue_mutex_ internally
    //   precursor_id_by_tracking_ -- precursorIdForTracking_ locks precursor_map_mutex_ internally
    //   logger_                   -- IdaLogger serialises each stream itself
    //   exploration_active_, current_faims_cv_ -- atomics, release/acquire
    //   faims_.isEnabled()        -- NOT synchronised. Safe only because FAIMS::enabled_ is assigned
    //                                once in the FAIMS constructor and never again. That immutability
    //                                is the drain's last unsynchronised cross-thread read and is
    //                                pinned nowhere; a "disable FAIMS mid-run" feature would make it
    //                                a real race.
    double faims_cv = faims_.isEnabled() ? current_faims_cv_.load(std::memory_order_acquire) : 0.0;

    // Step 1: AGC scan if needed
    if (queue_.needsAGC())
    {
      out = queue_.makeAGC();
      out.faims_cv = faims_cv;
      out.scan_id = queue_.nextTrackingId();
      queue_.recordAGCTime();

      uint64_t now_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(
          std::chrono::steady_clock::now().time_since_epoch()).count());
      out.enqueue_timestamp_ms = now_ms;
      out.dequeue_timestamp_ms = now_ms;

      // Scan description: {3-char ID}A
      std::string id_str = ScanCommandQueue::encode(out.scan_id);
      ScanCommandQueue::writeMs1Description(out, ScanRole::Agc);

      EventLine() << "[TRACK-CREATE] id=" << id_str << " ms_level=1 type=agc";
      queue_.registerPending(out);
      // No analysis_mutex_. Taking it here would park the instrument event thread behind a whole
      // deconvolution to write one row -- see the note on analysis_mutex_ in FLASHIda.h. Serialising
      // a log stream is IdaLogger's job, not the analysis lock's.
      logger_.writeScanCommandRow(out);
      return 1;
    }

    const bool sweeping = exploration_active_.load(std::memory_order_acquire);

    // Step 2: Cycle time -- force MS1 if too long since last survey scan
    // Suppressed while any exploration group is active.
    // Queued at priority 0 (not returned immediately) so it goes through normal dequeue.
    if (config_.scheduling().cycle_time_enabled
        && !sweeping
        && queue_.msSinceLastMS1() > static_cast<uint64_t>(config_.scheduling().cycle_time_ms)
    )
    {
      ScanCommand ms1_cmd = queue_.makeMS1();
      ms1_cmd.faims_cv = faims_cv;
      ms1_cmd.scan_id = queue_.nextTrackingId();
      ms1_cmd.priority = 0;
      // (A `scan_description[3] = 'C'` used to sit here and was DEAD: the snprintf four lines below
      // overwrites the whole buffer, so a cycle-time MS1 has always gone out as 'S' -- correctly, it
      // is a survey. Removed with ADR-0038 rather than left to look like a third marker site.)
      queue_.recordMS1Time();

      std::string id_str = ScanCommandQueue::encode(ms1_cmd.scan_id);
      ScanCommandQueue::writeMs1Description(ms1_cmd, ScanRole::Survey);

      EventLine() << "[TRACK-CREATE] id=" << id_str << " ms_level=1 type=cycle_time";
      queue_.push(ms1_cmd);
      // Fall through to Step 3 (cleanup) and Step 4 (dequeue)
    }

    // Step 2b: MONITOR scan -- a periodic MS1 that lets the operator watch the source while a sweep
    // is running, and that drives NO acquisition decision (ADR-0042).
    //
    // NOT an `else` of Step 2, though the two are behaviourally complementary (Step 2 fires only
    // when nothing is sweeping, Step 2b only when something is). takeMonitorDue must be reached on
    // EVERY drain, because its `sweeping == false` path is what re-arms a level for its next
    // episode. Put this in an else and the arm survives the end of a sweep, so the next sweep
    // silently loses its anchor scan -- visible only as a missing first data point.
    //
    // Both levels are always asked, even once one has answered yes, so each consumes its own clock:
    // it is ONE MS1 and it serves both levels' purposes, so neither should stay due afterwards.
    {
      int due_level = 0;
      for (int i = 0; i < 2; ++i)
      {
        const auto& lvl_cfg = config_.level(i + 2);
        const bool lvl_sweeping = lvl_cfg.monitor_ms1_enabled
                                  && exploration_active_lvl_[i].load(std::memory_order_acquire) > 0;
        if (queue_.takeMonitorDue(i, lvl_sweeping, lvl_cfg.monitor_ms1_interval_ms) && due_level == 0)
          due_level = i + 2;
      }

      if (due_level > 0)
      {
        // ms_settings.ms1 VERBATIM, so a monitor reading is directly comparable with the run's real
        // surveys -- that comparability is the point, and it is why there is no cheaper dedicated
        // scan config. At production settings (240k, 4 microscans) this costs ~2 s.
        ScanCommand mon_cmd = queue_.makeMS1();
        mon_cmd.faims_cv = faims_cv;   // the CV the sweep froze it at; a monitor scan never advances it
        mon_cmd.scan_id  = queue_.nextTrackingId();
        // Priority 0 is MANDATORY, not a preference. Priority 3 is ADR-0031's idle-survey sentinel
        // that five role-blind drain loops break on; 1 and 2 are the sweep's own lanes, so a monitor
        // scan would queue behind the very sweep it is meant to interrupt and the authored interval
        // would never govern. 0 is the lane the cycle-time and CV-transition MS1s already use.
        mon_cmd.priority = 0;
        // NO recordMS1Time() here -- see the drain tail. A monitor scan is not a survey.
        ScanCommandQueue::writeMs1Description(mon_cmd, ScanRole::Monitor);

        EventLine() << "[TRACK-CREATE] id=" << ScanCommandQueue::encode(mon_cmd.scan_id)
                  << " ms_level=1 type=monitor lvl=" << due_level;
        queue_.push(mon_cmd);   // pushed, not returned: inherits Step 4's registerPending, the
                                // timestamps and the scan_commands.tsv row
      }
    }

    // Step 3: Cleanup expired commands
    queue_.cleanupExpired();

    // Step 4: Dequeue by priority (0 = highest -> 3 = lowest)
    auto dequeued = queue_.dequeue();

    if (!dequeued.has_value())
    {
      // Step 5: Idle survey -- the queue is drained, so emit a fallback survey MS1 at the lowest
      // priority and hand it straight back, so the instrument is never left without a command.
      //
      // There is deliberately NO AGC prescan on this path (ADR-0031). A prescan is a scheduled
      // flux measurement, emitted by Step 1 when scheduling.agc_interval_seconds has elapsed and
      // at no other time; it is not filler for an idle instrument. Fabricating one here also
      // called recordAGCTime(), which reset that very timer -- so Step 1 could only ever fire in a
      // run whose queue stayed non-empty for a whole interval, and the authored interval never
      // governed the real cadence.
      ScanCommand ms1_cmd = queue_.makeMS1();
      ms1_cmd.faims_cv = faims_cv;
      ms1_cmd.scan_id = queue_.nextTrackingId();
      ms1_cmd.priority = 3;

      std::string ms1_id_str = ScanCommandQueue::encode(ms1_cmd.scan_id);
      ScanCommandQueue::writeMs1Description(ms1_cmd, ScanRole::Survey);

      EventLine() << "[TRACK-CREATE] id=" << ms1_id_str << " ms_level=1 type=idle_ms1";

      dequeued = queue_.pushAndDequeue(ms1_cmd);

      // Re-entering dequeue() rather than returning ms1_cmd directly is what lets the idle survey
      // inherit the whole Step 4 tail below -- recordMS1Time(), the enqueue/dequeue timestamps,
      // pending_scan_map_ registration, and the log row carrying precursor_id. A bypass would get
      // none of those and would silently stop resetting the cycle-time clock.
      //
      // It is also the correct read under a concurrent processScan: if that thread pushed
      // higher-priority work BEFORE our atomic push-and-take, that command wins and ours waits at
      // priority 3. Taking under the SAME lock as the push is what makes this safe -- see
      // ScanCommandQueue::pushAndDequeue().
      //
      // The fallback below is now UNREACHABLE BY CONSTRUCTION: we pushed at a clamped priority
      // under the lock we then dequeue under, so dequeue_ always finds something, and
      // cancelByScanIds can no longer interleave either. It is retained only as a belt-and-braces
      // backstop for the hard invariant that getNextScanCommand must never return 0 for an empty
      // queue. Do NOT "restore" the old push()-then-dequeue() split to make it reachable again:
      // that gap let a concurrent drainer steal this survey, after which this thread logged its
      // local copy of a command the thief had ALREADY logged -- a duplicate tracking id, and one
      // fewer id allocated, because the thief never built a command of its own.
      if (!dequeued.has_value()) dequeued = ms1_cmd;
    }

    out = dequeued.value();
    // The added roleDecides conjunct keeps a MONITOR scan from resetting the SURVEY clock (ADR-0042).
    // It satisfies `msn_level == 1 && is_agc == 0` exactly as a survey does, so without this it would
    // stand in for one -- and that is character-for-character the ADR-0031 bug, where the idle path
    // called recordAGCTime() and the authored AGC interval silently stopped governing the cadence.
    // Here the victim would be scheduling.cycle_time: monitoring a long sweep would starve the very
    // survey the cycle time exists to force. Monitor and Window (ADR-0071) are the non-AGC roles with
    // decides == false: neither resets the survey clock.
    if (out.msn_level == 1 && out.is_agc == 0 && roleDecides(roleOf(out)))
      queue_.recordMS1Time();
    // faims_cv already set at creation time (MS2 -> parent CV, CV-transition MS1 -> next CV)
    //
    // No analysis_mutex_ -- this is the one drain site that reads shared state, and it now takes
    // only the leaf locks it actually needs. precursorIdForTracking_ locks precursor_map_mutex_
    // itself; takeMS3Proteoform locks queue_mutex_ itself. Neither can be held for longer than a
    // hash lookup, whereas analysis_mutex_ is held across a whole deconvolution.
    //
    // The VALUE read here is already final and would be even without the map lock: the write
    // happens before its queue_.push(), and the dequeue() above acquired the same queue_mutex_
    // that push released. The lock exists for the container -- a concurrent insert can rehash the
    // table while find() is walking it. See FLASHIda.h.
    //
    // Take the wide MS3 fragment ProForma stashed at buildMS3 time (empty for non-MS3 commands) so the
    // scan_commands.tsv row carries the fired MS3 target's fragment identity.
    std::string ms3pf = (out.msn_level == 3) ? queue_.takeMS3Proteoform(out.scan_id) : std::string();
    // What the survey that planned it decided it on, set at the swap; a one-shot take under queue_mutex_ like the
    // proteoform above. A command no survey decided has none.
    const std::optional<DecisionInfo> decision = queue_.takeDecisionInfo(out.scan_id);
    // ADR-0082 d.10: the send gate's decisions this dequeue made (every gated MS3 it decided before the one it returned,
    // refused or sent), written here, outside queue_mutex_: one ms3_gate.tsv row each, an [MS3-W] line per refusal.
    if (send_gate_) writeMs3GateRecords_(queue_.takeMs3GateRecords());
    logger_.writeScanCommandRow(out, precursorIdForTracking_(out.scan_id), ms3pf, decision ? &*decision : nullptr);
    board_.onSent(out, precursorIdForTracking_(out.scan_id));   // ADR-0065: a dequeue is a commit
    return 1;
  }

  int FLASHIda::getNextTrackingId()
  {
    return queue_.nextTrackingId();
  }

} // namespace OpenMS
