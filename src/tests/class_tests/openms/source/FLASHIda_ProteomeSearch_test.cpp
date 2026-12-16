// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom Mueller $
// $Authors: Tom Mueller $
// --------------------------------------------------------------------------

// ADR-0061 d.4: the real-time search is FLASHTnT's own. The fixture is 200 consecutive MS2s of a lab E. coli LC-MS
// run (test-data-private/ecoli_parity/, in the PRIVATE parent repo) and OpenMS's public K-12 FASTA. Every MS2 goes
// through the engine's MS2 deconvolution (FLASHIda/Deconvolution::deconvolveMSn) and is handed to FLASHTnT the
// way its TOPP tool reads FLASHDeconv's output (DeconvolvedSpectrum::toSpectrum), with its raw peaks for the
// annotation. FLASHTnT's parameters are ProteomeSearch::defaultParameters(): its defaults with exactly three diffs,
// one_proteoform_per_feature false and ex:skip_precursor_inference true (d.13), and ion_type b y (FLASHTnT's auto is
// resolved from the spectra, which a prepared database cannot be built for).
//
// Three things are pinned to each other:
//   - FLASHTnTAlgorithm::run on the whole slice, nothing prepared, to tnt_reference.tsv, per scan as a multiset with
//     the raw-evidence scores tolerant (sameCaptureRow: the whole run varies between builds). First captured before the
//     prepared-database edit; recaptured after the OpenMS 3.6 FDmerge merge (run 49854665435, owner-approved 2026-12-16:
//     one PrSM per spectrum since FDmerge), whose own TOPP references (TOPP_FLASHDeconv_9, TOPP_FLASHTnT_1/2, in the CI)
//     show that our edits leave FLASHTnT's results as FDmerge has them. FLASHIDA_TNT_CAPTURE writes the whole run;
//   - ProteomeSearch's per-MS2 search (a prepared database, run() on one spectrum) to that whole run;
//   - the per-MS2 search on 4 threads, each with its own Worker, to the serial one.

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Deconvolution.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/FragmentAnalysis.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ProteomeSearch.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHTnTAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FixedModifications.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ProteinHit.h>

#include "FLASHIda_TestAccess.h"   // FragmentAnalysisTestAccess (ADR-0067)
#include "FLASHIda_TestHelpers.h"  // buildJsonWithLogDir

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS;

namespace
{
  const std::string kSlice = "../../test-data-private/ecoli_parity/ms2_slice.mzML";
  const std::string kReference = "../../test-data-private/ecoli_parity/tnt_reference.tsv";

  // The converted MS2s (FLASHTnT's input, in slice order), and per scan the engine's deconvolution and the raw spectrum.
  struct ParityInput
  {
    MSExperiment deconvolved;
    std::vector<int> scans;  // the scans of `deconvolved`, in order
    std::map<int, DeconvolvedSpectrum> ds;
    std::map<int, MSSpectrum> raw;
    double ms2_tol = 0;
    int ms2_count = 0;
  };

  int scanOf(const std::string& native_id)
  {
    const auto p = native_id.rfind("scan=");
    return p == std::string::npos ? -1 : std::stoi(native_id.substr(p + 5));
  }

  // The engine's MS2 deconvolution of every MS2: the deconvolution section of buildJsonWithLogDir, which is
  // method_ms3_cytc_real.json's (charges 4-50, masses 500-50000, 10 ppm at every level; its tqscore_threshold gates
  // MS1 exclusion only). The precursor mass is the selected ion's (m/z - proton) x charge. A spectrum without a mass
  // is left out of both sides: toSpectrum reads its first mass.
  ParityInput buildInput()
  {
    MSExperiment slice;
    MzMLFile().load(kSlice, slice);
    Config config(buildJsonWithLogDir(""));
    Deconvolution deconv(config, config.toleranceList());
    ParityInput in;
    in.ms2_tol = config.toleranceList()[1];
    for (const auto& spec : slice)
    {
      if (spec.getMSLevel() != 2) continue;
      in.ms2_count++;
      const int scan = scanOf(spec.getNativeID());
      in.raw[scan] = spec;
      std::vector<double> mzs, ints;
      for (const auto& p : spec)
      {
        mzs.push_back(p.getMZ());
        ints.push_back(p.getIntensity());
      }
      double mass = 0;
      int z = 0;
      if (! spec.getPrecursors().empty() && spec.getPrecursors()[0].getCharge() > 0)
      {
        z = spec.getPrecursors()[0].getCharge();
        mass = (spec.getPrecursors()[0].getMZ() - Constants::PROTON_MASS_U) * z;
      }
      deconv.deconvolveMSn(mzs.data(), ints.data(), (int)mzs.size(), spec.getRT(), mass, z);
      DeconvolvedSpectrum ds = deconv.storedMS2();
      if (ds.empty()) continue;
      in.ds.emplace(scan, ds);
      ds.sort();  // toSpectrum sorts the peaks but not its per-mass lists
      MSSpectrum out = ds.toSpectrum(0, in.ms2_tol, false);
      out.setNativeID(spec.getNativeID());
      out.setMSLevel(2);
      out.setRT(spec.getRT());
      in.deconvolved.addSpectrum(out);
      in.scans.push_back(scan);
    }
    return in;
  }

  FLASHTnTAlgorithm::RawSpectrumLoader loaderOf(const ParityInput& in)
  {
    return [&in](const std::set<int>& scans, std::map<int, MSSpectrum>& out) {
      for (int s : scans)
      {
        const auto it = in.raw.find(s);
        if (it != in.raw.end()) out[s] = it->second;
      }
    };
  }

  std::vector<FASTAFile::FASTAEntry> reference()
  {
    std::vector<FASTAFile::FASTAEntry> fasta;
    FASTAFile().load(OPENMS_GET_TEST_DATA_PATH("uniprot-mg1655-filtered-reviewed_yes.fasta"), fasta);
    return fasta;
  }

  // One PrSM as a row: every value a parity comparison reads, doubles at full precision.
  const std::vector<std::string> kPrsmMeta = {"Scan", "StartPosition", "EndPosition", "Modifications", "ModificationStarts",
                                              "ModificationEnds", "ExtensionScore", "RawScore"};

  std::string cellOf(const ProteinHit& h, const std::string& key)
  {
    if (! h.metaValueExists(key)) return "NA";
    const DataValue& v = h.getMetaValue(key);
    std::ostringstream o;
    o << std::setprecision(17);
    switch (v.valueType())
    {
      case DataValue::DOUBLE_VALUE: o << (double)v; break;
      case DataValue::DOUBLE_LIST: {
        const auto l = v.toDoubleList();
        for (Size i = 0; i < l.size(); i++) o << (i ? "," : "") << l[i];
        break;
      }
      case DataValue::INT_LIST: {
        const auto l = v.toIntList();
        for (Size i = 0; i < l.size(); i++) o << (i ? "," : "") << l[i];
        break;
      }
      default: o << v.toString(); break;
    }
    return o.str();
  }

  std::string prsmHeader()
  {
    std::string s = "accession\tscore";
    for (const auto& k : kPrsmMeta) s += "\t" + k;
    return s;
  }

  std::string prsmRow(const ProteinHit& h)
  {
    std::ostringstream o;
    o << std::setprecision(17) << h.getAccession() << "\t" << h.getScore();
    for (const auto& k : kPrsmMeta) o << "\t" << cellOf(h, k);
    return o.str();
  }

  std::vector<std::string> split(const std::string& s, char d)
  {
    std::vector<std::string> out;
    std::string cur;
    std::istringstream is(s);
    while (std::getline(is, cur, d)) out.push_back(cur);
    if (! s.empty() && s.back() == d) out.emplace_back();
    return out;
  }

  bool asNumber(const std::string& s, double& x)
  {
    if (s.empty()) return false;
    char* end = nullptr;
    x = std::strtod(s.c_str(), &end);
    return end == s.c_str() + s.size();
  }

  // equal as text, or as numbers (each comma-separated piece) to relative 1e-9 (ADR-0061 d.4)
  bool sameCell(const std::string& a, const std::string& b)
  {
    if (a == b) return true;
    const auto pa = split(a, ','), pb = split(b, ',');
    if (pa.size() != pb.size()) return false;
    for (Size i = 0; i < pa.size(); i++)
    {
      double x, y;
      if (! asNumber(pa[i], x) || ! asNumber(pb[i], y)) return false;
      if (! (std::fabs(x - y) <= 1e-9 * std::max(std::fabs(x), std::fabs(y)))) return false;
    }
    return true;
  }

  bool sameRow(const std::string& a, const std::string& b, const std::string& what)
  {
    const auto ca = split(a, '\t'), cb = split(b, '\t');
    bool same = ca.size() == cb.size();
    for (Size i = 0; same && i < ca.size(); i++) same = sameCell(ca[i], cb[i]);
    if (! same) std::cout << "    [PARITY-MISMATCH] " << what << "\n      " << a << "\n      " << b << std::endl;
    return same;
  }

  // A whole run against the stored capture (owner's rule, 2026-11-06). FLASHTnT's whole run varies between builds of the
  // same code: the order of a scan's PrSMs, and in one of three builds one spectrum's pooled raw scores (scan 1005, by
  // 0.4-1.0 %; a cold rebuild of the pre-edit code, run 42298462925, matched the post-edit run, not the capture). So a
  // scan's PrSMs are compared as a sorted multiset: what FLASHTnT reports exactly (accession, Scan, start, end,
  // modification positions, ExtensionScore; modification masses to relative 1e-9), RawScore to relative 2e-2, and the
  // score only as FLASHTnT's formula moves it for that RawScore change: score = ExtensionScore + 8 x max(0, RawScore -
  // log10 count), so |d score| <= 8 x |d RawScore| (0 where clamped). RawScore carries one chance rate per spectrum,
  // pooled over its PrSMs' decoy fragments (FLASHAnnotatorAlgorithm::annotate), so one decoy match at a tolerance edge
  // moves every RawScore of that spectrum.
  const std::vector<double> kCaptureRel = {0, -1, 0, 0, 0, 1e-9, 0, 0, 0, 2e-2};  // per column of prsmHeader(); 0 exact, -1 the score
  const Size kScoreColumn = 1, kRawColumn = 9;

  bool sameCaptureRow(const std::vector<std::string>& a, const std::vector<std::string>& b)
  {
    if (a.size() != b.size() || a.size() != kCaptureRel.size()) return false;
    for (Size i = 0; i < a.size(); i++)
    {
      if (a[i] == b[i]) continue;
      if (i == kScoreColumn)
      {
        double sa, sb, ra = 0, rb = 0;
        if (! asNumber(a[i], sa) || ! asNumber(b[i], sb)) return false;
        if (asNumber(a[kRawColumn], ra) != asNumber(b[kRawColumn], rb)) return false;
        if (! (std::fabs(sa - sb) <= 8.0 * std::fabs(ra - rb) + 1e-9 * std::max(std::fabs(sa), std::fabs(sb)))) return false;
        continue;
      }
      if (kCaptureRel[i] == 0) return false;
      const auto pa = split(a[i], ','), pb = split(b[i], ',');
      if (pa.size() != pb.size()) return false;
      for (Size k = 0; k < pa.size(); k++)
      {
        double x, y;
        if (! asNumber(pa[k], x) || ! asNumber(pb[k], y)) return false;
        if (! (std::fabs(x - y) <= kCaptureRel[i] * std::max(std::fabs(x), std::fabs(y)))) return false;
      }
    }
    return true;
  }

  // per scan, its rows sorted by what identifies a PrSM (never by a tolerant column)
  std::map<std::string, std::vector<std::vector<std::string>>> captureByScan(const std::vector<std::string>& rows)
  {
    std::map<std::string, std::vector<std::vector<std::string>>> out;
    for (const auto& r : rows) {
      auto cells = split(r, '\t');
      if (cells.size() > 2) out[cells[2]].push_back(cells);
    }
    for (auto& [scan, v] : out)
    {
      std::sort(v.begin(), v.end(), [](const std::vector<std::string>& l, const std::vector<std::string>& r) {
        for (Size i : {Size(0), Size(3), Size(4), Size(6), Size(7), Size(8), Size(5)})
        {
          if (i >= l.size() || i >= r.size()) return l.size() < r.size();
          if (l[i] != r[i]) return l[i] < r[i];
        }
        return false;
      });
    }
    return out;
  }

  // FLASHTnT's rank of a spectrum's PrSMs (FLASHTnTAlgorithm.cpp, score then coverage); the earlier one on a tie
  const ProteinHit* bestOf(const std::vector<ProteinHit>& hits)
  {
    const ProteinHit* best = nullptr;
    for (const auto& h : hits)
    {
      if (best == nullptr || h.getScore() > best->getScore() || (h.getScore() == best->getScore() && h.getCoverage() > best->getCoverage()))
        best = &h;
    }
    return best;
  }

  std::map<int, std::vector<ProteinHit>> byScan(const std::vector<ProteinHit>& hits)
  {
    std::map<int, std::vector<ProteinHit>> out;
    for (const auto& h : hits) out[(int)h.getMetaValue("Scan")].push_back(h);
    return out;
  }

  void setTeamSize()
  {
#ifdef _OPENMP
    omp_set_num_threads(4);  // as SearchPool's workers do: a new thread does not inherit the team size
#endif
  }
} // namespace

START_TEST(FLASHIda_ProteomeSearch, "$Id$")

const ParityInput in = buildInput();
const auto fasta = reference();
const Param params = ProteomeSearch::defaultParameters();
std::map<int, std::vector<ProteinHit>> whole;   // the whole run's PrSMs by scan
std::map<int, std::vector<ProteinHit>> serial;  // the serial per-MS2 search's

START_SECTION(the_whole_run_equals_the_capture_from_before_the_prepared_database_edit)
{
  FLASHTnTAlgorithm tnt;
  tnt.setParameters(params);
  tnt.setRawSpectrumLoader(loaderOf(in));
  tnt.run(in.deconvolved, fasta);
  whole = byScan(tnt.getProteoforms());

  std::ifstream ref(kReference);
  TEST_EQUAL(ref.good(), true)
  std::vector<std::string> rows;
  for (std::string line; std::getline(ref, line);)
  {
    if (! line.empty() && line.back() == '\r') line.pop_back();  // the parent checkout may carry CRLF
    rows.push_back(line);
  }
  TEST_EQUAL(rows.empty(), false)
  TEST_EQUAL(rows.empty() ? std::string() : rows[0], prsmHeader())
  const auto& hits = tnt.getProteoforms();
  TEST_EQUAL(hits.size() + 1, rows.size())
  std::vector<std::string> now;
  for (const auto& h : hits) now.push_back(prsmRow(h));
  // FLASHIDA_TNT_CAPTURE=<file>: the whole run in tnt_reference.tsv's format, for a recapture the owner reviews (the CI saves
  // it as the run's tnt-reference-capture; FDmerge merge with OpenMS 3.6, 2026-12-16)
  if (const char* capture = std::getenv("FLASHIDA_TNT_CAPTURE"); capture != nullptr && *capture != '\0')
  {
    std::ofstream out(capture, std::ios::binary);
    out << prsmHeader() << '\n';
    for (const auto& row : now) out << row << '\n';
    std::cout << "[PARITY] captured " << now.size() << " PrSMs to " << capture << std::endl;
  }
  const auto now_by = captureByScan(now);
  const auto ref_by = captureByScan(std::vector<std::string>(rows.begin() + (rows.empty() ? 0 : 1), rows.end()));
  TEST_EQUAL(now_by.size(), ref_by.size())
  Size same = 0;
  for (const auto& [scan, ref_rows] : ref_by)
  {
    const auto it = now_by.find(scan);
    if (it == now_by.end() || it->second.size() != ref_rows.size())
    {
      std::cout << "    [PARITY-MISMATCH] scan " << scan << ": " << ref_rows.size() << " PrSMs captured, "
                << (it == now_by.end() ? 0 : it->second.size()) << " now" << std::endl;
      continue;
    }
    for (Size i = 0; i < ref_rows.size(); i++)
    {
      if (sameCaptureRow(it->second[i], ref_rows[i])) { same++; continue; }
      std::string a, b;
      for (const auto& c : it->second[i]) a += c + "\t";
      for (const auto& c : ref_rows[i]) b += c + "\t";
      std::cout << "    [PARITY-MISMATCH] whole run vs capture, scan " << scan << "\n      " << a << "\n      " << b << std::endl;
    }
  }
  TEST_EQUAL(same, hits.size())
  std::cout << "[PARITY] ms2=" << in.ms2_count << " deconvolved=" << in.deconvolved.size() << " prsms=" << hits.size()
            << " scans_with_prsm=" << whole.size() << " fasta=" << fasta.size() << std::endl;
  TEST_EQUAL(in.ms2_count, 200)
}
END_SECTION

START_SECTION(the_per_ms2_search_equals_the_whole_run)
{
  ProteomeSearch search(fasta, params);
  TEST_EQUAL(search.decoysDropped(), 0)
  ProteomeSearch::Worker worker(search);
  std::vector<double> ms;
  for (int scan : in.scans)
  {
    const auto t0 = std::chrono::steady_clock::now();
    auto hits = worker.search(in.ds.at(scan), in.ms2_tol, in.raw.at(scan), scan);
    ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    if (! hits.empty()) serial[scan] = std::move(hits);
  }
  std::vector<int> whole_scans, serial_scans;
  for (const auto& [s, h] : whole) whole_scans.push_back(s);
  for (const auto& [s, h] : serial) serial_scans.push_back(s);
  TEST_EQUAL(serial_scans == whole_scans, true)  // the same spectra without a PrSM
  Size same = 0;
  for (const auto& [scan, hits] : whole)
  {
    const auto it = serial.find(scan);
    if (it == serial.end()) continue;
    same += sameRow(prsmRow(*bestOf(it->second)), prsmRow(*bestOf(hits)), "best PrSM, per MS2 vs whole run, scan " + std::to_string(scan));
  }
  TEST_EQUAL(same, whole.size())
  TEST_EQUAL(whole.size() >= 20, true)  // an empty pair cannot pass
  std::sort(ms.begin(), ms.end());
  std::cout << "[PARITY] per-MS2 search: " << ms.size() << " spectra, " << serial.size() << " with a PrSM, median "
            << ms[ms.size() / 2] << " ms, p95 " << ms[(ms.size() * 95) / 100] << " ms, max " << ms.back() << " ms" << std::endl;
}
END_SECTION

START_SECTION(the_per_ms2_search_on_4_threads_equals_the_serial_search)
{
  ProteomeSearch search(fasta, params);
  std::vector<std::map<int, std::vector<ProteinHit>>> found(4);
  std::vector<std::thread> threads;
  for (int t = 0; t < 4; t++)
  {
    threads.emplace_back([&, t]() {
      setTeamSize();
      ProteomeSearch::Worker worker(search);
      for (Size k = t; k < in.scans.size(); k += 4)
      {
        const int scan = in.scans[k];
        auto hits = worker.search(in.ds.at(scan), in.ms2_tol, in.raw.at(scan), scan);
        if (! hits.empty()) found[t][scan] = std::move(hits);
      }
    });
  }
  for (auto& th : threads) th.join();
  std::map<int, std::vector<ProteinHit>> parallel;
  for (auto& f : found) parallel.insert(f.begin(), f.end());
  TEST_EQUAL(parallel.size(), serial.size())
  Size same = 0, compared = 0;
  for (const auto& [scan, hits] : serial)
  {
    const auto it = parallel.find(scan);
    if (it == parallel.end() || it->second.size() != hits.size())
    {
      std::cout << "    [PARITY-MISMATCH] scan " << scan << ": " << hits.size() << " PrSMs serially, "
                << (it == parallel.end() ? 0 : it->second.size()) << " on 4 threads" << std::endl;
      continue;
    }
    for (Size i = 0; i < hits.size(); i++)
    {
      compared++;
      same += sameRow(prsmRow(it->second[i]), prsmRow(hits[i]), "4 threads vs serial, scan " + std::to_string(scan));
    }
  }
  Size serial_prsms = 0;
  for (const auto& [scan, hits] : serial) serial_prsms += hits.size();
  TEST_EQUAL(compared, serial_prsms)
  TEST_EQUAL(same, serial_prsms)
}
END_SECTION

START_SECTION(a_decoy_entry_is_dropped_at_load)
{
  auto with_decoy = fasta;
  with_decoy.emplace_back("DECOY_sp|P0A7V0|RS2_ECOLI", "a decoy", "MATVSMRDMLKAGVHFGHQTRYWNPKMKPFIFGARNKVHIINLEKTVPMFNEALAELNKIASRKGKILFVGTKRAASEAVKDAALSCDQFFVNHRWLGGMLTNWKTVRQSIKRLKDLETQSQDGTFDKLTKKEALMRTRELEKLENSLGGIKDMGGLPDALFVIDADHEHIAIKEANNLGIPVFAIVDTNSDPDGVDFVIPGNDDAIRAVTLYLGAVAATVREGRSQDLASQAEESFVEAE");
  ProteomeSearch search(with_decoy, params);
  TEST_EQUAL(search.decoysDropped(), 1)
  TEST_EQUAL(search.reference().size(), fasta.size())
  ProteomeSearch::Worker worker(search);
  Size same = 0, compared = 0;
  for (Size k = 0; k < in.scans.size() && k < 20; k++)  // results unchanged on the first 20 spectra
  {
    const int scan = in.scans[k];
    const auto hits = worker.search(in.ds.at(scan), in.ms2_tol, in.raw.at(scan), scan);
    const auto it = serial.find(scan);
    const Size expected = it == serial.end() ? 0 : it->second.size();
    TEST_EQUAL(hits.size(), expected)
    for (Size i = 0; i < hits.size() && i < expected; i++)
    {
      compared++;
      same += sameRow(prsmRow(hits[i]), prsmRow(it->second[i]), "with a decoy entry vs without, scan " + std::to_string(scan));
    }
  }
  TEST_EQUAL(same, compared)
}
END_SECTION

// The fixture is scan 1325 of a real E. coli iodoTMT run (CID 28, z=10 at m/z 761.5118), which TopPIC identified as YdfZ
// (P64463, Met retained, iodoTMT6plex on C52, E 5.4e-37), deconvolved as the engine does at TopPIC's precursor mass.
// ADR-0067 push 2: an authored identification.flashtnt.fixed_mod reaches the real-time search through parametersFor,
// with no label. The iodoTMT YdfZ scan is identified with iodoTMT6plex fixed on its cysteine as a residue mass (never a
// PrSM modification), and matchFromPrSM, given the table, matches the fragments that carry it.
START_SECTION(authored_fixed_mod_identifies_the_itmt_fixture)
{
  const auto scans = loadTsvScans("../../FlashIDA/test-data/spectra/ms2_itmt_ydfz_cid28_scan1325.txt");
  TEST_EQUAL(scans.size(), 1)
  if (! scans.empty())
  {
    Config config(buildJsonWithLogDir(""));
    Deconvolution deconv(config, config.toleranceList());
    const ScanData& sd = scans[0];
    deconv.deconvolveMSn(sd.mzs.data(), sd.ints.data(), (int)sd.mzs.size(), sd.rt, 7600.99053, 10);
    const DeconvolvedSpectrum ds = deconv.storedMS2();
    MSSpectrum raw;
    for (Size i = 0; i < sd.mzs.size(); ++i) raw.emplace_back(Peak1D(sd.mzs[i], sd.ints[i]));
    raw.setRT(sd.rt);
    raw.setMSLevel(2);
    const std::string ydfz = "MTTYDRNRNAITTGSRVMVSGTGHTGKILSIDTEGLTAEQIRRGKTVVVEGCEEKLAPLDLIRLGMN";
    std::vector<FASTAFile::FASTAEntry> ref;
    ref.emplace_back("sp|P64463|YDFZ_ECOLI", "", ydfz);
    FlashTnTSettings with_fixed;
    with_fixed.fixed_mod = {"iodoTMT6plex (C)"};
    auto searchWith = [&](const FlashTnTSettings& settings) {
      ProteomeSearch search(ref, ProteomeSearch::parametersFor(settings));
      ProteomeSearch::Worker worker(search);
      return worker.search(ds, config.toleranceList()[1], raw, 1325);
    };
    const auto hits = searchWith(with_fixed);
    TEST_EQUAL(hits.empty(), false)
    if (! hits.empty())
    {
      const ProteinHit& best = *bestOf(hits);
      TEST_STRING_EQUAL(best.getAccession(), "sp|P64463|YDFZ_ECOLI")
      bool label_as_modification = false;
      if (best.metaValueExists("Modifications"))
      {
        for (double m : best.getMetaValue("Modifications").toDoubleList())
          if (std::fabs(m - 329.226595) < 0.01) label_as_modification = true;
      }
      TEST_EQUAL(label_as_modification, false)  // a fixed modification is a residue mass, not a PrSM modification
      const FixedModifications table = FixedModifications::fromNames(with_fixed.fixed_mod);
      const auto ions = FragmentAnalysis::getIonTypesForFragmentationMethod("CID");
      FragmentAnalysis::ProteoformMatch with_table, without_table;
      std::vector<FragmentAnalysisTestAccess::Match> m_with, m_without;
      const int n_with = FragmentAnalysisTestAccess::matchFromPrSM(best, ydfz, ds, ions, config.toleranceList()[1], with_table, m_with, table);
      const int n_without = FragmentAnalysisTestAccess::matchFromPrSM(best, ydfz, ds, ions, config.toleranceList()[1], without_table, m_without);
      std::cout << "[FIXED-MOD-ITMT] score " << best.getScore() << ", fragments matched with the table " << n_with << ", without "
                << n_without << std::endl;
      TEST_EQUAL(n_with > n_without, true)  // the fragments that carry the label match only with the table
    }
  }
}
END_SECTION

// ADR-0067 push 2, the paired negative: without fixed_mod (and no label) the same scan is not matched as well -- YdfZ is
// absent, or its best PrSM scores strictly lower than with the label fixed.
START_SECTION(without_fixed_mod_the_itmt_fixture_is_not_matched_as_well)
{
  const auto scans = loadTsvScans("../../FlashIDA/test-data/spectra/ms2_itmt_ydfz_cid28_scan1325.txt");
  TEST_EQUAL(scans.size(), 1)
  if (! scans.empty())
  {
    Config config(buildJsonWithLogDir(""));
    Deconvolution deconv(config, config.toleranceList());
    const ScanData& sd = scans[0];
    deconv.deconvolveMSn(sd.mzs.data(), sd.ints.data(), (int)sd.mzs.size(), sd.rt, 7600.99053, 10);
    const DeconvolvedSpectrum ds = deconv.storedMS2();
    MSSpectrum raw;
    for (Size i = 0; i < sd.mzs.size(); ++i) raw.emplace_back(Peak1D(sd.mzs[i], sd.ints[i]));
    raw.setRT(sd.rt);
    raw.setMSLevel(2);
    const std::string ydfz = "MTTYDRNRNAITTGSRVMVSGTGHTGKILSIDTEGLTAEQIRRGKTVVVEGCEEKLAPLDLIRLGMN";
    std::vector<FASTAFile::FASTAEntry> ref;
    ref.emplace_back("sp|P64463|YDFZ_ECOLI", "", ydfz);
    FlashTnTSettings with_fixed;
    with_fixed.fixed_mod = {"iodoTMT6plex (C)"};
    auto searchWith = [&](const FlashTnTSettings& settings) {
      ProteomeSearch search(ref, ProteomeSearch::parametersFor(settings));
      ProteomeSearch::Worker worker(search);
      return worker.search(ds, config.toleranceList()[1], raw, 1325);
    };
    const auto with = searchWith(with_fixed);
    const auto without = searchWith(FlashTnTSettings{});
    TEST_EQUAL(with.empty(), false)
    if (! with.empty())
    {
      const double s_with = bestOf(with)->getScore();
      const double s_without = without.empty() ? -1.0 : bestOf(without)->getScore();
      std::cout << "[FIXED-MOD-ITMT] best score with fixed_mod " << s_with << ", without " << (without.empty() ? std::string("none") : StringUtils::toStr(s_without))
                << std::endl;
      TEST_EQUAL(without.empty() || s_without < s_with, true)
    }
  }
}
END_SECTION

// ADR-0067 d.4: the fixed_mod parameter gives the search the FLASHTnT tool's former process-wide ResidueDB overwrite gave it.
// Real data both times: the iodoTMT YdfZ scan with iodoTMT6plex (C), and the E. coli slice with Carbamidomethyl (C). The parameter
// route runs first, on a clean ResidueDB; then the old route overwrites C as the tool did and searches without fixed_mod. LAST
// SECTION: the overwrite is process-wide (it is restored at the end, but nothing after it may rely on that).
START_SECTION(the_fixed_mod_parameter_equals_the_residuedb_overwrite)
{
  const FixedModifications itmt = FixedModifications::fromNames({"iodoTMT6plex (C)"});
  const FixedModifications cam = FixedModifications::fromNames({"Carbamidomethyl (C)"});
  Param p_itmt = params;
  p_itmt.setValue("fixed_mod", std::vector<std::string> {"iodoTMT6plex (C)"});
  Param p_cam = params;
  p_cam.setValue("fixed_mod", std::vector<std::string> {"Carbamidomethyl (C)"});

  // the YdfZ fixture, deconvolved as labelled_search_identifies_the_itmt_fixture does
  const auto scans = loadTsvScans("../../FlashIDA/test-data/spectra/ms2_itmt_ydfz_cid28_scan1325.txt");
  TEST_EQUAL(scans.size(), 1)
  if (! scans.empty())
  {
    Config config(buildJsonWithLogDir(""));
    Deconvolution deconv(config, config.toleranceList());
    const ScanData& sd = scans[0];
    deconv.deconvolveMSn(sd.mzs.data(), sd.ints.data(), (int)sd.mzs.size(), sd.rt, 7600.99053, 10);
    const DeconvolvedSpectrum ds = deconv.storedMS2();
    MSSpectrum raw;
    for (Size i = 0; i < sd.mzs.size(); ++i) raw.emplace_back(Peak1D(sd.mzs[i], sd.ints[i]));
    raw.setRT(sd.rt);
    raw.setMSLevel(2);
    std::vector<FASTAFile::FASTAEntry> ref3;
    ref3.emplace_back("sp|P64463|YDFZ_ECOLI", "", "MTTYDRNRNAITTGSRVMVSGTGHTGKILSIDTEGLTAEQIRRGKTVVVEGCEEKLAPLDLIRLGMN");
    ref3.emplace_back("two_cys", "", "MKCAQCHTVEKGGKHKTGPNLHGLFGRK");
    ref3.emplace_back("no_cys", "", "MAKLHDYYKDEVVKKLMTEFNYNSVMQVPRVEK");

    auto searchYdfZ = [&](const Param& p) {
      ProteomeSearch search(ref3, p);
      ProteomeSearch::Worker worker(search);
      return worker.search(ds, config.toleranceList()[1], raw, 1325);
    };
    auto searchSlice = [&](const Param& p) {
      std::map<int, std::vector<ProteinHit>> by_scan;
      ProteomeSearch search(fasta, p);
      ProteomeSearch::Worker worker(search);
      for (int scan : in.scans)
      {
        auto hits = worker.search(in.ds.at(scan), in.ms2_tol, in.raw.at(scan), scan);
        if (! hits.empty()) by_scan[scan] = std::move(hits);
      }
      return by_scan;
    };
    auto spansC = [](const ProteinHit& h) {
      const std::string& seq = h.getSequence();
      const int start = h.metaValueExists("StartPosition") ? (int)h.getMetaValue("StartPosition") : 0;
      const int end = h.metaValueExists("EndPosition") ? (int)h.getMetaValue("EndPosition") : 0;
      const int first = start > 0 ? start - 1 : 0, last = end > 0 ? std::min(end, (int)seq.size()) : (int)seq.size();
      return first < last && seq.substr(first, last - first).find('C') != std::string::npos;
    };
    // the parameter route, ResidueDB clean
    TEST_EQUAL(ResidueDB::getInstance()->getResidue((unsigned char)'C')->getMonoWeight(Residue::Internal) == FixedModifications::none().mass('C'), true)
    const auto new_ydfz = searchYdfZ(p_itmt);
    const auto new_slice = searchSlice(p_cam);

    // the old route: the tool's overwrite, then no fixed_mod
    Residue* c = const_cast<Residue*>(ResidueDB::getInstance()->getResidue((unsigned char)'C'));
    const double plain_full = c->getMonoWeight(Residue::Full);
    c->setMonoWeight(plain_full + itmt.delta('C'));
    TEST_EQUAL(c->getMonoWeight(Residue::Internal) == itmt.mass('C'), true) // the table's fixed mass is the overwrite's, to the bit
    const auto old_ydfz = searchYdfZ(params);
    c->setMonoWeight(plain_full + cam.delta('C'));
    const auto old_slice = searchSlice(params);
    c->setMonoWeight(plain_full);

    std::cout << "[FIXED-MOD-EQUIVALENCE] ydfz hits new=" << new_ydfz.size() << " old=" << old_ydfz.size() << "; slice scans with a PrSM new="
              << new_slice.size() << " old=" << old_slice.size() << std::endl;
    // not vacuous: a real labelled identification, and slice PrSMs whose span carries a fixed C
    TEST_EQUAL(new_ydfz.empty(), false)
    if (! new_ydfz.empty())
    {
      TEST_STRING_EQUAL(bestOf(new_ydfz)->getAccession(), "sp|P64463|YDFZ_ECOLI")
    }
    Size with_c = 0;
    for (const auto& [scan, hits] : new_slice) with_c += spansC(*bestOf(hits)) ? 1 : 0;
    std::cout << "[FIXED-MOD-EQUIVALENCE] slice best PrSMs spanning a C: " << with_c << std::endl;
    TEST_EQUAL(with_c > 0, true)

    // compared as the file's in-process parity sections compare two searches: the same spectra with a PrSM, and per spectrum the
    // best PrSM by sameRow (accession, positions, modification positions exact; every number to relative 1e-9). A spectrum's PrSM
    // order is not stable, so only the best PrSM is compared.
    TEST_EQUAL(new_ydfz.empty(), old_ydfz.empty())
    if (! new_ydfz.empty() && ! old_ydfz.empty())
    {
      TEST_EQUAL(sameRow(prsmRow(*bestOf(new_ydfz)), prsmRow(*bestOf(old_ydfz)), "YdfZ best PrSM, fixed_mod vs ResidueDB overwrite"), true)
    }
    std::vector<int> new_scans, old_scans;
    for (const auto& [s, h] : new_slice) new_scans.push_back(s);
    for (const auto& [s, h] : old_slice) old_scans.push_back(s);
    TEST_EQUAL(new_scans == old_scans, true)
    Size same = 0;
    for (const auto& [scan, hits] : new_slice)
    {
      const auto it = old_slice.find(scan);
      if (it == old_slice.end()) continue;
      same += sameRow(prsmRow(*bestOf(hits)), prsmRow(*bestOf(it->second)), "slice best PrSM, fixed_mod vs ResidueDB overwrite, scan " + std::to_string(scan));
    }
    TEST_EQUAL(same, new_slice.size())
  }
}
END_SECTION

END_TEST
