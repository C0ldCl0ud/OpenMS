// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom Mueller $
// $Authors: Tom Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/FragmentAnalysis.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/MS3FragmentMatcher.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Config.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Deconvolution.h>
#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Exploration.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ScanCommandQueue.h>
#include <OpenMS/ANALYSIS/TOPDOWN/PeakGroup.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHelperClasses.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include "FLASHIda_TestAccess.h"   // ExplorationTestAccess::feedResult (private-state access)

#include <algorithm>
#include <fstream>
#include <string>
#include <vector>

using namespace OpenMS;

namespace
{
  struct ScanData
  {
    std::vector<double> mzs;
    std::vector<double> ints;
    double rt;
    std::string scan_id;
  };

  std::vector<ScanData> loadTsvScans(const std::string& path)
  {
    std::vector<ScanData> scans;
    std::ifstream f(path);
    std::string line;
    while (std::getline(f, line))
    {
      if (line.substr(0, 4) == "Spec")
      {
        scans.emplace_back();
        auto tab = line.find('\t');
        scans.back().scan_id = line.substr(10, tab - 10);
        scans.back().rt = std::stod(line.substr(tab + 1));
      }
      else if (!scans.empty())
      {
        auto tab = line.find('\t');
        if (tab != std::string::npos)
        {
          scans.back().mzs.push_back(std::stod(line.substr(0, tab)));
          scans.back().ints.push_back(std::stod(line.substr(tab + 1)));
        }
      }
    }
    return scans;
  }

  // Horse heart cytochrome c sequence (104 AA)
  const char* cytochrome_c_seq = "GDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFSYTDANKNKGITWGEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE";

  const std::string ms2_cytc_path = "../../FlashIDA/test-data/spectra/ms2_cytc_scan149.txt";

  // JSON config for fragment analysis tests
  const char* fragment_test_config = R"({
  "deconvolution": {
    "score_threshold": 0.0,
    "tqscore_threshold": 0.9,
    "min_charge": 4,
    "max_charge": 50,
    "min_mass": 500,
    "max_mass": 50000,
    "tol": [
      10,
      10,
      10
    ]
  },
  "faims": {
    "cv_values": [],
    "max_cv_skip": 0,
    "cv_precursor_threshold": 15
  },
  "scheduling": {
    "cycle_time": {
      "enabled": false,
      "value_ms": 60000
    },
    "scan_timeout": {
      "enabled": false,
      "value_ms": 30000
    }
  },
  "files": {
    "target_logs": [],
    "inclusion_list": ""
  },
  "precursor_selection": {
    "rt_window": 180,
    "targeting": "none",
    "consider_all_charges": false,
    "strict_inclusion": false,
    "tie_threshold": 0.1,
    "rank_by": "qscore",
    "max_precursors": 3
  },
  "identification": {
    "reference": {
      "sequence": "GDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFSYTDANKNKGITWGEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE"
    },
    "flashtnt": {
      "min_length": 3,
      "max_length": 8,
      "max_blind_mod_count": 2,
      "max_mod_mass": 700
    },
    "characterization": {
      "mode": "ambiguity",
      "max_targets": 3
    }
  },
  "ms_settings": {
    "ms1": {
      "analyzer": "Orbitrap",
      "first_mass": 500,
      "last_mass": 2000,
      "resolution": 120000,
      "agc_target": 800000,
      "max_it": 246
    },
    "ms2": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 29,
      "resolution": 120000
    },
    "ms3": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 35,
      "resolution": 120000
    }
  },
  "quantification": {
    "enabled": false,
    "reporter_mz_tol": 0.002,
    "fold_change_threshold": 1.4
  }
}
)";

  // Config with fragment_count exploration metric + protein sequence
  const char* fragment_count_exploration_config = R"({
  "deconvolution": {
    "score_threshold": 0.0,
    "tqscore_threshold": 0.9,
    "min_charge": 4,
    "max_charge": 50,
    "min_mass": 500,
    "max_mass": 50000,
    "tol": [
      10,
      10,
      10
    ]
  },
  "faims": {
    "cv_values": [],
    "max_cv_skip": 0,
    "cv_precursor_threshold": 15
  },
  "scheduling": {
    "cycle_time": {
      "enabled": false,
      "value_ms": 60000
    },
    "scan_timeout": {
      "enabled": false,
      "value_ms": 30000
    }
  },
  "files": {
    "target_logs": [],
    "inclusion_list": ""
  },
  "precursor_selection": {
    "rt_window": 180,
    "targeting": "none",
    "consider_all_charges": false,
    "strict_inclusion": false,
    "tie_threshold": 0.1,
    "rank_by": "qscore",
    "max_precursors": 3,
    "exploration": {
      "metric": "fragment_count",
      "ce_min": 20.0,
      "ce_max": 30.0,
      "ce_step": 10.0
    }
  },
  "identification": {
    "reference": {
      "sequence": "GDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFSYTDANKNKGITWGEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE"
    },
    "flashtnt": {
      "min_length": 3,
      "max_length": 8,
      "max_blind_mod_count": 2,
      "max_mod_mass": 700
    }
  },
  "ms_settings": {
    "ms1": {
      "analyzer": "Orbitrap",
      "first_mass": 500,
      "last_mass": 2000,
      "resolution": 120000,
      "agc_target": 800000,
      "max_it": 246
    },
    "ms2": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 29,
      "resolution": 120000
    },
    "ms3": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 35,
      "resolution": 120000
    }
  },
  "quantification": {
    "enabled": false,
    "reporter_mz_tol": 0.002,
    "fold_change_threshold": 1.4
  }
}
)";

  // Config with mass_count exploration metric + protein sequence (same sequence present)
  const char* mass_count_exploration_config = R"({
  "deconvolution": {
    "score_threshold": 0.0,
    "tqscore_threshold": 0.9,
    "min_charge": 4,
    "max_charge": 50,
    "min_mass": 500,
    "max_mass": 50000,
    "tol": [
      10,
      10,
      10
    ]
  },
  "faims": {
    "cv_values": [],
    "max_cv_skip": 0,
    "cv_precursor_threshold": 15
  },
  "scheduling": {
    "cycle_time": {
      "enabled": false,
      "value_ms": 60000
    },
    "scan_timeout": {
      "enabled": false,
      "value_ms": 30000
    }
  },
  "files": {
    "target_logs": [],
    "inclusion_list": ""
  },
  "precursor_selection": {
    "rt_window": 180,
    "targeting": "none",
    "consider_all_charges": false,
    "strict_inclusion": false,
    "tie_threshold": 0.1,
    "rank_by": "qscore",
    "max_precursors": 3,
    "exploration": {
      "metric": "mass_count",
      "ce_min": 20.0,
      "ce_max": 30.0,
      "ce_step": 10.0
    }
  },
  "identification": {
    "reference": {
      "sequence": "GDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFSYTDANKNKGITWGEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE"
    },
    "flashtnt": {
      "min_length": 3,
      "max_length": 8,
      "max_blind_mod_count": 2,
      "max_mod_mass": 700
    }
  },
  "ms_settings": {
    "ms1": {
      "analyzer": "Orbitrap",
      "first_mass": 500,
      "last_mass": 2000,
      "resolution": 120000,
      "agc_target": 800000,
      "max_it": 246
    },
    "ms2": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 29,
      "resolution": 120000
    },
    "ms3": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 35,
      "resolution": 120000
    }
  },
  "quantification": {
    "enabled": false,
    "reporter_mz_tol": 0.002,
    "fold_change_threshold": 1.4
  }
}
)";

  // Param-builder fixture: every flashtnt key the tagger builder reads carries a NON-default value
  // (min_length 4 != 3, max_length 9 != 8, allow_gap true != false, max_aa_in_gap 3 != 2), so a
  // dropped setValue in buildTaggerParam cannot pass by accident. fixed_mod is [] -- the only value
  // Config accepts since ADR-0061 push 4c -- which differs from the Tagger's declared {""}.
  // NOTE the custom JSON delimiter -- keep it. A fixture carrying a parenthesised modification name
  // (e.g. Carbamidomethyl (C)) in an UNdelimited raw string ends at the first close-paren followed
  // by a double-quote; without the delimiter the literal once ended mid-JSON and everything after it
  // was compiled as C++ (broke CI 2026-08-09).
  const char* tagger_param_config = R"JSON({
  "deconvolution": {
    "score_threshold": 0.0,
    "tqscore_threshold": 0.9,
    "min_charge": 4,
    "max_charge": 50,
    "min_mass": 500,
    "max_mass": 50000,
    "tol": [
      10,
      10,
      10
    ]
  },
  "faims": {
    "cv_values": [],
    "max_cv_skip": 0,
    "cv_precursor_threshold": 15
  },
  "scheduling": {
    "cycle_time": {
      "enabled": false,
      "value_ms": 60000
    },
    "scan_timeout": {
      "enabled": false,
      "value_ms": 30000
    }
  },
  "files": {
    "target_logs": [],
    "inclusion_list": ""
  },
  "precursor_selection": {
    "rt_window": 180,
    "targeting": "none",
    "consider_all_charges": false,
    "strict_inclusion": false,
    "tie_threshold": 0.1,
    "rank_by": "qscore",
    "max_precursors": 3
  },
  "identification": {
    "reference": {
      "sequence": "GDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFSYTDANKNKGITWGEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE"
    },
    "flashtnt": {
      "min_length": 4,
      "max_length": 9,
      "allow_gap": true,
      "max_aa_in_gap": 3,
      "fixed_mod": []
    },
    "characterization": {
      "mode": "ambiguity",
      "max_targets": 3
    }
  },
  "ms_settings": {
    "ms1": {
      "analyzer": "Orbitrap",
      "first_mass": 500,
      "last_mass": 2000,
      "resolution": 120000,
      "agc_target": 800000,
      "max_it": 246
    },
    "ms2": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 29,
      "resolution": 120000
    },
    "ms3": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 35,
      "resolution": 120000
    }
  },
  "quantification": {
    "enabled": false,
    "reporter_mz_tol": 0.002,
    "fold_change_threshold": 1.4
  }
}
)JSON";

  // Same, but with an EXPLICITLY EMPTY fixed_mod -- the case the deleted
  // `if (!config_.targeting().fixed_mod.empty())` guards used to suppress. max_blind_mod_count is
  // non-default (4 != 2) so the extender builder's carry-through is genuinely proven.
  const char* empty_fixed_mod_config = R"({
  "deconvolution": {
    "score_threshold": 0.0,
    "tqscore_threshold": 0.9,
    "min_charge": 4,
    "max_charge": 50,
    "min_mass": 500,
    "max_mass": 50000,
    "tol": [
      10,
      10,
      10
    ]
  },
  "faims": {
    "cv_values": [],
    "max_cv_skip": 0,
    "cv_precursor_threshold": 15
  },
  "scheduling": {
    "cycle_time": {
      "enabled": false,
      "value_ms": 60000
    },
    "scan_timeout": {
      "enabled": false,
      "value_ms": 30000
    }
  },
  "files": {
    "target_logs": [],
    "inclusion_list": ""
  },
  "precursor_selection": {
    "rt_window": 180,
    "targeting": "none",
    "consider_all_charges": false,
    "strict_inclusion": false,
    "tie_threshold": 0.1,
    "rank_by": "qscore",
    "max_precursors": 3
  },
  "identification": {
    "reference": {
      "sequence": "GDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFSYTDANKNKGITWGEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE"
    },
    "flashtnt": {
      "min_length": 3,
      "max_length": 8,
      "max_blind_mod_count": 4,
      "fixed_mod": []
    },
    "characterization": {
      "mode": "ambiguity",
      "max_targets": 3
    }
  },
  "ms_settings": {
    "ms1": {
      "analyzer": "Orbitrap",
      "first_mass": 500,
      "last_mass": 2000,
      "resolution": 120000,
      "agc_target": 800000,
      "max_it": 246
    },
    "ms2": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 29,
      "resolution": 120000
    },
    "ms3": {
      "analyzer": "Orbitrap",
      "activation": "HCD",
      "collision_energy": 35,
      "resolution": 120000
    }
  },
  "quantification": {
    "enabled": false,
    "reporter_mz_tol": 0.002,
    "fold_change_threshold": 1.4
  }
}
)";

  PeakGroup makeSyntheticPeakGroup(double mz, double mass, int charge)
  {
    PeakGroup pg(charge, charge, true);
    pg.setMonoisotopicMass(mass);
    FLASHHelperClasses::LogMzPeak lp;
    lp.mz = mz;
    lp.abs_charge = charge;
    pg.push_back(lp);
    return pg;
  }

  /// One spectrum of OpenMS's own FLASHDeconv sample (test data of this repository, not a FlashIDA fixture):
  /// index 0 is an intact-protein scan that deconvolves at either MS level.
  struct SampleScan
  {
    std::vector<double> mzs;
    std::vector<double> ints;
    double rt = 0.0;
  };

  SampleScan loadSampleScan(Size index)
  {
    PeakMap exp;
    MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("FLASHDeconv_sample_input1.mzML"), exp);
    SampleScan scan;
    if (index >= exp.size()) return scan;
    for (const auto& p : exp[index])
    {
      scan.mzs.push_back(p.getMZ());
      scan.ints.push_back(p.getIntensity());
    }
    scan.rt = exp[index].getRT();
    return scan;
  }

  std::vector<double> monoMasses(const DeconvolvedSpectrum& spec)
  {
    std::vector<double> masses;
    for (const auto& pg : spec) masses.push_back(pg.getMonoMass());
    return masses;
  }

  Size targetedCount(const DeconvolvedSpectrum& spec)
  {
    return static_cast<Size>(std::count_if(spec.begin(), spec.end(), [](const PeakGroup& pg) { return pg.isTargeted(); }));
  }

} // anonymous namespace


START_TEST(FragmentAnalysis, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(getTopFragmentMatches_cytochrome_c)
{
  auto scans = loadTsvScans(ms2_cytc_path);
  ABORT_IF(scans.empty())

  Config cfg{std::string(fragment_test_config)};
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});

  // Deconvolve scan 149 (MS2, no precursor info)
  int pg_count = deconv.deconvolveMSn(scans[0].mzs.data(), scans[0].ints.data(),
                                       (int)scans[0].mzs.size(), scans[0].rt, 0.0, 0);
  TEST_EQUAL(pg_count > 0, true)

  FragmentAnalysis fragments(cfg);

  double masses[20], qscores[20], wstarts[20], wends[20];
  int charges[20], frag_indices[20];
  char ion_types[20];

  FragmentAnalysis::ProteoformMatch match_result;
  int found = fragments.getTopFragmentMatches(cytochrome_c_seq, 20,
                                               masses, qscores, charges,
                                               wstarts, wends, ion_types,
                                               frag_indices, deconv.storedMS2(), match_result);
  TEST_EQUAL(found > 0, true)

  for (int i = 0; i < found; ++i)
  {
    TEST_EQUAL(masses[i] > 0, true)
    TEST_EQUAL(charges[i] > 0, true)
    TEST_EQUAL(frag_indices[i] > 0, true)
    TEST_EQUAL(ion_types[i] == 'b' || ion_types[i] == 'y', true)
  }
}
END_SECTION

START_SECTION(getTerminalFragmentIons_cytochrome_c)
{
  auto scans = loadTsvScans(ms2_cytc_path);
  ABORT_IF(scans.empty())

  Config cfg{std::string(fragment_test_config)};
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});

  deconv.deconvolveMSn(scans[0].mzs.data(), scans[0].ints.data(),
                        (int)scans[0].mzs.size(), scans[0].rt, 0.0, 0);

  FragmentAnalysis fragments(cfg);

  double masses[20], qscores[20], wstarts[20], wends[20];
  int charges[20], frag_indices[20];
  char ion_types[20];

  FragmentAnalysis::ProteoformMatch term_result;
  int found = fragments.getTerminalFragmentIons(cytochrome_c_seq, 10,
                                                 masses, qscores, charges,
                                                 wstarts, wends, ion_types,
                                                 frag_indices, deconv.storedMS2(), term_result);
  TEST_EQUAL(found > 0, true)

  for (int i = 0; i < found; ++i)
  {
    TEST_EQUAL(masses[i] > 0, true)
    TEST_EQUAL(ion_types[i] == 'b' || ion_types[i] == 'y', true)
  }
}
END_SECTION

START_SECTION(getTopFragmentMatches_empty_spectrum_returns_zero)
{
  Config cfg{std::string(fragment_test_config)};
  FragmentAnalysis fragments(cfg);

  DeconvolvedSpectrum ds(1);

  double masses[20], qscores[20], wstarts[20], wends[20];
  int charges[20], frag_indices[20];
  char ion_types[20];

  FragmentAnalysis::ProteoformMatch empty_result;
  int found = fragments.getTopFragmentMatches(cytochrome_c_seq, 20,
                                               masses, qscores, charges,
                                               wstarts, wends, ion_types,
                                               frag_indices, ds, empty_result);
  TEST_EQUAL(found, 0)
}
END_SECTION

START_SECTION(getBestMS2Masses_returns_deconvolved_peaks)
{
  auto scans = loadTsvScans(ms2_cytc_path);
  ABORT_IF(scans.empty())

  Config cfg{std::string(fragment_test_config)};
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});

  deconv.deconvolveMSn(scans[0].mzs.data(), scans[0].ints.data(),
                        (int)scans[0].mzs.size(), scans[0].rt, 0.0, 0);

  FragmentAnalysis fragments(cfg);

  double masses[10], qscores[10], wstarts[10], wends[10];
  int charges[10];

  int found = fragments.getBestMS2Masses(10, masses, qscores, charges,
                                          wstarts, wends, deconv.storedMS2());
  TEST_EQUAL(found > 0, true)

  for (int i = 0; i < found; ++i)
  {
    TEST_EQUAL(masses[i] >= 500.0, true)
    TEST_EQUAL(wstarts[i] < wends[i], true)
  }
}
END_SECTION

START_SECTION(fragment_count_populated_for_fragment_count_metric)
{
  // Deconvolve real cytochrome c MS2 spectrum
  auto scans = loadTsvScans(ms2_cytc_path);
  ABORT_IF(scans.empty())

  Config cfg{std::string(fragment_count_exploration_config)};
  ScanCommandQueue queue(cfg);
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});
  FragmentAnalysis fragments(cfg);
  Exploration exploration(cfg, fragments);

  // Deconvolve scan 149 to produce a spectrum with real fragment matches
  deconv.deconvolveMSn(scans[0].mzs.data(), scans[0].ints.data(),
                        static_cast<int>(scans[0].mzs.size()), scans[0].rt, 0.0, 0);

  // Initiate exploration group — CE variants 20 and 30
  auto pg = makeSyntheticPeakGroup(800.0, 2400.0, 3);
  auto cmds = exploration.initiate(2, pg, 3, queue);
  ABORT_IF(cmds.empty())

  // Feed deconvolved spectrum to first variant
  int tracking_id = queue.decode(std::string(cmds[0].scan_description).substr(0, 3));
  auto info = ExplorationTestAccess::feedResult(exploration,tracking_id, deconv.storedMS2(), 1.0, queue);

  // FragmentCount metric: fragment analysis should have run
  TEST_EQUAL(info.metric.fragment_count > 0, true)
  TEST_EQUAL(info.identification.matched_protein.empty(), false)
  TEST_EQUAL(info.identification.proteoform_sequence.empty(), false)
  TEST_STRING_EQUAL(info.identification.proteoform_sequence, std::string(cytochrome_c_seq))
}
END_SECTION

START_SECTION(fragment_analysis_populated_for_mass_count_metric)
{
  // Same real cytochrome c spectrum that produces fragment matches
  auto scans = loadTsvScans(ms2_cytc_path);
  ABORT_IF(scans.empty())

  Config cfg{std::string(mass_count_exploration_config)};
  ScanCommandQueue queue(cfg);
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});
  FragmentAnalysis fragments(cfg);
  Exploration exploration(cfg, fragments);

  // Deconvolve — same data as above, would produce matches if fragment analysis ran
  deconv.deconvolveMSn(scans[0].mzs.data(), scans[0].ints.data(),
                        static_cast<int>(scans[0].mzs.size()), scans[0].rt, 0.0, 0);

  // Initiate exploration group with mass_count metric
  auto pg = makeSyntheticPeakGroup(800.0, 2400.0, 3);
  auto cmds = exploration.initiate(2, pg, 3, queue);
  ABORT_IF(cmds.empty())

  // Feed same deconvolved spectrum
  int tracking_id = queue.decode(std::string(cmds[0].scan_description).substr(0, 3));
  auto info = ExplorationTestAccess::feedResult(exploration,tracking_id, deconv.storedMS2(), 1.0, queue);

  // MassCount metric: fragment analysis still runs (populates metadata for all metrics)
  TEST_EQUAL(info.metric.fragment_count > 0, true)
  TEST_EQUAL(info.identification.matched_protein.empty(), false)
  TEST_EQUAL(info.identification.proteoform_sequence == cytochrome_c_seq, true)
}
END_SECTION

/////////////////////////////////////////////////////////////
// buildTaggerParam / buildExtenderParam -- the shared FLASHTnT Param builders.
//
// The same six tagger Params used to be assembled inline in TWO places (FragmentAnalysis.cpp and
// PrecursorSelection.cpp), each wrapping fixed_mod in `if (!config_.targeting().fixed_mod.empty())`.
// The builders replace both copies and set fixed_mod UNCONDITIONALLY. These sections cover the two
// things a reviewer cannot see by diffing two deleted blocks against one new function:
//   T1 -- nothing was dropped in the extraction (every key set, from non-default config values);
//   T2/T3 -- the removed guard stays removed. fixed_mod is inert inside FLASHTnT today, so NO other
//            test in either project can notice if someone reintroduces the conditional.
/////////////////////////////////////////////////////////////
START_SECTION(buildTaggerParam_sets_every_key)
{
  Config cfg{std::string(tagger_param_config)};

  // {"c","z"}, NOT {"b","y"}: {"b","y"} is FLASHTaggerAlgorithm's OWN declared default, so asserting
  // it would pass even if the builder never set ion_type at all.
  Param p = FragmentAnalysis::buildTaggerParam(cfg, {"c", "z"});

  TEST_EQUAL((int)p.getValue("min_length"), 4)
  TEST_EQUAL((int)p.getValue("max_length"), 9)
  TEST_STRING_EQUAL(p.getValue("allow_gap").toString(), std::string("true"))
  TEST_EQUAL((int)p.getValue("max_aa_in_gap"), 3)

  auto ion_types = p.getValue("ion_type").toStringVector();
  TEST_EQUAL((int)ion_types.size(), 2)
  TEST_STRING_EQUAL(ion_types[0], std::string("c"))
  TEST_STRING_EQUAL(ion_types[1], std::string("z"))

  // fixed_mod: the authored [] reaches the Param as the empty list, not the Tagger's declared {""}.
  auto fixed_mod = p.getValue("fixed_mod").toStringVector();
  TEST_EQUAL((int)fixed_mod.size(), 0)
}
END_SECTION

START_SECTION(buildTaggerParam_sets_fixed_mod_when_empty)
{
  // THE regression guard for the removed `if (!fixed_mod.empty())`. With the guard back, the builder
  // would leave FLASHTaggerAlgorithm's declared {""} default in place and the size assertion fails.
  Config cfg{std::string(empty_fixed_mod_config)};

  Param p = FragmentAnalysis::buildTaggerParam(cfg, {"b", "y"});

  // exists() is true EITHER WAY -- getDefaults() already declares fixed_mod, so the guard never
  // removed the key, it only left the {""} placeholder in place. The size assertion below is the
  // load-bearing one; do not "simplify" it away.
  TEST_EQUAL(p.exists("fixed_mod"), true)
  TEST_EQUAL((int)p.getValue("fixed_mod").toStringVector().size(), 0)  // [] verbatim, NOT the declared {""}
}
END_SECTION

START_SECTION(buildExtenderParam_sets_fixed_mod_when_empty)
{
  Config cfg{std::string(empty_fixed_mod_config)};

  Param p = FragmentAnalysis::buildExtenderParam(cfg, {"c", "z"}, 555.0);

  // See buildTaggerParam_sets_fixed_mod_when_empty: exists() passes either way, the size is the guard.
  TEST_EQUAL(p.exists("fixed_mod"), true)
  TEST_EQUAL((int)p.getValue("fixed_mod").toStringVector().size(), 0)  // [] verbatim, NOT the declared {""}

  // The two values the extender builder must carry through: one from config, one from the argument.
  TEST_EQUAL((int)p.getValue("max_blind_mod_count"), 4)   // flashtnt.max_blind_mod_count (non-default)
  TEST_REAL_SIMILAR((double)p.getValue("max_mod_mass"), 555.0)
}
END_SECTION

START_SECTION(buildExtenderParam_sets_every_key)
{
  // The extender counterpart of buildTaggerParam_sets_every_key, and it exists for one key in
  // particular: skip_precursor_inference. The builder sets it "true" against the extender's own
  // declared default of "false", and NOTHING else in either project asserts it -- so if that
  // setValue were ever dropped, the extender would silently resume inferring precursor masses from
  // complementary fragment pairs during MS2 identification, with no test anywhere noticing.
  Config cfg{std::string(empty_fixed_mod_config)};

  // {"c","z"} again, not the declared {"b","y"} default -- otherwise a dropped ion_type set passes.
  Param p = FragmentAnalysis::buildExtenderParam(cfg, {"c", "z"}, 555.0);

  TEST_STRING_EQUAL(p.getValue("skip_precursor_inference").toString(), std::string("true"))

  auto ion_types = p.getValue("ion_type").toStringVector();
  TEST_EQUAL((int)ion_types.size(), 2)
  TEST_STRING_EQUAL(ion_types[0], std::string("c"))
  TEST_STRING_EQUAL(ion_types[1], std::string("z"))

  TEST_EQUAL((int)p.getValue("max_blind_mod_count"), 4)
  TEST_REAL_SIMILAR((double)p.getValue("max_mod_mass"), 555.0)
}
END_SECTION

/////////////////////////////////////////////////////////////
// narrowFragmentPTMSites -- per-scan MS3 identification-LEAF localizer (Change L: equiv-frame gap-partition).
//
// REGRESSION SUITE for the MS3 leaf flip/mislocalization bug. Every case INJECTS its matched-fragment set
// directly (no deconvolution -> deterministic, immune to the OpenMS build-nondeterminism that flaps score
// goldens) and drives the PRODUCTION narrowFragmentPTMSites + toProForma. Cases A/B are the two owner-validated
// ground-truth proformas (kept in sync with FlashIDA/test-data/reference/ms3_leaf_expected.tsv); their real
// matched ion sets come from the ms3_cytc capture as raw MS3 ion -> equivalent full-protein ion:
//   !!& (b80): b22,b26,b28 direct + yb67 -> b13 (complement flip)
//   !!' (b70): b26,b34,b44,b48,b61 direct + yb69 -> b1 (complement flip; b1 = 42.01 = M-89)
//
// Leg 1 (ions->leaf):     the injected equiv-frame ions localize each mod exactly as ground truth expects.
// Leg 2 (leaf<->pooled):  the leaf's include/exclude verdict == the pooled predicate
//                         MS3FragmentMatcher::coveredAmbiguousInEquivFrame for the same fragment+mod
//                         (the two localization paths cannot drift apart).
// The retired raw-frame test read fm.ion_type/ion_index; Change L reads fm.equiv_type/equiv_index, so it is
// rewritten here to the equiv contract.
/////////////////////////////////////////////////////////////
START_SECTION(narrowFragmentPTMSites)
{
  using PTM = FragmentAnalysis::PTMSite;
  using FM  = FragmentAnalysis::ProteoformMatch::FragmentMatch;

  // Inject one equiv-frame fragment: raw sub-ion (ion_type/ion_index) + its projected full-protein equivalent
  // (equiv_type/equiv_index) + the complement-flip flag + the sub-frame includes_ptm verdict. narrowFragmentPTMSites
  // reads ONLY the equiv fields + flip + verdict (the raw fields document provenance / the flip source).
  auto mkEq = [](const char* raw_t, int raw_i, const char* eq_t, int eq_i, bool flip, bool inc) {
    FM f; f.ion_type = raw_t; f.ion_index = raw_i; f.equiv_type = eq_t; f.equiv_index = eq_i;
    f.is_complement_flip = flip; f.includes_ptm = inc; return f; };

  // The 105-aa M-start cytC reference the ms3_cytc goldens render against (NOT the 104-aa des-Met
  // `cytochrome_c_seq` above). A b<k> MS3 precursor renders over the k-residue prefix CYTC105[0:k].
  const std::string CYTC105 =
    "MGDVEKGKKIFVQKCAQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGFTYTDANKNKGITWKEETLMEYLENPKKYIPGTKMIFAGIKKKTEREDLIAYLKKATNE";

  // Ground truth (== test-data/reference/ms3_leaf_expected.tsv). -89.0302 = N-terminal net loss (Met-excision +
  // N-alpha-acetyl) anchored at residue 1; +615.2498 = heme; +526.2196 = -89.0302 + 615.2498 (the summed shift
  // when the two are co-observed and no fragment separates them).
  const std::string EXP_AMP  =  // !!& (b80): -89 over (1-13), +615 over (14-22)
    "(MGDVEKGKKIFVQ)[-89.0302](KCAQCHTVE)[+615.2498]KGGKHKTGPNLHGLFGRKTGQAPGFTYTDANKNKGITWKEETLMEYLENPKKYIPGTK";
  const std::string EXP_APOS =  // !!' (b70): -89 localized to M1, +615 over (2-26)
    "M[-89.0302](GDVEKGKKIFVQKCAQCHTVEKGGK)[+615.2498]HKTGPNLHGLFGRKTGQAPGFTYTDANKNKGITWKEETLMEYLE";

  // The a-priori (wide) MS2 model base the two real scans narrow FROM.
  std::vector<PTM> wideAB = { PTM{4, 1, 8, -89.0302}, PTM{20, 15, 26, 615.2498} };

  // ---- Case A (!!&, b80): wide-seed to (1-13)/(14-22) ------------------------------------------------
  // b13 (=flipped yb67) fully-covers -89 (caps hi 13) and no-overlaps +615 (excludes -> lo 14); b22 straddle-
  // includes +615 (hi 22). yields -89 (1-13), +615 (14-22), rendered over the 80-residue b80 prefix.
  auto sitesA = FragmentAnalysis::narrowFragmentPTMSites(
      wideAB, 80, { mkEq("yb", 67, "b", 13, true, true), mkEq("b", 22, "b", 22, false, true),
                    mkEq("b", 26, "b", 26, false, true), mkEq("b", 28, "b", 28, false, true) }, 0, 0);
  std::string pfA = FragmentAnalysis::toProForma(CYTC105.substr(0, 80), sitesA);
  TEST_STRING_EQUAL(pfA, EXP_AMP)

  // ---- Case B (!!', b70): THE flip case -------------------------------------------------------------
  // b1 (=flipped yb69 = M-89). The N-terminal-loss exception keeps -89 on M1 DESPITE the flip; b26 caps +615
  // at 26 and b1 excludes it from residue 1 (lo 2). yields -89 localized to M1, +615 (2-26).
  auto sitesB = FragmentAnalysis::narrowFragmentPTMSites(
      wideAB, 70, { mkEq("yb", 69, "b", 1, true, true), mkEq("b", 26, "b", 26, false, true),
                    mkEq("b", 34, "b", 34, false, true), mkEq("b", 44, "b", 44, false, true),
                    mkEq("b", 48, "b", 48, false, true), mkEq("b", 61, "b", 61, false, true) }, 0, 0);
  std::string pfB = FragmentAnalysis::toProForma(CYTC105.substr(0, 70), sitesB);
  TEST_STRING_EQUAL(pfB, EXP_APOS)
  // ISSUE(old raw-frame narrower): the flipped b1 (raw yb69) was read as a suffix over [2..70] -> -89 dragged
  // off M1 to (2-8). Reading the EQUIV b1 + the nterm-loss exception pins it to M1.

  // ---- Case C: flip-INVERT (non-N-terminal) ---------------------------------------------------------
  // Controlled scenario for the flip-invert branch: a complement-flipped includer must INVERT its sub-verdict.
  // b15 excludes the heme (lo 16); the flipped b22 (sub_includes_ptm=false) inverts to an includer (hi 22),
  // keeping the heme in the His-region.
  auto sitesC = FragmentAnalysis::narrowFragmentPTMSites(
      { PTM{20, 15, 26, 615.2498} }, 80,
      { mkEq("b", 15, "b", 15, false, false), mkEq("yb", 58, "b", 22, true, false) }, 0, 0);
  TEST_EQUAL((int)sitesC.size(), 1)
  TEST_EQUAL(sitesC[0].start_position, 16)
  TEST_EQUAL(sitesC[0].end_position, 22)   // ISSUE(no-invert): a non-inverted flipped b22 would EXCLUDE -> lo 23 -> wrong region

  // ---- Case D: co-observed MERGE --------------------------------------------------------------------
  // Drop the separating b13: nothing splits -89 from +615 this scan, so they MERGE into one summed shift.
  auto sitesD = FragmentAnalysis::narrowFragmentPTMSites(
      wideAB, 80, { mkEq("b", 22, "b", 22, false, true), mkEq("b", 26, "b", 26, false, true),
                    mkEq("b", 28, "b", 28, false, true) }, 0, 0);
  TEST_EQUAL((int)sitesD.size(), 1)
  TEST_EQUAL(sitesD[0].start_position, 1)
  TEST_EQUAL(sitesD[0].end_position, 22)
  TEST_REAL_SIMILAR(sitesD[0].mass_shift, 526.2196)   // -89.0302 + 615.2498

  // ---- Case E: separated STAYS split ----------------------------------------------------------------
  // Case A's set (b13 present) separates the mods -> they must NOT merge: 2 sites with the gap at 13/14.
  TEST_EQUAL((int)sitesA.size(), 2)
  TEST_EQUAL(sitesA[0].end_position, 13)     // -89 ends at 13
  TEST_EQUAL(sitesA[1].start_position, 14)   // +615 starts at 14 (b13 keeps them apart)

  // ---- Case F: symmetric SUFFIX (y-precursor equiv) -------------------------------------------------
  // Suffix-equiv y<k> covers [L-k+1, L]. Change L seeds [1,L] and tightens ONLY from fragments (the a-priori
  // mod range is used to CLASSIFY, never as an output bound), so a SINGLE suffix ion bounds one side and leaves
  // the other at the seed edge: y21 includer -> lower bound 60, upper stays L=80 -> [60,80]; y20 excluder ->
  // upper bound 60, lower stays 1 -> [1,60]; the two together bound both sides -> localized [60,60].
  auto sitesF1 = FragmentAnalysis::narrowFragmentPTMSites({ PTM{60, 50, 70, 42.0106} }, 80, { mkEq("y", 21, "y", 21, false, true) }, 0, 0);
  TEST_EQUAL(sitesF1[0].start_position, 60)
  TEST_EQUAL(sitesF1[0].end_position, 80)    // single includer bounds only the lower side; upper stays seed L
  auto sitesF2 = FragmentAnalysis::narrowFragmentPTMSites({ PTM{60, 50, 70, 42.0106} }, 80, { mkEq("y", 20, "y", 20, false, false) }, 0, 0);
  TEST_EQUAL(sitesF2[0].start_position, 1)   // single excluder bounds only the upper side; lower stays seed 1
  TEST_EQUAL(sitesF2[0].end_position, 60)
  auto sitesF3 = FragmentAnalysis::narrowFragmentPTMSites({ PTM{60, 50, 70, 42.0106} }, 80, { mkEq("y", 21, "y", 21, false, true), mkEq("y", 20, "y", 20, false, false) }, 0, 0);
  TEST_EQUAL(sitesF3[0].start_position, 60)
  TEST_EQUAL(sitesF3[0].end_position, 60)

  // ---- Case G: PREFIX OFFSET (the proteoform starts past residue 1) --------------------------------
  // computeEquivalentIon writes equiv indices in the FULL-PROTEIN frame (prefix `region_start + i`); the
  // brackets live in the fragment's render frame. With the Met removed (region_start 1) every equiv index is
  // one higher than its render index, and prefix_offset 1 must give back Case A's render-frame sites exactly.
  // ISSUE(offset ignored): reading the full-protein index as a render index shifts every bracket edge one
  // residue toward the C-terminus (seen on the ms3_cytc leaf under the 4c proteome search).
  auto sitesG = FragmentAnalysis::narrowFragmentPTMSites(
      wideAB, 80, { mkEq("yb", 67, "b", 14, true, true), mkEq("b", 22, "b", 23, false, true),
                    mkEq("b", 26, "b", 27, false, true), mkEq("b", 28, "b", 29, false, true) }, 1, 0);
  TEST_EQUAL((int)sitesG.size(), (int)sitesA.size())
  for (size_t k = 0; k < sitesG.size() && k < sitesA.size(); ++k)
  {
    TEST_EQUAL(sitesG[k].start_position, sitesA[k].start_position)
    TEST_EQUAL(sitesG[k].end_position, sitesA[k].end_position)
  }
  TEST_STRING_EQUAL(FragmentAnalysis::toProForma(CYTC105.substr(1, 80), sitesG),
                    FragmentAnalysis::toProForma(CYTC105.substr(1, 80), sitesA))

  // ---- Case H: SUFFIX OFFSET (the proteoform ends before the protein does) ---------------------------
  // Suffix equiv indices are full-protein too (`P - region_end + i`). Case F3's pair with region_end 5 short
  // of P: suffix_offset 5 must give back F3's localized [60,60].
  auto sitesH = FragmentAnalysis::narrowFragmentPTMSites({ PTM{60, 50, 70, 42.0106} }, 80,
      { mkEq("y", 21, "y", 26, false, true), mkEq("y", 20, "y", 25, false, false) }, 0, 5);
  TEST_EQUAL(sitesH[0].start_position, 60)
  TEST_EQUAL(sitesH[0].end_position, 60)

  // ---- Case I: a complement that matched WITHOUT an N-terminal net loss leaves it to the prefix --------
  // The refine_discriminating_cytc row of a b33 precursor: -89 somewhere in (1-8); yb27 (residues 7-33) matched
  // WITHOUT it, so it is not in 7-33 and the equivalent b6 carries it -> (1-6).
  // ISSUE(net-loss case kept the sub-ion's verdict): b6 read as an excluder -> (7-33), which shuts out residue 1.
  auto sitesI = FragmentAnalysis::narrowFragmentPTMSites(
      { PTM{4, 1, 8, -89.0302} }, 33, { mkEq("yb", 27, "b", 6, true, false) }, 0, 0);
  TEST_EQUAL((int)sitesI.size(), 1)
  TEST_EQUAL(sitesI[0].start_position, 1)
  TEST_EQUAL(sitesI[0].end_position, 6)

  // ---- No-op guards ---------------------------------------------------------------------------------
  PTM heme_np{20, 15, 26, 615.2498};
  auto rL1 = FragmentAnalysis::narrowFragmentPTMSites({ heme_np }, 1, { mkEq("b", 1, "b", 1, false, true) }, 0, 0);
  TEST_EQUAL(rL1[0].start_position, 15)      // L<=1: input returned untouched
  TEST_EQUAL(rL1[0].end_position, 26)
  auto rEmpty = FragmentAnalysis::narrowFragmentPTMSites({ heme_np }, 80, {}, 0, 0);
  TEST_EQUAL(rEmpty[0].start_position, 1)     // no fragment evidence -> maximal ambiguity over [1,L]
  TEST_EQUAL(rEmpty[0].end_position, 80)

  // ---- Leg 2: leaf verdict == pooled predicate (coveredAmbiguousInEquivFrame) -----------------------
  // (a) flip + N-terminal-loss (b1 / -89): the pooled predicate keeps -89 on the N-terminus (the nterm
  //     exception ignores the flip) -- matching the leaf localizing -89 to [1,1] (case B).
  MS3FragmentMatcher::ProteoformContext ctxNterm;
  ctxNterm.region_start = 0; ctxNterm.region_end = -1;
  ctxNterm.ptm_sites = { PTM{4, 1, 8, -89.0302} };
  bool pooled_b1 = MS3FragmentMatcher::coveredAmbiguousInEquivFrame(ctxNterm, "b", 1, 70, /*sub_includes_ptm=*/true, /*is_flip=*/true) != 0.0;
  auto leafB1 = FragmentAnalysis::narrowFragmentPTMSites({ PTM{4, 1, 8, -89.0302} }, 70, { mkEq("yb", 69, "b", 1, true, true) }, 0, 0);
  bool leaf_b1 = (leafB1[0].start_position == 1 && leafB1[0].end_position == 1);
  TEST_EQUAL(leaf_b1, pooled_b1)   // both true: the flipped b1 pins -89 to M1
  // (a') flip + N-terminal-loss, sub-ion matched WITHOUT (b6 / -89, Case I): the mass predicate folds the -89 into
  //      b6, matching the leaf bounding it at 6.
  bool pooled_b6 = MS3FragmentMatcher::coveredAmbiguousInEquivFrame(ctxNterm, "b", 6, 33, /*sub_includes_ptm=*/false, /*is_flip=*/true) != 0.0;
  bool leaf_b6 = (sitesI[0].start_position == 1 && sitesI[0].end_position == 6);
  TEST_EQUAL(pooled_b6, true)
  TEST_EQUAL(leaf_b6, pooled_b6)   // both true: b6 carries the -89 its complement lacks

  // (b) flip-INVERT (b22 / +615, non-nterm): the pooled predicate inverts the flipped sub-verdict so the
  //     equivalent ion carries the mod -- matching the leaf including b22 (case C).
  MS3FragmentMatcher::ProteoformContext ctxHeme;
  ctxHeme.region_start = 0; ctxHeme.region_end = -1;
  ctxHeme.ptm_sites = { PTM{20, 15, 26, 615.2498} };
  bool pooled_b22 = MS3FragmentMatcher::coveredAmbiguousInEquivFrame(ctxHeme, "b", 22, 80, /*sub_includes_ptm=*/false, /*is_flip=*/true) != 0.0;
  TEST_TRUE(pooled_b22)   // flip inverts sub=false -> equiv carries the mod (== leaf includer, case C)

  // Flip-frame classification (the projection property the old leaf ignored): a raw suffix-family ion ("yb")
  // whose equivalent is a prefix ("b") is a complement flip.
  TEST_TRUE(MS3FragmentMatcher::isPrefixIonType("b") != MS3FragmentMatcher::isPrefixIonType("yb"))
}
END_SECTION

// ADR-0059: isolation purity = the species' signal over ALL raw intensity inside the window.
START_SECTION(windowPurity)
{
  MSSpectrum spec;
  for (auto [mz, in] : std::vector<std::pair<double, double>>{{600.0, 100.0}, {600.5, 50.0}, {601.0, 50.0}})
  {
    Peak1D p;
    p.setMZ(mz);
    p.setIntensity(in);
    spec.push_back(p);
  }
  TEST_REAL_SIMILAR(FragmentAnalysis::windowPurity(spec, 599.9, 601.1, 100.0), 0.5)
  TEST_REAL_SIMILAR(FragmentAnalysis::windowPurity(spec, 599.9, 600.1, 100.0), 1.0)   // nothing else in the window
  TEST_REAL_SIMILAR(FragmentAnalysis::windowPurity(spec, 599.9, 601.1, 0.0), -1.0)    // no signal
  TEST_REAL_SIMILAR(FragmentAnalysis::windowPurity(spec, 700.0, 701.0, 100.0), -1.0)  // empty window
  TEST_REAL_SIMILAR(FragmentAnalysis::windowPurity(spec, 599.9, 600.1, 300.0), 1.0)   // clamped, never > 1
}
END_SECTION

START_SECTION(deconvolveMSn_ignores_the_ms1_target_masses)
{
  // PrecursorSelection::filterAndRank sets the survey's inclusion targets on the SpectralDeconvolution that
  // deconvolveMSn shares (engine().setTargetMasses). A target is an intact precursor mass and says nothing
  // about a fragment, so an MSn deconvolution must come out exactly as if no survey had set any. The targets
  // here are the very masses the spectrum deconvolves to -- the strongest exposure there is: while the targets
  // leaked, the targeted pass flagged its masses targeted (and they skipped the charge-error and overlap filters).
  const SampleScan scan = loadSampleScan(0);
  ABORT_IF(scan.mzs.empty())
  const int n = static_cast<int>(scan.mzs.size());

  Config cfg{std::string(fragment_test_config)};
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});

  // Two untargeted passes: the first primes the engine (setTargetMasses reads the isotope spacing that a
  // deconvolution sets), the second is the reference.
  deconv.deconvolveMSn(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0, 0);
  const int untargeted_count = deconv.deconvolveMSn(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0, 0);
  TEST_EQUAL(untargeted_count > 0, true)
  const std::vector<double> untargeted = monoMasses(deconv.storedMS2());
  ABORT_IF(untargeted.empty())

  std::vector<double> targets = untargeted;
  std::sort(targets.begin(), targets.end());
  deconv.engine().setTargetMasses(targets, false);   // what filterAndRank leaves on the engine in inclusion mode

  TEST_EQUAL(deconv.deconvolveMSn(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0, 0), untargeted_count)
  TEST_EQUAL(targetedCount(deconv.storedMS2()), 0)
  const std::vector<double> targeted = monoMasses(deconv.storedMS2());
  TEST_EQUAL(targeted.size(), untargeted.size())
  TEST_EQUAL(targeted == untargeted, true)   // the same masses, bit for bit, in the same order
}
END_SECTION

START_SECTION(an_ms3_is_deconvolved_at_level_3_with_its_own_cosine)
{
  // Order 1 of task v20: an MS3 is deconvolved at MS level 3, so SpectralDeconvolution reads the third entry of its
  // per-level lists (tol, min_cos, min_snr) -- the cosine from deconvolution.ms3_min_cos -- and never the MS2 slot.
  // Deconvolution gives every list three entries; SpectralDeconvolution's own defaults hold two.
  auto scans = loadTsvScans("../../FlashIDA/test-data/spectra/ms3_cytc2_b32_scan455.txt");
  ABORT_IF(scans.empty())
  const ScanData& s = scans[0];
  const int n = static_cast<int>(s.mzs.size());

  std::string strict_json(fragment_test_config);
  const std::string tol_key = "\"tol\": [";
  const size_t at = strict_json.find(tol_key);
  ABORT_IF(at == std::string::npos)
  strict_json.insert(at, "\"ms3_min_cos\": 0.95,\n    ");

  Config loose_cfg{std::string(fragment_test_config)};   // ms3_min_cos absent: 0.5
  Config strict_cfg{strict_json};
  TEST_REAL_SIMILAR(loose_cfg.deconvolution().ms3_min_cos, 0.5)
  TEST_REAL_SIMILAR(strict_cfg.deconvolution().ms3_min_cos, 0.95)

  Deconvolution loose(loose_cfg, {10.0, 10.0, 10.0});
  Deconvolution strict(strict_cfg, {10.0, 10.0, 10.0});
  const int n_loose = loose.deconvolveMSn(s.mzs.data(), s.ints.data(), n, s.rt, 0.0, 0, 3);
  const int n_strict = strict.deconvolveMSn(s.mzs.data(), s.ints.data(), n, s.rt, 0.0, 0, 3);
  TEST_EQUAL(n_loose > 0, true)
  TEST_EQUAL(loose.storedMS2().getOriginalSpectrum().getMSLevel(), 3)

  // The level-3 cosine is the key's: every mass the strict engine keeps clears 0.95, and the loose engine keeps at
  // least one mass the strict one could not have kept.
  bool all_strict = true;
  for (const PeakGroup& pg : strict.storedMS2()) all_strict = all_strict && pg.getIsotopeCosine() >= 0.95f;
  TEST_EQUAL(all_strict, true)
  bool loose_below_strict = false;
  for (const PeakGroup& pg : loose.storedMS2()) loose_below_strict = loose_below_strict || pg.getIsotopeCosine() < 0.95f;
  TEST_EQUAL(loose_below_strict, true)
  TEST_EQUAL(n_loose >= n_strict, true)

  // An MS2 call is untouched: level 2 by default, with the MS2 cosine.
  loose.deconvolveMSn(s.mzs.data(), s.ints.data(), n, s.rt, 0.0, 0);
  TEST_EQUAL(loose.storedMS2().getOriginalSpectrum().getMSLevel(), 2)

  // The key is refused outside the range SpectralDeconvolution accepts, naming itself.
  std::string low_json(fragment_test_config);
  low_json.insert(low_json.find(tol_key), "\"ms3_min_cos\": 0.4,\n    ");
  TEST_EXCEPTION(std::invalid_argument, Config{low_json})
  std::string high_json(fragment_test_config);
  high_json.insert(high_json.find(tol_key), "\"ms3_min_cos\": 1.1,\n    ");
  TEST_EXCEPTION(std::invalid_argument, Config{high_json})
}
END_SECTION

START_SECTION(the_ms1_target_masses_still_reach_the_next_survey)
{
  // The other half of the contract: deconvolveMSn clears the targets on the shared engine and the caller sets
  // them again before every survey (filterAndRank), so a survey that follows an MSn scan is still targeted.
  const SampleScan scan = loadSampleScan(0);
  ABORT_IF(scan.mzs.empty())
  const int n = static_cast<int>(scan.mzs.size());

  Config cfg{std::string(fragment_test_config)};
  Deconvolution deconv(cfg, {10.0, 10.0, 10.0});

  deconv.deconvolveMS1(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0);
  std::vector<double> targets = monoMasses(deconv.deconvolvedMS1());
  ABORT_IF(targets.empty())
  std::sort(targets.begin(), targets.end());

  deconv.engine().setTargetMasses(targets, false);   // survey 1
  deconv.deconvolveMS1(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0);
  TEST_EQUAL(targetedCount(deconv.deconvolvedMS1()) > 0, true)

  deconv.deconvolveMSn(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0, 0);   // an MSn scan in between
  TEST_EQUAL(targetedCount(deconv.storedMS2()), 0)

  deconv.engine().setTargetMasses(targets, false);   // survey 2, as filterAndRank sets them
  deconv.deconvolveMS1(scan.mzs.data(), scan.ints.data(), n, scan.rt, 0.0);
  TEST_EQUAL(targetedCount(deconv.deconvolvedMS1()) > 0, true)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
// ADR-0067 push 2: a fixed modification is a residue mass, so every ladder ion that contains the residue carries it.
START_SECTION(the_ladder_carries_the_fixed_mass)
{
  const FixedModifications itmt = FixedModifications::fromNames({"iodoTMT6plex (C)"});
  const std::string seq = "PEPCTIDE";  // C is residue 4 (1-based): b4.. and y5.. contain it
  std::map<char, std::vector<double>> plain, fixed, none;
  FragmentAnalysis::computePTMAdjustedFragmentMasses(seq, {}, {"b", "y"}, plain);
  FragmentAnalysis::computePTMAdjustedFragmentMasses(seq, {}, {"b", "y"}, none, FixedModifications::none());
  FragmentAnalysis::computePTMAdjustedFragmentMasses(seq, {}, {"b", "y"}, fixed, itmt);
  TEST_EQUAL(plain == none, true)  // an empty table changes nothing, to the bit
  TEST_EQUAL(fixed['b'].size(), plain['b'].size())
  TEST_EQUAL(fixed['y'].size(), plain['y'].size())
  TOLERANCE_ABSOLUTE(1e-6)
  for (Size i = 0; i < fixed['b'].size() && i < plain['b'].size(); ++i)  // b_(i+1)
  {
    TEST_REAL_SIMILAR(fixed['b'][i], plain['b'][i] + (i + 1 >= 4 ? 329.226595 : 0.0))
  }
  for (Size i = 0; i < fixed['y'].size() && i < plain['y'].size(); ++i)  // y_(i+1)
  {
    TEST_REAL_SIMILAR(fixed['y'][i], plain['y'][i] + (i + 1 >= 5 ? 329.226595 : 0.0))
  }
}
END_SECTION

// ADR-0067 push 2: an authored fixed_mod reaches the single-protein matcher's Tagger and Extender verbatim.
START_SECTION(buildTaggerParam_passes_an_authored_fixed_mod)
{
  std::string json = empty_fixed_mod_config;
  const std::string from = R"("fixed_mod": [])";
  const auto at = json.find(from);
  TEST_EQUAL(at != std::string::npos, true)
  if (at != std::string::npos)
  {
    json.replace(at, from.size(), R"JSON("fixed_mod": ["iodoTMT6plex (C)"])JSON");
    Config cfg{json};
    const Param tagger = FragmentAnalysis::buildTaggerParam(cfg, {"b", "y"});
    const Param extender = FragmentAnalysis::buildExtenderParam(cfg, {"b", "y"}, 500.0);
    for (const Param* p : {&tagger, &extender})
    {
      const auto fm = p->getValue("fixed_mod").toStringVector();
      TEST_EQUAL(fm.size(), 1)
      if (fm.size() == 1) TEST_STRING_EQUAL(fm[0], "iodoTMT6plex (C)")
    }
  }
}
END_SECTION

END_TEST
