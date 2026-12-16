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

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/FragmentAnalysis.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/ChanceMatch.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/EventLog.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/NotchSelection.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Refine.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHExtenderAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHTaggerAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/PeakGroup.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <unordered_set>

namespace OpenMS
{

// Anonymous namespace for fragment analysis helper functions
namespace
{
  /// Get ion type mass shift for N-terminal (prefix) ions
  /// Uses Residue class methods for consistency with FLASHTnT
  inline double getPrefixIonShift(const std::string& ion_type)
  {
    if (ion_type == "b") return Residue::getInternalToBIon().getMonoWeight();
    if (ion_type == "a") return Residue::getInternalToAIon().getMonoWeight();
    if (ion_type == "c") return Residue::getInternalToCIon().getMonoWeight();
    return Residue::getInternalToBIon().getMonoWeight(); // default to b
  }

  /// Get ion type mass shift for C-terminal (suffix) ions
  /// Uses Residue class methods for consistency with FLASHTnT
  inline double getSuffixIonShift(const std::string& ion_type)
  {
    if (ion_type == "y") return Residue::getInternalToYIon().getMonoWeight();
    if (ion_type == "x") return Residue::getInternalToXIon().getMonoWeight();
    if (ion_type == "z") return Residue::getInternalToZIon().getMonoWeight();
    return Residue::getInternalToYIon().getMonoWeight(); // default to y
  }

  /// Check if ion type is a prefix (N-terminal) ion
  inline bool isPrefixIon(char ion_type)
  {
    return ion_type == 'a' || ion_type == 'b' || ion_type == 'c';
  }

  using PTMSite = FragmentAnalysis::PTMSite;




} // anonymous namespace


  std::vector<std::string> FragmentAnalysis::getIonTypesForFragmentationMethod(const std::string& method)
  {
    std::string lower_method = method;
    std::transform(lower_method.begin(), lower_method.end(), lower_method.begin(), ::tolower);

    if (lower_method == "hcd") return {"b", "y"};
    if (lower_method == "cid") return {"b", "y"};
    if (lower_method == "etd") return {"c", "z"};
    if (lower_method == "ethcd") return {"b", "c", "y", "z"};
    if (lower_method == "etcid") return {"b", "c", "y", "z"};
    if (lower_method == "uvpd") return {"a", "b", "c", "x", "y", "z"};
    return {"b", "y"};  // default to HCD
  }

  Param FragmentAnalysis::buildTaggerParam(const Config& config, const std::vector<std::string>& ion_types)
  {
    FLASHTaggerAlgorithm tagger;
    Param p = tagger.getDefaults();
    p.setValue("ion_type", ion_types);
    p.setValue("min_length", config.identification().flashtnt.min_length);
    p.setValue("max_length", config.identification().flashtnt.max_length);
    p.setValue("allow_gap", config.identification().flashtnt.allow_gap ? "true" : "false");
    p.setValue("max_aa_in_gap", config.identification().flashtnt.max_aa_in_gap);
    // Unconditional: an empty config list is passed through verbatim as an empty Param list,
    // NOT left at the algorithm's declared {""} placeholder.
    p.setValue("fixed_mod", config.identification().flashtnt.fixed_mod);
    return p;
  }

  Param FragmentAnalysis::buildExtenderParam(const Config& config, const std::vector<std::string>& ion_types,
                                             double max_mod_mass)
  {
    FLASHExtenderAlgorithm extender;
    Param p = extender.getDefaults();
    p.setValue("ion_type", ion_types);
    p.setValue("max_mod_mass", max_mod_mass);
    p.setValue("skip_precursor_inference", "true");
    p.setValue("max_blind_mod_count", config.identification().flashtnt.max_blind_mod_count);
    // Unconditional -- see buildTaggerParam.
    p.setValue("fixed_mod", config.identification().flashtnt.fixed_mod);
    return p;
  }

  /// Calculate theoretical fragment masses for multiple ion types with PTM adjustments
  /// @param sequence the protein sequence
  /// @param ptm_sites PTM sites from FLASHExtender
  /// @param ion_types vector of ion type strings (e.g., {"a", "b", "c", "x", "y", "z"})
  /// @param fragment_masses_map output: map from ion type char to vector of masses
  void FragmentAnalysis::computePTMAdjustedFragmentMasses(
      const std::string& sequence,
      const std::vector<PTMSite>& ptm_sites,
      const std::vector<std::string>& ion_types,
      std::map<char, std::vector<double>>& fragment_masses_map,
      const FixedModifications& fixed_mods)
  {
    fragment_masses_map.clear();

    // Clean sequence (replace I with L for mass calculation)
    std::string clean_seq = sequence;
    std::replace(clean_seq.begin(), clean_seq.end(), 'I', 'L');
    int seq_len = static_cast<int>(clean_seq.size());

    // Separate prefix and suffix ion types
    std::vector<std::string> prefix_ions, suffix_ions;
    for (const auto& ion : ion_types)
    {
      if (ion == "a" || ion == "b" || ion == "c") prefix_ions.push_back(ion);
      else if (ion == "x" || ion == "y" || ion == "z") suffix_ions.push_back(ion);
    }

    // Pre-calculate PTM contributions for prefix ions (b-ion style)
    std::vector<double> ptm_at_or_before(seq_len + 1, 0.0);
    for (const auto& ptm : ptm_sites)
    {
      for (int i = ptm.end_position; i <= seq_len; ++i)
      {
        ptm_at_or_before[i] += ptm.mass_shift;
      }
    }

    // Pre-calculate PTM contributions for suffix ions (y-ion style)
    std::vector<double> ptm_for_suffix(seq_len + 1, 0.0);
    for (const auto& ptm : ptm_sites)
    {
      int min_n = seq_len - ptm.start_position + 1;
      for (int n = min_n; n <= seq_len; ++n)
      {
        ptm_for_suffix[n] += ptm.mass_shift;
      }
    }

    // Calculate base cumulative mass for prefix direction (N->C)
    std::vector<double> prefix_base_masses;
    prefix_base_masses.reserve(seq_len);
    double cumulative_mass = 0.0;
    for (int i = 0; i < seq_len; ++i)
    {
      char aa = clean_seq[i];
      if (aa != 'X')
      {
        const Residue* res = ResidueDB::getInstance()->getResidue(aa);
        if (res != nullptr)
        {
          cumulative_mass += fixed_mods.mass(aa);
        }
      }
      double ptm_contribution = ptm_at_or_before[i + 1];
      prefix_base_masses.push_back(cumulative_mass + ptm_contribution);
    }

    // Calculate base cumulative mass for suffix direction (C->N)
    std::vector<double> suffix_base_masses;
    suffix_base_masses.reserve(seq_len);
    cumulative_mass = 0.0;
    for (int i = seq_len - 1; i >= 0; --i)
    {
      char aa = clean_seq[i];
      if (aa != 'X')
      {
        const Residue* res = ResidueDB::getInstance()->getResidue(aa);
        if (res != nullptr)
        {
          cumulative_mass += fixed_mods.mass(aa);
        }
      }
      int y_number = seq_len - i;
      double ptm_contribution = ptm_for_suffix[y_number];
      suffix_base_masses.push_back(cumulative_mass + ptm_contribution);
    }

    // Apply ion-specific shifts for each prefix ion type
    for (const auto& ion : prefix_ions)
    {
      double shift = getPrefixIonShift(ion);
      char ion_char = ion[0];
      std::vector<double> masses;
      masses.reserve(seq_len);
      for (double base_mass : prefix_base_masses)
      {
        masses.push_back(base_mass + shift);
      }
      fragment_masses_map[ion_char] = std::move(masses);
    }

    // Apply ion-specific shifts for each suffix ion type
    for (const auto& ion : suffix_ions)
    {
      double shift = getSuffixIonShift(ion);
      char ion_char = ion[0];
      std::vector<double> masses;
      masses.reserve(seq_len);
      for (double base_mass : suffix_base_masses)
      {
        masses.push_back(base_mass + shift);
      }
      fragment_masses_map[ion_char] = std::move(masses);
    }
  }

  FragmentAnalysis::FragmentAnalysis(const Config& config)
    : config_(config)
  {
  }

  // Re-compute the fragment precursor's deconvolution scores from the live PeakGroup,
  // mirroring buildMS2 (ScanCommandQueue.cpp) getter-for-getter. Used for the stage-1
  // (fragment) scoring columns of an MS3 scan_commands row.
  FragmentAnalysis::FragmentScores
  FragmentAnalysis::FragmentScores::fromPeakGroup(const PeakGroup& pg, int abs_charge)
  {
    FragmentScores s;
    s.mono_mass            = pg.getMonoMass();
    s.qscore               = pg.getQscore();
    s.charge_cos           = pg.getChargeIsotopeCosine(abs_charge);
    s.charge_snr           = pg.getChargeSNR(abs_charge);
    s.iso_cos              = pg.getIsotopeCosine();
    s.snr                  = pg.getSNR();
    s.charge_score         = pg.getChargeScore();
    s.ppm_error            = pg.getAvgPPMError();
    s.precursor_intensity  = pg.getChargeIntensity(abs_charge);
    s.peakgroup_intensity  = pg.getIntensity();
    return s;
  }

  int FragmentAnalysis::getBestMS2Masses(int n,
                                         double* masses,
                                         double* qscores,
                                         int* charges,
                                         double* window_starts,
                                         double* window_ends,
                                         DeconvolvedSpectrum& stored_ms2)
  {
    if (stored_ms2.empty())
    {
      return 0;
    }

    std::sort(stored_ms2.begin(), stored_ms2.end(),
    [](const PeakGroup& a, const PeakGroup& b) {
      return a.getChargeIntensity(a.getMaxIntensityAbsCharge()) > b.getChargeIntensity(b.getMaxIntensityAbsCharge());
    });

    int output_idx = 0;
    for (Size pg_idx = 0; pg_idx < stored_ms2.size() && output_idx < n; ++pg_idx)
    {
      const auto& pg = stored_ms2[pg_idx];
      double mono_mass = pg.getMonoMass();

      // Single charge behavior (most intense charge)
      int charge = pg.getMaxIntensityAbsCharge();
      masses[output_idx] = mono_mass;
      qscores[output_idx] = pg.getQscore();
      charges[output_idx] = charge;
      auto [mz1, mz2] = pg.getMzRange(charge);
      window_starts[output_idx] = mz1 - optimal_window_margin_;
      window_ends[output_idx] = mz2 + optimal_window_margin_;
      ++output_idx;
    }

    return output_idx;
  }

  int FragmentAnalysis::runTagBasedFragmentMatching_(const std::string& protein_sequence,
                                                     std::vector<TagBasedFragmentMatch>& matches,
                                                     DeconvolvedSpectrum& stored_ms2,
                                                     ProteoformMatch& result,
                                                     const std::string& fragmentation_method,
                                                     double tolerance_ppm)
  {
    matches.clear();

    if (stored_ms2.empty() || protein_sequence.empty())
    {
      return 0;
    }

    // 1. Copy and sort deconvolved spectrum
    DeconvolvedSpectrum dspec = stored_ms2;
    dspec.sort();

    // 2. Run FLASHTagger to generate sequence tags
    double ppm_tolerance = (tolerance_ppm > 0.0) ? tolerance_ppm : config_.level(2).tolerance_ppm;
    std::vector<std::string> ion_types_str = FragmentAnalysis::getIonTypesForFragmentationMethod(fragmentation_method);
    FLASHTaggerAlgorithm tagger;
    tagger.setParameters(FragmentAnalysis::buildTaggerParam(config_, ion_types_str));
    tagger.run(dspec, ppm_tolerance);

    std::vector<FLASHHelperClasses::Tag> tags;
    tagger.fillTags(tags);

    // E4: record the FLASHTagger tag count generated during identification so the logged tag_count
    // reflects the real value (reuses the already-generated tags — no extra work, no re-run).
    result.tag_count = static_cast<int>(tags.size());

    if (tags.empty())
    {
      // No tags found - return empty
      return 0;
    }

    // 3. Create ProteinHit with proper metadata for matching
    std::string clean_seq = protein_sequence;
    std::replace(clean_seq.begin(), clean_seq.end(), 'I', 'L');

    ProteinHit hit(0.0, 0, "input_protein", protein_sequence);
    hit.setMetaValue("Scan", 1);
    hit.setMetaValue("FastaIndex", 0);

    // Find tag positions in the protein
    std::vector<int> tag_positions;
    std::set<int> tag_indices_set;
    for (Size i = 0; i < tags.size(); ++i)
    {
      std::string tag_seq = tags[i].getUppercaseSequence();
      Size pos = clean_seq.find(tag_seq);
      if (pos != std::string::npos)
      {
        tag_positions.push_back(static_cast<int>(pos));
        tag_indices_set.insert(static_cast<int>(i));
      }
    }

    if (tag_positions.empty())
    {
      // No tags match the protein - return empty
      return 0;
    }

    hit.setMetaValue("TagIndices", std::vector<int>(tag_indices_set.begin(), tag_indices_set.end()));
    hit.setMetaValue("TagPositions", tag_positions);
    hit.setMetaValue("MatchedAA", static_cast<int>(tag_positions.size()));
    hit.setCoverage(static_cast<double>(tag_positions.size()) / protein_sequence.size());

    // Calculate flanking masses for tag matching
    std::set<int> n_flanking_masses_set, c_flanking_masses_set;
    for (Size i = 0; i < tags.size(); ++i)
    {
      std::string tag_seq = tags[i].getUppercaseSequence();
      Size pos = clean_seq.find(tag_seq);
      if (pos != std::string::npos)
      {
        double n_mass = 0;
        for (Size j = 0; j < pos; ++j)
        {
          n_mass += config_.identification().fixed_mods.mass(clean_seq[j]);
        }
        double n_diff = static_cast<int>(std::round(n_mass - tags[i].getNtermMass()));
        n_flanking_masses_set.insert(n_diff);

        double c_mass = 0;
        Size tag_end = pos + tag_seq.size();
        for (Size j = tag_end; j < clean_seq.size(); ++j)
        {
          c_mass += config_.identification().fixed_mods.mass(clean_seq[j]);
        }
        double c_diff = static_cast<int>(std::round(c_mass - tags[i].getCtermMass()));
        c_flanking_masses_set.insert(c_diff);
      }
    }
    hit.setMetaValue("NtermFlankingMasses", std::vector<int>(n_flanking_masses_set.begin(), n_flanking_masses_set.end()));
    hit.setMetaValue("CtermFlankingMasses", std::vector<int>(c_flanking_masses_set.begin(), c_flanking_masses_set.end()));

    std::vector<ProteinHit> hits;
    hits.push_back(hit);

    // 4. Create spec_vec (integer masses from spectrum)
    std::vector<int> spec_vec;
    spec_vec.reserve(dspec.size() + 1);
    spec_vec.push_back(0);
    for (const auto& pg : dspec)
    {
      spec_vec.push_back(static_cast<int>(std::round(pg.getMonoMass())));
    }

    // 5. Create vec_pro and rev_vec_pro for the protein
    std::unordered_set<int> vec, rev_vec;
    double mass = 0;
    vec.insert(0);
    rev_vec.insert(0);

    for (Size j = 0; j < clean_seq.size(); ++j)
    {
      mass += config_.identification().fixed_mods.mass(clean_seq[j]);
      vec.insert(static_cast<int>(std::round(mass)));
    }

    mass = 0;
    for (Size j = clean_seq.size(); j > 0; --j)
    {
      mass += config_.identification().fixed_mods.mass(clean_seq[j - 1]);
      rev_vec.insert(static_cast<int>(std::round(mass)));
    }

    std::vector<std::unordered_set<int>> vec_pro = {vec};
    std::vector<std::unordered_set<int>> rev_vec_pro = {rev_vec};

    // 6. Run FLASHTagger matching
    double max_mod_mass = config_.identification().flashtnt.max_mod_mass;  // default 700.0 preserves prior hardcoded behavior

    FLASHTaggerAlgorithm::runMatching(hits, dspec, spec_vec, vec_pro, rev_vec_pro, max_mod_mass);

    if (hits.empty())
    {
      return 0;
    }

    // 7. Run FLASHExtender for path-based validation
    FLASHExtenderAlgorithm extender;
    extender.setParameters(FragmentAnalysis::buildExtenderParam(config_, ion_types_str, max_mod_mass));
    // the masses in the iteration order of the sets above (FLASHExtenderAlgorithm::run)
    const std::vector<std::vector<int>> vec_ordered = {std::vector<int>(vec_pro[0].begin(), vec_pro[0].end())},
                                        rev_vec_ordered = {std::vector<int>(rev_vec_pro[0].begin(), rev_vec_pro[0].end())};
    extender.run(hits, dspec, spec_vec, vec_ordered, rev_vec_ordered, tags, ppm_tolerance, false);

    std::vector<ProteinHit> proteoform_hits;
    extender.fillProteoforms(proteoform_hits);

    if (proteoform_hits.empty())
    {
      return 0;
    }

    // 8. The best proteoform hit: its FLASHExtender score is this matcher's evidence; matchFromPrSM converts it and
    //    re-matches the spectrum's fragments on the proteoform (shared with the proteome search, ADR-0061 push 4c).
    const auto& best_hit = proteoform_hits[0];
    result.score = best_hit.getScore();
    return matchFromPrSM(best_hit, protein_sequence, stored_ms2, ion_types_str, ppm_tolerance, result, matches,
                         config_.identification().fixed_mods);
  }

  // A PrSM on @p protein_sequence (FLASHExtender's, or FLASHTnT's whose positions are the same 1-based inclusive ones)
  // as a ProteoformMatch, and every deconvolved mass of @p stored_ms2 re-matched on that proteoform. Lifted out of
  // runTagBasedFragmentMatching_ as it was (ADR-0061 push 4c); it sets all of @p result but score, tag_count and matched_protein.
  int FragmentAnalysis::matchFromPrSM(const ProteinHit& best_hit, const std::string& protein_sequence,
                                      const DeconvolvedSpectrum& stored_ms2, const std::vector<std::string>& ion_types_str,
                                      double ppm_tolerance, ProteoformMatch& result,
                                      std::vector<TagBasedFragmentMatch>& matches, const FixedModifications& fixed_mods,
                                      bool emit_event, double mass_offset_ppm)
  {
    matches.clear();

    // Print matched proteoform sequence (using FLASHExtender truncation info)
    // Note: FLASHExtender positions are 1-based, convert to 0-based for substr
    int start_pos = -1, end_pos = -1;
    if (best_hit.metaValueExists("StartPosition"))
      start_pos = static_cast<int>(best_hit.getMetaValue("StartPosition")) - 1;
    if (best_hit.metaValueExists("EndPosition"))
      // TODO: Why not end??
      end_pos = static_cast<int>(best_hit.getMetaValue("EndPosition"));
    // An open terminus is -1 on the PrSM. With exactly one open, keep the closed side's real bound and take the protein's
    // own end on the open side: written as -1, the region read as "full sequence" at every reader, which dropped the
    // closed bound too. Both open stays "full sequence" (StartPosition -1 gave -2 here; every reader tests the sign only).
    if ((start_pos >= 0) != (end_pos >= 0))
    {
      if (start_pos < 0)
        start_pos = 0;
      else
        end_pos = static_cast<int>(protein_sequence.size());
    }
    else if (start_pos < 0)
    {
      start_pos = -1;
    }

    // Populate proteoform region in result
    result.region_start = start_pos;  // 0-based, or -1 if not found
    result.region_end = end_pos;       // 0-based exclusive, or -1
    result.proteoform_sequence = protein_sequence;

    // Extract PTM sites from FLASHExtender metadata
    std::vector<double> mod_masses;
    std::vector<int> mod_starts;
    std::vector<int> mod_ends;

    if (best_hit.metaValueExists("Modifications") &&
        best_hit.metaValueExists("ModificationStarts") &&
        best_hit.metaValueExists("ModificationEnds"))
    {
      mod_masses = best_hit.getMetaValue("Modifications");
      mod_starts = best_hit.getMetaValue("ModificationStarts");
      mod_ends = best_hit.getMetaValue("ModificationEnds");
      // Convert positions - TODO: Why??
      for (auto& pos : mod_starts) pos += 1;
      for (auto& pos : mod_ends) pos += 1;
    }

    // Populate PTM sites in result
    result.ptm_sites.clear();
    for (Size i = 0; i < mod_masses.size(); ++i)
    {
      PTMSite site;
      site.start_position = mod_starts[i];
      site.end_position = mod_ends[i];
      site.position = (site.start_position + site.end_position) / 2;
      site.mass_shift = mod_masses[i];
      result.ptm_sites.push_back(site);
    }

    // 8. Build local PTM sites for fragment matching
    std::vector<PTMSite> local_ptm_sites;
    for (Size i = 0; i < mod_masses.size(); ++i)
    {
      PTMSite site;
      site.start_position = mod_starts[i];
      site.end_position = mod_ends[i];
      site.position = (site.start_position + site.end_position) / 2;
      site.mass_shift = mod_masses[i];
      local_ptm_sites.push_back(site);
    }

    // 9. Handle truncation: use truncated sequence if FLASHExtender detected it
    std::string matching_sequence = protein_sequence;

    if (start_pos >= 0 && end_pos > start_pos)
    {
      // Use truncated sequence for fragment matching
      matching_sequence = StringUtils::substr(protein_sequence, start_pos, end_pos - start_pos);

      // Adjust PTM positions to be relative to truncated sequence
      for (auto& site : local_ptm_sites)
      {
        site.start_position -= start_pos;
        site.end_position -= start_pos;
        site.position -= start_pos;

        // Clamp to valid range within truncated sequence
        site.start_position = std::max(1, site.start_position);
        site.end_position = std::min(static_cast<int>(matching_sequence.size()), site.end_position);
      }
    }

    // 10. Calculate PTM-adjusted theoretical fragment masses for all configured ion types
    std::map<char, std::vector<double>> fragment_masses_map;
    FragmentAnalysis::computePTMAdjustedFragmentMasses(matching_sequence, local_ptm_sites, ion_types_str, fragment_masses_map, fixed_mods);

    // 11. Match observed masses against PTM-adjusted theoretical masses (all ion types)
    for (Size peak_idx = 0; peak_idx < stored_ms2.size(); ++peak_idx)
    {
      const auto& pg = stored_ms2[peak_idx];
      // ADR-0081: compared with theory after the run's MS2 mass offset; the match keeps the measured mass, so its logged
      // diff_ppm is the raw error the offset is fed with.
      const double raw_mass = pg.getMonoMass();
      double observed_mass = raw_mass / (1.0 + mass_offset_ppm * 1e-6);

      // Find best match across all configured ion types
      char best_ion_type = '\0';
      int best_frag_idx = -1;
      double best_ppm = ppm_tolerance;
      double best_theo = 0;

      for (const auto& [ion_char, masses] : fragment_masses_map)
      {
        for (Size i = 0; i < masses.size(); ++i)
        {
          double theo_mass = masses[i];
          if (theo_mass <= 0) continue;
          double ppm_error = std::abs(observed_mass - theo_mass) / theo_mass * 1e6;
          if (ppm_error < best_ppm)
          {
            best_ppm = ppm_error;
            best_ion_type = ion_char;
            best_frag_idx = static_cast<int>(i) + 1;  // 1-based index
            best_theo = theo_mass;
          }
        }
      }

      // Store best match if found
      if (best_ion_type != '\0')
      {
        TagBasedFragmentMatch match;
        match.peak_index = static_cast<int>(peak_idx);
        match.observed_mass = raw_mass;
        match.intensity = pg.getChargeIntensity(pg.getMaxIntensityAbsCharge());
        match.charge = pg.getMaxIntensityAbsCharge();
        match.fragment_index = best_frag_idx;
        match.ion_type = best_ion_type;
        match.theoretical_mass = best_theo;
        match.ppm_error = best_ppm;
        matches.push_back(match);
      }
    }

    // 11. Sort by intensity descending
    std::sort(matches.begin(), matches.end(),
              [](const TagBasedFragmentMatch& a, const TagBasedFragmentMatch& b) {
                return a.intensity > b.intensity;
              });

    // ADR-0075: the chance matches the matched ladder expects -- every theoretical mass it was matched against, at the
    // tolerance it was matched at, over the matched chain's own mass
    {
      std::vector<double> ladder_masses;
      for (const auto& [ion_char, masses] : fragment_masses_map) ladder_masses.insert(ladder_masses.end(), masses.begin(), masses.end());
      std::vector<double> shifts;
      for (const auto& site : local_ptm_sites) shifts.push_back(site.mass_shift);
      result.chance_lambda = ChanceMatch::chanceLambda(stored_ms2.size(), ladder_masses, ppm_tolerance,
                                                       ChanceMatch::chainMass(matching_sequence, shifts, fixed_mods));
    }

    // ADR-0065: one summary event per matched PrSM, replacing the per-ion dump.
    if (emit_event)
      EventLine() << "[MATCH] region=" << (start_pos >= 0 ? start_pos + 1 : 1) << "-"
                  << (end_pos >= 0 ? end_pos : static_cast<int>(protein_sequence.size())) << " protein_length=" << protein_sequence.size()
                  << " ptm_sites=" << mod_masses.size() << " fragments=" << matches.size() << " masses=" << stored_ms2.size();

    result.total_match_count = static_cast<int>(matches.size());
    result.fragments.clear();
    result.fragments.reserve(matches.size());
    for (const auto& m : matches)
    {
      ProteoformMatch::FragmentMatch fm;
      fm.ion_type = std::string(1, m.ion_type);
      fm.ion_index = m.fragment_index;
      fm.observed_mass = m.observed_mass;
      // MS2 three-mass contract: carry the matcher's PTM-adjusted theoretical (best_theo) + residual so the
      // pooled/identification theoretical & diff columns are real for MS2 fragments (not 0). adjusted_mass
      // stays 0 (MS3-only frame conversion); for MS2 measured == adjusted == observed.
      fm.theoretical_mass = m.theoretical_mass;
      fm.diff_da = m.observed_mass - m.theoretical_mass;
      fm.diff_ppm = (m.theoretical_mass != 0.0) ? (fm.diff_da / m.theoretical_mass * 1e6) : 0.0;
      // MS2 leg of fragment_qscores. Read straight off the source PeakGroup via the peak_index the
      // matcher already carries, rather than through a second field on TagBasedFragmentMatch: one
      // index that is set where the match is made cannot drift out of step with the mass it describes.
      // getQscore() is the representative-charge read point, matching deconv_qscores exactly; note
      // TagBasedFragmentMatch::intensity is NOT this (it is getChargeIntensity, unbounded).
      if (m.peak_index >= 0 && static_cast<Size>(m.peak_index) < stored_ms2.size())
        fm.qscore = stored_ms2[m.peak_index].getQscore();
      result.fragments.push_back(std::move(fm));
    }
    return static_cast<int>(matches.size());
  }

  // Refine's MS2 match (ADR-0049): the sibling of runTagBasedFragmentMatching_, chosen by identification.method. Nothing
  // here reaches into FLASHTnT; the ladder's residue arithmetic is computePTMAdjustedFragmentMasses (via Refine::ladder).
  int FragmentAnalysis::runRefineMatching_(const std::string& protein_sequence,
                                           std::vector<TagBasedFragmentMatch>& matches,
                                           DeconvolvedSpectrum& stored_ms2,
                                           ProteoformMatch& result,
                                           const std::string& fragmentation_method,
                                           double tolerance_ppm)
  {
    matches.clear();

    if (stored_ms2.empty() || protein_sequence.empty())
    {
      return 0;
    }

    // 1. The deconvolved masses ascending (Refine's input), each with its index into stored_ms2 -- the out-arrays,
    //    the m/z windows and the qscores are read off the PeakGroup itself, exactly as on the tag path.
    std::vector<Size> order(stored_ms2.size());
    for (Size i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](Size a, Size b) { return stored_ms2[a].getMonoMass() < stored_ms2[b].getMonoMass(); });
    std::vector<double> masses, intensities;
    masses.reserve(order.size());
    intensities.reserve(order.size());
    for (Size idx : order)
    {
      masses.push_back(stored_ms2[idx].getMonoMass());
      intensities.push_back(stored_ms2[idx].getIntensity());
    }

    // 2. Detect, Assemble. tolerance_ppm overrides the configured tolerance the way it does on the tag path.
    RefineSettings settings = config_.identification().refine;
    if (tolerance_ppm > 0.0) settings.tolerance_ppm = tolerance_ppm;
    const Refine::Ladder ladder = Refine::ladder(protein_sequence, FragmentAnalysis::getIonTypesForFragmentationMethod(fragmentation_method),
                                                 config_.identification().fixed_mods);
    auto rec = std::make_shared<RefineCandidates>();
    rec->detect = Refine::detect(masses, intensities, ladder, settings);
    rec->assemble = Refine::assemble(masses, intensities, ladder, rec->detect, settings);
    rec->cut = rec->detect.cut;
    rec->n_levels = rec->detect.n_kept;

    // 3. Markers (stdout, like [MS3-PLAN]). The caller's log line stamps the precursor id; here the scan number.
    const int scan = stored_ms2.getScanNumber();
    {
      int n_loss = 0, n_sat = 0, n_cap = 0, n_b = 0, n_y = 0;
      std::ostringstream shifts;
      shifts << std::fixed << std::setprecision(2);
      for (Size i = 0; i < rec->detect.levels.size(); ++i)
      {
        const Refine::Level& l = rec->detect.levels[i];
        const char* letter = "";
        switch (l.excluded)
        {
          case Refine::Level::Exclusion::None:
            n_b += l.n_prefix > 0;
            n_y += l.n_suffix > 0;
            break;
          case Refine::Level::Exclusion::NeutralLoss: letter = "N"; ++n_loss; break;
          case Refine::Level::Exclusion::NeutronSatellite: letter = "S"; ++n_sat; break;
          case Refine::Level::Exclusion::Capped: letter = "C"; ++n_cap; break;
        }
        if (i > 0) shifts << ';';
        shifts << l.shift << ':' << l.signal << ':' << l.n_prefix << ':' << l.n_suffix << letter;
      }
      EventLine() << "[LEVELS] scan=" << scan << " cut=" << rec->detect.cut << " n=" << rec->detect.n_kept << " b=" << n_b
                << " y=" << n_y << " excluded=" << n_loss << '+' << n_sat << '+' << n_cap
                << " shifts=" << (rec->detect.levels.empty() ? std::string("-") : shifts.str());
    }
    for (const Refine::Path& p : rec->assemble.candidates) // every candidate (decision 5)
    {
      std::ostringstream line;
      line << std::fixed << std::setprecision(2);
      line << "[CANDIDATES] scan=" << scan << " total=" << p.total << " S=" << p.score << " jumps=" << p.jumps << " N=" << p.ions
           << " levels=";
      for (Size j = 0; j < p.levels.size(); ++j) line << (j > 0 ? "," : "") << p.levels[j];
      line << " windows=";
      if (p.windows.empty()) line << '-';
      for (Size j = 0; j < p.windows.size(); ++j) line << (j > 0 ? ";" : "") << p.windows[j].first << '-' << p.windows[j].second;
      EventLine() << line.str();
    }

    result.tag_count = -1; // no tagger ran (identification.tsv's tag_count vocabulary)
    result.refine = rec;
    if (rec->assemble.candidates.empty())
    {
      return 0;
    }

    // 4. The best path fills the contract.
    const Refine::Path& best = rec->assemble.candidates.front();
    const double precursor_mass = stored_ms2.getPrecursorPeakGroup().getMonoMass();
    rec->precursor_mass_difference = precursor_mass > 0 ? precursor_mass - (ladder.sequence_mass + best.total) : 0.0;

    result.score = best.score;
    result.region_start = 0;
    result.region_end = static_cast<int>(protein_sequence.size());
    result.proteoform_sequence = protein_sequence;
    result.matched_protein = "input_protein";
    result.ptm_sites = Refine::ptmSites(best);
    result.fragments.clear();
    result.fragments.reserve(best.ions_explained.size());
    matches.reserve(best.ions_explained.size());
    for (const Refine::Path::Ion& ion : best.ions_explained)
    {
      if (ion.mass_idx < 0 || static_cast<Size>(ion.mass_idx) >= order.size()) continue;
      const Size peak_index = order[ion.mass_idx];
      const PeakGroup& pg = stored_ms2[peak_index];
      const double observed = masses[ion.mass_idx];

      ProteoformMatch::FragmentMatch fm;
      fm.ion_type = std::string(1, ion.type);
      fm.ion_index = ion.index;
      fm.observed_mass = observed;
      fm.theoretical_mass = ion.theoretical;
      fm.diff_da = observed - ion.theoretical;
      fm.diff_ppm = (ion.theoretical != 0.0) ? (fm.diff_da / ion.theoretical * 1e6) : 0.0;
      fm.qscore = pg.getQscore(); // the representative-charge read point, as on the tag path
      result.fragments.push_back(fm);

      TagBasedFragmentMatch m;
      m.peak_index = static_cast<int>(peak_index);
      m.observed_mass = observed;
      m.theoretical_mass = ion.theoretical;
      m.charge = pg.getMaxIntensityAbsCharge();
      m.intensity = pg.getChargeIntensity(m.charge);
      m.fragment_index = ion.index;
      m.ion_type = ion.type;
      m.ppm_error = std::abs(fm.diff_ppm);
      matches.push_back(m);
    }
    result.total_match_count = static_cast<int>(result.fragments.size());

    // the tag path's order for the out-arrays: intensity descending (stable: site order within a tie)
    std::stable_sort(matches.begin(), matches.end(),
                     [](const TagBasedFragmentMatch& a, const TagBasedFragmentMatch& b) { return a.intensity > b.intensity; });
    return static_cast<int>(matches.size());
  }

  // The searched MS2's match step (ADR-0061 push 4c): the proteome search already chose the PrSM, so nothing here tags.
  int FragmentAnalysis::matchSearched_(const SearchedPrSM& searched, bool refine, std::vector<TagBasedFragmentMatch>& matches,
                                       DeconvolvedSpectrum& stored_ms2, ProteoformMatch& result,
                                       const std::string& fragmentation_method, double tolerance_ppm)
  {
    matches.clear();
    // tag_count's vocabulary: -1 = no tagger ran; on a searched MS2 the search's tagger ran, under either method, so it is
    // every tag the search produced (ADR-0061 push 4c), PrSM or not
    result.tag_count = searched.tag_count;
    if (!searched.found || stored_ms2.empty() || searched.protein_sequence.empty())
    {
      return 0;
    }

    const ProteinHit& hit = searched.hit;
    // score = ExtensionScore + 8 x max(0, RawScore - log10 candidates) (FLASHTnTAlgorithm's raw annotation); the second
    // term is the search's raw term, which every method adds to its own score (ADR-0061 d.5)
    const double extension = hit.metaValueExists("ExtensionScore") ? static_cast<double>(hit.getMetaValue("ExtensionScore")) : hit.getScore();
    const double raw_term = hit.getScore() - extension;
    result.search_identification_score = hit.getScore();   // ADR-0061 d.5: the number a close-out reads
    int n = 0;
    if (refine)
    {
      // Refine annotates the protein the search chose (ADR-0061 d.11); its best path's score is the method's score
      n = runRefineMatching_(searched.protein_sequence, matches, stored_ms2, result, fragmentation_method, tolerance_ppm);
      result.tag_count = searched.tag_count;  // runRefineMatching_ writes -1 (no tagger of its own); the search's ran
      if (result.proteoform_sequence.empty())
      {
        return n;  // Refine assembled no path: nothing identified
      }
      result.identification_score = result.score + raw_term;
    }
    else
    {
      result.score = extension;
      const double ppm_tolerance = (tolerance_ppm > 0.0) ? tolerance_ppm : config_.level(2).tolerance_ppm;
      n = matchFromPrSM(hit, searched.protein_sequence, stored_ms2, FragmentAnalysis::getIonTypesForFragmentationMethod(fragmentation_method),
                        ppm_tolerance, result, matches, config_.identification().fixed_mods, true, searched.ms2_offset_ppm);
      result.identification_score = hit.getScore();
    }
    // ADR-0075: the chance-match p-value of the search's PrSM, k counted by matchFromPrSM under every method (under Refine
    // in a scratch match, so Refine's own result is untouched), and its E-value: times the proteins searched and the
    // windows a blind shift opened
    {
      int k = result.total_match_count;
      double lambda = result.chance_lambda;
      if (refine)
      {
        ProteoformMatch scratch;
        std::vector<TagBasedFragmentMatch> scratch_matches;
        const double ppm_tolerance = (tolerance_ppm > 0.0) ? tolerance_ppm : config_.level(2).tolerance_ppm;
        k = matchFromPrSM(hit, searched.protein_sequence, stored_ms2, FragmentAnalysis::getIonTypesForFragmentationMethod(fragmentation_method),
                          ppm_tolerance, scratch, scratch_matches, config_.identification().fixed_mods, /*emit_event*/ false,
                          searched.ms2_offset_ppm);
        lambda = scratch.chance_lambda;
      }
      if (lambda >= 0.0)
      {
        result.chance_log10_p = ChanceMatch::log10PoissonTail(k, lambda);
        result.chance_log10_e = *result.chance_log10_p + std::log10(static_cast<double>(std::max<std::size_t>(searched.reference_size, 1)))
                                + std::log10(std::max(searched.shifted_windows, 1.0));
      }
    }
    result.raw_term = raw_term;
    result.raw_score = hit.metaValueExists("RawScore") ? static_cast<double>(hit.getMetaValue("RawScore")) : -1.0;
    // ADR-0074: the annotator's terminal bond coverage of the same PrSM, a percentage on the hit, a fraction here
    const double raw_coverage = hit.metaValueExists("RawCoverage") ? static_cast<double>(hit.getMetaValue("RawCoverage")) : -1.0;
    result.bond_coverage = raw_coverage >= 0.0 ? raw_coverage / 100.0 : -1.0;
    result.explained_signal = searched.explained_signal;
    const bool inferred = hit.metaValueExists("ProteoformMassByFragmentMass") && hit.metaValueExists("Mass")
                          && static_cast<int>(hit.getMetaValue("ProteoformMassByFragmentMass")) == 1;
    result.inferred_precursor_mass = inferred ? static_cast<double>(hit.getMetaValue("Mass")) : -1.0;
    result.matched_protein = searched.accession;
    return n;
  }

  int FragmentAnalysis::getTopFragmentMatches(const std::string& protein_sequence,
                                              int n,
                                              double* masses,
                                              double* qscores,
                                              int* charges,
                                              double* window_starts,
                                              double* window_ends,
                                              char* ion_types,
                                              int* fragment_indices,
                                              DeconvolvedSpectrum& stored_ms2,
                                              ProteoformMatch& result,
                                              const std::string& fragmentation_method,
                                              double tolerance_ppm,
                                              FragmentScores* frag_scores,
                                              const SearchedPrSM* searched)
  {
    // identification.method (ADR-0049): Refine, or the tag-based workflow (FLASHTagger + FLASHExtender). A searched MS2
    // (ADR-0061 push 4c) takes the search's PrSM instead of tagging, under either method.
    std::vector<TagBasedFragmentMatch> matches;
    result.refine.reset(); // set only by the Refine path; a reused result must not carry a stale record
    const bool refine = config_.identification().method == AnnotationMethod::Refine;
    if (searched != nullptr)
      matchSearched_(*searched, refine, matches, stored_ms2, result, fragmentation_method, tolerance_ppm);
    else if (refine)
      runRefineMatching_(protein_sequence, matches, stored_ms2, result, fragmentation_method, tolerance_ppm);
    else
      runTagBasedFragmentMatching_(protein_sequence, matches, stored_ms2, result, fragmentation_method, tolerance_ppm);

    int output_idx = 0;
    for (size_t i = 0; i < matches.size() && output_idx < n; ++i)
    {
      const auto& m = matches[i];
      const auto& pg = stored_ms2[m.peak_index];

      // Single charge behavior
      masses[output_idx] = m.observed_mass;
      qscores[output_idx] = m.intensity;
      charges[output_idx] = m.charge;
      ion_types[output_idx] = m.ion_type;
      fragment_indices[output_idx] = m.fragment_index;
      auto [mz1, mz2] = pg.getMzRange(m.charge);
      window_starts[output_idx] = mz1 - optimal_window_margin_;
      window_ends[output_idx] = mz2 + optimal_window_margin_;
      if (frag_scores) frag_scores[output_idx] = FragmentScores::fromPeakGroup(pg, std::abs(m.charge));
      ++output_idx;
    }

    return output_idx;
  }

  int FragmentAnalysis::getAmbiguityEnclosingIons(const std::string& protein_sequence,
                                                  int n,
                                                  double* masses,
                                                  double* qscores,
                                                  int* charges,
                                                  double* window_starts,
                                                  double* window_ends,
                                                  char* ion_types,
                                                  int* fragment_indices,
                                                  DeconvolvedSpectrum& stored_ms2,
                                                  ProteoformMatch& result,
                                                  const std::string& fragmentation_method,
                                                  double tolerance_ppm,
                                                  FragmentScores* frag_scores,
                                                  const SearchedPrSM* searched)
  {
    // Get fragment matches AND PTM sites from FLASHExtender
    std::vector<TagBasedFragmentMatch> fragment_ion_match;
    // a searched MS2 (ADR-0061 push 4c) converts the search's PrSM; this matcher never ran Refine, and still does not
    int match_count = (searched != nullptr)
        ? matchSearched_(*searched, false, fragment_ion_match, stored_ms2, result, fragmentation_method, tolerance_ppm)
        : runTagBasedFragmentMatching_(protein_sequence, fragment_ion_match, stored_ms2, result, fragmentation_method, tolerance_ppm);

    if (match_count == 0)
    {
      return 0;
    }

    if (result.ptm_sites.empty())
    {
      EventLine() << "[AMBIGUITY-IONS] fragments=" << match_count << " ptm_sites=0 output=0";
      return 0;
    }

    // New data structures for interleaved PTM site output
    struct EnclosingIon {
      float intensity;  // max-charge intensity (sort key, copied from TagBasedFragmentMatch.intensity); NOT a qscore
      int peak_index;
      char ion_type;
      int fragment_index;
      int n_terminal_pos;  // For boundary checking: (L-fragment_index+1) for suffix, 1 for prefix
      int c_terminal_pos;  // For boundary checking: L for suffix, fragment_index for prefix
    };

    struct PTMBrackets {
      std::vector<EnclosingIon> left_ions;   // All valid left brackets, sorted by distance (closest first)
      std::vector<EnclosingIon> right_ions;  // All valid right brackets, sorted by distance (closest first)
      int ptm_start;
      int ptm_end;
      float priority;
    };

    std::set<int> used_peaks;
    std::vector<PTMBrackets> ptm_brackets;
    int seq_len = static_cast<int>(protein_sequence.size());

    // Collect ALL valid brackets per PTM site
    for (const auto& site : result.ptm_sites)
    {
      PTMBrackets brackets;
      brackets.ptm_start = site.start_position;
      brackets.ptm_end = site.end_position;

      // Collect ALL valid left brackets (suffix ions), sorted by distance to PTM
      std::vector<std::pair<int, const TagBasedFragmentMatch*>> left_candidates;  // (distance, match)
      for (const auto& m : fragment_ion_match)
      {
        if (!isPrefixIon(m.ion_type))  // suffix ion (y, x, z)
        {
          // suffix ion covers positions (L-n+1)..L where n=fragment_index
          int min_y = seq_len - site.end_position;
          if (m.fragment_index >= min_y)
          {
            int distance = m.fragment_index + 1 - min_y;
            left_candidates.emplace_back(distance, &m);
          }
        }
      }
      std::sort(left_candidates.begin(), left_candidates.end());  // Sort by distance (closest first)

      for (const auto& [dist, m] : left_candidates)
      {
        int n_term = seq_len - m->fragment_index + 1;  // N-terminal position
        brackets.left_ions.push_back({static_cast<float>(m->intensity), m->peak_index, m->ion_type,
                                      m->fragment_index, n_term, seq_len});
      }

      // Collect ALL valid right brackets (prefix ions), sorted by distance to PTM
      std::vector<std::pair<int, const TagBasedFragmentMatch*>> right_candidates;
      for (const auto& m : fragment_ion_match)
      {
        if (isPrefixIon(m.ion_type))  // prefix ion (b, a, c)
        {
          // prefix ion covers positions 1..fragment_index
          if (m.fragment_index >= site.end_position - 1)
          {
            int distance = m.fragment_index - site.end_position;
            right_candidates.emplace_back(distance, &m);
          }
        }
      }
      std::sort(right_candidates.begin(), right_candidates.end());

      for (const auto& [dist, m] : right_candidates)
      {
        brackets.right_ions.push_back({static_cast<float>(m->intensity), m->peak_index, m->ion_type,
                                       m->fragment_index, 1, m->fragment_index});
      }

      // Priority = max intensity of primary brackets
      brackets.priority = 0.0f;
      if (!brackets.left_ions.empty()) brackets.priority = std::max(brackets.priority, brackets.left_ions[0].intensity);
      if (!brackets.right_ions.empty()) brackets.priority = std::max(brackets.priority, brackets.right_ions[0].intensity);

      if (!brackets.left_ions.empty() || !brackets.right_ions.empty())
        ptm_brackets.push_back(brackets);
    }

    // Sort PTM sites by priority (highest first)
    std::sort(ptm_brackets.begin(), ptm_brackets.end(),
              [](const auto& a, const auto& b) { return a.priority > b.priority; });

    // Helper to check if ion covers a PTM
    auto covers_ptm = [&](const EnclosingIon& ion, const PTMBrackets& ptm) -> bool {
      if (isPrefixIon(ion.ion_type)) {
        return ion.c_terminal_pos >= ptm.ptm_start;  // Prefix covers if C-term >= PTM start
      } else {
        return ion.n_terminal_pos <= ptm.ptm_end;    // Suffix covers if N-term <= PTM end
      }
    };

    // Helper to check if secondary covers an ADDITIONAL PTM that primary doesn't
    auto crosses_additional_ptm = [&](const EnclosingIon& secondary,
                                       const EnclosingIon& primary,
                                       const PTMBrackets& current) -> bool {
      for (const auto& other : ptm_brackets) {
        if (&other == &current) continue;
        if (covers_ptm(secondary, other) && !covers_ptm(primary, other)) {
          return true;  // Secondary covers a PTM that primary doesn't
        }
      }
      return false;
    };

    // Helper to output one ion (single most-intense charge)
    int output_idx = 0;
    auto output_ion = [&](const EnclosingIon& ion) {
      if (used_peaks.find(ion.peak_index) != used_peaks.end()) return;  // Already output
      used_peaks.insert(ion.peak_index);

      const auto& pg = stored_ms2[ion.peak_index];
      double mono_mass = pg.getMonoMass();

      int charge = pg.getMaxIntensityAbsCharge();
      masses[output_idx] = mono_mass;
      qscores[output_idx] = ion.intensity;
      charges[output_idx] = charge;
      ion_types[output_idx] = ion.ion_type;
      fragment_indices[output_idx] = ion.fragment_index;
      auto [mz1, mz2] = pg.getMzRange(charge);
      window_starts[output_idx] = mz1 - optimal_window_margin_;
      window_ends[output_idx] = mz2 + optimal_window_margin_;
      if (frag_scores) frag_scores[output_idx] = FragmentScores::fromPeakGroup(pg, charge);
      ++output_idx;
    };

    // Phase 1: Primary brackets (first ion per PTM site)
    for (auto& brackets : ptm_brackets)
    {
      if (output_idx >= n) break;

      // Output primary left bracket
      if (!brackets.left_ions.empty())
      {
        output_ion(brackets.left_ions[0]);
      }
      if (output_idx >= n) break;

      // Output primary right bracket
      if (!brackets.right_ions.empty())
      {
        output_ion(brackets.right_ions[0]);
      }
    }

    const int primary_output = output_idx;

    // Phase 2: Secondary brackets (additional ions that don't cover ADDITIONAL PTMs)
    for (size_t ion_idx = 1; output_idx < n; ++ion_idx)
    {
      bool any_output = false;
      for (auto& brackets : ptm_brackets)
      {
        if (output_idx >= n) break;

        // Output secondary left bracket if available and doesn't cover additional PTM
        if (ion_idx < brackets.left_ions.size() && !brackets.left_ions.empty())
        {
          const auto& secondary = brackets.left_ions[ion_idx];
          const auto& primary = brackets.left_ions[0];
          if (used_peaks.find(secondary.peak_index) == used_peaks.end() &&
              !crosses_additional_ptm(secondary, primary, brackets))
          {
            output_ion(secondary);
            any_output = true;
          }
        }
        if (output_idx >= n) break;

        // Output secondary right bracket if available and doesn't cover additional PTM
        if (ion_idx < brackets.right_ions.size() && !brackets.right_ions.empty())
        {
          const auto& secondary = brackets.right_ions[ion_idx];
          const auto& primary = brackets.right_ions[0];
          if (used_peaks.find(secondary.peak_index) == used_peaks.end() &&
              !crosses_additional_ptm(secondary, primary, brackets))
          {
            output_ion(secondary);
            any_output = true;
          }
        }
      }
      if (!any_output) break;  // No more secondary ions available
    }

    // ADR-0065: one summary event per call, replacing the per-site bracket dump.
    EventLine() << "[AMBIGUITY-IONS] fragments=" << match_count << " ptm_sites=" << result.ptm_sites.size()
                << " bracketed_sites=" << ptm_brackets.size() << " primary=" << primary_output
                << " secondary=" << (output_idx - primary_output) << " output=" << output_idx;

    return output_idx;
  }

  int FragmentAnalysis::getTerminalFragmentIons(
      const std::string& protein_sequence,
      int n,
      double* masses,
      double* qscores,
      int* charges,
      double* window_starts,
      double* window_ends,
      char* ion_types,
      int* fragment_indices,
      DeconvolvedSpectrum& stored_ms2,
      ProteoformMatch& result,
      const std::string& fragmentation_method,
      double tolerance_ppm,
      FragmentScores* frag_scores,
      const SearchedPrSM* searched)
  {
    // Run fragment matching to get all matches
    std::vector<TagBasedFragmentMatch> matches;
    // a searched MS2 (ADR-0061 push 4c) converts the search's PrSM; this matcher never ran Refine, and still does not
    if (searched != nullptr)
      matchSearched_(*searched, false, matches, stored_ms2, result, fragmentation_method, tolerance_ppm);
    else
      runTagBasedFragmentMatching_(protein_sequence, matches, stored_ms2, result, fragmentation_method, tolerance_ppm);

    if (matches.empty()) return 0;

    // Separate into prefix ions (a, b, c) and suffix ions (x, y, z)
    std::vector<TagBasedFragmentMatch> prefix_ions, suffix_ions;
    for (const auto& m : matches)
    {
      if (isPrefixIon(m.ion_type)) prefix_ions.push_back(m);
      else suffix_ions.push_back(m);
    }

    // Sort prefix ions by fragment_index descending (rightmost first), then intensity descending
    std::sort(prefix_ions.begin(), prefix_ions.end(), [](const auto& a, const auto& b) {
      if (a.fragment_index != b.fragment_index) return a.fragment_index > b.fragment_index;
      return a.intensity > b.intensity;
    });

    // Sort suffix ions by fragment_index descending (leftmost first), then intensity descending
    std::sort(suffix_ions.begin(), suffix_ions.end(), [](const auto& a, const auto& b) {
      if (a.fragment_index != b.fragment_index) return a.fragment_index > b.fragment_index;
      return a.intensity > b.intensity;
    });

    // Interleave output: prefix, suffix, prefix, suffix, ...
    int output_idx = 0;
    size_t idx_prefix = 0, idx_suffix = 0;
    bool select_prefix = true;  // Start with prefix

    while (output_idx < n && (idx_prefix < prefix_ions.size() || idx_suffix < suffix_ions.size()))
    {
      const TagBasedFragmentMatch* selected = nullptr;

      if (select_prefix)  // Prefer prefix ion
      {
        if (idx_prefix < prefix_ions.size()) {
          selected = &prefix_ions[idx_prefix++];
        } else if (idx_suffix < suffix_ions.size()) {
          selected = &suffix_ions[idx_suffix++];
        }
      }
      else  // Prefer suffix ion
      {
        if (idx_suffix < suffix_ions.size()) {
          selected = &suffix_ions[idx_suffix++];
        } else if (idx_prefix < prefix_ions.size()) {
          selected = &prefix_ions[idx_prefix++];
        }
      }

      if (selected)
      {
        const auto& pg = stored_ms2[selected->peak_index];

        // Single charge behavior
        masses[output_idx] = selected->observed_mass;
        qscores[output_idx] = selected->intensity;
        charges[output_idx] = selected->charge;
        ion_types[output_idx] = selected->ion_type;
        fragment_indices[output_idx] = selected->fragment_index;
        auto [mz_start, mz_end] = pg.getMzRange(selected->charge);
        window_starts[output_idx] = mz_start - optimal_window_margin_;
        window_ends[output_idx] = mz_end + optimal_window_margin_;
        if (frag_scores) frag_scores[output_idx] = FragmentScores::fromPeakGroup(pg, std::abs(selected->charge));
        ++output_idx;
      }
      select_prefix = !select_prefix;  // Alternate between prefix and suffix
    }

    // ADR-0065: one summary event per call, replacing the per-ion dump.
    {
      EventLine ev;
      ev << "[TERMINAL-IONS] prefix=" << prefix_ions.size() << " suffix=" << suffix_ions.size() << " output=" << output_idx
         << " ions=";
      if (output_idx == 0) ev << '-';
      for (int i = 0; i < output_idx; ++i) ev << (i > 0 ? "," : "") << ion_types[i] << fragment_indices[i];
    }

    return output_idx;
  }

  double FragmentAnalysis::windowSnr(const MSSpectrum& source, double lo, double hi, double signal_intensity)
  {
    // SNR over the ACTUAL commanded isolation window
    if (signal_intensity <= 0.0 || hi <= lo) return 0.0;
    double total = 0.0;
    for (const auto& peak : source)
    {
      const double mz = peak.getMZ();
      if (mz >= lo && mz <= hi) total += peak.getIntensity();
    }
    const double noise = std::max(total - signal_intensity, 0.0);
    // Floor noise at 0.1% of signal so a perfectly pure window yields a bounded high SNR (~1000) rather
    // than dividing by ~0. (D5: the ε in "signal / (noise + ε)", chosen relative so magnitudes stay sane.)
    const double denom = std::max(noise, 1e-3 * signal_intensity);
    return signal_intensity / denom;
  }

  double FragmentAnalysis::windowPurity(const MSSpectrum& source, double lo, double hi, double signal_intensity)
  {
    if (signal_intensity <= 0.0 || hi <= lo) return -1.0;
    double total = 0.0;
    for (const auto& peak : source)
    {
      const double mz = peak.getMZ();
      if (mz >= lo && mz <= hi) total += peak.getIntensity();
    }
    if (total <= 0.0) return -1.0;
    return std::min(1.0, signal_intensity / total);
  }

  std::string FragmentAnalysis::toProForma(const std::string& sequence,
                                           const std::vector<PTMSite>& ptm_sites)
  {
    if (ptm_sites.empty()) return sequence;

    std::vector<PTMSite> sorted_sites = ptm_sites;
    std::sort(sorted_sites.begin(), sorted_sites.end(),
              [](const PTMSite& a, const PTMSite& b) { return a.start_position > b.start_position; });

    std::string result = sequence;
    for (const auto& site : sorted_sites)
    {
      std::ostringstream mass_ss;
      mass_ss << std::fixed << std::setprecision(4);
      if (site.mass_shift >= 0)
        mass_ss << "[+" << site.mass_shift << "]";
      else
        mass_ss << "[" << site.mass_shift << "]";
      std::string mass_str = mass_ss.str();

      if (site.start_position == site.end_position)
      {
        // Localized: insert after residue at 1-based position
        int insert_pos = site.start_position;  // 1-based position -> insert at this index
        if (insert_pos >= 0 && insert_pos <= static_cast<int>(result.size()))
          result.insert(insert_pos, mass_str);
      }
      else
      {
        // Ambiguous: wrap region in parentheses
        int end_idx = site.end_position;  // insert ')' + mass after this 1-based position
        int start_idx = site.start_position - 1;  // insert '(' before this 1-based position (0-based)
        if (end_idx >= 0 && end_idx <= static_cast<int>(result.size()))
          result.insert(end_idx, ")" + mass_str);
        if (start_idx >= 0 && start_idx <= static_cast<int>(result.size()))
          result.insert(start_idx, "(");
      }
    }
    return result;
  }

  std::string FragmentAnalysis::regionProForma(const ProteoformMatch& match)
  {
    const std::string& protein = match.proteoform_sequence;
    const int P = static_cast<int>(protein.size());
    const int ws = std::min(std::max(match.region_start, 0), P);
    const int we = (match.region_end < 0) ? P : std::min(std::max(match.region_end, ws), P);
    if (ws == 0 && we == P) return toProForma(protein, match.ptm_sites);

    // The region frame the pooled log renders (ProteoformTracker: region_pos = full_pos - ws), clamped to [1, L] as
    // matchFromPrSM clamps the frame it matched the fragments in, so a site at the cut is moved inward, not dropped.
    const int L = we - ws;
    std::vector<PTMSite> sites;
    sites.reserve(match.ptm_sites.size());
    for (PTMSite site : match.ptm_sites)
    {
      site.start_position = std::min(std::max(site.start_position - ws, 1), L);
      site.end_position = std::min(std::max(site.end_position - ws, 1), L);
      site.position = (site.start_position + site.end_position) / 2;
      sites.push_back(site);
    }
    return toProForma(protein.substr(ws, L), sites);
  }

  std::vector<FragmentAnalysis::PTMSite> FragmentAnalysis::narrowFragmentPTMSites(
      const std::vector<PTMSite>& wide_sites, int L,
      const std::vector<ProteoformMatch::FragmentMatch>& fragments,
      int prefix_offset, int suffix_offset)
  {
    // Per-scan MS3 identification-LEAF localizer (identification.tsv `proteoform` column ONLY). The pooled path
    // (ProteoformTracker::narrowModifications_ Pass B) is a SEPARATE code path -- untouched, byte-identical.
    //
    // Bracket each modification over THIS scan's matched fragments in the EQUIVALENT (full-protein) frame,
    // using the SAME flip/mod-aware verdict as pooled Pass B: fm.equiv_type/fm.equiv_index geometry +
    // fm.is_complement_flip + fm.includes_ptm -- NOT the raw sub-frame ion (fm.ion_type/fm.ion_index). For a
    // b-fragment MS3 precursor the equivalent prefix index equals the render sub-sequence index, so the equiv
    // geometry renders directly. (The old code narrowed over the RAW sub-ion: e.g. the complement-flipped
    // suffix `yb69` -- whose equivalent is prefix `b1`=42.01=M-89 -- was read as a suffix over [2..L], which
    // dragged the N-terminal -89 OFF residue 1 to (2-8).)
    //
    // Seed WIDE over the full fragment region [1,L] and tighten inward from THIS scan's bracketing evidence, so
    // the leaf reflects exactly what this scan's ions resolve -- it may be WIDER than the pooled/scan_commands
    // a-priori base (per-scan, not cumulative). Finally MERGE any adjacent mods that no fragment separates
    // (overlapping brackets == a shared gap) into ONE shift = arithmetic SUM over their UNION range ("reflect
    // what the ion sees": a scan that only ever co-observes two shifts reports their sum, e.g. -89+615 = +526).
    // (The retired Change-W widen-to-widest-containing-fragment floor is gone -- honest bracketing IS the range.)
    if (L <= 1) return wide_sites;

    auto is_prefix_ion = [](const std::string& t) { return !t.empty() && (t[0] == 'a' || t[0] == 'b' || t[0] == 'c'); };

    // STEP 1 -- per-mod bracket over EQUIV ions, seed [1,L], inward-only.
    struct Bracket { int lo; int hi; double mass; };
    std::vector<Bracket> brackets;
    brackets.reserve(wide_sites.size());
    for (const auto& site : wide_sites)
    {
      const int mod_lo = site.start_position, mod_hi = site.end_position;   // a-priori (wide) range, 1-based
      if (mod_lo >= mod_hi) { brackets.push_back({mod_lo, mod_hi, site.mass_shift}); continue; }  // localized/fixed
      // N-terminal net-loss composite (Met-excision + N-alpha-acetyl = -89 at residue 1): stays N-terminal on a
      // complement flip. Prefix-only -- the sub-frame-1 == abs-0 identity holds solely when region_start==0.
      const bool nterm_loss = (site.mass_shift < 0.0) && (mod_lo == 1);
      int lo = 1, hi = L;                                    // neutral: no excluder -> lo=1 ; no includer -> hi=L
      for (const auto& fm : fragments)
      {
        if (fm.equiv_type.empty() || fm.equiv_index <= 0) continue;   // bracket over the EQUIV (projected) ion
        if (is_prefix_ion(fm.equiv_type))                             // prefix-equiv covers residues [1, equiv_index]
        {
          const int cover_end = fm.equiv_index - prefix_offset;       // full-protein -> render frame
          if (cover_end <= 0 || cover_end >= L) continue;             // covers all / none -> constrains nothing
          bool includes;
          if (mod_hi <= cover_end)      includes = true;              // fully covers the a-priori range -> includer
          else if (mod_lo > cover_end)  includes = false;             // no overlap -> excluder
          else                                                        // straddle -> the one rule (== mass, pooled Pass B)
            includes = equivalentCarriesShift(fm.includes_ptm, fm.is_complement_flip, nterm_loss);
          if (includes) { if (cover_end < hi) hi = cover_end; }       // includer -> upper bound
          else          { if (cover_end + 1 > lo) lo = cover_end + 1; } // excluder -> lower bound
        }
        else                                                          // suffix-equiv (y-precursor) covers [cover_start, L]
        {
          const int cover_start = L - (fm.equiv_index - suffix_offset) + 1;   // full-protein -> render-frame suffix coverage
          if (cover_start <= 1 || cover_start > L) continue;          // covers all / none -> constrains nothing
          bool includes;                                              // nterm_loss NOT applied on suffix (subframe-1 != abs-0)
          if (mod_lo >= cover_start)      includes = true;            // fully covers -> includer
          else if (mod_hi < cover_start)  includes = false;           // no overlap -> excluder
          else                                                        // straddle -> the one rule, no net-loss case
            includes = equivalentCarriesShift(fm.includes_ptm, fm.is_complement_flip, false);
          if (includes) { if (cover_start > lo) lo = cover_start; }   // includer -> lower bound
          else          { if (cover_start - 1 < hi) hi = cover_start - 1; } // excluder -> upper bound
        }
      }
      if (lo > hi) { lo = hi = std::min(std::max((mod_lo + mod_hi) / 2, 1), L); }  // degenerate safety
      brackets.push_back({lo, hi, site.mass_shift});
    }

    // STEP 2 -- gap-partition MERGE: adjacent mods whose brackets OVERLAP were never separated by a fragment
    // this scan, so they collapse to ONE PTMSite = arithmetic SUM of the masses over the UNION range.
    std::vector<std::size_t> order(brackets.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      return brackets[a].lo != brackets[b].lo ? brackets[a].lo < brackets[b].lo
                                              : brackets[a].hi < brackets[b].hi; });
    std::vector<PTMSite> out;
    out.reserve(brackets.size());
    for (std::size_t i = 0; i < order.size();)
    {
      int g_lo = brackets[order[i]].lo, g_hi = brackets[order[i]].hi;
      double g_mass = brackets[order[i]].mass;
      std::size_t j = i + 1;
      for (; j < order.size() && brackets[order[j]].lo <= g_hi; ++j)   // inclusive overlap -> same gap -> merge
      {
        g_hi = std::max(g_hi, brackets[order[j]].hi);
        g_mass += brackets[order[j]].mass;
      }
      PTMSite s;
      s.start_position = g_lo;
      s.end_position = g_hi;
      s.position = (g_lo + g_hi) / 2;
      s.mass_shift = g_mass;
      out.push_back(s);
      i = j;
    }
    return out;
  }

} // namespace OpenMS
