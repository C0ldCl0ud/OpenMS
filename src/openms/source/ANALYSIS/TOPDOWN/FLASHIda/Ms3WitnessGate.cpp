// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/Ms3WitnessGate.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHIda/LogFormat.h>

#include <algorithm>
#include <cctype>
#include <cmath>

namespace OpenMS
{
  namespace
  {
    const double kNaN = std::numeric_limits<double>::quiet_NaN();

    /// Where a ProForma string's residues start: after a leading <...> (only when it is closed, as the reference's
    /// regular expression ^<[^>]*> removes it).
    size_t afterGlobalMods(const std::string& proforma)
    {
      if (!proforma.empty() && proforma[0] == '<')
      {
        const size_t close = proforma.find('>');
        if (close != std::string::npos) return close + 1;
      }
      return 0;
    }
  } // namespace

  double asLoggedSig6(double v)
  {
    if (std::isnan(v)) return v;
    return parseLogged(formatSig6(v));   // the logger's own formatter (LogFormat.h), never a second copy
  }

  double asLoggedFixed4(double v)
  {
    if (std::isnan(v)) return v;
    return parseLogged(formatFixed4(v));
  }

  std::string proformaLetters(const std::string& proforma)
  {
    std::string out;
    int depth = 0;
    for (size_t i = afterGlobalMods(proforma); i < proforma.size(); ++i)
    {
      const char c = proforma[i];
      if (c == '[') ++depth;
      else if (c == ']') depth = depth > 0 ? depth - 1 : 0;
      else if (depth == 0 && std::isalpha(static_cast<unsigned char>(c))) out.push_back(c);
    }
    return out;
  }

  int proformaResidueCount(const std::string& proforma)
  {
    // inputs_from_log_v17.residues: re.sub(r"[^A-Z]", "", re.sub(r"\[[^\]]*\]", "", re.sub(r"^<[^>]*>", "", s)))
    int n = 0;
    size_t i = afterGlobalMods(proforma);
    while (i < proforma.size())
    {
      const char c = proforma[i];
      if (c == '[')
      {
        const size_t close = proforma.find(']', i + 1);
        if (close != std::string::npos)
        {
          i = close + 1;
          continue;
        }
      }
      if (c >= 'A' && c <= 'Z') ++n;
      ++i;
    }
    return n;
  }

  bool proformaHasShift(const std::string& proforma) { return proforma.find('[', afterGlobalMods(proforma)) != std::string::npos; }

  double loggedStage(const std::string& cell, int stage)
  {
    std::vector<std::string> groups;
    size_t s = 0;
    while (true)
    {
      const size_t semi = cell.find(';', s);
      groups.push_back(cell.substr(s, semi == std::string::npos ? std::string::npos : semi - s));
      if (semi == std::string::npos) break;
      s = semi + 1;
    }
    const std::string& g = stage >= 0 ? (static_cast<size_t>(stage) < groups.size() ? groups[static_cast<size_t>(stage)] : groups.back())
                                      : groups.back();
    const std::string anchor = g.substr(0, g.find(','));
    if (anchor.empty()) return kNaN;
    return parseLogged(anchor);
  }

  double witnessMs1Plan(const WitnessLastMs1& ms1, double mono_mass)
  {
    static const double kOffsets[] = {0.0, 1.00335, -1.00335};
    double best = 0.0;
    for (const auto& [mass, intensity] : ms1.masses)
      for (double off : kOffsets)
      {
        const double target = mono_mass + off;
        // inputs_from_log_v17: abs(mi - (mass + off)) <= 1e-5 * mass -- the tolerance on the precursor mass itself.
        if (std::fabs(mass - target) <= 1e-5 * mono_mass && intensity > best) best = intensity;
      }
    return best;
  }

  std::array<double, kW8RawCount> witnessPlanRaw(const ScanCommand& cmd, const std::string& ms3_proteoform,
                                                  const WitnessPlanContext& ctx)
  {
    std::array<double, kW8RawCount> raw;
    raw.fill(kNaN);
    const std::pair<std::string, int> ion = ms3IonOf(cmd);
    const char t = ion.first.empty() ? '\0' : static_cast<char>(std::tolower(static_cast<unsigned char>(ion.first[0])));
    const ScanCommandCells cells = scanCommandCells(cmd);
    // The command's own cells, as its scan_commands.tsv row prints them (inputs_from_log_v17.row_inputs).
    raw[kW8FragN] = (t == 'a' || t == 'b' || t == 'c') ? 1.0 : ((t == 'x' || t == 'y' || t == 'z') ? 0.0 : kNaN);
    raw[kW8ZMs2] = loggedStage(cells.charge, 0);
    raw[kW8ZMs3] = loggedStage(cells.charge, -1);
    raw[kW8Ce1] = loggedStage(cells.collision_energy, 0);
    raw[kW8Cid3] = loggedStage(cells.collision_energy, -1);
    raw[kW8Intensity] = loggedStage(cells.precursor_intensity, -1);
    raw[kW8L] = ms3_proteoform.empty() ? kNaN : static_cast<double>(proformaResidueCount(ms3_proteoform));
    raw[kW8IsoCos] = loggedStage(cells.iso_cos, -1);
    raw[kW8Qscore] = loggedStage(cells.qscore, -1);
    raw[kW8Snr] = loggedStage(cells.snr, -1);
    raw[kW8HasShift] = ms3_proteoform.empty() ? kNaN : (proformaHasShift(ms3_proteoform) ? 1.0 : 0.0);
    raw[kW8MassMs2] = loggedStage(cells.mono_mass, 0);
    raw[kW8MassMs3] = loggedStage(cells.mono_mass, -1);
    raw[kW8PrecIntensity] = loggedStage(cells.precursor_intensity, 0);
    raw[kW8PrecQscore] = loggedStage(cells.qscore, 0);
    raw[kW8PrecIsoCos] = loggedStage(cells.iso_cos, 0);
    raw[kW8PrecSnr] = loggedStage(cells.snr, 0);
    raw[kW8ChargeSnr] = loggedStage(cells.charge_snr, -1);
    raw[kW8ChargeCos] = loggedStage(cells.charge_cos, -1);
    raw[kW8ChargeScore] = loggedStage(cells.charge_score, -1);
    raw[kW8PpmError] = loggedStage(cells.ppm_error, -1);
    // The parent's rows and the last MS1.
    raw[kW8IdScore] = ctx.parent.id_score;
    raw[kW8Ms1Plan] = ctx.x_ms1_plan;
    raw[kW8Ms2MassCount] = ctx.parent.mass_count;
    raw[kW8Ms2TicCoverage] = ctx.parent.tic_coverage;
    raw[kW8Ms2PrecursorShare] = ctx.parent.precursor_share;
    raw[kW8Ms2FragmentCount] = ctx.parent.fragment_count;
    raw[kW8Ms2TagCount] = ctx.parent.tag_count;
    raw[kW8Ms2Ions] = ctx.parent.ms2_ions;
    return raw;
  }
} // namespace OpenMS
