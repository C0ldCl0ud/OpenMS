// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Tom David Mueller $
// $Authors: Tom David Mueller $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <vector>

/**
  @brief The settings of the MS3 send gate (ADR-0082), a header of its own so Config.h can hold them by value.

  A header of its own for the reason RefineSettings.h is one: the gate's input builders need ScanCommand.h and
  FragmentAnalysis.h, and FragmentAnalysis.h includes Config.h. This file includes nothing from FLASHIda.
*/
namespace OpenMS
{
  /// identification.characterization.yield_gate (ADR-0082): every MS3 of the characterization is decided when it is sent,
  /// by its witness probability W of the shipped W8 trees (Ms3WitnessModel.h). The i-th MS3 a unit sends (a proteoform
  /// under per_proteoform, else a precursor id) needs W_live >= thresholds[i]; a unit sends at most thresholds.size().
  struct OPENMS_DLLAPI YieldGateConfig
  {
    /// Required, 1-10 values, each in [0, 1).
    std::vector<double> thresholds;
    /// The live logit offset d (prior N(0, 0.6^2), one Laplace step per resolved MS3). The operating points are measured
    /// with it on; false decides on the static W.
    bool live_calibration = true;
  };
} // namespace OpenMS
