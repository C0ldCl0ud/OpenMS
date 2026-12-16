### the directory name
set(directory include/OpenMS/ANALYSIS/TOPDOWN)

### list all header files of the directory here
set(sources_list_h
        DeconvolvedSpectrum.h
        FLASHAnnotatorAlgorithm.h
        SpectralDeconvolution.h
        FLASHDeconvAlgorithm.h
        FLASHHelperClasses.h
        FLASHHugePages.h
        FLASHExtenderAlgorithm.h
        FLASHIda.h
        FLASHIda/Config.h
        FLASHIda/ConsoleView.h
        FLASHIda/Deconvolution.h
        FLASHIda/Exploration.h
        FLASHIda/EngineClock.h
        FLASHIda/EventLog.h
        FLASHIda/FAIMS.h
        FLASHIda/AnnotatorMetrics.h
        FLASHIda/ChanceMatch.h
        FLASHIda/ChargeCheck.h
        FLASHIda/KineticModel.h
        FLASHIda/Refine.h
        FLASHIda/RefineSettings.h
        FLASHIda/FragmentAnalysis.h
        FLASHIda/IdaLogger.h
        FLASHIda/LogCell.h
        FLASHIda/LogFormat.h
        FLASHIda/BuildInfo.h
        FLASHIda/MassOffset.h
        FLASHIda/MS3FragmentMatcher.h
        FLASHIda/Ms1Buffer.h
        FLASHIda/Ms3WitnessGate.h
        FLASHIda/Ms3WitnessModel.h
        FLASHIda/Ms3YieldModel.h
        FLASHIda/PrecursorBoard.h
        FLASHIda/PrecursorSelection.h
        FLASHIda/ProteomeSearch.h
        FLASHIda/Quantification.h
        FLASHIda/ScanCommandJoin.h
        FLASHIda/ScanCommand.h
        FLASHIda/ScanCommandQueue.h
        FLASHIda/ScanRole.h
        FLASHIda/SearchPool.h
        FLASHIda/Sha256.h
        FLASHIda/YieldGateSettings.h
        FLASHIdaBridgeFunctions.h
        FLASHGappedTaggerAlgorithm.h
        FLASHTaggerAlgorithm.h
        FLASHTnTAlgorithm.h
        FLASHTnTCandidateRanker.h
        FLASHQuantAlgorithm.h
        FLASHQuantHelper.h
        MassFeatureTrace.h
        PeakGroup.h
        PeakGroupScoring.h
        Qvalue.h
        TopDownIsobaricQuantification.h
        MassLadderAlgorithm.h
        ProteoformDatabase.h
        FixedModifications.h
)

### add path to the filenames
set(sources_h)
foreach (i ${sources_list_h})
    list(APPEND sources_h ${directory}/${i})
endforeach (i)

### source group definition
source_group("Header Files\\OpenMS\\ANALYSIS\\TOPDOWN" FILES ${sources_h})

set(OpenMS_sources_h ${OpenMS_sources_h} ${sources_h})

