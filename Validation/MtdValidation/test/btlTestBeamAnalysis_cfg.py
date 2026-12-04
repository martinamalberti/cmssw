# Example analysis of the BTL test beam simulation (BtlTestBeamAnalysis): selection of the events as in the test
# beam analysis and a few example histograms. Runs on the output of the BTL test beam step2
# (Geometry/MTDTBCommonData/test/BTLTB2025_step2_DUTbehind_cfg.py), which contains the persistent BTL BaseRecHits
# (btlBaseRecHitsAoS), and writes DQMIO. The histograms are then saved in a ROOT file by btlTestBeamHarvesting_cfg.py.
#   cmsRun btlTestBeamAnalysis_cfg.py inputFiles=file:BTLTB2025_step2.root outputFile=BTLTB2025_analysis_inDQM.root
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

options = VarParsing.VarParsing('analysis')
options.inputFiles = 'file:BTLTB2025_step2.root'
options.outputFile = 'BTLTB2025_analysis_inDQM.root'
options.parseArguments()

from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9
process = cms.Process('ANALYSIS', Phase2C22I13M9)

process.load('Configuration.StandardSequences.Services_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('DQMServices.Core.DQMStoreNonLegacy_cff')

process.maxEvents = cms.untracked.PSet(input = cms.untracked.int32(options.maxEvents))
process.source = cms.Source("PoolSource", fileNames = cms.untracked.vstring(options.inputFiles))
process.options = cms.untracked.PSet(numberOfThreads = cms.untracked.uint32(1),
                                     numberOfStreams = cms.untracked.uint32(0))

# --- BTL test beam analysis: the default parameters are in fillDescriptions of BtlTestBeamAnalysis.cc
process.load('Validation.MtdValidation.btlTestBeamAnalysis_cfi')
# examples of selection parameters that can be changed here
# process.btlTestBeamAnalysis.sipmMinAmplitude = 50.  # [ADC counts]
# process.btlTestBeamAnalysis.dutBar = 7
# process.btlTestBeamAnalysis.refBar = 7

process.DQMoutput = cms.OutputModule("DQMRootOutputModule",
    dataset = cms.untracked.PSet(dataTier = cms.untracked.string('DQMIO'), filterName = cms.untracked.string('')),
    fileName = cms.untracked.string('file:' + options.outputFile),
    outputCommands = process.DQMEventContent.outputCommands,
    splitLevel = cms.untracked.int32(0)
)

process.analysis_step = cms.Path(process.btlTestBeamAnalysis)
process.DQMoutput_step = cms.EndPath(process.DQMoutput)
process.schedule = cms.Schedule(process.analysis_step, process.DQMoutput_step)

process.MessageLogger.cerr.FwkReport.reportEvery = 100
