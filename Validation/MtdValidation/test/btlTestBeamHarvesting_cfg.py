# Harvesting of the example BTL test beam analysis (BtlTestBeamAnalysis): reads the DQMIO output of
# btlTestBeamAnalysis_cfg.py and saves the histograms in DQM_V0001_R000000001__BTLTB2025__beamAlongZ__ANALYSIS.root
# (folder DQMData/Run 1/MTD/Run summary/BTL/TestBeam).
#   cmsRun btlTestBeamHarvesting_cfg.py inputFiles=file:BTLTB2025_analysis_inDQM.root
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

options = VarParsing.VarParsing('analysis')
options.inputFiles = 'file:BTLTB2025_analysis_inDQM.root'
options.parseArguments()

from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9
process = cms.Process('HARVESTING', Phase2C22I13M9)

process.load('Configuration.StandardSequences.Services_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('DQMServices.Core.DQMStoreNonLegacy_cff')
process.load('Configuration.StandardSequences.DQMSaverAtRunEnd_cff')

process.maxEvents = cms.untracked.PSet(input = cms.untracked.int32(-1))
process.source = cms.Source("DQMRootSource", fileNames = cms.untracked.vstring(options.inputFiles))

process.dqmSaver.workflow = '/BTLTB2025/beamAlongZ/ANALYSIS'

process.dqmsave_step = cms.Path(process.DQMSaver)
process.schedule = cms.Schedule(process.dqmsave_step)
