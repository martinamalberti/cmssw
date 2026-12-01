# DQM harvesting for the ETL test beam validation: reads the DQMIO file written by
# ETLTB2026_step2_with_SoA_val_cfg.py / ETLTB2027_DESY_step2_with_SoA_val_cfg.py and saves the standard DQM file
#   cmsRun ETLTB_harvesting_cfg.py inputFiles=file:ETLTB2026_step2_inDQM.root setup=SPS
#   -> DQM_V0001_R000000001__ETLTB__<setup>__Validation.root (MTD/ETL/... folders, open with TBrowser)
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

options = VarParsing.VarParsing('analysis')
options.register('setup', 'SPS', VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.string,
                 "label of the test beam setup in the DQM file name")
options.parseArguments()

process = cms.Process('HARVESTING')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('DQMServices.Core.DQMStore_cfi')
process.load('DQMServices.Components.DQMFileSaver_cfi')
process.source = cms.Source("DQMRootSource", fileNames = cms.untracked.vstring(options.inputFiles))
process.dqmSaver.workflow = '/ETLTB/%s/Validation' % options.setup
process.dqmSaver.saveByRun = 1
process.dqmsave_step = cms.Path(process.dqmSaver)
process.schedule = cms.Schedule(process.dqmsave_step)
