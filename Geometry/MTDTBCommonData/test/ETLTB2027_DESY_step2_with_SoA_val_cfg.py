# DIGI (+ MTD local reco) for the ETL test beam 2027 at DESY geometry (DD4hep), adapted from BTLTB2025_step2_DUTbehind_cfg.py
#   cmsRun ETLTB2027_DESY_step2_with_SoA_val_cfg.py inputFiles=file:ETLTB2027_DESY_step1.root outputFile=ETLTB2027_DESY_step2.root tbDigi=True
# same as the plain step2 cfg of this setup, plus the ETL validation (DQM) in the same job
# tbDigi=False runs the ETL digitizer with the standard CMS parameters
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

options = VarParsing.VarParsing('analysis')
options.inputFiles = 'file:ETLTB2026_step1.root'
options.outputFile = 'ETLTB2026_step2.root'
options.register('tbDigi', True, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.bool,
                 "apply the test beam settings to the ETL digitizer")
options.register('localReco', True, VarParsing.VarParsing.multiplicity.singleton, VarParsing.VarParsing.varType.bool,
                 "run the MTD local reconstruction")
options.parseArguments()

from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9
from Configuration.ProcessModifiers.dd4hep_cff import dd4hep
process = cms.Process('DIGI', Phase2C22I13M9, dd4hep)

process.load('Configuration.StandardSequences.Services_cff')
process.load('Configuration.StandardSequences.Accelerators_cff')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('SimGeneral.MixingModule.mixNoPU_cfi')
process.load('Geometry.MTDTBCommonData.GeometryDD4hepExtendedETLTB2027Reco_DESY_cff')
process.load('Configuration.StandardSequences.MagneticField_0T_cff')
process.load('Configuration.StandardSequences.Digi_cff')
process.load('Configuration.StandardSequences.EndOfProcess_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
process.load('RecoLocalFastTime.Configuration.RecoLocalFastTime_cff')

process.maxEvents = cms.untracked.PSet(input = cms.untracked.int32(options.maxEvents))
process.source = cms.Source("PoolSource", fileNames = cms.untracked.vstring(options.inputFiles))
process.options = cms.untracked.PSet(numberOfThreads = cms.untracked.uint32(1),
                                     numberOfStreams = cms.untracked.uint32(0))

process.FEVTDEBUGoutput = cms.OutputModule("PoolOutputModule",
    dataset = cms.untracked.PSet(dataTier = cms.untracked.string('GEN-SIM-DIGI-RECO'), filterName = cms.untracked.string('')),
    fileName = cms.untracked.string('file:' + options.outputFile),
    outputCommands = process.FEVTDEBUGHLTEventContent.outputCommands,
    splitLevel = cms.untracked.int32(0)
)

process.mix.digitizers = cms.PSet(process.theDigitizersValid)
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, 'auto:phase2_realistic_0T', '')

# keep only the MTD digitizer and the aliases of its products (as in the BTL test beam step2)
for name in list(process.aliases_().keys()):
    if name not in ("FTLBarrel", "FTLEndcap"):
        delattr(process, name)
for k in list(process.mix.digitizers.parameters_().keys()):
    if k not in ("fastTimingLayer", "MC_fastTimingLayer"):
        delattr(process.mix.digitizers, k)

# no BTL in the test beam geometry: there are no FastTimerHitsBarrel SimHits to be mixed
_mixSH = process.mix.mixObjects.mixSH
_mixSH.input = cms.VInputTag(*[t for t in _mixSH.input if t.productInstanceLabel != "FastTimerHitsBarrel"])
_mixSH.subdets = cms.vstring(*[x for x in _mixSH.subdets if x != "FastTimerHitsBarrel"])
_mixSH.crossingFrames = cms.untracked.vstring(*[x for x in _mixSH.crossingFrames if x != "FastTimerHitsBarrel"])
_mtdTruth = process.mix.digitizers.MC_fastTimingLayer
_mtdTruth.simHitCollections.mtdCollections = cms.VInputTag(cms.InputTag("g4SimHits", "FastTimerHitsEndcap"))
# the beam is along z (eta = 10): keep it in the MTD truth (default abs(eta) < 5)
_mtdTruth.MaxPseudoRapidity = 20.

if options.tbDigi:
    etlDevice = process.mix.digitizers.fastTimingLayer.endcapDigitizer.DeviceSimulation
    # Unirradiated sensors: the fluence is parametrised vs the radius in CMS (r >= 30 cm), while here the
    # modules are centred on the z axis (r ~ 0-3 cm) and the formula would give a negative gain.
    etlDevice.IntegratedLuminosity = 0.
    # The TDC window is defined in absolute time for the ETL at z ~ 3 m (hits at ~10 ns): in the test beam the
    # hits arrive at ~1.7-3 ns after the generation of the particle at z = -50 cm. Same window width (12.5 ns).
    etlDevice.tdcWindowStart = 0.
    etlDevice.tdcWindowEnd = 12.5
    # The same window start must be used to encode the ETROC2-like ToA of the SoA digis (ElectronicsSimulation)
    # and to decode it in the SoA reco (etlBaseRecHitsSoA: t = 12.5 ns - ToA*LSB + tdcWindowStart): with the
    # CMS default (9.375 ns) the 10-bit ToA saturates for hits at ~2 ns and the SoA RecHit time is lost.
    process.mix.digitizers.fastTimingLayer.endcapDigitizer.ElectronicsSimulation.tdcWindowStart = etlDevice.tdcWindowStart
    process.etlBaseRecHitsSoA.tdcWindowStart = etlDevice.tdcWindowStart

process.digitisation_step = cms.Path(cms.SequencePlaceholder("randomEngineStateProducer") * process.mix)
process.mtdlocalreco_step = cms.Path(process.fastTimingLocalReco)
process.endjob_step = cms.EndPath(process.endOfProcess)
process.FEVTDEBUGoutput_step = cms.EndPath(process.FEVTDEBUGoutput)
steps = [process.digitisation_step]
if options.localReco:
    steps.append(process.mtdlocalreco_step)
process.schedule = cms.Schedule(*steps, process.endjob_step, process.FEVTDEBUGoutput_step)
from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

process.MessageLogger.cerr.FwkReport.reportEvery = 50

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)

# ETL validation (DQM): SimHits, legacy and SoA digis (ToA, ToT), SoA local reco
# (the legacy EtlLocalRecoValidation needs the reco-to-sim cluster association, which requires the
#  TrackingParticles: not produced in the test beam step2, whose mixing keeps only the MTD digitizer)
# The DQMIO output (<outputFile>_inDQM.root) is turned into a DQM file with ETLTB_harvesting_cfg.py
process.load('DQMServices.Core.DQMStoreNonLegacy_cff')
from Validation.MtdValidation.etlSimHitsValid_cfi import etlSimHitsValid
from Validation.MtdValidation.etlDigiHitsValid_cfi import etlDigiHitsValid
from Validation.MtdValidation.etlDigiSoAHitsValid_cfi import etlDigiSoAHitsValid
from Validation.MtdValidation.etlLocalRecoSoAValid_cfi import etlLocalRecoSoAValid
process.etlSimHitsValid = etlSimHitsValid.clone(optionalPlots = True)
process.etlDigiHitsValid = etlDigiHitsValid.clone(optionalPlots = True)
process.etlDigiSoAHitsValid = etlDigiSoAHitsValid.clone(optionalPlots = True)
process.etlLocalRecoSoAValid = etlLocalRecoSoAValid.clone(optionalPlots = True, BaseRecHitsPlots = True)

process.DQMoutput = cms.OutputModule("DQMRootOutputModule",
    dataset = cms.untracked.PSet(dataTier = cms.untracked.string('DQMIO'), filterName = cms.untracked.string('')),
    fileName = cms.untracked.string('file:' + options.outputFile.replace('.root', '_inDQM.root')),
    outputCommands = process.DQMEventContent.outputCommands,
    splitLevel = cms.untracked.int32(0)
)

process.validation_step = cms.Path(process.etlSimHitsValid + process.etlDigiHitsValid + process.etlDigiSoAHitsValid +
                                   process.etlLocalRecoSoAValid)
process.DQMoutput_step = cms.EndPath(process.DQMoutput)
process.schedule = cms.Schedule(*steps, process.validation_step, process.endjob_step,
                                process.FEVTDEBUGoutput_step, process.DQMoutput_step)
