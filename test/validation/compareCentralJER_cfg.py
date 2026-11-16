"""Our PATJetJERCProducer next to the central SmearedPATJetProducer (PhysicsTools/PatUtils), on the same V4-corrected
slimmedJetsAK8 and the same JRV2 payload (JME text files, which the central producer needs; the JSON is ours).

cmsRun compareCentralJER_cfg.py inputFiles=file:mini.root textDir=<dir under $CMSSW_BASE/src> [outputFile=jer.root]
Then: python3 compareCentralJER.py jer.root
textDir holds Summer22EE_22Sep2023_JRV2_MC_{PtResolution,SF}_AK8PFPuppi.txt from github.com/cms-jet/JRDatabase
(textFiles/Summer22EE_22Sep2023_JRV2_MC; both are links to AK4PFPuppi files: the SF to JRV2, the resolution to JRV1).
"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

opts = VarParsing('analysis')
opts.register('textDir', '', VarParsing.multiplicity.singleton, VarParsing.varType.string,
             'JRV2 text-file directory, relative to $CMSSW_BASE/src (FileInPath)')
opts.setDefault('outputFile', 'jer.root')
opts.parseArguments()

JSON = '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/fatJet_jerc.json.gz'
TXT = opts.textDir + '/Summer22EE_22Sep2023_JRV2_MC_%s_AK8PFPuppi.txt'

process = cms.Process('JERCMP')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 500
process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(opts.inputFiles))
process.maxEvents.input = opts.maxEvents

process.jec = cms.EDProducer('PATJetJECProducer', src=cms.InputTag('slimmedJetsAK8'),
                             rho=cms.InputTag('fixedGridRhoFastjetAll'), correctionFile=cms.string(JSON),
                             key=cms.string('Summer22EE_22Sep2023_V4_MC_L1L2L3Res_AK8PFPuppi'), uncKey=cms.string(''),
                             jetIdFile=cms.string(''), jetIdType=cms.string(''), sortByPt=cms.bool(False))
process.ours = cms.EDProducer('PATJetJERCProducer', src=cms.InputTag('jec'), type=cms.string('jer'),
                              direction=cms.string('nominal'), correctionFile=cms.string(JSON),
                              jesKey=cms.string('Summer22EE_22Sep2023_V4_MC_Total_AK8PFPuppi'),
                              jerScaleFactorKey=cms.string('Summer22EE_22Sep2023_JRV2_MC_ScaleFactor_AK8PFPuppi'),
                              jerScaleFactorUncertaintyKey=cms.string('Summer22EE_22Sep2023_JRV2_MC_SFUncertainty_AK8PFPuppi'),
                              jerResolutionKey=cms.string('Summer22EE_22Sep2023_JRV2_MC_PtResolution_AK8PFPuppi'),
                              rho=cms.InputTag('fixedGridRhoFastjetAll'), genJets=cms.InputTag('slimmedGenJetsAK8'),
                              jetR=cms.double(0.8), seedSalt=cms.uint32(0))
process.central = cms.EDProducer('SmearedPATJetProducer', src=cms.InputTag('jec'), enabled=cms.bool(True),
                                 rho=cms.InputTag('fixedGridRhoFastjetAll'),
                                 resolutionFile=cms.FileInPath(TXT % 'PtResolution'),
                                 scaleFactorFile=cms.FileInPath(TXT % 'SF'),
                                 genJets=cms.InputTag('slimmedGenJetsAK8'), dRMax=cms.double(0.4),
                                 dPtMaxFactor=cms.double(3), variation=cms.int32(0), uncertaintySource=cms.string(''),
                                 debug=cms.untracked.bool(False))
process.out = cms.OutputModule('PoolOutputModule', fileName=cms.untracked.string(opts.outputFile),
                               outputCommands=cms.untracked.vstring('drop *', 'keep *_jec_*_JERCMP',
                                                                    'keep *_ours_*_JERCMP', 'keep *_central_*_JERCMP',
                                                                    'keep *_slimmedGenJetsAK8_*_*',
                                                                    'keep double_fixedGridRhoFastjetAll_*_*'))
process.p = cms.Path(process.jec + process.ours + process.central)
process.e = cms.EndPath(process.out)
