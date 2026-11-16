"""Runs the MET correction modules through the production wiring (eventSelection_cff._metCorrections) on MiniAOD and
writes the MET collections, for checkMET.py.
Usage: cmsRun validateMET_cfg.py config=<yaml> inputFiles=file:in.root outputFile=met.root [isMC=1] [jer=1] [maxEvents=N]
Products: metType1Stored (production JEC factors stored in the jets: closure against slimmedMETsPuppi), metType1,
metXY (the chain of the YAML metCorrections block; jer=0 switches the JER propagation off)."""
import FWCore.ParameterSet.Config as cms
import yaml
from FWCore.ParameterSet.VarParsing import VarParsing

from SRothman.EventSelection.eventSelection_cff import _metCorrections

opts = VarParsing('analysis')
opts.register('config', '', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'analysis YAML')
opts.register('isMC', 1, VarParsing.multiplicity.singleton, VarParsing.varType.int, 'MC (1) or data (0)')
opts.register('jer', 1, VarParsing.multiplicity.singleton, VarParsing.varType.int, 'propagate the JER (MC)')
opts.parseArguments()
cfg = yaml.safe_load(open(opts.config))
reco, inputs = cfg['selection']['reco'], cfg['inputs']
reco['metCorrections']['apply'] = True
reco['metCorrections']['type1']['jer']['enabled'] = bool(opts.jer)
reco['metCorrections']['muons']['propagate'] = False

process = cms.Process('METVAL')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 500
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.maxEvents))
process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(opts.inputFiles))
t = reco['metCorrections']['type1']
process.metType1Stored = cms.EDProducer(
    'PATMETType1Producer', met=cms.InputTag(inputs['met']), jets=cms.InputTag(t['jets']), muons=cms.InputTag(inputs['muons']),
    rho=cms.InputTag(t['rho']), jecSource=cms.string('stored'), correctionFile=cms.string(''), l1Key=cms.string(''), key=cms.string(''),
    applyJER=cms.bool(False), ptMin=cms.double(t['ptMin']), absEtaMax=cms.double(t['absEtaMax']),
    emFractionMax=cms.double(t['emFractionMax']))
task = cms.Task(process.metType1Stored)
_metCorrections(process, reco, inputs, bool(opts.isMC), task, '')
process.p = cms.EndPath(process.metType1Stored + process.metType1 + (process.metXY if hasattr(process, 'metXY') else
                        cms.Sequence()), task)
process.out = cms.OutputModule('PoolOutputModule', fileName=cms.untracked.string(opts.outputFile),
                               outputCommands=cms.untracked.vstring('drop *', 'keep *_metType1Stored_*_*', 'keep *_metType1_*_*',
                                                                    'keep *_metXY_*_*'))
process.e = cms.EndPath(process.out)
