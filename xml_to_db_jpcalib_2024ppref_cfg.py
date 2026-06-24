import FWCore.ParameterSet.Config as cms

process = cms.Process("JPXMLTODB")
process.load("FWCore.MessageLogger.MessageLogger_cfi")

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(1))
process.source = cms.Source("EmptySource", firstRun=cms.untracked.uint32(1))

process.jpXmlToDB = cms.EDAnalyzer(
    "JPXmlToDB",
    #calibFile2d=cms.string("/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/jpCalibration/parallel2D_Pythia8_jpCalib_final/Calib2D.xml"),
    #calibFile3d=cms.string("/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/jpCalibration/parallel_Pythia8_jpCalib_final/Calib3D.xml"),
    calibFile2d=cms.string("/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/jpCalibration/parallel_HardProbes0_jpCalib/Calib2D.xml"),
    calibFile3d=cms.string("/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/jpCalibration/parallel_HardProbes0_jpCalib/Calib3D.xml"),
    write2D=cms.bool(True),
    write3D=cms.bool(True),
)

process.PoolDBOutputService = cms.Service(
    "PoolDBOutputService",
    #connect=cms.string("sqlite_file:JPcalib_MC141X_2024ppRef_Pythia8_v1.db"),
    connect=cms.string("sqlite_file:JPcalib_Data141X_2024ppRef_HardProbes0_v1.db"),
    timetype=cms.untracked.string("runnumber"),
    DBParameters=cms.PSet(messageLevel=cms.untracked.int32(0)),
    toPut=cms.VPSet(
        cms.PSet(
            record=cms.string("BTagTrackProbability2DRcd"),
            #tag=cms.string("probBTagPDF2D_tag_mc_2024ppRef_Pythia8_v1"),
            tag=cms.string("probBTagPDF2D_tag_data_2024ppRef_HardProbes0_v1"),
        ),
        cms.PSet(
            record=cms.string("BTagTrackProbability3DRcd"),
            #tag=cms.string("probBTagPDF3D_tag_mc_2024ppRef_Pythia8_v1"),
            tag=cms.string("probBTagPDF3D_tag_data_2024ppRef_HardProbes0_v1"),
        ),
    ),
)

process.p = cms.Path(process.jpXmlToDB)
