# JetProbability track-probability calibration notes

This area collects the small set of macros and helper scripts used to derive and validate CMS JetProbability track-probability calibrations from the Run 3 pp reference HiForest ntuples.  This was tested in `CMSSW_14_1_9_patch2`

The workflow was ported from the older `bTagAnalyzer` style calibration to the current `HiInclusiveJetAnalyzer` forest format.  The central input track variable is `trkIp3dSig`; the calibration uses the negative-IP side of the selected-track distribution in the standard JetProbability track categories.



### Core calibration macros

```text
fillJPHistosFromForest.C
fillJPHistosFromForest2D.C
drawJPHistos.C
writeJPXmlFromHists.C
compareJPRecalibration.C
```

What they do:

- `fillJPHistosFromForest.C`: fills the 3D IP-significance category histograms from forest ntuples.
- `fillJPHistosFromForest2D.C`: same idea for 2D IP significance.
- `drawJPHistos.C`: QA plots for the calibration histograms before writing XML.
- `writeJPXmlFromHists.C`: converts the merged category histograms into calibration XML.
- `compareJPRecalibration.C`: compares before/after ntuples, including `trkIpProb3d` and `discr_pfJP`; for MC it can optionally split JP by b/c/light jet flavor.


### XML-to-SQLite conversion

The XML-to-DB step uses a small CMSSW analyzer plus a normal `PoolDBOutputService` cfg.  Copy these files into some scram compilable package, e.g.,:

```text
HeavyIonsAnalysis/Configuration/plugins/JPXmlToDB.cc
HeavyIonsAnalysis/Configuration/plugins/BuildFile.xml
HeavyIonsAnalysis/Configuration/test/jpCalibration/xml_to_db_jpcalib_2024ppref_cfg.py
```

What they do:

- `JPXmlToDB.cc`: reads one or two XML files containing serialized `TrackProbabilityCalibration` objects and writes them to conditions records.
- `BuildFile.xml`: declares this as an EDM plugin and links the CMSSW conditions, framework, BTau object, and ROOT XML I/O libraries needed by the analyzer.
- `xml_to_db_jpcalib_2024ppref_cfg.py`: configures the analyzer and `PoolDBOutputService`, including XML input paths, output SQLite file, records, and tags.

The plugin writes to:

```text
BTagTrackProbability3DRcd
BTagTrackProbability2DRcd
```

The 2D payload is optional.  If only the 3D calibration is wanted, set `write2D = False` and remove or ignore the 2D `toPut` entry.


## Basic 3D calibration workflow

Start from merged or chunked HiForest ntuples containing at least:

```text
ak4PFJetAnalyzer/t
hiEvtAnalyzer/HiTree
```

For MC, `hiEvtAnalyzer/HiTree/weight` is used by setting `isMC=true`.  For data, run with `isMC=false`.

### 1. Fill per-chunk histograms

Example:

```bash
cd $CMSSW_BASE/src/HeavyIonsAnalysis/Configuration/test/jpCalibration
root -l -b -q 'fillJPHistosFromForest.C+("input.root","jpCalibHists.root",false,10.0)'
```

Arguments:

```text
fillJPHistosFromForest(inputRoot, outputRoot, isMC, minJetPt)
```

Use `isMC=true` only for MC samples with the flattened-spectrum event weight.

### 2. Merge histogram outputs

```bash
hadd -f jpCalibHists_merged.root jpCalibHists_chunk*.root
```

### 3. Draw QA plots

```bash
root -l -b -q 'drawJPHistos.C("jpCalibHists_merged.root","plots")'
```

Inspect the category shapes, category populations, cutflow, and tail-probability plots before writing XML.

### 4. Write XML

```bash
root -l -b -q 'writeJPXmlFromHists.C+("jpCalibHists_merged.root","Calib3D.xml")'
```

The XML names were adjusted for CMSSW 14 style class names, e.g. `TrackProbabilityCalibration__Entry`.

### 5. Convert XML to SQLite DB

The XML file is not used directly by reconstruction.  It first needs to be converted to a local SQLite conditions DB.

Make sure the plugin is in place:

```text
HeavyIonsAnalysis/Configuration/plugins/JPXmlToDB.cc
HeavyIonsAnalysis/Configuration/plugins/BuildFile.xml
```

Then build the package:

```bash
cd $CMSSW_BASE/src
scram b -j 8 HeavyIonsAnalysis/Configuration
```

Edit:

```text
HeavyIonsAnalysis/Configuration/test/jpCalibration/xml_to_db_jpcalib_2024ppref_cfg.py
```

The important fields are:

```python
process.jpXmlToDB = cms.EDAnalyzer(
    "JPXmlToDB",
    calibFile2d = cms.string("path/to/Calib2D.xml"),
    calibFile3d = cms.string("path/to/Calib3D.xml"),
    write2D = cms.bool(True),
    write3D = cms.bool(True),
)

process.PoolDBOutputService = cms.Service(
    "PoolDBOutputService",
    connect = cms.string("sqlite_file:JPcalib_Data141X_2024ppRef_HardProbes0_v1.db"),
    timetype = cms.untracked.string("runnumber"),
    toPut = cms.VPSet(
        cms.PSet(
            record = cms.string("BTagTrackProbability2DRcd"),
            tag = cms.string("probBTagPDF2D_tag_data_2024ppRef_HardProbes0_v1"),
        ),
        cms.PSet(
            record = cms.string("BTagTrackProbability3DRcd"),
            tag = cms.string("probBTagPDF3D_tag_data_2024ppRef_HardProbes0_v1"),
        ),
    ),
)
```

For a 3D-only DB, use:

```python
write2D = cms.bool(False)
write3D = cms.bool(True)
```

and keep only the `BTagTrackProbability3DRcd` `toPut` entry.

Run:

```bash
cd $CMSSW_BASE/src
cmsenv
cd HeavyIonsAnalysis/Configuration/test/jpCalibration
cmsRun xml_to_db_jpcalib_2024ppref_cfg.py
```

Use distinct tags for MC and data, for example:

```text
probBTagPDF3D_tag_mc_2024ppRef_Pythia8_v1
probBTagPDF3D_tag_data_2024ppRef_HardProbes0_v1
```

The analyzer uses `PoolDBOutputService::createOneIOV` at `beginOfTime()`.  For a single local calibration, no special IOV handling is needed; the DB contains one payload per tag valid for the whole job.  Multiple IOVs would only be needed if you intentionally want different calibrations for different run ranges.

Useful sanity checks:

```bash
conddb listTags sqlite_file:JPcalib_Data141X_2024ppRef_HardProbes0_v1.db
conddb dump sqlite_file:JPcalib_Data141X_2024ppRef_HardProbes0_v1.db \
  -t probBTagPDF3D_tag_data_2024ppRef_HardProbes0_v1
```

If `cmsRun` cannot find the `JPXmlToDB` plugin, rebuild the package.  In some local CMSSW areas it may also be necessary to refresh the plugin cache, for example by running `edmPluginRefresh`.

## Applying a local SQLite calibration

In the cmsRun config, override the GlobalTag:

```python
process.GlobalTag.toGet.extend([
    cms.PSet(
        record = cms.string("BTagTrackProbability3DRcd"),
        tag = cms.string("probBTagPDF3D_tag_data_2024ppRef_HardProbes0_v1"),
        connect = cms.string("sqlite_file:JPcalib_Data141X_2024ppRef_HardProbes0_v1.db"),
    )
])
```

For CRAB, include the DB file in `config.JobType.inputFiles` and use the basename in `sqlite_file:...`.

## Before/after validation

Use `compareJPRecalibration.C` on the pre- and post-recalibration forest ntuples.

For data:

```bash
root -l -b -q 'compareJPRecalibration.C+("pre_chunks.txt","post_chunks.txt","plots_data_recalJP",false,10.0,-1,false)'
```

The final two booleans are:

```text
useWeight = false
drawFlavor = false
```

For MC:

```bash
root -l -b -q 'compareJPRecalibration.C+("pre_chunks.txt","post_chunks.txt","plots_mc_recalJP",true,10.0,-1,true)'
```

MC validation uses `hiEvtAnalyzer/HiTree/weight` and can draw JP distributions split by hierarchical flavor:

```text
b jet:     jtNbHad > 0
c jet:     jtNbHad == 0 && jtNcHad > 0
light jet: otherwise
```

The most important sanity check is that `|trkIpProb3d|` for negative-IP tracks is much flatter after recalibration.  The `discr_pfJP` before/after plot includes an `after / before` ratio pad.

## Notes and caveats

- The calibration categories are currently hard-coded in the macros and follow the historical JetProbability category definitions used for the Run 2 pp/PbPb exercises.
- The current helper scripts assume `ak4PFJetAnalyzer/t` and `hiEvtAnalyzer/HiTree` tree names.
- Transfer scripts are intentionally not part of the physics algorithm and should be treated as site-local utilities.
- If running `gfal-ls` from a CMSSW-polluted shell, use a clean environment for that command, e.g. unset `PYTHONHOME`, `PYTHONPATH`, and `LD_LIBRARY_PATH`.
