#!/bin/bash
#
# Measure the per-event size of the NGT scouting NANO with inspectNanoFile.py:
#   compact : NANO:@NGTScouting as it is now (hltCompactNano_cfi)
#   legacy  : the same flavour with the previous track and PF candidate tables put back (no vertex link, no covariance)
# Both jobs re-run the HLT on the same input events.
#
# Usage: measureCompactNanoSize.sh [NEVENTS=500] [NTHREADS=8]
# Output: nano_{compact,legacy}.root, size_{compact,legacy}.{json,html}, and a summary on stdout.

function die { echo $1: status $2 ;  exit $2; }

NEVENTS=${1:-500}
NTHREADS=${2:-8}

LOCALPATH='/eos/cms/store/relval/CMSSW_20_0_0_pre1/RelValTTbar_14TeV/GEN-SIM-DIGI-RAW/PU_150X_mcRun4_realistic_v1_STD_D121_RegeneratedGS_PU-v1/2590000/'
ALL_FILES=""
for f in $(ls ${LOCALPATH}); do
    ALL_FILES+="file:${LOCALPATH}/${f},"
done
ALL_FILES="${ALL_FILES%?}"  # drop last comma

TRIGOBJ='process.hltTriggerObjP4Table.triggerEvent=cms.InputTag("hltTriggerSummaryAOD","","@currentProcess")'
# put the previous tables back in place of the compact ones
LEGACY='process.hltCompactTrackAndPFCandidateTables.remove(process.hltBeamSpotTable); process.hltCompactTrackAndPFCandidateTables.remove(process.hltGeneralTrackCovTable); process.hltCompactTrackAndPFCandidateTables.remove(process.hltMuonCovTable); process.hltCompactTrackAndPFCandidateTables.remove(process.hltGeneralTrackVertexLinkTable); process.hltCompactTrackAndPFCandidateTables.replace(process.hltGeneralTrackCompactTable, process.hltGeneralTrackTable); process.hltCompactTrackAndPFCandidateTables.replace(process.hltGeneralTrackCompactExtTable, process.hltGeneralTrackExtTable); process.hltCompactTrackAndPFCandidateTables.replace(process.hltPFCandidateTrackFoldingTable, process.hltPFCandidateTable)'

for layout in compact legacy; do
    CUSTOM="${TRIGOBJ}"
    [[ "$layout" == "legacy" ]] && CUSTOM="${TRIGOBJ}; ${LEGACY}"

    cmsDriver.py step2 -s L1P2GT,HLT:NGTScouting,NANO:@NGTScouting \
        --conditions auto:phase2_realistic_T35 \
        --datatier NANOAODSIM \
        --eventcontent NANOAODSIM \
        -n ${NEVENTS} \
        --geometry ExtendedRun4D110 \
        --era Phase2C17I13M9 \
        --procModifier alpaka,ngtScouting \
        --filein $ALL_FILES \
        --nThreads ${NTHREADS} \
        --process HLTX \
        --fileout file:nano_${layout}.root \
        --customise_commands="${CUSTOM}" \
        --inputCommands='keep *, drop *_hlt*_*_HLT, drop triggerTriggerFilterObjectWithRefs_l1t*_*_HLT' \
        --python_filename step2_${layout}.py \
        > step2_${layout}.log 2>&1 || die "cmsRun step2_${layout}.py failed (see step2_${layout}.log)" $?

    inspectNanoFile.py nano_${layout}.root -j size_${layout}.json -s size_${layout}.html \
        || die "inspectNanoFile.py failed on nano_${layout}.root" $?
done

## Summary: kB per event, whole file and per branch group
python3 - size_compact.json size_legacy.json <<'@EOF'
import json, sys

c, l = (json.load(open(f)) for f in sys.argv[1:3])
ec, el = c["trees"]["Events"], l["trees"]["Events"]
nc, nl = ec["entries"], el["entries"]
print(f"\nevents written: compact {nc}, legacy {nl}\n")
print(f"{'kB / event':28s} {'compact':>9s} {'legacy':>9s} {'diff':>8s}")
def row(name, a, b):
    d = f"{100 * (a - b) / b:+7.1f}%" if b else ""
    print(f"{name:28s} {a:9.2f} {b:9.2f} {d:>8s}")
row("whole file", c["filesize"] / nc, l["filesize"] / nl)
row("Events tree", ec["allsize"] / nc, el["allsize"] / nl)
print()
gc, gl = ec["branchgroups"], el["branchgroups"]
names = sorted(set(gc) | set(gl), key=lambda n: -max(gc.get(n, {}).get("tot", 0) / nc, gl.get(n, {}).get("tot", 0) / nl))
for n in names[:15]:
    row(n, gc.get(n, {}).get("tot", 0) / nc, gl.get(n, {}).get("tot", 0) / nl)
@EOF

echo
echo "Detailed reports: size_compact.html, size_legacy.html"
