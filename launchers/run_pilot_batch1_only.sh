#!/usr/bin/env bash
# Only the 6-sample pilot (no TEST1, no call, no batch2). Uses user-space tools via env_tools.sh.
set -euo pipefail
source ~/c15_rerun/meta/env_tools.sh
cd ~/c15_rerun/pipeline
export BATCH_ALLOW_MISSING_RAW=YES
export GROUPS_CONFIRMED=YES
export RAW_DIR=$HOME/c15_rerun/raw
export REF_DIR=$HOME/c15_rerun/reference_input
export OUT=$HOME/c15_rerun/results
export SAMPLE_TABLE=$HOME/c15_rerun/pipeline/samples.tsv
export HOST_FASTA=$REF_DIR/GCF_958299795.1_jaPorLute2.1_genomic.fna
export SYMB_ARCHIVE=$REF_DIR/SymbC15_plutea_v2.1.fna.tgz
PILOT_LIST=JYPT12-5,JYPT12-4,JYPT12-3,JYP-4,JYP-2,JYP-1
echo "LAUNCH $(date -Is) PATH=$PATH BATCH_ALLOW_MISSING_RAW=$BATCH_ALLOW_MISSING_RAW PILOT_LIST=$PILOT_LIST"
fastp --version 2>&1; samtools --version | head -1; bcftools --version | head -1; df -h / | tail -1
set +e
bash joint_snp.sh pilot "$PILOT_LIST"
rc=$?
echo "WRAPPER_EXIT rc=$rc at $(date -Is)"
exit $rc
