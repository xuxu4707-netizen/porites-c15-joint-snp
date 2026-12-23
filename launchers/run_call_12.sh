#!/usr/bin/env bash
# 12-sample joint call (batch1 restored from Drive + batch2). call only; NO filter.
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
echo "LAUNCH $(date -Is) MODE=call BATCH_ALLOW_MISSING_RAW=$BATCH_ALLOW_MISSING_RAW GROUPS_CONFIRMED=$GROUPS_CONFIRMED"
sha256sum joint_snp.sh stream_helpers.py
fastp --version 2>&1; samtools --version | head -1; bcftools --version | head -1; df -h / | tail -1; free -b | head -2
set +e
BATCH_ALLOW_MISSING_RAW=YES GROUPS_CONFIRMED=YES bash joint_snp.sh call
rc=$?
echo "WRAPPER_EXIT rc=$rc at $(date -Is)"
exit $rc
