#!/bin/bash
set -eo pipefail
sr=$HOME/software/spaceranger-4.1.0
source "$sr/sourceme.bash"
export MROPATH="$sr/mro/rna:$sr/mro:${MROPATH:-}" PATH="$sr/lib/bin:$sr/external/martian/bin:$sr/external/anaconda/bin:$PATH"
"$sr/external/anaconda/bin/python" render.py "$1" "$2" "$sr/probe_sets/Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv" "$PWD/refdata-gex-GRCh38-2020-A" "$3" "$4"
cd "$3"
"$sr/external/martian/bin/mro" check invocation.mro
if [[ $4 == count ]]; then
 "$sr/external/martian/bin/mrp" "$PWD/invocation.mro" native_counts --jobmode=local --localcores=24 --localmem=128 --disable-ui
 test -s native_counts/outs/raw_feature_bc_matrix_h5.h5
fi
