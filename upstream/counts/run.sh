#!/usr/bin/env bash
set -eo pipefail
if [[ $# != 6 || ( "$1" != compile && "$1" != count ) ]]; then
 echo 'Usage: run.sh compile|count GSM fastq-root mm10-reference spaceranger-root NEW-workdir' >&2; exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
mode=$1; array=$2; fq=$(realpath "$3"); ref=$(realpath "$4"); sr=$(realpath "$5")
mkdir "$6"; work=$(realpath "$6")
source "$sr/sourceme.bash"
set -u
export MROPATH="$sr/mro/rna:$sr/mro:${MROPATH:-}" PATH="$sr/lib/bin:$sr/external/martian/bin:$sr/external/anaconda/bin:$PATH"
cd "$work"
args=()
if [[ $mode == compile ]]; then args+=(--compile-only); fi
"$sr/external/anaconda/bin/python" "$here/prepare.py" "$array" "$fq" "$ref" "$sr" "$work" "${args[@]}"
"$sr/external/martian/bin/mro" check invocation.mro 2>&1 | tee compile.log
if [[ $mode == count ]]; then
 "$sr/external/martian/bin/mrp" "$work/invocation.mro" native_counts --jobmode=local --localcores="${CORES:-24}" --localmem="${MEM_GB:-128}" --disable-ui 2>&1 | tee count.log
 test -s native_counts/outs/raw_feature_bc_matrix_h5.h5
fi
