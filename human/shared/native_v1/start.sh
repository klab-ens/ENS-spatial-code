#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ ${1:-} != worker ]];then
 tmux new-session -d -s human302569_native -c "$PWD" 'bash start.sh worker >>native.log 2>&1'
 echo 'Started human302569_native. Run bash check.sh'
 exit
fi
exec 9>lock
flock -n 9 || exit 1
export TMPDIR="${TMPDIR:-/tmp}" PATH="$HOME/software/sratoolkit/bin:$PATH"
stamp=$(date -u +%Y%m%dT%H%M%SZ)
trap 'echo "Worker exit $? at $(date -u)"' EXIT
date -u
sha256sum *.sh *.py human.mro.in "$HOME"/software/spaceranger-4.1.0/probe_sets/*Human*v2.0* > "$stamp.sources"
prefetch --version
"$HOME/software/spaceranger-4.1.0/spaceranger" --version
fetch(){
 curl -fLSs --retry 5 --connect-timeout 45 -C - -o "$2.part" "$1" && mv -n "$2.part" "$2"
}
ref=refdata-gex-GRCh38-2020-A
echo "Checking $ref"
if [[ ! -f $ref.tar.gz ]];then
 fetch "https://cf.10xgenomics.com/supp/cell-exp/$ref.tar.gz" "$ref.tar.gz"
fi
echo "dfd654de39bff23917471e7fcc7a00cd  $ref.tar.gz" | md5sum -c -
if [[ ! -f ref.ok ]];then
 mkdir "ref-$stamp"
 tar xzf "$ref.tar.gz" -C "ref-$stamp"
 test ! -e "$ref"
 mv "ref-$stamp/$ref" .
 sha256sum "$ref/reference.json" > ref.ok
fi
sha256sum -c ref.ok
process(){
 set -euo pipefail
 gsm=$1; run=$2; pairs=$3
 if [[ -s $gsm.done ]];then sha256sum -c "$gsm.done"; exit;fi
 echo "$(date -u) $gsm $run downloading $pairs pairs"
 mkdir -p "$run"
 if [[ ! -f $run/reads.sha256 ]];then
  sra="$run/$run.sra"
  if [[ ! -s $sra ]];then
   fetch "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" "$sra" || prefetch --max-size 100G --output-directory "$PWD" "$run"
  fi
  vdb-validate "$sra"
  echo "$(date -u) extracting $run"
  tmp="$run/extract-$stamp";mkdir "$tmp"
  fasterq-dump --split-files --include-technical -e 12 -t "$tmp" -O "$tmp" "$sra"
  files=("$tmp"/"$run"_*.fastq)
  [[ ${#files[@]} == 2 ]] || { echo "Unexpected read structure";exit 1; }
  for f in "${files[@]}";do
   [[ $(wc -l < "$f") == $((pairs*4)) ]]
   pigz -k -p 12 "$f"
   gzip -t "$f.gz"
   mv -n "$f.gz" "$run/"
  done
  sha256sum "$run"/"$run"_*.fastq.gz > "$tmp/reads.sha256"
  mv "$tmp/reads.sha256" "$run/"
 else
  sha256sum -c "$run/reads.sha256"
 fi
 work="$gsm-$stamp"
 mkdir "$work"
 echo "$(date -u) counting $gsm"
 bash count.sh "$gsm" "$run" "$work" count
 matrix="$work/native_counts/outs/raw_feature_bc_matrix_h5.h5"
 sha256sum "$matrix" > "$work/complete"
 mv "$work/complete" "$gsm.done"
 echo "$(date -u) $gsm count complete, published agreement pending"
}
failed=0
for args in 'GSM9106294 SRR34531977 345203155' 'GSM9106293 SRR34531978 255482681'; do
 set +e
 ( process $args )
 rc=$?
 set -e
 if ((rc));then echo "Failed $args with status $rc";failed=1;fi
done
exit "$failed"
