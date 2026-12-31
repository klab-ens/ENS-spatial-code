#!/bin/bash
set -eu
cd "$(dirname "$0")"
if [[ ${1:-} != worker ]]; then
  tmux new-session -d -s human302569 -c "$PWD" 'bash start.sh worker >>download.log 2>&1'
  echo 'Started human302569'
  exit
fi
exec 9>run.lock
flock -n 9 || exit 1
set -o pipefail
trap 'echo "Stopped at line $LINENO, check log before retrying"' ERR
date -u
mkdir -p inputs
for name in tissue_hires_image.png scalefactors_json.json tissue_positions.csv tissue_lowres_image.png aligned_fiducials.jpg detected_tissue_image.jpg features.tsv barcodes.tsv matrix.mtx; do
 for pair in GSM9106293_CD1 GSM9106294_CD2; do
  f="${pair}_$name.gz"
  gsm=${pair%_*}
  url="https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm%???}nnn/$gsm/suppl/$f"
  echo "$url"
  if [[ ! -f inputs/$f ]]; then
   tmp=$(mktemp inputs/part.XXXXXXXX)
   if ! curl -fsSL --retry 3 --connect-timeout 30 "$url" -o "$tmp"; then
     echo "Trying GEO download endpoint for $f"
     curl -fsSL --retry 3 --connect-timeout 30 "https://www.ncbi.nlm.nih.gov/geo/download/?acc=$gsm&format=file&file=$f" -o "$tmp"
   fi
   gzip -t "$tmp"
   mv -n "$tmp" "inputs/$f"
  fi
  if [[ $name == tissue_hires_image.png && ! -e $pair.png ]]; then
   gzip -dc "inputs/$f" > "$pair.png.tmp"
   mv -n "$pair.png.tmp" "$pair.png"
   file "$pair.png"
  fi
 done
done
for pair in GSM9106293_CD1 GSM9106294_CD2; do
 gzip -dc inputs/"$pair"_matrix.mtx.gz | awk '!/^%/ && !n {print "matrix dimensions and entries", $0; n=1; expected=$3; next} n {k++} END{if(!n || k!=expected)exit 1}'
done
sha256sum inputs/*.gz *.png start.sh > "checksums-$(date -u +%Y%m%dT%H%M%SZ).txt"
echo 'Download complete'
