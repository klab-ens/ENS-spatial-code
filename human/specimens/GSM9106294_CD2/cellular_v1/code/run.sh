set -eo pipefail
source "$HOME/software/spaceranger-4.1.0/sourceme.bash"
export TMPDIR="${TMPDIR:-/tmp}"
"$HOME/software/spaceranger-4.1.0/external/anaconda/bin/python" -u code/cells.py
