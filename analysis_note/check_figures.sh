#!/bin/bash
# Compare the note against a separate ROOT rebuild, with both trees rooted at the repository level.
set -euo pipefail
if [[ $# != 1 ]]; then echo "Usage: bash check_figures.sh <rebuilt-repository-root>" >&2; exit 2; fi
other=$(cd "$1" && pwd -P)
cd "$(dirname "$0")/.."
checks=analysis_note/OUTPUT_CHECKS.tsv
render() {
    pdftoppm -r 125 "$1" | shasum -a 256 | cut -d' ' -f1
}
check() {
    local file=$1 pdf=$2 macro=$3 source=$4 a b
    if [[ ! -s $file || ! -s $other/$file || ! -s $macro || $file -ef $other/$file ]]; then
        echo "Missing or non-independent panel or producer: $file" >&2
        return 1
    fi
    printf '%s  %s\n' "$pdf" "$file" "$source" "$macro" | shasum -a 256 -c --status - || {
        echo "Manifest hash mismatch: $file or $macro" >&2
        return 1
    }
    a=$(render "$file") || return 1
    b=$(render "$other/$file") || return 1
    if [[ $a != "$b" ]]; then echo "Different render: $file" >&2; return 1; fi
}
export other
export -f check render
awk -F '\t' 'NR>1 && !seen[$1]++ {
    if (!$1 || !$5 || !$6 || !$7) exit 1
    printf "%s%c%s%c%s%c%s%c", $1,0,$6,0,$5,0,$7,0
} END {if (NR<2) exit 1}' "$checks" |
    xargs -0 -P 4 -n 4 bash -euo pipefail -c 'check "$@"' _
awk -F '\t' 'NR>1 && !seen[$1]++ {n++} END {print n, "distinct PDFs matched across", NR-1, "placements"}' "$checks"
