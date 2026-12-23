#!/bin/sh
# Validate from current data, then compare the complete reference output set.
set -eu
export LC_ALL=C
bin=$(cd "$1" && pwd)
out=$2
case "$3" in
    release|checked) record="$PWD/reference/$3.sha256" ;;
    *) echo "Unknown reference configuration" >&2; exit 1 ;;
esac
(
    cd "$out"
    "$bin/validate"
    shasum -a 256 -c "$record"
)
printf 'Verified %s against %s reference.\n' "$out" "$3"
