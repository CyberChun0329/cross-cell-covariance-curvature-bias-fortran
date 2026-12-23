#!/bin/sh
# The working directory starts empty. The science executables see no reference files.
set -eu
export LC_ALL=C
bin=$(cd "$1" && pwd)
out=$2
tasks="experiments enclosures 01 02 03 04 05 06 07 09 14 08 10 11 12 13 15 16 17 analysis engineering checks gls_precision gls_audit figures validate"
case "$out" in ''|-*) echo "Choose a fresh output path" >&2; exit 1 ;; esac
mkdir "$out" || { echo "Use a fresh OUT directory." >&2; exit 1; }
{
    cat "$bin/.build-config"
    printf 'OMP_NUM_THREADS=%s\n' "${OMP_NUM_THREADS:-unset}"
    printf '%s\n' "Integer certificate also uses -ftrapv"
    printf 'Executable SHA-256 digests:\n'
    (cd "$bin" && shasum -a 256 $tasks)
    uname -sm
    shasum -a 256 */*.f90 validation/*.inc Makefile tests/*.sh tests/*.awk
} > "$out/compiler.txt"
cd "$out"
run_one() {
    printf 'Running %s\n' "$1"
    report=$1.txt
    if [ "$1" = enclosures ]; then report=bounds.txt; fi
    "$bin/$1" > "$report"
    test -s "$report" || { echo "Empty report: $1" >&2; exit 1; }
}

# Both checks read no generated files. Join them before inspecting any reports.
mc= gls=
if [ "${OMP_NUM_THREADS:-1}" != 1 ]; then
    run_one checks & mc=$!
    run_one gls_audit & gls=$!
    trap 'wait' EXIT
fi
for task in $tasks; do
    case "$task" in
        checks)    if [ -n "$mc" ]; then wait "$mc"; continue; fi ;;
        gls_audit) if [ -n "$gls" ]; then wait "$gls"; continue; fi ;;
    esac
    run_one "$task"
done
cat validate.txt
