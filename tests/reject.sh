#!/bin/sh
# Apply one fault at a time to private copies. The original output is never opened for writing.
set -eu
bin=$(cd "$1" && pwd)
out=$(cd "$2" && pwd)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/thermal-negative.XXXXXXXX")
trap 'rm -rf -- "${tmp:?}"' EXIT
mkdir "$tmp/copy"
cp "$out"/* "$tmp/copy/"
(cd "$tmp/copy" && "$bin/validate") > "$tmp/positive.txt"
for fault in blank scale2 scale4 table4 status nonfinite bias15 absolute4a endpoint coordinate \
             ceiling slab root glserr truncation additive label sign series integer_end axis_label gls_weight power_root slab_coherent ols_swap figure3_design
do
    cp "$out"/* "$tmp/copy/"
    (cd "$tmp/copy" && "$bin/inject" "$fault")
    if (cd "$tmp/copy" && "$bin/validate") > "$tmp/log" 2>&1; then
        echo "Validator accepted $fault" >&2
        exit 1
    fi
    case "$fault" in
        slab_coherent) expected='slab quantitative reference' ;;
        ols_swap) expected='table3.csv method label' ;;
        figure3_design) expected='figure3 design' ;;
        *) expected='' ;;
    esac
    if [ -n "$expected" ] && ! grep '^FAIL:' "$tmp/log" | grep -F "$expected" >/dev/null; then
        echo "Wrong failure for $fault (expected $expected)" >&2
        cat "$tmp/log" >&2
        exit 1
    fi
    reason=$(grep -m 1 '^FAIL:' "$tmp/log") || { cat "$tmp/log" >&2; exit 1; }
    printf 'Rejected %-10s  %s\n' "$fault" "${reason#FAIL: }"
done
