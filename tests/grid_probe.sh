#!/bin/sh
# Run from package root: sh tests/grid_probe.sh BUILD OUT FC [FLAGS...]
set -eu
export LC_ALL=C
bin=$(cd "$1" && pwd)
out=$(cd "$2" && pwd)
shift 2
tmp=$(mktemp -d "${TMPDIR:-/tmp}/thermal-grid.XXXXXXXX")
trap 'rm -rf -- "${tmp:?}"' EXIT
# An expected rejection is quiet. Show the actual diagnostic on a mismatch.
expect_error() {
  grep -F "ERROR STOP $1" "$2" >/dev/null || {
    echo "Missing expected diagnostic: $1" >&2
    cat "$2" >&2
    exit 1
  }
}

# Trace the reference design before running any source mutations. The
# independent evaluator uses y-first contractions and checks every operand.
"$@" -c tests/audit_grid.f90 -o "$tmp/audit_grid.o"
awk -f tests/grid_trace.awk src/14_AppC1_kappa.f90 > "$tmp/observed.f90"
"$@" "$tmp/observed.f90" "$tmp/audit_grid.o" "$bin/thermal_numerics.o" -o "$tmp/observed"
mkdir "$tmp/trace"
cp "$out/table2_inputs.dat" "$tmp/trace/"
(cd "$tmp/trace" && ../observed > 14.txt)
cmp "$tmp/trace/14.txt" "$out/14.txt"
cmp "$tmp/trace/kappa.dat" "$out/kappa.dat"
echo 'Verified all 17049605 calibration sites at the dot product.'
"$@" tests/grid_probe.f90 -o "$tmp/grid_probe"
(cd "$tmp" && ./grid_probe make && "$bin/14" > 14.txt && ./grid_probe check)
# Confirm normal input still produces the reference bytes.
mkdir "$tmp/default"
cp "$out/table2_inputs.dat" "$tmp/default/"
(cd "$tmp/default" && "$bin/14" > 14.txt)
cmp "$tmp/default/14.txt" "$out/14.txt"
cmp "$tmp/default/kappa.dat" "$out/kappa.dat"
printf '%s\n' 'Full calibration scan and analytic control passed.'
# Recompile the documented stride mutation and require its own scan diagnostic.
sed '/^      do iy = 1, n$/s/= 1, n$/= 1, n, merge(16,1,ia==4)/' src/14_AppC1_kappa.f90 > "$tmp/mutant.f90"
if [ "$(grep -c 'merge(16,1,ia==4)' "$tmp/mutant.f90")" -ne 1 ]; then
  echo 'Stride mutation was not applied exactly once' >&2; exit 1
fi
"$@" "$tmp/mutant.f90" "$bin/thermal_numerics.o" -o "$tmp/mutant"
if (cd "$tmp" && ./mutant > mutant.log 2>&1); then
  echo 'Stride mutation unexpectedly succeeded' >&2; exit 1
fi
expect_error 'Incomplete calibration grid scan.' "$tmp/mutant.log"
printf '%s\n' 'Stride 16 mutation rejected: Incomplete calibration grid scan.'
# If the count guard is bypassed, the analytic interior maximum must still expose the skip.
sed '/if (visits \/= n) error stop/d' "$tmp/mutant.f90" > "$tmp/hidden.f90"
"$@" "$tmp/hidden.f90" "$bin/thermal_numerics.o" -o "$tmp/hidden"
(cd "$tmp" && ./hidden > 14.txt)
if (cd "$tmp" && ./grid_probe check > hidden.log 2>&1); then
    echo 'Analytic fixture missed a hidden stride' >&2; exit 1
fi
expect_error 'Analytic peak index mismatch' "$tmp/hidden.log"
printf '%s\n' 'Hidden stride 16 rejected: Analytic peak index mismatch.'

# Each analytic fixture has a unique maximum on a different side of the diagonal.
for pair in '1545 3501' '3501 1545'; do
  x=${pair% *} y=${pair#* }
  (cd "$tmp" && ./grid_probe make "$x" "$y" && "$bin/14" > 14.txt && ./grid_probe check "$x" "$y")
  for relation in gt lt; do
    sed "/^        qval = dot_product(xh, ey(:, iy))$/i\\
        if (iy .$relation. ix) cycle
" src/14_AppC1_kappa.f90 > "$tmp/triangle.f90"
    test "$(grep -c "if (iy .$relation. ix) cycle" "$tmp/triangle.f90")" -eq 1
    "$@" "$tmp/triangle.f90" "$bin/thermal_numerics.o" -o "$tmp/triangle"
    if (cd "$tmp" && ./triangle > triangle.log 2>&1); then
      echo "Triangle $relation unexpectedly succeeded" >&2; exit 1
    fi
    expect_error 'Incomplete calibration grid scan.' "$tmp/triangle.log"
    sed '/if (visits \/= n) error stop/d' "$tmp/triangle.f90" > "$tmp/triangle-hidden.f90"
    "$@" "$tmp/triangle-hidden.f90" "$bin/thermal_numerics.o" -o "$tmp/triangle-hidden"
    (cd "$tmp" && ./triangle-hidden > 14.txt)
    if { [ "$relation" = gt ] && [ "$y" -gt "$x" ]; } || { [ "$relation" = lt ] && [ "$y" -lt "$x" ]; }; then
      if (cd "$tmp" && ./grid_probe check "$x" "$y" > triangle-check.log 2>&1); then
        echo "Off-axis fixture missed triangle $relation" >&2; exit 1
      fi
      expect_error 'Analytic peak index mismatch' "$tmp/triangle-check.log"
      echo "Triangle $relation rejected at the expected peak ($x,$y)."
    else
      (cd "$tmp" && ./grid_probe check "$x" "$y")
    fi
  done
done

# All four additional off-axis maxima must be reached by the clean program.
for pair in '1545 3502' '3502 1545' '1545 3504' '3504 1545'; do
  x=${pair% *} y=${pair#* }
  (cd "$tmp" && ./grid_probe make "$x" "$y" && "$bin/14" > 14.txt && ./grid_probe check "$x" "$y")
done

# Even-index peaks expose reused adjacent kernels on either axis. Compile each
# fault into the actual program; all grid visits and count guards remain intact.
for axis in y x; do
  if [ "$axis" = y ]; then
    x=1545 y=3502
    sed 's@k\*sy/pos(iy)@k*sy/pos(merge(1+2*((iy-1)/2),iy,ia==4))@' src/14_AppC1_kappa.f90 > "$tmp/alias.f90"
    marker='pos(merge(1+2*((iy-1)/2),iy,ia==4))'
  else
    x=3502 y=1545
    sed 's@k\*sx/pos(ix)@k*sx/pos(merge(1+2*((ix-1)/2),ix,ia==4))@' src/14_AppC1_kappa.f90 > "$tmp/alias.f90"
    marker='pos(merge(1+2*((ix-1)/2),ix,ia==4))'
  fi
  test "$(grep -F -c "$marker" "$tmp/alias.f90")" -eq 1
  "$@" "$tmp/alias.f90" "$bin/thermal_numerics.o" -o "$tmp/alias"
  if (cd "$tmp/default" && "$tmp/alias" > alias-direct.log 2>&1); then
    echo "Even $axis kernel alias unexpectedly passed cache check" >&2; exit 1
  fi
  axis_upper=$(printf '%s' "$axis" | tr 'xy' 'XY')
  expect_error "$axis_upper kernel cache mismatch." "$tmp/default/alias-direct.log"
  printf '%s\n' "Even $axis kernel alias rejected directly: $axis_upper kernel cache mismatch."
  # Test peak detection independently of the cache assertions.
  sed '/error stop .[XY] kernel cache mismatch\./d' "$tmp/alias.f90" > "$tmp/alias-diagnostic.f90"
  "$@" "$tmp/alias-diagnostic.f90" "$bin/thermal_numerics.o" -o "$tmp/alias-diagnostic"
  for peak in 3502 3504; do
    if [ "$axis" = y ]; then x=1545 y=$peak; else x=$peak y=1545; fi
    (cd "$tmp" && ./grid_probe make "$x" "$y" && "$tmp/alias-diagnostic" > 14.txt)
    if (cd "$tmp" && ./grid_probe check "$x" "$y" > alias-check.log 2>&1); then
      echo "Even $axis kernel alias missed by isolated peak diagnostic" >&2; exit 1
    fi
    expect_error 'Analytic peak index mismatch' "$tmp/alias-check.log"
    grep -F 'observed ix iy' "$tmp/alias-check.log"
    printf '%s\n' "Even $axis alias peak $peak rejected by isolated peak diagnostic: Analytic peak index mismatch."
  done
done

# Reuse the preceding kernel at every fourth index on each axis.
for axis in y x; do
  if [ "$axis" = y ]; then
    # Substitute y columns after cache construction, before computing endpoints.
    awk '/^    endpoints\(:,ia\) =/ {print "    do iy=4,n,4"; print "      ey(:,iy)=ey(:,iy-1)"; print "    end do"} {print}' src/14_AppC1_kappa.f90 > "$tmp/lane.f90"
  else
    # At the x point of use, substitute every fourth cache with its predecessor.
    awk '/^      tcheck = \(\(n-ix\)/ {print "      if (ia==4 .and. mod(ix,4)==0) then"; print "        do k=0,ngx-1"; print "          ex(k)=exp(-0.5_dp*(k*sx/pos(ix-1))**2)"; print "        end do"; print "      end if"} {print}' src/14_AppC1_kappa.f90 > "$tmp/lane.f90"
  fi
  "$@" "$tmp/lane.f90" "$bin/thermal_numerics.o" -o "$tmp/lane"
  if (cd "$tmp/default" && "$tmp/lane" > lane.log 2>&1); then
    echo "Fourth-lane $axis mutation unexpectedly passed" >&2; exit 1
  fi
  axis_upper=$(printf '%s' "$axis" | tr 'xy' 'XY')
  expect_error "$axis_upper kernel cache mismatch." "$tmp/default/lane.log"
  printf '%s\n' "Fourth-lane $axis mutation rejected directly: $axis_upper kernel cache mismatch."
  # Disable only the cache checks in this copy. The reported maximum and
  # peak 3502 stay unchanged, but the peak at 3504 must move to 3505.
  sed '/error stop .[XY] kernel cache mismatch\./d' "$tmp/lane.f90" > "$tmp/lane-hidden.f90"
  "$@" "$tmp/lane-hidden.f90" "$bin/thermal_numerics.o" -o "$tmp/lane-hidden"
  (cd "$tmp/default" && "$tmp/lane-hidden" > lane.txt)
  cmp "$tmp/default/lane.txt" "$out/14.txt"
  cmp "$tmp/default/kappa.dat" "$out/kappa.dat"
  if test "$axis" = y; then x=1545 y=3502; else x=3502 y=1545; fi
  (cd "$tmp" && ./grid_probe make "$x" "$y" && ./lane-hidden > 14.txt && ./grid_probe check "$x" "$y")
  if test "$axis" = y; then x=1545 y=3504; else x=3504 y=1545; fi
  (cd "$tmp" && ./grid_probe make "$x" "$y" && ./lane-hidden > 14.txt)
  if (cd "$tmp" && ./grid_probe check "$x" "$y" > lane-peak.log 2>&1); then
    echo "Fourth-lane $axis error missed by peak test" >&2; exit 1
  fi
  expect_error 'Analytic peak index mismatch' "$tmp/lane-peak.log"
  if test "$axis" = y; then pair='1545  3505'; else pair='3505  1545'; fi
  grep -F 'observed ix iy' "$tmp/lane-peak.log" | grep -F "$pair"
  printf '%s\n' "Fourth-lane $axis isolated: reference outputs match, peak 3502 unchanged, peak 3504 rejected."
done

# Check the operands at the contraction itself. A per-column substitution can
# evade cache checks and the other seven maxima while all visits remain intact.
for pair in '32 3504' '3504 32'; do
  x=${pair% *} y=${pair#* }
  (cd "$tmp" && ./grid_probe make "$x" "$y" && "$bin/14" > 14.txt && ./grid_probe check "$x" "$y")
done
sed 's@qval = dot_product(xh, ey(:, iy))@qval = dot_product(xh, ey(:, merge(iy-1, iy, ia==4 .and. ix==32 .and. iy>1)))@' src/14_AppC1_kappa.f90 > "$tmp/operand.f90"
marker='qval = dot_product(xh, ey(:, merge(iy-1, iy, ia==4 .and. ix==32 .and. iy>1)))'
if [ "$(grep -F -c "$marker" "$tmp/operand.f90")" -ne 1 ]; then
  echo 'Operand alias mutation was not applied exactly once' >&2; exit 1
fi
awk -f tests/grid_trace.awk "$tmp/operand.f90" > "$tmp/trace-bad.f90"
"$@" "$tmp/trace-bad.f90" "$tmp/audit_grid.o" "$bin/thermal_numerics.o" -o "$tmp/trace-bad"
if (cd "$tmp/trace" && ../trace-bad > fault.log 2>&1); then
  echo "Grid operand check accepted the wrong column" >&2; exit 1
fi
expect_error 'y kernel at use discrepancy' "$tmp/trace/fault.log"
grep -F 'y kernel at site ix iy  32 2,' "$tmp/trace/fault.log"
echo 'Operand substitution rejected numerically at (32,2).'
"$@" "$tmp/operand.f90" "$bin/thermal_numerics.o" -o "$tmp/operand"
(cd "$tmp" && ./grid_probe make 32 3504 && ./operand > 14.txt)
if (cd "$tmp" && ./grid_probe check 32 3504 > operand-check.log 2>&1); then
  echo 'Point-of-use operand alias missed by analytic peak' >&2; exit 1
fi
expect_error 'Analytic peak index mismatch' "$tmp/operand-check.log"
grep -F 'observed ix iy' "$tmp/operand-check.log"
printf '%s\n' 'Point-of-use operand alias rejected: Analytic peak index mismatch.'
