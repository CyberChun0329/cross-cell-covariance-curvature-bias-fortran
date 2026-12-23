# Add observation calls to a temporary copy of program 14. Keep the producer
# statement intact. Forward its two operands, including the actual subscripts.
# Refuse an unrecognized source layout separately from a failed numerical test.
/^  implicit none \(type, external\)$/ {
    print "  use audit_grid, only: audit_prepare, audit_begin, audit_check_x, audit_visit, audit_finish"
    imports++
}
/Appendix C\.1: fixed-weight calibration/ {
    print "  call audit_prepare(ngx, ngy, w, sx, sy, lx, ly, q0v)"
    prepare++
}
/^    columns = 0$/ { print "    call audit_begin(ia, n)"; starts++ }
/^      visits = 0$/ { print "      call audit_check_x(ix, ex)"; xchecks++ }
{ print }
/^        qval = dot_product\(.*\)$/ {
    args=$0
    sub(/^[^(]*\(/, "", args)
    sub(/\)$/, "", args)
    # Materialize the y section. This also avoids a checked-build descriptor
    # issue for an array slice with a MERGE expression in the second index.
    if (!sub(/^xh, /, "", args)) { print "Unrecognized grid contraction" > "/dev/stderr"; exit 2 }
    print "        call audit_visit(ix, iy, xh, [" args "], qval)"
    visits++
}
/^    if \(columns \/= n\) error stop/ {
    print "    call audit_finish(ia, ixmax, iymax, qmax)"
    finishes++
}
END {
    if (imports!=1 || prepare!=1 || starts!=1 || xchecks!=1 || visits!=1 || finishes!=1) {
        print "Grid audit instrumentation failed: verify the program 14 source layout" > "/dev/stderr"
        exit 2
    }
}
