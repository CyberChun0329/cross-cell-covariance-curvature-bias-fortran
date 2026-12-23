# Read only the five literal arrays. Reject expressions instead of taking
# individual numbers out of them.
function invalid() {
    print "Unexpected reference array at " FILENAME ":" FNR > "/dev/stderr"
    failed = 1
    exit 1
}

# Match the decimal formats in high_precision.f90 without rounding the digits.
function decimal(s, fixed,    a, b, digits, point, first, places, suffix) {
    split(s, a, "e")
    split(a[1], b, /[.]/)
    digits = b[1] b[2]
    first = match(digits, /[1-9]/)
    point = length(b[1]) + (a[2] + 0) - first + 1
    digits = substr(digits, first)
    sub(/0+$/, "", digits)
    if (!first || point < -39 || point > 39) invalid()
    if (!fixed) {
        suffix = "e" (point - 1)
        point = 1
    }
    places = fixed ? 39 : 31
    while (point < 1) { digits = "0" digits; point++ }
    if (length(digits) > point + places) invalid()
    while (length(digits) < point + places) digits = digits "0"
    return substr(digits, 1, point) "." substr(digits, point + 1) suffix
}

function emit(line, id, n,    s, v, i, kind) {
    if (id != ++group) invalid()
    s = substr(line, index(line, "[") + 1)
    if (id == 1 && !sub(/\]$/, "", s)) invalid()
    if (id == 2 && !sub(/\],\[3,7\]\)$/, "", s)) invalid()
    if (id >= 3 && !sub(/\],.*/, "", s)) invalid()
    if (id == 5 && (!sub(/,merge\(/, ",", s) || !sub(/,s==1\)$/, "", s))) invalid()
    if (split(s, v, ",") != n) invalid()
    kind = id <= 2 ? "_qp" : "_dp"
    for (i = 1; i <= n; i++) {
        s = v[i]
        if (substr(s, length(s)-2) != kind) invalid()
        s = substr(s, 1, length(s)-3)
        if (s !~ /^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)(e[+-]?[0-9]+)?$/) invalid()
        sub(/^\+/, "", s)
        if (id == 1 || (id == 2 && i % 3 != 1)) {
            if (s ~ /^-/) invalid()
            s = decimal(s, id == 1)
        }
        print s
    }
}

{
    # Quoted messages may contain a comment marker or statement separator.
    gsub(/"([^"]|"")*"|'([^']|'')*'/, "''")
    sub(/!.*/, "")
    gsub(/[[:space:]]/, "")
    if ($0 == "") next
    sub(/^&/, "")
    record = record tolower($0)
    if (sub(/&$/, "", record)) next
    count = split(record, statements, ";")
    record = ""
    for (j = 1; j <= count; j++) {
        line = statements[j]
        if (index(line, "real(qp),parameter::reference(3)=[") == 1) emit(line,1,3)
        if (index(line, "real(qp),parameter::references(3,7)=reshape([") == 1) emit(line,2,21)
        if (index(line, "callapprox(a(i:i+3,3),[") == 1) emit(line,3,4)
        if (index(line, "callapprox(a(1:8,4),[") == 1) emit(line,4,8)
        if (index(line, "callapprox(slab_ref(:,s),[") == 1) emit(line,5,3)
    }
}
END { if (!failed && group != 5) invalid() }
