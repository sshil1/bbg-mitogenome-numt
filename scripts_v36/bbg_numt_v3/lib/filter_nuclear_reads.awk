# filter_nuclear_reads.awk  (combined-reference arm "B")
# Reads SAM text on stdin (with header), writes SAM to stdout.
# Drops a read when ANY of these point to a contig other than the mitochondrial one:
#   - its mate (RNEXT column) ,
#   - an SA:Z: (supplementary) alignment ,
#   - an XA:Z: (alternative hit, BWA-style) alignment.
# Environment: MT = mitochondrial contig name.  No shell evaluation of input is done.
BEGIN { FS = OFS = "\t"; mt = ENVIRON["MT"]; if (mt == "") { print "MT not set" > "/dev/stderr"; exit 2 } }
/^@/ { print; next }
{
    bad = 0
    if ($7 != "=" && $7 != "*" && $7 != mt) bad = 1
    for (i = 12; i <= NF && !bad; i++) {
        if ($i ~ /^(SA|XA):Z:/) {
            v = substr($i, 6)
            n = split(v, a, ";")
            for (j = 1; j <= n; j++) {
                if (a[j] == "") continue
                split(a[j], b, ",")
                if (b[1] != mt) { bad = 1; break }
            }
        }
    }
    if (!bad) print
}
