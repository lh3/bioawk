#!/bin/sh
# Run after make: sh tests/nextfile.sh [path/to/bioawk]
set -eu
bioawk=${1:-./bioawk}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/bioawk-nextfile.XXXXXX")
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
failed=0

check() {
    if diff -u "$tmp/expected" "$tmp/actual"; then
        printf 'PASS: %s\n' "$1"
    else
        printf 'FAIL: %s\n' "$1"
        failed=$((failed + 1))
    fi
}

for name in a b c d; do
    printf '>%s1\nACGT\n>%s2\nTGCA\n' "$name" "$name" > "$tmp/$name.fa"
    printf '@%s1\nACGT\n+\nIIII\n@%s2\nTGCA\n+\nIIII\n' \
        "$name" "$name" > "$tmp/$name.fq"
    printf '%s1\t0\t4\n%s2\t4\t8\n' "$name" "$name" > "$tmp/$name.bed"
    gzip -c "$tmp/$name.fq" > "$tmp/$name.fq.gz"
done

program='{printf "%d:%d:%s\n", FNR, NR, $1; nextfile}'
printf '1:1:a1\n1:2:b1\n1:3:c1\n1:4:d1\n' > "$tmp/expected"
for extension in fa fq fq.gz; do
    "$bioawk" -c fastx "$program" "$tmp/a.$extension" "$tmp/b.$extension" \
        "$tmp/c.$extension" "$tmp/d.$extension" > "$tmp/actual"
    check "fastx $extension"
done
"$bioawk" -c bed "$program" "$tmp/a.bed" "$tmp/b.bed" \
    "$tmp/c.bed" "$tmp/d.bed" > "$tmp/actual"
check 'bed'
"$bioawk" "$program" "$tmp/a.bed" "$tmp/b.bed" \
    "$tmp/c.bed" "$tmp/d.bed" > "$tmp/actual"
check 'ordinary awk input'

printf 'a1:first\nb1:second\n' > "$tmp/expected"
"$bioawk" -c fastx '{printf "%s:%s\n", $name, label; nextfile}' \
    label=first "$tmp/a.fa" label=second "$tmp/b.fa" > "$tmp/actual"
check 'assignments between files'

printf '1:1:a1\n1:2:b1\n' > "$tmp/expected"
"$bioawk" -c fastx "$program" - "$tmp/b.fa" < "$tmp/a.fa" > "$tmp/actual"
check 'explicit stdin followed by a file'

printf '1:1:a1\n' > "$tmp/expected"
"$bioawk" -c fastx "$program" < "$tmp/a.fa" > "$tmp/actual"
check 'implicit stdin'

printf '1:1:a1\n2:2:a2\n1:3:b1\n2:4:b2\n' > "$tmp/expected"
"$bioawk" -c fastx '{printf "%d:%d:%s\n", FNR, NR, $name}' \
    "$tmp/a.fa" "$tmp/b.fa" > "$tmp/actual"
check 'ordinary EOF transitions'

test "$failed" -eq 0
