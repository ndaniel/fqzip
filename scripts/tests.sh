#!/usr/bin/env bash
# Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>
#
# Correctness tests for fqzip. Build first: ./make.sh
#
# usage: scripts/tests.sh [big.fastq | big.fastq.gz]
#   Without an argument, data/SRR2584863_1.fastq.gz is used if it exists;
#   otherwise only the small hand-made cases run.
set -u
export LC_ALL=C

here=$(cd "$(dirname "$0")/.." && pwd)
F=$here/target/release/fqzip
big=${1:-$here/data/SRR2584863_1.fastq.gz}
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
cd "$W" || exit 1

pass=0
fail=0
ok() { # ok <exit status> <description>
  if [ "$1" = 0 ]; then pass=$((pass + 1)); echo "  PASS $2"; else fail=$((fail + 1)); echo "  FAIL $2"; fi
}
# zraw <bytes, as for printf> <file>: a stream made by hand.
zraw() { printf "$1" | zstd -q -c > "$2"; }
# endraw <reads> <file>: the end member of an archive of one block with so
# many reads, before the names of the members: the bytes 2 (the version) and
# 1 (one block), then the number as a varint.
endraw() { printf "$(awk -v n="$1" 'BEGIN { printf "\\002\\001"; for (; n >= 128; n = int(n / 128)) printf "\\%03o", 128 + n % 128; printf "\\%03o", n }')" > "$2"; }
# endhead <end member>: its bytes before the names: the version byte and two
# varints (a varint ends with the first byte below 128).
endhead() { head -c "$(od -An -v -t u1 "$1" | awk '{ for (i = 1; i <= NF; i++) { k++; if (k > 1 && $i < 128 && ++v == 2) { print k; exit } } }')" "$1"; }
# listed <archive>: the same archive with an end member that names the
# members it has, as fqzip writes it, and last. For archives put together by
# hand from other members than the archive they come from had: fqzip refuses
# an archive whose members are not the ones its end member names, and such an
# archive is here to test something else.
# (The archive is packed anew: tar --delete leaves some archives damaged.)
listed() {
  local d end
  d=$(mktemp -d -p .) || return 1
  end=$(tar tf "$1" | grep -m 1 -x -e blocks.raw -e ./blocks.raw) && tar xOf "$1" "$end" > "$d.old" && tar xf "$1" -C "$d" &&
    { endhead "$d.old"; tar tf "$1" | grep -v -e '/$' | sed 's|^\./||' | grep -v -x blocks.raw; } > "$d/blocks.raw" &&
    tar cf "$1" -C "$d" $(tar tf "$1" | grep -v -e '/$' | grep -v -x -e blocks.raw -e ./blocks.raw) blocks.raw && rm -r "$d" "$d.old"
}
# ended <archive> <reads> <new archive>: the archive with the end member
# added, if it has none.
ended() {
  cp "$1" "$3" && chmod u+w "$3" || return 1
  if ! tar tf "$3" | grep -q '^blocks.raw$'; then
    (d=$(mktemp -d -p .) && endraw "$2" "$d/blocks.raw" && tar rf "$3" -C "$d" blocks.raw && rm -r "$d" && listed "$3")
  fi
}
# members <archive>: its members but for the end member, which every archive has.
members() { tar tf "$1" | grep -v '^blocks.raw$' | tr '\n' ' '; }
# The input as fqzip is expected to give it back: with a final newline.
norm() { sed -e '$a\' "$1"; }
# What -i is expected to give: every ID replaced by the read's number in base
# 62, every third line by "+"; both lines end like the sequence line.
numbered() {
  norm "$1" | LC_ALL=C awk '
    function b62(i,  s) { s = ""; do { s = substr(D, i % 62 + 1, 1) s; i = int(i / 62) } while (i > 0); return s }
    BEGIN { D = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz" }
    NR % 4 == 2 { cr = ($0 ~ /\r$/) ? "\r" : ""; printf "@%s%s\n%s\n+%s\n", b62(n++), cr, $0, cr }
    NR % 4 == 0 { print }'
}
# rejects <archive> <part of the message> <description>: -d must fail, say
# why, and leave no output file.
rejects() {
  rm -f x
  "$F" -d "$1" -o x 2> err.txt
  [ $? = 1 ] && grep -q -- "$2" err.txt && [ ! -e x ]
  ok $? "$3"
}
# Records as sorted single lines, to compare contents regardless of order.
records() { paste -d '\001' - - - - | sort | md5sum; }

echo "=== unit tests (cargo test)"
if command -v cargo > /dev/null; then
  (cd "$here" && cargo test --release > "$W/unit.log" 2>&1); ok $? "unit tests of the ID coder"
else
  echo "  cargo not found; skipped"
fi

echo "=== small cases"
: > empty.fastq
printf '@r1\n\n+\n\n' > zerolen.fastq
printf '@r1\nACGT\n+\nIIII\n@r2\n\n+\n\n@r3\nGG\n+\n#I\n' > mixedzero.fastq
printf '@r1\nACGTACGTACGTACGTACGTACGTAC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIII\n@r2\nTTTTACGTACGTACGTACGTACGTACGG\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII' > nofinalnl.fastq
# Lines that end in CR, but not the first: every byte is kept. (A file whose
# first line ends with CR LF loses its CRs: the case of mis_dos below.)
printf '@r1 x\nACGTNNACGT\r\n+\r\nIIII##IIII\r\n@r2\r\nGGGGNCCCC\r\n+\r\nABCDEFGHI\r\n' > crlf.fastq
# Reads of 40 bases: long enough to be reordered and merged (shorter than 35
# and a block keeps its order; see "short reads" below).
x5() { printf "$1%.0s" 1 2 3 4 5; }
printf '@r1 desc\n%s\n+r1 desc\n%s\n@r2\n%s\n+\n%s\n' "$(x5 ACGTACGT)" "$(x5 IIIIIIII)" "$(x5 GGGGCCCC)" "$(x5 ABCDEFGH)" > plusname.fastq
printf '@r1\nNNNNNNNN\n+\n########\n@r2\nacgtacgtacgtacgtacgtacgtacgt\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' > nlower.fastq
printf '@@odd\nACGT\n+\nIIII\n@\nAC\n+\nII\n' > at.fastq
# IDs that stress the ID coder: leading zeros, huge numbers, changing numbers
# of fields, empty IDs, tabs, bytes that are not ASCII.
{
  for id in 'r_0098' 'r_0099' 'r_0100' 'r_100' '0' '00' '007' '7x' '' '' 'a:1:22:333' 'a:2:22' 'a:2:22:334:x' \
    '18446744073709551615' '18446744073709551616' '123456789012345678901234567890' 'a 1' 'b 1' 'a 1' \
    $'tab\t1\t2' $'n\xc3\xa4me 1' $'\xff\xfe 2' ' ' '  3  ' 'SRR1.5 HWI:1:1101:4712:2181/1' 'SRR1.6 HWI:1:1101:8571:2191/1'; do
    printf '@%s\n%s\n+\n%s\n' "$id" "$(x5 ACGTTGCA)" "$(x5 IIIIHHHH)"
  done
} > oddids.fastq
# Sequence lines end in CR, quality lines do not.
printf '@r1\nACGT\r\n+\nIIII\n@r2\nGG\r\n+\n#I\n' > mixedeol.fastq
# Reads of 21 bases as a barcode and UMI protocol gives them: one of 8
# barcodes of 12 bases, 8 random bases and a T. Some have an N, one is cut.
awk 'BEGIN { srand(5); split("ACGTTGCAAGGC TAGCTAGGATCC GATCGATTAGCC ATGACCGTTAAG GCTTACGATCAA CCGGTTAACCGG TTGACAGTCAGT AACCGGTTACGT", bc, " ")
  for (i = 0; i < 3000; i++) { r = bc[1 + int(rand() * 8)]; for (j = 0; j < 8; j++) r = r substr("ACGT", 1 + int(rand() * 4), 1); r = r "T"
    if (i % 97 == 0) r = substr(r, 1, 6) "N" substr(r, 8); if (i == 1500) r = substr(r, 1, 9)
    printf "@NS5:9:HG3:1:11101:%d:%d 1:N:0:ATCTCAGG\n%s\n+\n%s\n", int(rand() * 20000), 1000 + i, r, substr("AAAAAEEEEEEEEEEEEEEE6", 1, length(r)) } }' > tags.fastq
# Short reads with 17 distinct characters: too many for the short-read coder.
printf '@r1\nABCDEFGHIJKLMNOPQ\n+\nIIIIIIIIIIIIIIIII\n@r2\nACGT\n+\nIIII\n' > manysym.fastq
# 70 distinct quality characters: too many for the quality coder.
q70=$(printf '%s' '!"#$%&()*+,-./0123456789:;<=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[]^_abcdefghi')
printf '@r1\n%s\n+\n%s\n@r2\nACGT\n+\nIIII\n' "$(printf 'A%.0s' $(seq ${#q70}))" "$q70" > manyq.fastq
# A read, its reverse complement, and a shifted copy from the other strand.
g=ACGTTGCAAGGCTAGCTAGGATCCGATCGATTAGCCATGACCGTTAAGGCTTACGATC
rc() { printf '%s' "$1" | rev | tr ACGTacgt TGCAtgca; }
q() { printf 'I%.0s' $(seq ${#1}); }
r1=${g:0:50}; r2=$(rc "${g:0:50}"); r3=$(rc "${g:5:50}"); r4=$(rc "${g:0:20}N${g:21:29}")
printf '@a\n%s\n+\n%s\n@b\n%s\n+\n%s\n@c\n%s\n+\n%s\n@d\n%s\n+\n%s\n' "$r1" "$(q $r1)" "$r2" "$(q $r2)" "$r3" "$(q $r3)" "$r4" "$(q $r4)" > strands.fastq
# The same awkward cases with one read of 40 bases in front, so that the
# block is not one of short reads and goes through sorting and merging.
l40=$(x5 ACGTTGCA); q40=$(x5 IIIIHHHH)
for c in zerolen mixedzero nofinalnl nlower at manysym; do { printf '@long\n%s\n+\n%s\n' "$l40" "$q40"; cat $c.fastq; } > ${c}_long.fastq; done
{ printf '@long\n%s\r\n+\r\n%s\r\n' "$l40" "$q40"; cat crlf.fastq; } > crlf_long.fastq
{ printf '@long\n%s\r\n+\n%s\n' "$l40" "$q40"; cat mixedeol.fastq; } > mixedeol_long.fastq
# IDs that end in a tag of 8 random bases, new in every read (a UMI).
awk -v L="$l40" -v Q="$q40" 'BEGIN { srand(9); for (i = 0; i < 3000; i++) { t = ""; for (j = 0; j < 8; j++) t = t substr("ACGT", 1 + int(rand() * 4), 1)
  if (i % 400 == 3) t = substr(t, 1, 2) "N" substr(t, 4)
  printf "@NS5:9:HG3:1:11101:%d:%d 2:N:0:ATCTCAGG %s\n%s\n+\n%s\n", int(rand() * 20000), 1000 + i, t, L, Q } }' > tagids.fastq
# Names of a patterned flow cell: x takes one value in 18 or 19 and y goes
# up in steps of 15 or 16, and stays for a few reads. freeids: the same with
# x anywhere.
awk -v L="$l40" -v Q="$q40" 'BEGIN { srand(11); y = 1000; for (i = 0; i < 30000; i++) { k = int(rand() * 1700)
  if (rand() < 0.2) y += 15 + int(rand() * 2) + 31 * int(rand() * 3)
  if (i % 9000 == 8999) y = 1000
  printf "@A00519:593:HNW3FDSXY:1:%d:%d:%d 1:N:0:GGTCAATA\n%s\n+\n%s\n", 1101 + int(i / 9000), 1000 + k * 18 + int(k * 3 / 4), y, L, Q } }' > gridids.fastq
awk -v L="$l40" -v Q="$q40" 'BEGIN { srand(11); for (i = 0; i < 30000; i++)
  printf "@A00519:593:HNW3FDSXY:1:1101:%d:%d 1:N:0:GGTCAATA\n%s\n+\n%s\n", 1000 + int(rand() * 31000), 1000 + i, L, Q }' > freeids.fastq
# Reads of 60 bases along a small genome. Every eighth one runs into an
# adapter (TruSeq, with index and flow cell primer), which takes the rest of
# the read: from base 0, 7, 14, ... 49 on; from 49 on only 11 bases of it fit.
# Read 12 ends in just the first 12 bases of it, read 20 holds it twice.
# <junk>, if given, follows the adapter in a few reads.
ad=AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG
adapt_reads() { # adapt_reads <read length> <junk>
  awk -v AD="$ad" -v L="$1" -v J="$2" 'BEGIN { x = 1; g = ""; for (i = 0; i < 3200; i++) { x = (x * 75 + 74) % 65537; g = g substr("ACGT", 1 + int(x / 16) % 4, 1) }
    for (i = 0; i < 400; i++) { r = substr(g, 1 + i * 7, L)
      if (i % 8 == 0) { h = (i / 8 * 7) % 50; if (L < 60 && h > L - 20) h = L - 20; r = substr(r, 1, h) substr(AD, 1, L - h) }
      if (i == 12 && L == 60) r = substr(r, 1, 48) substr(AD, 1, 12)
      if (i == 20 && L == 60) r = substr(r, 1, 10) substr(AD, 1, 20) substr(r, 11, 10) substr(AD, 1, 20)
      if (i % 80 == 4 && J != "") r = substr(r, 1, 20) substr(AD, 1, 20) J
      q = sprintf("%" length(r) "s", ""); gsub(/ /, "I", q); printf "@r%d\n%s\n+\n%s\n", i, r, q } }'
}
adapt_reads 60 "" > adapt.fastq
sed '2,$s/$/\r/' adapt.fastq > adapt_crlf.fastq
adapt_reads 60 BDEFHIJKLMOPQRSUVWXY > adapt17.fastq
adapt_reads 30 "" > adapt_short.fastq
# Reads with wrong bases: 400 reads of 60 bases, each 7 bases further on in a
# made-up sequence, so that they overlap. <wrong> = 1: every 5th read has one
# base that differs from the sequence, every 25th two. <wrong> = 0: none.
mis_reads() { # mis_reads <wrong>
  awk -v W="$1" 'function other(c) { return substr("CATG", index("ACGT", c), 1) }
    function swap(r, p) { return substr(r, 1, p - 1) other(substr(r, p, 1)) substr(r, p + 1) }
    BEGIN { x = 1; g = ""; for (i = 0; i < 3200; i++) { x = (x * 75 + 74) % 65537; g = g substr("ACGT", 1 + int(x / 16) % 4, 1) }
    for (i = 0; i < 400; i++) { r = substr(g, 1 + i * 7, 60)
      if (W && i % 5 == 2) r = swap(r, 1 + (i * 13) % 60)
      if (W && i % 25 == 4) r = swap(swap(r, 1 + (i * 7) % 30), 31 + (i * 11) % 30)
      q = sprintf("%60s", ""); gsub(/ /, "I", q); printf "@r%d\n%s\n+\n%s\n", i, r, q } }'
}
mis_reads 1 > mis.fastq
mis_reads 0 > misclean.fastq
for c in empty zerolen mixedzero nofinalnl crlf plusname nlower at oddids mixedeol manyq strands tags manysym tagids \
  adapt adapt_crlf adapt17 adapt_short mis misclean \
  zerolen_long mixedzero_long nofinalnl_long nlower_long at_long manysym_long crlf_long mixedeol_long; do
  "$F" -o $c.plain $c.fastq 2> /dev/null &&
    [ "$(norm $c.fastq | records)" = "$(records < $c.plain)" ] &&
    "$F" -o $c.fastq.gz $c.fastq 2> /dev/null && gzip -dc $c.fastq.gz | cmp -s - $c.plain &&
    "$F" -o $c.fqz $c.fastq 2> /dev/null && "$F" -d $c.fqz 2> /dev/null | cmp -s - <(norm $c.fastq) &&
    "$F" -R -o $c.R.fqz $c.fastq 2> /dev/null && "$F" -d $c.R.fqz 2> /dev/null | cmp -s - <(norm $c.fastq)
  ok $? "$c: plain keeps the records, .gz = plain, .fqz and -R .fqz give back the input"
  numbered $c.fastq > $c.numbered
  "$F" -i -o $c.i.plain $c.fastq 2> /dev/null && [ "$(records < $c.numbered)" = "$(records < $c.i.plain)" ] &&
    "$F" -i -o $c.i.fastq.gz $c.fastq 2> /dev/null && gzip -dc $c.i.fastq.gz | cmp -s - $c.i.plain &&
    "$F" -i -o $c.i.fqz $c.fastq 2> /dev/null && "$F" -d $c.i.fqz 2> /dev/null | cmp -s - $c.numbered &&
    "$F" -i -R -o $c.iR.fqz $c.fastq 2> /dev/null && "$F" -d $c.iR.fqz 2> /dev/null | cmp -s - $c.numbered
  ok $? "$c: -i gives the input with numbers as IDs (plain, .gz, .fqz, -R .fqz)"
  st=0
  for b in 1 40 100; do
    "$F" -b $b -o $c.b.fqz $c.fastq 2> /dev/null && "$F" -d $c.b.fqz 2> /dev/null | cmp -s - <(norm $c.fastq) &&
      "$F" -b $b -R -o $c.bR.fqz $c.fastq 2> /dev/null && "$F" -d $c.bR.fqz 2> /dev/null | cmp -s - <(norm $c.fastq) &&
      "$F" -b $b -i -o $c.bi.fqz $c.fastq 2> /dev/null && "$F" -d $c.bi.fqz 2> /dev/null | cmp -s - $c.numbered &&
      "$F" -b $b -o $c.b.plain $c.fastq 2> /dev/null && [ "$(norm $c.fastq | records)" = "$(records < $c.b.plain)" ] &&
      "$F" -b $b -i -o $c.bi.plain $c.fastq 2> /dev/null && [ "$(records < $c.numbered)" = "$(records < $c.bi.plain)" ] || st=1
  done
  ok $st "$c: the same in blocks of 1, 40 and 100 bytes (.fqz, -R, -i, plain)"
  "$F" -1 -o $c.one.fqz $c.fastq 2> /dev/null && "$F" -d $c.one.fqz 2> /dev/null | cmp -s - <(norm $c.fastq) &&
    "$F" -1 -R -o $c.oneR.fqz $c.fastq 2> /dev/null && "$F" -d $c.oneR.fqz 2> /dev/null | cmp -s - <(norm $c.fastq) &&
    "$F" -1 -R -i -o $c.oneRi.fqz $c.fastq 2> /dev/null && "$F" -d $c.oneRi.fqz 2> /dev/null | cmp -s - $c.numbered &&
    "$F" -1 -R -b 40 -o $c.oneRb.fqz $c.fastq 2> /dev/null && "$F" -d $c.oneRb.fqz 2> /dev/null | cmp -s - <(norm $c.fastq)
  ok $? "$c: -1 gives back the input (alone, with -R, with -R -i, with -R in blocks of 40 bytes)"
done

echo "=== blocks"
"$F" -b 1M -o oneblock.fqz oddids.fastq 2> /dev/null && cmp -s oneblock.fqz oddids.fqz
ok $? "an input smaller than the block size gives the same archive as without -b"
"$F" -b 100 -o blocks.fqz oddids.fastq 2> /dev/null
[ "$(tar tf blocks.fqz | head -n 4 | tr '\n' ' ')" = "fqzip a00000/contigmx.raw a00000/seqpos.zst a00000/order.zst " ] &&
  [ "$(tar tf blocks.fqz | grep '^b00000/' | tr '\n' ' ')" = "b00000/nametok.zst b00000/sorted.raw b00000/qualcm.raw " ] &&
  [ "$(tar tf blocks.fqz | tail -n 1)" = blocks.raw ] && [ "$(tar tf blocks.fqz | grep -c '^b.*/sorted.raw$')" -gt 3 ] &&
  ! tar tf blocks.fqz | grep -q -E '^b.*/(order|contig|seqpos)'
ok $? "a larger input gives sorted parts with the sequences of the whole file, then numbered blocks, and blocks.raw at the end"
"$F" -b 100 -t 1 -o blocks1.fqz oddids.fastq 2> /dev/null && cmp -s blocks.fqz blocks1.fqz
ok $? "blocks: identical with 1 thread"
# Blocks that need different streams: CR line ends, named third lines, many
# quality characters, quality lines of another length, short reads.
cat crlf.fastq plusname.fastq manyq.fastq mixedeol.fastq nlower.fastq at.fastq nlower.fastq oddids.fastq > mixedblocks.fastq
st=0
"$F" -b 150 -o mixedblocks.fqz mixedblocks.fastq 2> /dev/null && "$F" -d mixedblocks.fqz 2> /dev/null | cmp -s - mixedblocks.fastq || st=1
for m in seq.zst contigmx.raw seqpos.zst order.zst seqcm.raw qualcm.raw qualcat.zst qual.zst plus.zst; do tar tf mixedblocks.fqz | grep -q "/$m\$" || st=1; done
ok $st "blocks that need different streams each get their own"
mkdir repack && (cd repack && tar xf ../blocks.fqz && tar cf ../repacked.fqz ./* && listed ../repacked.fqz) && "$F" -d repacked.fqz 2> /dev/null | cmp -s - oddids.fastq
ok $? "an archive unpacked and packed again with tar still decompresses"
printf '@r1\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n\n\r\n\n' > blankend.fastq
st=0
for b in 1 17 20 22 25 4G; do
  "$F" -b $b -o blankend.fqz blankend.fastq 2> /dev/null && "$F" -d blankend.fqz 2> /dev/null | cmp -s - <(head -n 8 blankend.fastq) || st=1
done
ok $st "blank lines after the last record are dropped, wherever the blocks end"
printf '@r1\nACGT\n+\nIIII\n\n@r2\nGG\n+\nII\n' > blankmid.fastq
st=0
for b in 1 17 18 19 4G; do "$F" -b $b -o x.fqz blankmid.fastq 2> err.txt; [ $? = 1 ] && grep -q "record 2: unexpected blank line" err.txt || st=1; done
ok $st "a blank line between records is rejected, wherever the blocks end"
printf '@r1\nACGT\n+\nIIII\n@r2\nGGG\n+\nII\n' > badlater.fastq
"$F" -b 1 -o x.fqz badlater.fastq 2> err.txt; [ $? = 1 ] && grep -q "record 2: sequence and quality lengths differ" err.txt
ok $? "bad input in a later block is reported with its record number"
# A run that fails leaves no output file that it made or emptied (a file of
# that name that it had not touched yet stays as it was). /dev/null is not a
# file of its own and stays.
st=0
for o in left.fqz left.fastq left.fastq.gz; do
  rm -f $o; "$F" -b 1 -o $o badlater.fastq 2> /dev/null; [ $? = 1 ] && [ ! -e $o ] || st=1
  echo before > $o; "$F" -b 1 -o $o badlater.fastq 2> /dev/null; [ $? = 1 ] && { [ ! -e $o ] || [ "$(cat $o)" = before ]; } || st=1
done
[ ! -e left.fqz ] || st=1
"$F" -b 1 -f fqz -o /dev/null badlater.fastq 2> /dev/null; [ $? = 1 ] && [ -c /dev/null ] || st=1
"$F" -o left.fqz oddids.fastq 2> /dev/null && [ -s left.fqz ] || st=1
ok $st "a compression that fails leaves no output file (.fqz, plain, .gz)"
# Input and output are the same file: the output is emptied when it is made,
# and with more than one block the input is not all read by then (the archive
# held the reads of the first block and no more, or the run failed and
# removed the file). Refused before anything is touched, in every mode.
st=0
same() { [ $? = 1 ] && grep -q "input and output are the same file" err.txt && cmp -s same.fastq oddids.fastq || { st=1; echo "  not refused: $1"; }; }
cp oddids.fastq same.fastq; ln -s same.fastq same.link; ln same.fastq same.hard
"$F" -b 150 -f fqz -o same.fastq same.fastq 2> err.txt; same "archive, blocks"
"$F" -f fqz -o same.fastq same.fastq 2> err.txt; same "archive, one block"
"$F" -o same.fastq same.fastq 2> err.txt; same "text"
"$F" -f gz -o same.fastq same.fastq 2> err.txt; same "gzip"
"$F" -f fqz -o ./same.fastq "$PWD/same.fastq" 2> err.txt; same "the name written in two ways"
"$F" -f fqz -o same.link same.fastq 2> err.txt; same "a symbolic link"
"$F" -f fqz -o same.hard same.fastq 2> err.txt; same "a hard link"
"$F" -f fqz -o same.fastq < same.fastq 2> err.txt; same "stdin"
"$F" -f fqz same.fastq >> same.fastq 2> err.txt; same "stdout"
[ -L same.link ] || st=1
ok $st "input and output that are the same file are refused, and the file stays as it was"
"$F" -b 150 -o same.fqz oddids.fastq 2> /dev/null; cp same.fqz same.keep
"$F" -d -f fastq -o same.fqz same.fqz 2> err.txt; [ $? = 1 ] && grep -q "input and output are the same file" err.txt && cmp -s same.fqz same.keep
ok $? "-d onto the archive itself is refused, and the archive stays as it was"
"$F" -f fqz < oddids.fastq 2> /dev/null > same2.fqz && "$F" -d < same2.fqz 2> /dev/null | cmp -s - oddids.fastq && "$F" -d same2.fqz < /dev/null > /dev/null 2>&1
ok $? "stdin and stdout that are different files, or no files, are not taken for the same"
printf '@r1\nACGT\n+\nIIII\n@r2\nGG\n+\nI' > cutoff.fastq
st=0
for b in 1 20 4G; do "$F" -b $b -o x.fqz cutoff.fastq 2> err.txt; [ $? = 1 ] && grep -q "record 2: sequence and quality lengths differ" err.txt || st=1; done
printf '@r1\nACGT\n+\nIIII\n@r2\nGG\n+' > cutoff2.fastq
for b in 1 20 4G; do "$F" -b $b -o x.fqz cutoff2.fastq 2> err.txt; [ $? = 1 ] && grep -q "record 2: file ends inside a record" err.txt || st=1; done
ok $st "an input cut off inside a record is rejected, wherever the blocks end"
"$F" -b 0 oddids.fastq > /dev/null 2>&1; [ $? = 1 ]; ok $? "-b 0"
"$F" -b 5X oddids.fastq > /dev/null 2>&1; [ $? = 1 ]; ok $? "-b with an unknown unit"
"$F" -d -b 1M oddids.fqz > /dev/null 2>&1; [ $? = 1 ]; ok $? "-b with -d"

echo "=== sequences are sorted over the whole file"
merged() { sed -n 's/^fqzip: \([0-9]*\) of [0-9]* reads merged.*/\1/p' "$1"; }
mkdir tmpdir
# With -1: the further rounds join the contigs of one sorted part only, so
# they do not give the same in parts as in one block.
"$F" -1 -o adapt.one.fqz adapt.fastq 2> adapt.one.err
"$F" -1 -b 4000 -T tmpdir -o adapt.sorted.fqz adapt.fastq 2> adapt.sorted.err && "$F" -d -T tmpdir adapt.sorted.fqz 2> /dev/null | cmp -s - adapt.fastq &&
  grep -q " blocks=1[0-9] .*sorted_parts=" adapt.sorted.err && [ -n "$(merged adapt.one.err)" ] && [ "$(merged adapt.sorted.err)" = "$(merged adapt.one.err)" ]
ok $? "an input of many blocks: as many reads merge as in one block ($(merged adapt.sorted.err) of 400)"
[ -z "$(ls -A tmpdir)" ]
ok $? "the temporary files are gone afterwards"
"$F" -1 -b 4000 -t 1 -o adapt.sorted1.fqz adapt.fastq 2> /dev/null && cmp -s adapt.sorted.fqz adapt.sorted1.fqz &&
  TMPDIR=$PWD/tmpdir "$F" -1 -b 4000 -o adapt.sorted2.fqz adapt.fastq 2> /dev/null && cmp -s adapt.sorted.fqz adapt.sorted2.fqz
ok $? "whole-file sort: identical with 1 thread, and wherever the temporary files are"
"$F" -b 4000 -R -1 -o adapt.sorted.Rone.fqz adapt.fastq 2> /dev/null && "$F" -d adapt.sorted.Rone.fqz 2> /dev/null | cmp -s - adapt.fastq &&
  "$F" -b 4000 -i -o adapt.sorted.i.fqz adapt.fastq 2> /dev/null && "$F" -d adapt.sorted.i.fqz 2> /dev/null | cmp -s - adapt.numbered &&
  "$F" -b 4000 -f fqz adapt.fastq 2> /dev/null | "$F" -d 2> /dev/null | cmp -s - adapt.fastq
ok $? "whole-file sort: with -R -1, with -i, through pipes"
[ "$(tar tf adapt.sorted.fqz | grep -c '/tailcm.raw$')" -ge 1 ] && ! tar tf adapt.sorted.fqz | grep '^b' | grep -q tail
ok $? "whole-file sort: what was cut off at adapters is with the sorted parts"
"$F" -b 4000 -T /nonexistent/dir -o x.fqz adapt.fastq 2> err.txt; [ $? = 1 ] && grep -q "temporary file" err.txt && grep -q -- "-T" err.txt
ok $? "a directory for temporary files that does not exist is reported"
st=0
for c in adapt adapt_crlf oddids strands; do
  "$F" -o $c.plain1 $c.fastq 2> /dev/null && "$F" -b 300 -o $c.plainb $c.fastq 2> /dev/null && cmp -s $c.plain1 $c.plainb &&
    "$F" -i -o $c.iplain1 $c.fastq 2> /dev/null && "$F" -i -b 300 -o $c.iplainb $c.fastq 2> /dev/null && cmp -s $c.iplain1 $c.iplainb &&
    "$F" -b 300 -o $c.plainb.gz $c.fastq 2> /dev/null && gzip -dc $c.plainb.gz | cmp -s - $c.plain1 &&
    "$F" -b 300 -k 12 -n 3 -o $c.plainkn $c.fastq 2> /dev/null && "$F" -k 12 -n 3 -o $c.plainkn1 $c.fastq 2> /dev/null && cmp -s $c.plainkn $c.plainkn1 || st=1
done
! cmp -s adapt.plain1 adapt.fastq
ok $((st + $?)) "FASTQ output of many blocks is the same text as of one block: sorted over the whole file (plain, -i, .gz, -k -n)"
# All reads have the same sequence: one run of reads, larger than any block.
"$F" -b 3000 -o tagids.sorted.fqz tagids.fastq 2> tagids.sorted.err && "$F" -d tagids.sorted.fqz 2> /dev/null | cmp -s - tagids.fastq &&
  [ "$(tar tf tagids.sorted.fqz | grep -c '^a.*/contigmx.raw$')" -gt 20 ]
ok $? "reads that all share their key: the run is cut into parts, and comes back"
# idversion <archive> <member>: the first byte of its ID stream, which says
# what the columns may hold (3: some column holds ranks).
idversion() { tar xOf "$1" "$2" | zstd -dc | od -An -v -t u1 -N 1 | tr -d ' '; }
"$F" -o gridids.fqz gridids.fastq 2> /dev/null && "$F" -d gridids.fqz 2> /dev/null | cmp -s - gridids.fastq &&
  "$F" -o freeids.fqz freeids.fastq 2> /dev/null && "$F" -d freeids.fqz 2> /dev/null | cmp -s - freeids.fastq &&
  [ "$(idversion gridids.fqz nametok.zst)" = 3 ] && [ "$(idversion freeids.fqz nametok.zst)" = 1 ] &&
  [ "$(tar tvf gridids.fqz | awk '$6 == "nametok.zst" { print $3 }')" -lt "$(($(tar tvf freeids.fqz | awk '$6 == "nametok.zst" { print $3 }') * 9 / 10))" ]
ok $? "IDs of a patterned flow cell: the coordinates go as ranks, free coordinates do not, and both come back"
"$F" -b 30000 -o gridids.blocks.fqz gridids.fastq 2> /dev/null && "$F" -d gridids.blocks.fqz 2> /dev/null | cmp -s - gridids.fastq &&
  [ "$(idversion gridids.blocks.fqz b00000/nametok.zst)" = 1 ] &&
  "$F" -b 2M -o gridids.parts.fqz gridids.fastq 2> /dev/null && "$F" -d gridids.parts.fqz 2> /dev/null | cmp -s - gridids.fastq &&
  [ "$(idversion gridids.parts.fqz b00000/nametok.zst)" = 3 ] &&
  "$F" -t 1 -o gridids.t1.fqz gridids.fastq 2> /dev/null && cmp -s gridids.t1.fqz gridids.fqz
ok $? "IDs of a patterned flow cell in blocks: ranks in large blocks; a few IDs do not pay for the list of their numbers; the archive does not depend on -t"
# Blocks of short reads and blocks of long ones in one file.
cat tags.fastq adapt.fastq tags.fastq > shortlong.fastq
"$F" -b 20000 -o shortlong.fqz shortlong.fastq 2> /dev/null && "$F" -d shortlong.fqz 2> /dev/null | cmp -s - shortlong.fastq &&
  tar tf shortlong.fqz | grep -q '^b.*/seqcm.raw$' && tar tf shortlong.fqz | grep -q '^b.*/sorted.raw$' && tar tf shortlong.fqz | grep -q '^a00000/contigmx.raw$'
ok $? "blocks of short reads keep their sequences; the others share the sorted parts"
"$F" -b 2000 -o tags.blocks2.fqz tags.fastq 2> /dev/null && ! tar tf tags.blocks2.fqz | grep -q -E '^a|sorted'
ok $? "an input of short reads only has no sorted parts"

echo "=== pipes"
"$F" -f fqz < oddids.fastq 2> /dev/null | cmp -s - oddids.fqz; ok $? "FASTQ on stdin, archive on stdout (-f fqz) = archive made from the file"
"$F" -f fqz -o - oddids.fastq 2> /dev/null | cmp -s - oddids.fqz; ok $? "-o - is stdout"
gzip -c oddids.fastq | "$F" -f fqz 2> /dev/null | cmp -s - oddids.fqz; ok $? "gzip on stdin is recognised"
gzip -c oddids.fastq > named.txt && "$F" -o named.fqz named.txt 2> /dev/null && cmp -s named.fqz oddids.fqz; ok $? "a gzip file is recognised whatever its name"
{ gzip -c plusname.fastq; gzip -c oddids.fastq; } | "$F" -f fqz 2> /dev/null | "$F" -d 2> /dev/null | cmp -s - <(cat plusname.fastq oddids.fastq)
ok $? "gzip input made of several gzip streams is read to its end"
"$F" -d < oddids.fqz 2> /dev/null | cmp -s - oddids.fastq; ok $? "archive on stdin, FASTQ on stdout"
"$F" -d -f gz < oddids.fqz 2> /dev/null | gzip -dc | cmp -s - oddids.fastq; ok $? "archive on stdin, gzip on stdout (-f gz)"
"$F" -f gz < oddids.fastq 2> /dev/null | gzip -dc | cmp -s - oddids.plain; ok $? "reordered gzip on stdout (-f gz) = plain output"
"$F" -f fastq -o odd.gz oddids.fastq 2> /dev/null && cmp -s odd.gz oddids.plain; ok $? "-f overrides the format the name suggests"
cat oddids.fastq | "$F" -b 100 -R -f fqz 2> /dev/null | "$F" -d 2> /dev/null | cmp -s - oddids.fastq; ok $? "a pipeline in blocks: fqzip -b -R -f fqz | fqzip -d"
gzip -c oddids.fastq | head -c 60 | "$F" -o x.fqz 2> /dev/null; [ $? = 1 ]; ok $? "a cut-off gzip input is rejected"
"$F" -d -f fqz oddids.fqz > /dev/null 2>&1; [ $? = 1 ]; ok $? "-d with -f fqz"
"$F" -f zip oddids.fastq > /dev/null 2>&1; [ $? = 1 ]; ok $? "an unknown format"
[ "$(members plusname.i.fqz)" = "fqzip namenum.raw contigmx.raw seqpos.zst qualcm.raw order.zst " ]
ok $? "-i: no IDs and no third lines are stored"
awk 'BEGIN { for (i = 0; i < 4000; i++) printf "@read%d\nACGT\n+\nIIII\n", i }' > count.fastq
[ "$("$F" -i -o count.fqz count.fastq 2> /dev/null && "$F" -d count.fqz 2> /dev/null | sed -n '1p;37p;41p;245p;249p;15373p;15377p;15997p' | tr '\n' ' ')" = "@0 @9 @A @z @10 @zz @100 @12V " ]
ok $? "-i: IDs count 0-9, A-Z, a-z, then 10"
# The bases in the contigs: the text bytes of the first block of contigmx.raw
# less its lines (these files make one block).
bases() { tar xOf "$1" contigmx.raw | od -An -v -t u8 -j 9 -N 16 | awk '{ print $2 - $1 }'; }
[ "$(bases strands.fqz)" -lt "$(bases strands.R.fqz)" ]
ok $? "both strands are merged unless -R is given: fewer bases are stored when reads come from both strands ($(bases strands.fqz) against $(bases strands.R.fqz) with -R)"
"$F" -r -o strands.r.fqz strands.fastq 2> /dev/null && cmp -s strands.r.fqz strands.fqz
ok $? "-r is the default: the same archive with and without it"
# Reads of 100 bases, one every 7 bases along a genome of 3000, every third
# one from the other strand; the reads are shuffled.
awk 'BEGIN { srand(3); for (i = 0; i < 3000; i++) g = g substr("ACGT", 1 + int(rand() * 4), 1)
  c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; for (j = 0; j < 100; j++) q = q "I"
  for (i = 0; i * 7 + 100 <= 3000; i++) { r = substr(g, i * 7 + 1, 100)
    if (i % 3 == 1) { f = ""; for (j = 100; j > 0; j--) f = f c[substr(r, j, 1)]; r = f }
    printf "%d\t@t%d\t%s\t+\t%s\n", (i * 7919) % 1000, i, r, q } }' | sort -n | cut -f 2- | tr '\t' '\n' > tiled.fastq
st=0
for opt in "" "-R"; do
  "$F" $opt -o tiled.fqz tiled.fastq 2> /dev/null && "$F" -1 $opt -o tiled.1.fqz tiled.fastq 2> /dev/null &&
    "$F" -d tiled.fqz 2> /dev/null | cmp -s - tiled.fastq && "$F" -d tiled.1.fqz 2> /dev/null | cmp -s - tiled.fastq &&
    [ "$(bases tiled.fqz)" -lt "$(bases tiled.1.fqz)" ] &&
    [ "$(tar tf tiled.1.fqz | grep -v orderup | tr '\n' ' ')" = "$(tar tf tiled.fqz | grep -v orderup | tr '\n' ' ')" ] || st=1
  echo "  tiled reads${opt:+ with $opt}: $(bases tiled.fqz) bases stored, $(bases tiled.1.fqz) with -1"
done
ok $st "the further rounds store fewer bases than -1 when contigs overlap, in the same streams (also with -R)"

[ "$(tar tf plusname.fqz | grep -E '^(seq|contig)' | tr '\n' ' ')" = "contigmx.raw seqpos.zst " ]
ok $? "sequences are stored as contigs"
st=0
"$F" -f fqz < empty.fastq 2> /dev/null > stdout.fqz
for a in plusname.fqz plusname.i.fqz plusname.R.fqz plusname.b.fqz empty.fqz stdout.fqz; do
  [ "$(head -c 6 $a | od -An -c | tr -d ' \n')" = 'fqzip\0' ] && [ "$(tar xOf $a fqzip)" = "fqzip archive format 1" ] || st=1
done
ok $st "every archive starts with the bytes fqzip (plain, -i, -R, blocks, empty, stdout)"
[ "$(tar tf crlf.fqz | grep -E '^(seq|contigs)')" = seq.zst ] &&
  [ "$(members crlf_long.fqz)" = "fqzip nametok.zst seq.zst qualcm.raw plus.zst order.zst " ]
ok $? "sequence lines ending in a carriage return: sequences stored as lines (reordered ones with their order)"
[ "$(tar tf crlf.fqz | grep qual)" = qualcm.raw ]
ok $? "qualities go through the quality coder"
[ ${#q70} = 70 ] && [ "$(tar tf manyq.fqz | grep qual)" = qualcat.zst ]
ok $? "more than 64 distinct quality characters: qualities joined and stored with zstd"
[ "$(tar tf mixedeol.fqz | grep qual)" = qual.zst ] &&
  [ "$(members mixedeol_long.fqz)" = "fqzip nametok.zst seq.zst qual.zst order.zst " ]
ok $? "a quality line not as long as its sequence line: qualities stored as lines (reordered ones with their order)"

echo "=== short reads"
[ "$(members tags.fqz)" = "fqzip nametok.zst seqcm.raw qualcm.raw " ]
ok $? "reads shorter than 35 bases: kept in their order, one stream from the short-read coder, no order stream"
"$F" -k 12 -n 3 -o tags.kn.fqz tags.fastq 2> /dev/null && cmp -s tags.fqz tags.R.fqz && cmp -s tags.fqz tags.one.fqz && cmp -s tags.fqz tags.oneR.fqz && cmp -s tags.fqz tags.kn.fqz
ok $? "short reads: -R, -1, -k and -n change nothing"
"$F" -t 1 -o tags1.fqz tags.fastq 2> /dev/null && cmp -s tags.fqz tags1.fqz
ok $? "short reads: identical with 1 thread"
coded=$(tar xOf tags.fqz seqcm.raw | wc -c); zs=$(awk 'NR % 4 == 2' tags.fastq | zstd -19 -q -c | wc -c)
[ "$coded" -lt "$zs" ]
ok $? "short reads: barcodes and UMIs take less than with zstd -19, already in 3000 reads ($coded against $zs bytes)"
"$F" -b 2000 -o tags.blocks.fqz tags.fastq 2> /dev/null && "$F" -d tags.blocks.fqz 2> /dev/null | cmp -s - tags.fastq &&
  [ "$(tar tf tags.blocks.fqz | grep -c '/seqcm.raw$')" -gt 10 ] && ! tar tf tags.blocks.fqz | grep -q -E 'order|contigs|seqpos|/seq\.'
ok $? "short reads in blocks: every block has its own short-read stream"
"$F" -o tags.plain tags.fastq 2> /dev/null && ! cmp -s tags.plain tags.fastq && [ "$(records < tags.plain)" = "$(records < tags.fastq)" ]
ok $? "short reads: FASTQ output is still reordered"
# The limit: 34 bases are short, 35 are not; one read of 35 is enough.
b34=ACGTTGCAAGGCTAGCTAGGATCCGATCGATTAG
printf '@a\n%s\n+\n%s\n@b\n%s\n+\n%s\n' "$b34" "$(q $b34)" "${b34:3}" "$(q ${b34:3})" > len34.fastq
printf '@a\n%sC\n+\n%sI\n@b\n%s\n+\n%s\n' "$b34" "$(q $b34)" "${b34:3}" "$(q ${b34:3})" > len35.fastq
"$F" -o len34.fqz len34.fastq 2> /dev/null && "$F" -d len34.fqz 2> /dev/null | cmp -s - len34.fastq &&
  "$F" -o len35.fqz len35.fastq 2> /dev/null && "$F" -d len35.fqz 2> /dev/null | cmp -s - len35.fastq &&
  [ "$(members len34.fqz)" = "fqzip nametok.zst seqcm.raw qualcm.raw " ] &&
  [ "$(members len35.fqz)" = "fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst " ]
ok $? "the limit: all reads of 34 bases or less are short; one read of 35 and the block is reordered"
[ "$(members crlf.fqz)" = "fqzip nametok.zst seq.zst qualcm.raw plus.zst " ]
ok $? "short reads with lines ending in a carriage return: stored as lines, in their order"
[ "$(members manysym.fqz)" = "fqzip nametok.zst seq.zst qualcm.raw " ] &&
  [ "$(members manysym_long.fqz)" = "fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst letters.zst " ]
ok $? "short reads with more than 16 distinct characters: stored as lines, in their order (in contigs once a block is reordered)"
[ "$(members tags.i.fqz)" = "fqzip namenum.raw seqcm.raw qualcm.raw " ]
ok $? "short reads with -i"

echo "=== IDs"
idversion() { tar xOf "$1" nametok.zst | zstd -dc | head -c 1 | od -An -tu1 | tr -d ' \n'; }
[ "$(idversion tagids.fqz)" = 2 ] && [ "$(idversion oddids.fqz)" = 1 ] && [ "$(idversion tags.fqz)" = 1 ]
ok $? "IDs with a tag that is new in every read: the tags go through the short-read coder (ID stream version 2); other IDs stay version 1"
coded=$(tar xOf tagids.fqz nametok.zst | wc -c); xzs=$(awk 'NR % 4 == 1' tagids.fastq | xz -9 -c | wc -c)
[ "$coded" -lt "$xzs" ]
ok $? "IDs with tags: smaller than xz -9 of the IDs ($coded against $xzs bytes)"
"$F" -t 1 -o tagids1.fqz tagids.fastq 2> /dev/null && cmp -s tagids.fqz tagids1.fqz
ok $? "IDs with tags: identical with 1 thread"

echo "=== adapters"
layout() { tar xOf "$1" seqpos.zst | zstd -dc | head -c 1 | od -An -tu1 | tr -d ' \n'; }
cut=$(awk 'NR % 4 == 2' adapt.fastq | grep -c AGATCGGAAGAG)
"$F" -o adapt.fqz adapt.fastq 2> adapt.err
[ "$(members adapt.fqz | sed 's/mismatch.zst //')" = "fqzip nametok.zst contigmx.raw seqpos.zst tailcm.raw qualcm.raw order.zst " ] && [ "$cut" = 51 ] &&
  grep -q "adapter found: AGATCGGAAGAG (" adapt.err && grep -q "^fqzip: $cut reads cut where an adapter starts" adapt.err
ok $? "reads that run into an adapter are cut where it starts: $cut of 400 (12 bases of it are enough, 11 are not; the first one counts)"
# Reads of both strands that run into an adapter: those of adapt.fastq and
# the four of strands.fastq.
cat adapt.fastq strands.fastq > adaptstrands.fastq
"$F" -o adaptstrands.fqz adaptstrands.fastq 2> /dev/null && "$F" -d adaptstrands.fqz 2> /dev/null | cmp -s - adaptstrands.fastq &&
  [ "$(layout adapt.fqz)" = 3 ] && [ "$(layout adapt.R.fqz)" = 3 ] && [ "$(layout adaptstrands.fqz)" = 4 ] && [ "$(layout oddids.R.fqz)" = 1 ] && [ "$(layout strands.fqz)" = 2 ]
ok $? "adapters: the layout marks the reads that were cut (version 3, or 4 if some read is flipped too); without adapters it is as before (1 or 2)"
# Without the cut, 227 of the 400 reads merge and the contigs hold 12124 bases.
merged=$(sed -n 's/^fqzip: \([0-9]*\) of 400 reads merged.*/\1/p' adapt.err)
stored=$(sed -n 's/^fqzip: .* reads merged into contigs; \([0-9]*\) bases stored$/\1/p' adapt.err)
[ "${merged:-0}" -ge 240 ] && [ "${stored:-99999}" -lt 10000 ]
ok $? "adapters: the reads that were cut merge with their neighbours ($merged of 400 reads merged, $stored bases in contigs)"
"$F" -t 1 -o adapt1.fqz adapt.fastq 2> /dev/null && cmp -s adapt.fqz adapt1.fqz
ok $? "adapters: identical with 1 thread"
! members oddids.fqz | grep -q tail && ! members strands.fqz | grep -q tail && ! members tagids.fqz | grep -q tail
ok $? "no adapter in the reads: nothing is cut, no stream for it"
[ "$(members adapt17.fqz | sed 's/mismatch.zst //')" = "fqzip nametok.zst contigmx.raw seqpos.zst tailcm.raw qualcm.raw order.zst letters.zst " ]
ok $? "adapters followed by other letters: those are stored as letters, and what is cut off is four letters like the rest"
# Every fourth read begins with a known primer: that is no adapter the read
# ran into, and such a read must not be cut at its first base.
awk 'NR % 16 == 6 { print "TCCCTACACGACGC" $0; next } NR % 16 == 8 { print "IIIIIIIIIIIIII" $0; next } { print }' adapt.fastq > primer.fastq
awk 'NR % 4 == 2 || NR % 4 == 0 { print "TCCCTACACGACGC" $0; next } { print }' oddids.fastq | sed 'n;n;n;s/^TCCCTACACGACGC/IIIIIIIIIIIIII/' > primeronly.fastq
"$F" -o primer.fqz primer.fastq 2> primer.err && "$F" -d primer.fqz 2> /dev/null | cmp -s - primer.fastq &&
  [ "$(awk 'NR % 4 == 2' primer.fastq | grep -c '^TCCCTACACGAC')" = 100 ] && ! grep -q "TCCCTACACGAC" primer.err &&
  grep -q "adapter found: AGATCGGAAGAG (" primer.err && grep -q "^fqzip: $cut reads cut where an adapter starts" primer.err &&
  "$F" -o primeronly.fqz primeronly.fastq 2> primeronly.err && "$F" -d primeronly.fqz 2> /dev/null | cmp -s - primeronly.fastq &&
  ! grep -q "adapter" primeronly.err && ! members primeronly.fqz | grep -q tail
ok $? "a known sequence that the reads begin with is not an adapter: nothing is cut there, real adapters still are"
[ "$(members adapt_crlf.fqz)" = "fqzip nametok.zst seq.zst qualcm.raw plus.zst order.zst " ] &&
  [ "$(members adapt_short.fqz)" = "fqzip nametok.zst seqcm.raw qualcm.raw " ]
ok $? "adapters are left alone where nothing is merged: lines ending in a carriage return, short reads"
# An input of several blocks: the first reads of the file decide.
cat adapt.fastq tagids.fastq > mixadapt.fastq; cat tagids.fastq adapt.fastq > mixadapt2.fastq
"$F" -b 100000 -o mixadapt.fqz mixadapt.fastq 2> mixadapt.err && "$F" -d mixadapt.fqz 2> /dev/null | cmp -s - mixadapt.fastq &&
  "$F" -b 100000 -R -1 -o mixadapt.Rone.fqz mixadapt.fastq 2> /dev/null && "$F" -d mixadapt.Rone.fqz 2> /dev/null | cmp -s - mixadapt.fastq &&
  "$F" -b 100000 -o mixadapt2.fqz mixadapt2.fastq 2> /dev/null && "$F" -d mixadapt2.fqz 2> /dev/null | cmp -s - mixadapt2.fastq &&
  grep -q "^fqzip: $cut reads cut where an adapter starts" mixadapt.err && tar tf mixadapt.fqz | grep -q '^a.*/tailcm.raw$' && ! tar tf mixadapt2.fqz | grep -q tail
ok $? "adapters in an input of several blocks: the first reads of the file say which, for all of it"

echo "=== one or two mismatches"
differ() { sed -n 's/^fqzip: \([0-9]*\) of the merged reads differ from their contig in one or two bases$/\1/p' "$1"; }
stored() { sed -n 's/^fqzip: .* reads merged into contigs; \([0-9]*\) bases stored$/\1/p' "$1"; }
# With -1: these tests are about the first round, where reads are laid on
# contigs; a further round may join contigs that differ, too.
"$F" -1 -o mis.fqz mis.fastq 2> mis.err; "$F" -1 -o misclean.fqz misclean.fastq 2> misclean.err
[ "$(members mis.fqz)" = "fqzip nametok.zst contigmx.raw seqpos.zst mismatch.zst qualcm.raw order.zst " ] &&
  [ "$(members misclean.fqz)" = "fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst " ] && [ -z "$(differ misclean.err)" ]
ok $? "reads that differ from their contig get a stream of their own; reads that do not, none"
# 80 reads have one wrong base, 16 have two. A wrong base can give a read
# another minimizer, and then it is not with the reads it would lie on.
n=$(differ mis.err)
[ -n "$n" ] && [ "$n" -ge 48 ] && [ "$n" -le 96 ]
ok $? "a read with one or two wrong bases stays on its contig: $n of the 400 reads (80 have one wrong base, 16 have two)"
# How many mismatches are stored: more than reads, since some reads have two.
zstd -q -d -c < <(tar xOf mis.fqz mismatch.zst) | od -An -v -tu1 | tr -s ' \n' ' ' > mis.stream
m=$(awk '{ print $2 }' mis.stream)
[ "$(awk '{ print $1 }' mis.stream)" = 1 ] && [ "$m" -gt "$n" ] && [ "$m" -le $((2 * n)) ]
ok $? "a read may have two: $m mismatches in $n reads"
# Without wrong bases the contigs hold $(stored misclean.err) bases. Every
# read that starts a contig of its own adds up to 60.
[ "$(merged mis.err)" -ge $(($(merged misclean.err) - 60)) ] && [ "$(stored mis.err)" -le $(($(stored misclean.err) + 3600)) ]
ok $? "the contigs go on past such a read: $(merged mis.err) reads merged, $(stored mis.err) bases stored (without wrong bases: $(merged misclean.err) and $(stored misclean.err))"
"$F" -1 -t 1 -o mis1.fqz mis.fastq 2> /dev/null && cmp -s mis.fqz mis1.fqz
ok $? "mismatches: identical with 1 thread"
st=0
for opt in "-R" "-1" "-R -1" "-b 4000" "-R -1 -b 4000" "-k 12 -n 3" "-l 19"; do
  "$F" $opt -o mis.o.fqz mis.fastq 2> mis.o.err && "$F" -d mis.o.fqz 2> /dev/null | cmp -s - mis.fastq && [ -n "$(differ mis.o.err)" ] &&
    tar tf mis.o.fqz | grep -q 'mismatch.zst$' || st=1
done
"$F" -R -1 -b 4000 -o mis.o.fqz mis.fastq 2> /dev/null && tar tf mis.o.fqz | grep -q '^a00000/mismatch.zst$' && ! tar tf mis.o.fqz | grep -q '^b.*mismatch'
ok $((st + $?)) "mismatches: round trips with -R, -1, both, sorted parts (-b), other keys and levels; the stream is with the contigs"
# Adapters and wrong bases in the same reads.
paste -d '\n' <(awk 'NR % 4 == 1' adapt.fastq) <(awk 'NR % 4 == 2' adapt.fastq | awk '{ if (NR % 3 == 0) { p = 1 + (NR * 5) % 20; c = substr("CATG", index("ACGT", substr($0, p, 1)), 1); $0 = substr($0, 1, p - 1) c substr($0, p + 1) } print }') \
  <(awk 'NR % 4 == 3' adapt.fastq) <(awk 'NR % 4 == 0' adapt.fastq) > adaptmis.fastq
st=0
for opt in "" "-R" "-R -1" "-b 4000"; do
  "$F" $opt -o adaptmis.fqz adaptmis.fastq 2> adaptmis.err && "$F" -d adaptmis.fqz 2> /dev/null | cmp -s - adaptmis.fastq && [ -n "$(differ adaptmis.err)" ] &&
    grep -q "reads cut where an adapter starts" adaptmis.err || st=1
done
ok $st "mismatches in reads that are also cut at an adapter: round trips"
"$F" -o mis.plain mis.fastq 2> mis.plain.err && [ -z "$(differ mis.plain.err)" ] && [ "$(records < mis.plain)" = "$(records < mis.fastq)" ]
ok $? "FASTQ output is not touched by any of this"

echo "=== k-mer length"
chosen() { sed -n 's/^fqzip: k=\([0-9]*\) chosen for reads of \([0-9]*\) bases.*/\1 for \2/p' "$1"; }
# Reads of a given length, cut out of a made-up sequence.
len_reads() { # len_reads <length>
  awk -v L="$1" 'BEGIN { x = 1; g = ""; for (i = 0; i < 4000; i++) { x = (x * 75 + 74) % 65537; g = g substr("ACGT", 1 + int(x / 16) % 4, 1) }
    for (i = 0; i < 300; i++) { r = substr(g, 1 + i * 11, L); q = sprintf("%" L "s", ""); gsub(/ /, "I", q); printf "@r%d\n%s\n+\n%s\n", i, r, q } }'
}
st=0
for want in "36:11" "49:11" "50:13" "62:13" "72:15" "100:17" "125:19" "150:21" "200:25" "247:29" "248:31" "300:31"; do
  len_reads ${want%%:*} > len.fastq
  "$F" -o len.fqz len.fastq 2> len.err && [ "$(chosen len.err)" = "${want##*:} for ${want%%:*}" ] && grep -q "^fqzip: k=${want##*:} n=1 " len.err &&
    "$F" -d len.fqz 2> /dev/null | cmp -s - len.fastq || st=1
done
ok $st "without -k the k-mer length follows the read length: 11 at 36 bases, 13 at 62, 17 at 100, 21 at 150, 31 from 248 on"
"$F" -1 -k 0 -o mis.k0.fqz mis.fastq 2> mis.k0.err && cmp -s mis.k0.fqz mis.fqz && [ "$(chosen mis.k0.err)" = "13 for 60" ] &&
  "$F" -1 -k 13 -o mis.k13.fqz mis.fastq 2> mis.k13.err && cmp -s mis.k13.fqz mis.fqz && [ -z "$(chosen mis.k13.err)" ] &&
  "$F" -1 -k 21 -o mis.k21.fqz mis.fastq 2> mis.k21.err && ! cmp -s mis.k21.fqz mis.fqz && grep -q "^fqzip: k=21 n=1 " mis.k21.err &&
  "$F" -d mis.k21.fqz 2> /dev/null | cmp -s - mis.fastq
ok $? "-k 0 is the default and chooses; any other -k is used as it is given"
# The median of the first reads decides, once, for the whole file.
{ len_reads 150; len_reads 40; } > lenmix.fastq
"$F" -b 20000 -o lenmix.fqz lenmix.fastq 2> lenmix.err && [ "$(chosen lenmix.err)" = "21 for 150" ] && [ "$(grep -c chosen lenmix.err)" = 1 ] &&
  "$F" -d lenmix.fqz 2> /dev/null | cmp -s - lenmix.fastq && "$F" -f fqz < lenmix.fastq 2> lenmix.in.err | "$F" -d 2> /dev/null | cmp -s - lenmix.fastq &&
  [ "$(chosen lenmix.in.err)" = "21 for 150" ]
ok $? "the k-mer length is chosen once per file, from its first reads, also for input from a pipe and for many blocks"
"$F" -o len.plain len.fastq 2> len.plain.err && [ "$(chosen len.plain.err)" = "31 for 300" ] && [ "$(records < len.plain)" = "$(records < len.fastq)" ]
ok $? "FASTQ output chooses the k-mer length in the same way"
"$F" -k 32 mis.fastq > /dev/null 2> err.txt; [ $? = 1 ] && grep -q -- "-k must be 0 (chosen from the read length) or between 1 and 31" err.txt &&
  "$F" -k 31 -o mis.k31.fqz mis.fastq 2> /dev/null && "$F" -d mis.k31.fqz 2> /dev/null | cmp -s - mis.fastq
ok $? "-k 32 is refused, -k 31 is the largest"
"$F" -k 0 -o empty.k0.fqz empty.fastq 2> /dev/null && cmp -s empty.k0.fqz empty.fqz
ok $? "an input without reads: nothing to choose from, and no harm"

echo "=== letters, reads that are alone, the contig coder"
# 400 reads of 60 bases, each 7 further on in a made-up sequence. <kind>:
#   none   only A, C, G and T
#   n      every 4th read has an N, with quality #; every 50th is all N
#   stray  the same, and a # under a base that is not N in every 9th read
#   all    as n, and other letters (R, Y, lower case, a dot) in every 7th read
letter_reads() { # letter_reads <kind>
  awk -v K="$1" 'function put(r, p, c) { return substr(r, 1, p - 1) c substr(r, p + length(c)) }
    BEGIN { x = 1; g = ""; for (i = 0; i < 3200; i++) { x = (x * 75 + 74) % 65537; g = g substr("ACGT", 1 + int(x / 16) % 4, 1) }
    q0 = sprintf("%60s", ""); gsub(/ /, "I", q0); n60 = q0; gsub(/I/, "N", n60); h60 = q0; gsub(/I/, "#", h60)
    for (i = 0; i < 400; i++) { r = substr(g, 1 + i * 7, 60); q = q0
      if (K != "none" && i % 4 == 1) { p = 1 + (i * 13) % 60; r = put(r, p, "N"); q = put(q, p, "#") }
      if (K != "none" && i % 50 == 7) { r = n60; q = h60 }
      if (K == "stray" && i % 9 == 2) { p = 1 + (i * 11) % 60; if (substr(r, p, 1) != "N") q = put(q, p, "#") }
      if (K == "all" && i % 7 == 3 && i % 50 != 7) { p = 1 + (i * 5) % 56; if (substr(r, p, 4) !~ /N/) r = put(r, p, substr("RRYYacgtn.KM", 1 + (i % 6) * 2, 2) substr("RYn.", 1 + i % 4, 1)) }
      printf "@r%d\n%s\n+\n%s\n", i, r, q } }'
}
for k in none n stray all; do letter_reads $k > lets_$k.fastq; done
stream() { tar xOf "$1" "$2" | zstd -dc | od -An -v -tu1 | tr -s ' \n' ' '; }
st=0
for k in n stray all; do
  "$F" -o lets_$k.fqz lets_$k.fastq 2> lets_$k.err && "$F" -d lets_$k.fqz 2> /dev/null | cmp -s - lets_$k.fastq || st=1
  tar tf lets_$k.fqz | grep -q '^contigmx.raw$' && tar tf lets_$k.fqz | grep -q '^letters.zst$' && ! tar tf lets_$k.fqz | grep -q '^contigs.zst$' || st=1
done
"$F" -o lets_none.fqz lets_none.fastq 2> lets_none.err && ! tar tf lets_none.fqz | grep -q letters && ! grep -q "stored as A" lets_none.err
ok $((st + $?)) "letters that are not A, C, G or T: taken out of the reads, which are then four letters, and put back (N; N and others)"
nn=$(awk 'NR % 4 == 2' lets_n.fastq | tr -cd N | wc -c); nr=$(awk 'NR % 4 == 2' lets_n.fastq | grep -c N)
[ "$(stream lets_n.fqz letters.zst)" = " 1 1 35 " ] &&
  grep -q "^fqzip: $nn N and 0 other letters that are not A, C, G or T, in $nr reads, stored as A; where the N were follows from the qualities$" lets_n.err
ok $? "N with a quality of their own: three bytes say where they were ($nn N in $nr reads)"
[ "$(stream lets_stray.fqz letters.zst | cut -c1-5)" = " 1 0 " ] && grep -q "stored as A; where the N were is listed$" lets_stray.err
ok $? "N whose quality other bases have too: they are listed"
no=$(awk 'NR % 4 == 2' lets_all.fastq | tr -d 'ACGTN\n' | wc -c)
[ "$(stream lets_all.fqz letters.zst | cut -c1-8)" = " 1 1 35 " ] && [ "$no" -gt 100 ] &&
  grep -q "^fqzip: $nn N and $no other letters that are not A, C, G or T, in [0-9]* reads, stored as A; where the N were follows" lets_all.err
ok $? "other letters are listed beside the N that the qualities give ($no of them)"
# The reads are merged as if every N were an A in the file.
awk 'NR % 4 == 2 { gsub(/N/, "A") } { print }' lets_n.fastq > lets_a.fastq
"$F" -o lets_a.fqz lets_a.fastq 2> lets_a.err
[ "$(merged lets_n.err)" = "$(merged lets_a.err)" ] && [ "$(merged lets_n.err)" -gt 250 ] && [ "$(bases lets_n.fqz)" = "$(bases lets_a.fqz)" ] &&
  cmp -s <(tar xOf lets_n.fqz contigmx.raw) <(tar xOf lets_a.fqz contigmx.raw) && cmp -s <(tar xOf lets_n.fqz seqpos.zst) <(tar xOf lets_a.fqz seqpos.zst)
ok $? "reads with N are merged as the same reads with A in their place: the same contigs ($(merged lets_n.err) of 400 reads merged; without N $(merged lets_none.err))"
st=0
for k in n stray all; do
  for opt in "-R" "-1" "-R -1" "-i" "-b 4000" "-R -1 -b 4000" "-k 12 -n 3" "-l 19"; do
    "$F" $opt -o lets.o.fqz lets_$k.fastq 2> /dev/null || st=1
    case $opt in
      -i) "$F" -d lets.o.fqz 2> /dev/null | awk 'NR % 4 == 2 || NR % 4 == 0' | cmp -s - <(awk 'NR % 4 == 2 || NR % 4 == 0' lets_$k.fastq) || st=1 ;;
      *) "$F" -d lets.o.fqz 2> /dev/null | cmp -s - lets_$k.fastq || st=1 ;;
    esac
  done
  "$F" -t 1 -o lets.1.fqz lets_$k.fastq 2> /dev/null && cmp -s lets.1.fqz lets_$k.fqz || st=1
done
"$F" -b 4000 -o lets.b.fqz lets_all.fastq 2> /dev/null && tar tf lets.b.fqz | grep -q '^b.*/letters.zst$' && ! tar tf lets.b.fqz | grep -q '^a.*/letters'
ok $((st + $?)) "letters: round trips with -R, -1, -i, sorted parts (-b), other keys and levels; identical with 1 thread; the stream is with the blocks"
# Where reads are not merged the letters stay in the reads.
awk 'NR % 4 == 2 { $0 = substr($0, 1, 30) } NR % 4 == 0 { $0 = substr($0, 1, 30) } { print }' lets_all.fastq > lets_short.fastq
sed '2,$s/$/\r/' lets_all.fastq > lets_crlf.fastq
"$F" -o lets_short.fqz lets_short.fastq 2> lets_short.err && "$F" -d lets_short.fqz 2> /dev/null | cmp -s - lets_short.fastq &&
  "$F" -o lets_crlf.fqz lets_crlf.fastq 2> lets_crlf.err && "$F" -d lets_crlf.fqz 2> /dev/null | cmp -s - lets_crlf.fastq &&
  ! tar tf lets_short.fqz | grep -q letters && ! tar tf lets_crlf.fqz | grep -q letters && ! grep -q "stored as A" lets_short.err lets_crlf.err
ok $? "short reads and reads with carriage returns keep their letters: no stream for them"
# The stream by hand. The reads are counted in the order of the file.
letfqz() { # letfqz <dir> <bytes of the stream> <archive> [<archive to start from>]
  mkdir "$1" && (cd "$1" && tar xf "../${4:-lets_stray.fqz}" && zraw "$2" letters.zst && tar cf "../$3" $(tar tf "../${4:-lets_stray.fqz}" | grep -v '^letters.zst$') letters.zst && listed "../$3")
}
a=$(awk 'NR % 4 == 2 && /^A/ { print (NR - 2) / 4; exit }' misclean.fastq)
letfqz let1 "\\001\\000\\$(printf '%03o' "$a")\\000\\000R" lethand.fqz misclean.fqz
"$F" -d lethand.fqz 2> /dev/null > lethand.fastq
[ "$(diff lethand.fastq misclean.fastq | grep -c '^<')" = 1 ] && [ "$(sed -n "$((a * 4 + 2))p" lethand.fastq | cut -c1)" = R ] && [ "$(tr -cd R < lethand.fastq | wc -c)" = 1 ]
ok $? "the decoder takes a letters stream made by hand: the first base of read $a of the file becomes R"
letfqz let2 '\002\000\000\000\000N' letv2.fqz; rejects letv2.fqz "A, C, G or T: unknown format version" "a letters stream of an unknown version"
letfqz let3 '\001\007\000' letway.fqz; rejects letway.fqz "stored in an unknown way" "a letters stream that gives the N in an unknown way"
letfqz let4 '\001\000' letnone.fqz; rejects letnone.fqz "none are stored" "a letters stream with nothing in it"
letfqz let5 '\001\000\000\000' letcut.fqz; rejects letcut.fqz "A, C, G or T: the stream is damaged" "a letters stream that is cut off"
letfqz let6 '\001\000\000\000\000A' letbase.fqz; rejects letbase.fqz "A, C, G or T: the stream is damaged" "a listed letter that is a base"
letfqz let7 '\001\001#\000\000\000N' lettwice.fqz; rejects lettwice.fqz "A, C, G or T: the stream is damaged" "an N that is listed though the qualities give them"
letfqz let8 '\001\000\377\377\003\000\000N' letread.fqz; rejects letread.fqz "do not match the reads" "a letter in a read beyond the last"
letfqz let9 '\001\000\000\074\000N' letend.fqz; rejects letend.fqz "do not match the reads" "a letter beyond the end of its read"
letfqz let10 '\001\000\000\000\073R' letnota.fqz; rejects letnota.fqz "do not match the reads" "letters where the stored bases are not A"
letfqz let11 '\001\001I' letqual.fqz; rejects letqual.fqz "do not match the reads" "N by a quality that bases other than A have"

# Reads that are alone in their contig: last, in the order of the file.
awk 'BEGIN { x = 7; for (i = 0; i < 60; i++) { r = ""; for (j = 0; j < 80; j++) { x = (x * 75 + 74) % 65537; r = r substr("ACGT", 1 + int(x / 16) % 4, 1) }
  q = sprintf("%80s", ""); gsub(/ /, "I", q); printf "@u%d\n%s\n+\n%s\n", i, r, q } }' > unrel.fastq
head -n 4 unrel.fastq > one.fastq
st=0
for c in unrel one oddids; do
  for opt in "" "-1" "-R -1" "-b 2000" "-1 -b 2000"; do
    "$F" $opt -o alone.o.fqz $c.fastq 2> /dev/null && "$F" -d alone.o.fqz 2> /dev/null | cmp -s - $c.fastq || st=1
  done
done
"$F" -o unrel.fqz unrel.fastq 2> /dev/null && "$F" -o one.fqz one.fastq 2> /dev/null
orderbytes() { tar xOf "$1" order.zst | zstd -dc | wc -c; }
[ "$(members unrel.fqz)" = "fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst " ] && [ "$(orderbytes unrel.fqz)" = 0 ] &&
  [ "$(orderbytes one.fqz)" = 0 ] && [ "$(orderbytes oddids.fqz)" = 104 ] && ! { tar tf unrel.fqz; tar tf one.fqz; tar tf oddids.fqz; tar tf misclean.fqz; } | grep -q orderup
ok $((st + $?)) "reads that merge with no other are stored in file order: their numbers are not stored at all (the order stream is empty); reads that all merge are all in it"
[ "$(orderbytes misclean.fqz)" -gt 1300 ] && [ "$(orderbytes misclean.fqz)" -lt 1600 ] && [ $(($(orderbytes misclean.fqz) % 4)) = 0 ]
ok $? "some reads alone, most merged: the order stream holds the merged reads only (of 400 reads)"
# A read that is alone is stored as it is in the file, and a contig is
# turned to the strand of most of its reads: reads of one strand are not
# flipped, though both strands were looked at.
[ "$(layout unrel.fqz)" = 1 ] && [ "$(layout one.fqz)" = 1 ] && [ "$(layout oddids.fqz)" = 1 ] && [ "$(layout misclean.fqz)" = 1 ] && [ "$(layout strands.fqz)" = 2 ]
ok $? "no read of one strand is stored flipped (reads alone, reads that merge); reads of both strands are"
# The order stream by hand: the 26 reads of oddids are in file order, so the
# first 20 of them, or none, in the order stream give the same order: the
# reads that the stream lacks are the rest, in rising order.
upfqz() { # upfqz <dir> <reads in order.zst> <archive>
  mkdir "$1" && (cd "$1" && tar xf ../oddids.fqz &&
    printf "$(awk -v m="$2" 'BEGIN { for (j = 0; j < m; j++) printf "\\%03o", j; for (j = 0; j < 3 * m; j++) printf "\\000" }')" | zstd -q -c > order.zst &&
    tar cf "../$3" fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw && listed "../$3")
}
upfqz up1 20 upnone.fqz
upfqz up2 0 upnone0.fqz
"$F" -d upnone.fqz 2> /dev/null | cmp -s - oddids.fastq && "$F" -d upnone0.fqz 2> /dev/null | cmp -s - oddids.fastq
ok $? "the last reads are the ones that the order stream lacks, in rising order (6 of 26, all 26)"
# Their numbers as a stream of their own (orderup) belong to a sorted part
# only: in an archive of one block it is no member.
mkdir up1u && (cd up1u && tar xf ../upnone.fqz && zraw '\024\001\001\001\001\001' orderup.zst &&
  tar cf ../uphand.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst orderup.zst blocks.raw && listed ../uphand.fqz)
rejects uphand.fqz "unknown member orderup.zst" "orderup in an archive of one block"
# The reads 6..25 in the order stream: the six that it lacks, 0..5, come
# last, so the IDs go round by six reads.
mkdir up1r && (cd up1r && tar xf ../oddids.fqz &&
  printf "$(awk 'BEGIN { for (j = 6; j < 26; j++) printf "\\%03o", j; for (j = 0; j < 60; j++) printf "\\000" }')" | zstd -q -c > order.zst &&
  tar cf ../uprest.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw && listed ../uprest.fqz)
"$F" -d uprest.fqz 2> /dev/null > uprest.fastq
cmp -s <(awk 'NR % 4 == 1' uprest.fastq) <(awk 'NR % 4 == 1' oddids.fastq) &&
  cmp -s <(awk 'NR % 4 == 2' uprest.fastq) <(awk 'NR % 4 == 2' oddids.fastq | awk '{ r[NR] = $0 } END { for (i = 21; i <= 26; i++) print r[i]; for (i = 1; i <= 20; i++) print r[i] }')
ok $? "the reads that the order stream lacks are the last ones of the layout (the first six reads of the file get the last six sequences)"
mkdir up1o && (cd up1o && tar xf ../oddids.fqz && printf '\000\001\002\000\000\000\000' | zstd -q -c > order.zst &&
  tar cf ../upodd.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw && listed ../upodd.fqz)
rejects upodd.fqz "does not match the number of reads" "an order stream that is not four bytes a read"
mkdir up1m && (cd up1m && tar xf ../oddids.fqz &&
  printf "$(awk 'BEGIN { for (j = 0; j < 27; j++) printf "\\%03o", j; for (j = 0; j < 81; j++) printf "\\000" }')" | zstd -q -c > order.zst &&
  tar cf ../upover.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw && listed ../upover.fqz)
rejects upover.fqz "does not match the number of reads" "an order stream with more reads than there are"
mkdir up1t && (cd up1t && tar xf ../oddids.fqz &&
  printf "$(awk 'BEGIN { for (j = 0; j < 20; j++) printf "\\%03o", j < 19 ? j : 3; for (j = 0; j < 60; j++) printf "\\000" }')" | zstd -q -c > order.zst &&
  tar cf ../uptwice.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw && listed ../uptwice.fqz)
rejects uptwice.fqz "not a valid read order" "an order stream that names a read twice"
# The numbers of the last reads of a sorted part: orderup.
"$F" -b 2000 -o unrel.sorted.fqz unrel.fastq 2> /dev/null && tar tf unrel.sorted.fqz | grep -q '^a00000/orderup.zst$'
ok $? "a sorted part has the numbers of its last reads as a stream (orderup)"
mkdir up9 && (cd up9 && tar xf ../unrel.sorted.fqz && zraw '\005\000' a00000/orderup.zst && tar cf ../upsorted.fqz ./* && listed ../upsorted.fqz)
rejects upsorted.fqz "rising read numbers is damaged" "orderup of a sorted part: a number twice"
mkdir up9c && (cd up9c && tar xf ../unrel.sorted.fqz && zraw '\005\200' a00000/orderup.zst && tar cf ../upsortedcut.fqz ./* && listed ../upsortedcut.fqz)
rejects upsortedcut.fqz "rising read numbers is damaged" "orderup of a sorted part: cut off"
mkdir up10 && (cd up10 && tar xf ../unrel.sorted.fqz && rm a00000/orderup.zst && tar cf ../upgone.fqz ./* && listed ../upgone.fqz)
rejects upgone.fqz "order stream of a sorted part does not match its reads" "a sorted part without its orderup"

# The contig coder. contigmx.raw: a version byte, the number of blocks, then
# for each block its lines, its text bytes, and more.
cmfqz() { # cmfqz <dir> <command that changes contigmx.raw> <archive>
  mkdir "$1" && (cd "$1" && tar xf ../misclean.fqz && eval "$2" && mv s contigmx.raw && tar cf "../$3" $(tar tf ../misclean.fqz) && listed "../$3")
}
cmfqz cm1 'n=$(($(stat -c %s contigmx.raw) * 3 / 4)); { head -c $n contigmx.raw; printf "\\$(printf %03o $(( ($(od -An -tu1 -j $n -N 1 contigmx.raw) + 1) % 256 )))"; tail -c +$((n + 2)) contigmx.raw; } > s' cmbyte.fqz
rejects cmbyte.fqz "contigmx.raw: contig stream" "a changed byte in the coded contigs"
cmfqz cm2 'head -c 30 contigmx.raw > s' cmcut.fqz; rejects cmcut.fqz "contigmx.raw: contig stream: ends too early" "coded contigs that are cut off"
cmfqz cm3 '{ printf "\004"; tail -c +2 contigmx.raw; } > s' cmv3.fqz; rejects cmv3.fqz "contigmx.raw: contig stream: unknown format version" "coded contigs of an unknown version"
cmfqz cm3b '{ printf "\002"; tail -c +2 contigmx.raw; } > s' cmv1.fqz; rejects cmv1.fqz "contigmx.raw: contig stream: unknown format version" "coded contigs of the version before (a place was found by 12 bases, not 14)"
[ "$(tar xOf misclean.fqz contigmx.raw | od -An -tu1 -N 1 | tr -d ' ')" = 3 ]
ok $? "coded contigs are version 3"
# -c: megabytes of contigs coded as one piece. The decoder takes whatever it
# finds: the number of pieces is in the stream (8 bytes after the version).
pieces() { tar xOf "$1" contigmx.raw | od -An -v -t u8 -j 1 -N 8 | tr -d ' '; }
awk 'BEGIN { srand(5); for (i = 0; i < 60000; i++) { s = ""; for (j = 0; j < 150; j++) s = s substr("ACGT", 1 + int(rand() * 4), 1); q = ""; for (j = 0; j < 150; j++) q = q "F"; printf "@p%d\n%s\n+\n%s\n", i, s, q } }' > pieces.fastq
"$F" -o pieces0.fqz pieces.fastq 2> /dev/null && "$F" -d pieces0.fqz 2> /dev/null | cmp -s - pieces.fastq && [ "$(pieces pieces0.fqz)" = 1 ] &&
  "$F" -c 8 -o pieces8.fqz pieces.fastq 2> /dev/null && "$F" -d pieces8.fqz 2> /dev/null | cmp -s - pieces.fastq && [ "$(pieces pieces8.fqz)" = 2 ] &&
  "$F" -c 256 -o pieces256.fqz pieces.fastq 2> /dev/null && "$F" -d pieces256.fqz 2> /dev/null | cmp -s - pieces.fastq &&
  "$F" -C 8 -o piecesC.fqz pieces.fastq 2> /dev/null && cmp -s pieces0.fqz piecesC.fqz
ok $? "-c: 9 MB of contigs are one piece by default and two with -c 8, and both come back; -C changes nothing for such reads"
# -C: the same for reads of single-cell cDNA (the mark is in 200 of the
# first reads), and there -c changes nothing.
awk 'BEGIN { srand(6); for (i = 0; i < 100000; i++) { s = i < 200 ? "AAGCAGTGGTATCAACGCAGAG" : ""; while (length(s) < 90) s = s substr("ACGT", 1 + int(rand() * 4), 1); q = ""; for (j = 0; j < 90; j++) q = q "F"; printf "@p%d\n%s\n+\n%s\n", i, s, q } }' > piecesc.fastq
"$F" -o piecesc0.fqz piecesc.fastq 2> piecesc0.err && "$F" -d piecesc0.fqz 2> /dev/null | cmp -s - piecesc.fastq && [ "$(pieces piecesc0.fqz)" = 1 ] &&
  grep -q "single-cell cDNA: the sequence is coded in pieces of 128 MB" piecesc0.err &&
  "$F" -C 8 -o piecesc8.fqz piecesc.fastq 2> piecesc8.err && "$F" -d piecesc8.fqz 2> /dev/null | cmp -s - piecesc.fastq && [ "$(pieces piecesc8.fqz)" = 2 ] &&
  grep -q "single-cell cDNA: the sequence is coded in pieces of 8 MB" piecesc8.err &&
  "$F" -c 8 -o piecesc88.fqz piecesc.fastq 2> /dev/null && cmp -s piecesc0.fqz piecesc88.fqz &&
  "$F" -K 15 -C 8 -o piecesck.fqz piecesc.fastq 2> /dev/null && "$F" -d piecesck.fqz 2> /dev/null | cmp -s - piecesc.fastq && [ "$(pieces piecesck.fqz)" = 2 ]
ok $? "-C: 9 MB of contigs of single-cell cDNA are one piece by default and two with -C 8, also with -K; -c changes nothing for them"
"$F" -c 24 -o x.fqz mis.fastq 2> err.txt; st=$?; [ $st = 1 ] && grep -q -- "-c must be 8, 16, 32, 64, 128 or 256" err.txt && [ ! -e x.fqz ] &&
  { "$F" -C 0 -o x.fqz mis.fastq 2> err.txt; [ $? = 1 ]; } && grep -q -- "-C must be 8, 16, 32, 64, 128 or 256" err.txt && [ ! -e x.fqz ] &&
  { "$F" -c 8 mis.fastq > /dev/null 2> err.txt; [ $? = 1 ]; } && grep -q -- "-c only applies when writing a .fqz archive" err.txt &&
  { "$F" -C 8 mis.fastq > /dev/null 2> err.txt; [ $? = 1 ]; } && grep -q -- "-C only applies when writing a .fqz archive" err.txt
ok $? "-c and -C take the sizes of the list only, and only for an archive"
cmfqz cm4 '{ head -c 17 contigmx.raw; printf "\000\000\000\000\000\000\004\000"; tail -c +26 contigmx.raw; } > s' cmhuge.fqz
rejects cmhuge.fqz "contigmx.raw: contig stream: damaged data" "coded contigs that claim to be 2^50 bytes of text"
cmfqz cm5 '{ head -c 9 contigmx.raw; printf "\000\000\000\000\000\000\004\000"; tail -c +18 contigmx.raw; } > s' cmlines.fqz
rejects cmlines.fqz "contigmx.raw: contig stream: damaged data" "coded contigs that claim to be 2^50 lines"
cmfqz cm7 '{ head -c 1 contigmx.raw; printf "\000\000\000\000\000\000\000\020"; tail -c +10 contigmx.raw; } > s' cmblocks.fqz
rejects cmblocks.fqz "contigmx.raw: contig stream: ends too early" "coded contigs that claim to be 2^60 blocks"
cmfqz cm8 '{ cat contigmx.raw; printf "x"; } > s' cmmore.fqz
rejects cmmore.fqz "contigmx.raw: contig stream: data after the last block" "coded contigs with a byte after the last block"
mkdir cm6 && (cd cm6 && tar xf ../oddids.fqz && awk 'NR == 2' ../oddids.fastq | zstd -q > contigs.zst && tar cf ../cmtwice.fqz ./* && listed ../cmtwice.fqz)
rejects cmtwice.fqz "unknown member contigs.zst" "contigs through zstd, as fqzip once wrote them, are no member"
"$F" -x -o gone_x.fqz plusname.fastq 2> /dev/null; [ $? = 1 ] && [ ! -e gone_x.fqz ]; ok $? "-x is no option"
# Single-cell cDNA gets its own k: reads of 75 to 120 bases of which at
# least 50 of the first 5,000 hold the end of the template-switch oligo.
# cdna <reads with it> <length>: 5,200 reads, the first of them with it.
cdna() { awk -v m="$1" -v len="$2" 'BEGIN { srand(11); for (i = 0; i < 5200; i++) { s = i < m ? "AAGCAGTGGTATCAACGCAGAG" : ""; while (length(s) < len) s = s substr("ACGT", 1 + int(rand() * 4), 1); q = ""; for (j = 0; j < len; j++) q = q "F"; printf "@c%d\n%s\n+\n%s\n", i, s, q } }'; }
cdna 50 90 > cdna50.fastq; cdna 49 90 > cdna49.fastq; cdna 200 150 > cdna150.fastq; cdna 200 60 > cdna60.fastq
"$F" -o cdna50.fqz cdna50.fastq 2> cdna50.err && "$F" -d cdna50.fqz 2> /dev/null | cmp -s - cdna50.fastq &&
  grep -q "k=27 chosen for reads of 90 bases of single-cell cDNA" cdna50.err &&
  "$F" -o cdna49.fqz cdna49.fastq 2> cdna49.err && "$F" -d cdna49.fqz 2> /dev/null | cmp -s - cdna49.fastq &&
  grep -q "k=15 chosen for reads of 90 bases (" cdna49.err
ok $? "reads of 90 bases get k=27 when 50 of the first 5,000 hold the mark of single-cell cDNA, and the k of their length (15) when 49 do"
"$F" -o cdna150.fqz cdna150.fastq 2> cdna150.err && grep -q "k=21 chosen for reads of 150 bases (" cdna150.err &&
  "$F" -o cdna60.fqz cdna60.fastq 2> cdna60.err && grep -q "k=13 chosen for reads of 60 bases (" cdna60.err &&
  "$F" -K 19 -o cdna19.fqz cdna50.fastq 2> cdna19.err && grep -q "k=19 chosen for reads of 90 bases of single-cell cDNA" cdna19.err && grep -q "^fqzip: k=19 " cdna19.err &&
  "$F" -d cdna19.fqz 2> /dev/null | cmp -s - cdna50.fastq &&
  "$F" -k 19 -o cdna19k.fqz cdna50.fastq 2> cdna19k.err && grep -q "k=27 chosen for reads of 90 bases of single-cell cDNA" cdna19k.err && cmp -s cdna19k.fqz cdna50.fqz &&
  "$F" -K 19 -o cdna49K.fqz cdna49.fastq 2> /dev/null && cmp -s cdna49K.fqz cdna49.fqz &&
  "$F" -k 19 -o cdna49k.fqz cdna49.fastq 2> cdna49k.err && grep -q "^fqzip: k=19 " cdna49k.err && "$F" -d cdna49k.fqz 2> /dev/null | cmp -s - cdna49.fastq
ok $? "the k of single-cell cDNA is for reads of 75 to 120 bases only; -K sets it and -k does not, and -K changes nothing for other reads"
# A file whose lines end with CR LF (the first line tells): the CR is not
# kept, and the archive is that of the same file with LF.
sed 's/$/\r/' mis.fastq > mis_dos.fastq
"$F" -o mis_dos.fqz mis_dos.fastq 2> mis_dos.err && grep -q "end with CR LF; the CR is not kept" mis_dos.err &&
  "$F" -d mis_dos.fqz 2> /dev/null | cmp -s - mis.fastq &&
  "$F" -o mis_unix.fqz mis.fastq 2> mis_unix.err && cmp -s mis_dos.fqz mis_unix.fqz && ! grep -q "CR LF" mis_unix.err &&
  { st=0; for b in $(seq 4000 4047); do "$F" -b $b -o mis_dos.b.fqz mis_dos.fastq 2> /dev/null && "$F" -d mis_dos.b.fqz 2> /dev/null | cmp -s - mis.fastq || st=1; done; [ $st = 0 ]; } &&
  gzip -c mis_dos.fastq | "$F" -b 5000 -f fqz 2> /dev/null | "$F" -d 2> /dev/null | cmp -s - mis.fastq &&
  "$F" -o mis_dos.plain mis_dos.fastq 2> /dev/null && ! grep -q $'\r' mis_dos.plain &&
  printf '@a\r\nACGT\r\n+\r\nIIII\r' > endcr.fastq && "$F" -o endcr.fqz endcr.fastq 2> /dev/null && [ "$("$F" -d endcr.fqz 2> /dev/null | tr -d '\n')" = "@aACGT+IIII" ]
ok $? "a file whose lines end with CR LF comes back with LF, from a file, from gzip on stdin and in blocks of 48 sizes (a CR apart from its LF); a note says so"
# -s: the reads are taken as single-cell cDNA, whatever they look like.
"$F" -s -o cdna49s.fqz cdna49.fastq 2> cdna49s.err && grep -q "k=27 chosen for reads of 90 bases taken as single-cell cDNA (-s)" cdna49s.err &&
  "$F" -d cdna49s.fqz 2> /dev/null | cmp -s - cdna49.fastq &&
  "$F" -s -o cdna50s.fqz cdna50.fastq 2> /dev/null && cmp -s cdna50s.fqz cdna50.fqz &&
  "$F" -s -K 19 -o cdna150s.fqz cdna150.fastq 2> cdna150s.err && grep -q "k=19 chosen for reads of 150 bases taken as single-cell cDNA (-s)" cdna150s.err &&
  "$F" -d cdna150s.fqz 2> /dev/null | cmp -s - cdna150.fastq &&
  "$F" -s -C 8 -o piecess.fqz pieces.fastq 2> /dev/null && "$F" -d piecess.fqz 2> /dev/null | cmp -s - pieces.fastq && [ "$(pieces piecess.fqz)" = 2 ] &&
  "$F" -s -o miss.fqz mis.fastq 2> /dev/null && "$F" -d miss.fqz 2> /dev/null | cmp -s - mis.fastq &&
  { "$F" -s mis.fastq > /dev/null 2> err.txt; [ $? = 1 ]; } && grep -q -- "-s only applies when writing a .fqz archive" err.txt
ok $? "-s: reads that are not recognized as single-cell cDNA are taken as such (-K and -C hold), and recognized ones are as without it"
for bad in 0 32; do "$F" -K $bad -o x.fqz mis.fastq 2> err.txt; [ $? = 1 ] && grep -q -- "-K must be between 1 and 31" err.txt && [ ! -e x.fqz ] || false; done
ok $? "-K takes 1 to 31 only"
# -v and --version: the name and the version, then the copyright and the
# licence, on stdout, and nothing is read
# or written; -h and --help: the options, with both of them.
v=$("$F" -v < /dev/null 2> err.txt); st=$?
[ $st = 0 ] && [ ! -s err.txt ] && echo "$v" | head -n 1 | grep -q -x 'fqzip [0-9][0-9]*\.[0-9][0-9]*\.[0-9][0-9]*' && [ "$("$F" --version < /dev/null)" = "$v" ] &&
  echo "$v" | sed -n 2p | grep -q '^Copyright (c) [0-9]* Daniel Nicorici' && echo "$v" | grep -q 'GNU General Public License, version 3 ' && echo "$v" | grep -q 'NO WARRANTY' &&
  [ "$("$F" -v -o gone_v.fqz plusname.fastq)" = "$v" ] && [ ! -e gone_v.fqz ]
ok $? "-v and --version show the name, the version, the copyright and the licence, and do nothing else"
"$F" -V < /dev/null > /dev/null 2> err.txt; [ $? = 1 ] && grep -q "unknown option -V" err.txt
ok $? "-V is not an option (the version is -v)"
[ "$("$F" -h)" = "$("$F" --help)" ] && "$F" -h | grep -q -- '^  -v ' && "$F" -h | grep -q -- '--version' && "$F" -h | grep -q -- '--help'
ok $? "-h and --help show the same options, -v and --version among them"

echo "=== bad input is rejected"
rejects crlf.fastq "not a valid .fqz" "a FASTQ given to -d"
tar cf nothing.fqz --files-from /dev/null; rejects nothing.fqz "stream is missing" "an archive with no streams"
head -c 700 plusname.fqz > trunc.fqz; rejects trunc.fqz "not a valid .fqz" "a truncated archive"
mkdir bad && (cd bad && tar xf ../oddids.fqz && printf 'xxxx' | zstd -q > order.zst && tar cf ../badorder.fqz ./* && listed ../badorder.fqz)
rejects badorder.fqz "order stream" "a damaged order stream"
mkdir bad2 && (cd bad2 && tar xf ../oddids.fqz && printf 'xxxx' | zstd -q > nametok.zst && tar cf ../badnames.fqz ./* && listed ../badnames.fqz)
rejects badnames.fqz "nametok.zst" "a damaged ID stream"
mkdir bad3 && (cd bad3 && tar xf ../manyq.fqz && printf 'IIII' | zstd -q > qualcat.zst && tar cf ../badqual.fqz ./* && listed ../badqual.fqz)
rejects badqual.fqz "qualities do not match the sequences" "joined qualities shorter than the sequences"
# One changed byte in the middle of the coded qualities.
mkdir bad4 && (cd bad4 && tar xf ../oddids.fqz && n=$(($(stat -c %s qualcm.raw) - 12)) &&
  { head -c $n qualcm.raw; printf 'Z'; tail -c 11 qualcm.raw; } > q && mv q qualcm.raw && tar cf ../badqual2.fqz ./* && listed ../badqual2.fqz)
rejects badqual2.fqz "quality stream" "a damaged quality stream"
mkdir bad6 && (cd bad6 && tar xf ../oddids.fqz && printf 'xxxx' | zstd -q > seqpos.zst && tar cf ../badseqpos.fqz ./* && listed ../badseqpos.fqz)
rejects badseqpos.fqz "sequence layout" "a damaged sequence layout"
mkdir bad7 && (cd bad7 && tar xf ../oddids.fqz && rm seqpos.zst && tar cf ../noseqpos.fqz ./* && listed ../noseqpos.fqz)
rejects noseqpos.fqz "seqpos stream is missing" "contigs without the sequence layout"
mkdir bad8 && (cd bad8 && tar xf ../oddids.fqz && tar xf ../crlf.fqz seq.zst && tar cf ../twoseq.fqz ./* && listed ../twoseq.fqz)
rejects twoseq.fqz "sequences are stored more than once" "sequences stored twice"
mkdir bad9 && (cd bad9 && tar xf ../oddids.i.fqz && printf '\002' > namenum.raw && tar cf ../badnamenum.fqz ./* && listed ../badnamenum.fqz)
rejects badnamenum.fqz "namenum.raw" "numbered IDs of an unknown version"
mkdir bad10 && (cd bad10 && tar xf ../oddids.i.fqz && tar xf ../oddids.fqz nametok.zst && tar cf ../twoids.fqz ./* && listed ../twoids.fqz)
rejects twoids.fqz "IDs are stored more than once" "IDs stored and numbered at once"
"$F" -d -i oddids.fqz -o x 2> /dev/null; [ $? = 1 ]; ok $? "-i with -d"
mkdir blk && (cd blk && tar xf ../blocks.fqz &&
  tar cf ../noend.fqz a0* b0* && tar cf ../lost.fqz a0* b00000 b00002 blocks.raw && tar cf ../swapped.fqz a0* b00001 b00000 b00002 blocks.raw &&
  tar cf ../short.fqz fqzip a0* b00000 b00001 blocks.raw && listed ../short.fqz && tar cf ../after.fqz a0* b0* blocks.raw b00000/qualcm.raw &&
  cp blocks.raw ../blocks.raw.good && printf '\003\003\006' > blocks.raw && tar cf ../endv3.fqz a0* b0* blocks.raw &&
  printf '\002\003' > blocks.raw && tar cf ../endcut.fqz a0* b0* blocks.raw && cp ../blocks.raw.good blocks.raw &&
  mkdir c00000 && cp b00000/* c00000/ && tar cf ../odddir.fqz c00000 &&
  rm b00001/qualcm.raw && tar cf ../blknoqual.fqz a0* b0* blocks.raw && listed ../blknoqual.fqz)
mkdir blk2 && (cd blk2 && tar xf ../blocks.fqz && tar xf ../oddids.fqz &&
  tar cf ../mixed.fqz a0* b00000 order.zst blocks.raw)
rejects noend.fqz "cut short" "blocks: the last member is missing"
rejects lost.fqz "out of order" "blocks: one is missing"
rejects swapped.fqz "out of order" "blocks: two are swapped"
rejects short.fqz "does not hold the blocks" "blocks: the last ones are missing"
rejects after.fqz "after the end of the archive" "blocks: a member after the end"
rejects endv3.fqz "blocks.raw: unknown format version" "blocks: end member of an unknown version"
rejects endcut.fqz "blocks.raw is damaged" "blocks: damaged end member"
rejects odddir.fqz "unknown member" "blocks: a directory that is not a block"
rejects blknoqual.fqz "qualcm stream is missing" "blocks: a damaged second block (and the output of the first is removed)"
rejects mixed.fqz "out of order" "blocks mixed with members outside blocks"
# An archive of one block ends with blocks.raw too. The streams that are not
# needed are left out, so an archive cut off where a member starts (still a
# valid tar file) would otherwise look whole: without order.zst the reads
# came back under the wrong IDs, without letters.zst with A for N.
# cuts <archive> <input>: cut off before each member it is refused and leaves
# no output; whole, but for the empty blocks that end a tar file, it is read.
cuts() {
  local off=0 st=0 size name last
  while read -r size name; do
    last=$name
    if [ $off -gt 0 ]; then
      head -c $off "$1" > cut.fqz; rm -f x
      "$F" -d cut.fqz -o x 2> err.txt; [ $? = 1 ] && grep -q "cut short" err.txt && [ ! -e x ] || st=1
      "$F" -d cut.fqz > x.out 2> /dev/null; [ $? = 1 ] && [ ! -s x.out ] || st=1
    fi
    off=$((off + 512 + (size + 511) / 512 * 512))
  done < <(tar tvf "$1" | awk '{print $3, $NF}')
  [ "$last" = blocks.raw ] && head -c $off "$1" | "$F" -d 2> /dev/null | cmp -s - <(norm "$2") || st=1
  return $st
}
st=0
# With order.zst; letters.zst; plus.zst; short reads.
for t in oddids adapt17 plusname tags adapt; do
  "$F" -o one_$t.fqz $t.fastq 2> /dev/null && cuts one_$t.fqz $t.fastq || { st=1; echo "  $t: a cut-off archive is read"; }
done
"$F" -o one_nlower.fqz nlower.fastq 2> /dev/null && tar tf one_adapt17.fqz | grep -q '^letters.zst$' && tar tf one_plusname.fqz | grep -q '^plus.zst$' && tar tf one_oddids.fqz | grep -q '^order.zst$' || st=1
ok $st "an archive of one block cut off before any of its members is refused, and nothing is written"
"$F" -o empty.fqz /dev/null 2> /dev/null && [ "$(tar tf empty.fqz | tail -n 1)" = blocks.raw ] && [ "$("$F" -d empty.fqz 2> /dev/null | wc -c)" = 0 ]
ok $? "an archive of no reads has the end member too"
mkdir one1 && (cd one1 && tar xf ../one_nlower.fqz && tar cf ../onenoend.fqz $(tar tf ../one_nlower.fqz | grep -v '^blocks.raw$') &&
  tar cf ../onerepacked.fqz ./* && tar cf ../onetwice.fqz ./* blocks.raw &&
  printf '\002\001\003' > blocks.raw && tar cf ../onereads.fqz ./* && listed ../onereads.fqz && printf '\002\002\002' > blocks.raw && tar cf ../oneblocks.fqz ./* && listed ../oneblocks.fqz)
rejects onenoend.fqz "cut short" "one block: the end member is missing"
"$F" -d onerepacked.fqz 2> /dev/null | cmp -s - nlower.fastq; ok $? "one block: packed again with tar, the end member may come first"
rejects onetwice.fqz "after the end of the archive" "one block: two end members"
rejects onereads.fqz "does not hold the blocks" "one block: an end member that counts other reads"
rejects oneblocks.fqz "does not hold the blocks" "one block: an end member that counts more blocks"
[ "$(endraw 2 /dev/stdout | od -An -c | tr -d ' ')" = '002001002' ] && [ "$(endraw 300 /dev/stdout | od -An -b | tr -d ' ')" = '002001254002' ] &&
  ended one_nlower.fqz 9 onekept.fqz && cmp -s onekept.fqz one_nlower.fqz && ended onenoend.fqz 2 oneended.fqz && "$F" -d oneended.fqz 2> /dev/null | cmp -s - nlower.fastq
ok $? "the end member made by hand for the tests is the one fqzip writes"
# The end member names every other member, so that a member taken out of the
# middle of an archive is noticed like one cut off at the end: a stream that
# is not there looks like one that was not needed (the letters, the order).
# taken <archive> <output of the whole archive>: without any one of its
# members but the last it is refused, nothing is written, and whole it reads.
taken() {
  local st=0 m n=0
  for m in $(tar tf "$1" | grep -v -e '/$' -e '^blocks.raw$'); do
    rm -rf taken.d x && mkdir taken.d && tar xf "$1" -C taken.d && tar cf taken.fqz -C taken.d $(tar tf "$1" | grep -v -e '/$' | grep -v -x "$m")
    "$F" -d taken.fqz -o x 2> err.txt; [ $? = 1 ] && grep -q "${4:-does not hold the members that its last member names: $m is missing}" err.txt && [ ! -e x ] || { st=1; echo "  not refused: $1 without $m"; }
    "$F" -d taken.fqz > x.out 2> /dev/null; [ $? = 1 ] || st=1
    n=$((n + 1))
  done
  "$F" -d "$1" 2> /dev/null | cmp -s - "$2" && [ $n -ge "$3" ] && return $st
  return 1
}
st=0
taken mis.fqz mis.fastq 7 && [ ! -s x.out ] || st=1
taken one_adapt17.fqz <(norm adapt17.fastq) 6 && [ ! -s x.out ] || st=1
taken one_plusname.fqz <(norm plusname.fastq) 5 && [ ! -s x.out ] || st=1
ok $st "an archive of one block without any one of its members is refused, and nothing is written"
# With blocks, a block is decoded when the next one starts: a member taken
# out of an earlier block or of a sorted part is missed there, one of the
# last block by the names.
taken blocks.fqz oddids.fastq 20 "not a valid .fqz"; st=$?
m=$(tar tf blocks.fqz | grep '^b.*/qualcm.raw$' | tail -n 1)
rm -rf taken.d && mkdir taken.d && tar xf blocks.fqz -C taken.d && tar cf takenlast.fqz -C taken.d $(tar tf blocks.fqz | grep -v -x "$m")
ok $st "an archive of blocks without any one member of a sorted part or of a block is refused, and the output is removed"
rejects takenlast.fqz "does not hold the members that its last member names: $m is missing" "blocks: a member taken out of the last block"
# endnames <archive>: what its end member holds after the version and the two numbers.
endnames() { tar xOf "$1" blocks.raw > end.raw && tail -c +$(($(endhead end.raw | wc -c) + 1)) end.raw | tr '\n' ' '; }
[ "$(endnames mis.fqz)" = "$(members mis.fqz)" ] && endraw $(($(wc -l < mis.fastq) / 4)) /dev/stdout | cmp -s - <(endhead end.raw) &&
  [ "$(endnames blocks.fqz)" = "$(tar tf blocks.fqz | grep -v -e '/$' -e '^blocks.raw$' | tr '\n' ' ')" ] && [ "$(od -An -tu1 -N 1 end.raw | tr -d ' ')" = 2 ]
ok $? "the end member: version 2, the blocks, the reads, then the name of every other member and a newline"
mkdir end1 && (cd end1 && tar xf ../oddids.fqz && cp blocks.raw good &&
  tar xf ../plusname.fqz plus.zst && tar cf ../endmore.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst plus.zst blocks.raw &&
  tar cf ../endtwice.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst order.zst blocks.raw &&
  printf '\001\001\032' > blocks.raw && tar cf ../endv1.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw &&
  endhead good > blocks.raw && tar cf ../endbare.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw &&
  head -c -1 good > blocks.raw && tar cf ../endnonl.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw &&
  { cat good; printf '\n'; } > blocks.raw && tar cf ../endempty.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw &&
  { endhead good; tail -c +$(($(endhead good | wc -c) + 1)) good | tac; } > blocks.raw && tar cf ../endorder.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw)
rejects endmore.fqz "last member names: plus.zst is not one of the members" "a member that the end member does not name"
rejects endtwice.fqz "last member names: order.zst is there more than once" "a member twice"
rejects endv1.fqz "blocks.raw: unknown format version" "the end member of the version before, without the names, is refused"
rejects endbare.fqz "last member names: contigmx.raw is not one of the members" "an end member that names no member"
rejects endnonl.fqz "blocks.raw is damaged" "an end member whose last name does not end"
rejects endempty.fqz "blocks.raw is damaged" "an end member with an empty name"
"$F" -d endorder.fqz 2> /dev/null | cmp -s - oddids.fastq; ok $? "the names of the end member may be in any order"
# The ID stream says how many lines it holds, and a line without a token
# takes no byte of it but the count of its tokens: that count is always
# stored, a byte a line. Without it (width 0), 13 bytes asked for ten billion
# empty lines.
mkdir end2 && (cd end2 && tar xf ../oddids.fqz && zraw '\001\200\310\257\240\045\200\310\257\240\045\000\000' nametok.zst && tar cf ../idbomb.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw)
(ulimit -v 3000000; rm -f x; "$F" -d idbomb.fqz -o x 2> err.txt; [ $? = 1 ] && grep -q "the lines have no token counts" err.txt && [ ! -e x ])
ok $? "an ID stream of 13 bytes that claims ten billion empty lines is refused, without the memory for them"
printf '@\nACGT\n+\nIIII\n@\nTTGA\n+\nIIII\n@\nGGCA\n+\nIII#\n' > noids.fastq
"$F" -o noids.fqz noids.fastq 2> /dev/null && "$F" -d noids.fqz 2> /dev/null | cmp -s - noids.fastq && [ "$(tar xOf noids.fqz nametok.zst | zstd -dc | od -An -tu1 | tr -s ' ')" = " 1 3 3 1 0 0 0 0" ]
ok $? "reads without IDs: the count of tokens is stored for each (three zeros), and they come back"
# A number too large for the option is refused, not taken for a small one.
st=0
refused() { rm -f x.out; "$F" "$@" -o x.out oddids.fastq 2> err.txt; [ $? = 1 ] && grep -q -- "$want" err.txt && [ ! -e x.out ] || { st=1; echo "  not refused: $*"; }; }
want="-l must be between 1 and 19"; refused -f fqz -l 4294967297; refused -f fqz -l 18446744073709551615; refused -f fqz -l 20; refused -f fqz -l 0
want="-l must be between 1 and 9"; refused -f gz -l 4294967297; refused -f gz -l 10
want="-t must be at most 1024"; refused -f fqz -t 4294967297; refused -f fqz -t 1025
want="-l needs a number"; refused -f fqz -l 18446744073709551616
"$F" -f fqz -l 19 -t 1024 -o x.out oddids.fastq 2> /dev/null && "$F" -d x.out 2> /dev/null | cmp -s - oddids.fastq || st=1
ok $st "-l and -t: a number beyond the range is refused, also one beyond 32 bits (it was taken for its low bits)"
mkdir bad11 && (cd bad11 && tar xf ../oddids.fqz && printf 'fqzip archive format 2\n' > fqzip && tar cf ../newformat.fqz fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst)
rejects newformat.fqz "unknown archive format version" "an archive of a later format version"
mkdir bad12 && (cd bad12 && tar xf ../oddids.fqz && tar cf ../nomagic.fqz nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst blocks.raw && listed ../nomagic.fqz)
rejects nomagic.fqz "the archive has no fqzip member" "an archive without the fqzip member is refused"
mkdir bad5 && (cd bad5 && tar xf ../oddids.fqz && tar xf ../manyq.fqz qualcat.zst && tar cf ../twoqual.fqz ./* && listed ../twoqual.fqz)
rejects twoqual.fqz "qualities are stored more than once" "qualities stored twice"
# One changed byte in the middle of the coded short reads.
mkdir bad13 && (cd bad13 && tar xf ../tags.fqz && n=$(($(stat -c %s seqcm.raw) / 2)) &&
  { head -c $n seqcm.raw; printf 'Z'; tail -c +$((n + 2)) seqcm.raw; } > s && ! cmp -s s seqcm.raw && mv s seqcm.raw && tar cf ../badseqcm.fqz ./* && listed ../badseqcm.fqz)
rejects badseqcm.fqz "short-read stream" "a damaged short-read stream"
mkdir bad14 && (cd bad14 && tar xf ../tags.fqz && head -c 200 seqcm.raw > s && mv s seqcm.raw && tar cf ../cutseqcm.fqz ./* && listed ../cutseqcm.fqz)
rejects cutseqcm.fqz "short-read stream" "a short-read stream cut short"
mkdir bad15 && (cd bad15 && tar xf ../tags.fqz && { printf '\003'; tail -c +2 seqcm.raw; } > s && mv s seqcm.raw && tar cf ../seqcmv3.fqz ./* && listed ../seqcmv3.fqz)
rejects seqcmv3.fqz "short-read stream: unknown format version" "a short-read stream of an unknown version"
# The same for the qualities, and for an order of decisions that is none
# (two qualities, one decision each: two decisions for the first fit no tree).
mkdir bad15q && (cd bad15q && tar xf ../oddids.fqz && { printf '\006'; tail -c +2 qualcm.raw; } > s && mv s qualcm.raw && tar cf ../qualcmv5.fqz ./* && listed ../qualcmv5.fqz)
rejects qualcmv5.fqz "quality stream: unknown format version" "a quality stream of an unknown version"
# Version 5: after the qualities and their decisions, where the places 1 to
# 15 of a read start (two bytes each, the low one first), then the step in which the jumps of a read are told
# apart (a power of two). Reads of 80 qualities, all the same (one quality,
# no decision): no places fit them better than those of the rule (the first
# position, narrow places, then ten equal parts); the step for reads of 32
# qualities or more with few distinct ones is 2^2.
[ "$(tar xOf unrel.fqz qualcm.raw | od -An -v -tu1 -N 35 | tr -s ' \n' ' ')" = " 5 1 73 0 1 0 2 0 3 0 5 0 8 0 12 0 18 0 25 0 32 0 39 0 46 0 52 0 59 0 66 0 73 0 2 " ]
ok $? "the quality stream is version 5 and says where the places of a read start (reads of 80: 1 2 3 5 8 12 18 ... 73) and the step of the jumps (2)"
# The step: another one gives other qualities, and the checksum says so; one
# above 15 is refused. (Tried on the reads below, whose qualities are random:
# qualities that repeat exactly come out right with any step.)
qstep() { # qstep <dir> <byte> <archive>
  mkdir "$1" && (cd "$1" && tar xf ../qfit.fqz && k=$(od -An -t u1 -j 1 -N 1 qualcm.raw | tr -d ' ') &&
    { head -c $((32 + 2 * k)) qualcm.raw; printf "$2"; tail -c +$((34 + 2 * k)) qualcm.raw; } > s &&
    [ "$(stat -c %s s)" = "$(stat -c %s qualcm.raw)" ] && ! cmp -s s qualcm.raw && mv s qualcm.raw && tar cf "../$3" ./* && listed "../$3")
}
# Reads whose qualities change at a position that the rule does not know (30
# of 60, the rule has 26 and 31): the places are fitted to them.
awk 'BEGIN { srand(7); for (i = 0; i < 3000; i++) { q = ""; for (j = 0; j < 60; j++) q = q substr(j < 30 ? "FFFFFFFG" : "#$%", 1 + int(rand() * (j < 30 ? 8 : 3)), 1); printf "@r%d\n%s\n+\n%s\n", i, substr("ACGTTGCAAGCTTGACCATGGATCCGTAAGCTAGCTAGGATCCATGGTCAAGCTTGCAACGTACGT", 1, 60), q } }' > qfit.fastq
"$F" -o qfit.fqz qfit.fastq 2> /dev/null && "$F" -d qfit.fqz 2> /dev/null | cmp -s - qfit.fastq &&
  tar xOf qfit.fqz qualcm.raw | od -An -v -tu1 -j 12 -N 30 | tr -s ' \n' ' ' | grep -q ' 30 ' && ! tar xOf qfit.fqz qualcm.raw | od -An -v -tu1 -j 12 -N 30 | tr -s ' \n' ' ' | grep -q ' 26 '
ok $? "the places are fitted to the reads where that codes them smaller: a place starts where the qualities change (position 30 of 60)"
qstep bad15s '\000' qualcmstep.fqz; rejects qualcmstep.fqz "quality stream: checksum does not match" "a quality stream with another step of the jumps than it was coded with"
qstep bad15u '\020' qualcmstep16.fqz; rejects qualcmstep16.fqz "quality stream: bad step of the jumps" "a quality stream with a step of the jumps above 2^15"
# Any places are taken: with those of the versions before (16 positions
# each) in the header the qualities come out wrong, and the checksum says so.
mkdir bad15p && (cd bad15p && tar xf ../oddids.fqz && k=$(od -An -t u1 -j 1 -N 1 qualcm.raw | tr -d ' ') &&
  { head -c $((2 + 2 * k)) qualcm.raw; printf '\020\000\040\000\060\000\100\000\120\000\140\000\160\000\200\000\220\000\240\000\260\000\300\000\320\000\340\000\360\000'; tail -c +$((33 + 2 * k)) qualcm.raw; } > s &&
  [ "$(stat -c %s s)" = "$(stat -c %s qualcm.raw)" ] && ! cmp -s s qualcm.raw && mv s qualcm.raw && tar cf ../qualcmplaces.fqz ./* && listed ../qualcmplaces.fqz)
rejects qualcmplaces.fqz "quality stream: checksum does not match" "a quality stream with other places than it was coded with"
mkdir bad15t && (cd bad15t && tar xf ../oddids.fqz && k=$(od -An -t u1 -j 1 -N 1 qualcm.raw | tr -d ' ') &&
  { head -c $((2 + k)) qualcm.raw; printf '\002'; tail -c +$((4 + k)) qualcm.raw; } > s && ! cmp -s s qualcm.raw && mv s qualcm.raw && tar cf ../qualcmtree.fqz ./* && listed ../qualcmtree.fqz)
rejects qualcmtree.fqz "quality stream" "a quality stream with an order of decisions that fits no tree"
mkdir bad16 && (cd bad16 && tar xf ../tags.fqz && tar xf ../oddids.fqz contigmx.raw seqpos.zst && tar cf ../seqcmtwice.fqz ./* && listed ../seqcmtwice.fqz)
rejects seqcmtwice.fqz "sequences are stored more than once" "short reads stored together with contigs"
mkdir bad17 && (cd bad17 && tar xf ../tags.fqz && tar xf ../crlf.fqz seq.zst && tar cf ../seqcmlines.fqz ./* && listed ../seqcmlines.fqz)
rejects seqcmlines.fqz "sequences are stored more than once" "short reads stored together with sequence lines"
# One changed byte in the middle of what was cut off the reads.
mkdir bad18 && (cd bad18 && tar xf ../adapt.fqz && n=$(($(stat -c %s tailcm.raw) / 2)) &&
  { head -c $n tailcm.raw; printf 'Z'; tail -c +$((n + 2)) tailcm.raw; } > s && ! cmp -s s tailcm.raw && mv s tailcm.raw && tar cf ../badtail.fqz ./* && listed ../badtail.fqz)
rejects badtail.fqz "tailcm: short-read stream" "a damaged stream of cut-off read ends"
mkdir bad19 && (cd bad19 && tar xf ../adapt.fqz && rm tailcm.raw && tar cf ../notail.fqz ./* && listed ../notail.fqz)
rejects notail.fqz "too few tails" "reads marked as cut, but nothing that was cut off"
mkdir bad20 && (cd bad20 && tar xf ../oddids.fqz && tar xf ../adapt.fqz tailcm.raw && tar cf ../tailextra.fqz ./* && listed ../tailextra.fqz)
rejects tailextra.fqz "tails left over" "cut-off read ends that no read is marked for"
mkdir bad21 && (cd bad21 && tar xf ../crlf_long.fqz && tar xf ../adapt.fqz tailcm.raw && tar cf ../taillines.fqz ./* && listed ../taillines.fqz)
rejects taillines.fqz "there are no contigs" "cut-off read ends together with sequence lines"
# tail.zst: what was cut off as lines, as it is written when it holds many
# different letters.
mkdir bad22 && (cd bad22 && tar xf ../tags.fqz && printf 'ACGT\n' | zstd -q -c > tail.zst && tar cf ../tailshort.fqz ./* && listed ../tailshort.fqz)
rejects tailshort.fqz "there are no contigs" "cut-off read ends together with short reads"
mkdir bad23 && (cd bad23 && tar xf ../adapt.fqz && printf 'ACGT\n' | zstd -q -c > tail.zst && tar cf ../tailtwice.fqz ./* && listed ../tailtwice.fqz)
rejects tailtwice.fqz "cut off the reads is stored more than once" "cut-off read ends stored twice"
# The mismatch stream.
badmis() { # badmis <dir> <bytes of the stream> <archive>
  mkdir "$1" && (cd "$1" && tar xf ../mis.fqz && zraw "$2" mismatch.zst && tar cf "../$3" fqzip nametok.zst contigmx.raw seqpos.zst mismatch.zst qualcm.raw order.zst blocks.raw && listed "../$3")
}
badmis bad35 '\002\000\000\000\000' misv2.fqz
rejects misv2.fqz "mismatches: unknown format version" "a mismatch stream of an unknown version"
badmis bad36 '\001\001\001\000\001\000' miscut.fqz
rejects miscut.fqz "mismatches: the stream is damaged" "a mismatch stream that is cut off"
badmis bad37 '\001\001\003\377\377\003\001\000\001A' misread.fqz
rejects misread.fqz "mismatches: one is for a read that is not there" "a mismatch for a read beyond the last"
badmis bad38 '\001\001\001\000\001\074\001A' misat.fqz
rejects misat.fqz "mismatches: one lies outside its read" "a mismatch beyond the end of its read"
badmis bad39 '\001\001\001\000\001\005\001\n' misnl.fqz
rejects misnl.fqz "mismatches: a base cannot be a line end" "a mismatch that would put a line end into a read"
mkdir bad40 && (cd bad40 && tar xf ../mis.fqz && : > mismatch.raw && tar cf ../misempty.fqz fqzip nametok.zst contigmx.raw seqpos.zst mismatch.raw qualcm.raw order.zst blocks.raw && listed ../misempty.fqz)
rejects misempty.fqz "mismatch.raw is empty" "an empty mismatch stream"
mkdir bad41 && (cd bad41 && tar xf ../tags.fqz && tar xf ../mis.fqz mismatch.zst && tar cf ../misnocontigs.fqz ./* && listed ../misnocontigs.fqz)
rejects misnocontigs.fqz "there are no contigs" "mismatches in an archive without contigs"
# A stream made by hand is taken as it is: one base of one read becomes N.
mkdir bad42 && (cd bad42 && tar xf ../misclean.fqz && zraw '\001\001\001\007\001\005\001N' mismatch.zst &&
  tar cf ../mishand.fqz fqzip nametok.zst contigmx.raw seqpos.zst mismatch.zst qualcm.raw order.zst blocks.raw && listed ../mishand.fqz)
"$F" -d mishand.fqz 2> /dev/null > mishand.fastq
[ "$(diff mishand.fastq misclean.fastq | grep -c '^<')" = 1 ] && [ "$(diff mishand.fastq misclean.fastq | sed -n 's/^< //p' | cut -c6)" = N ] &&
  [ "$(tr -cd N < mishand.fastq | wc -c)" = 1 ]
ok $? "the decoder takes any mismatch stream: one made by hand changes one base of one read"
# Two in the same read (the second has 0 as its read number step), and one
# in the read after it.
mkdir bad43 && (cd bad43 && tar xf ../misclean.fqz && zraw '\001\003\003\007\000\001\003\005\011\002\003NNN' mismatch.zst &&
  tar cf ../mishand2.fqz fqzip nametok.zst contigmx.raw seqpos.zst mismatch.zst qualcm.raw order.zst blocks.raw && listed ../mishand2.fqz)
"$F" -d mishand2.fqz 2> /dev/null > mishand2.fastq
[ "$(diff mishand2.fastq misclean.fastq | grep -c '^<')" = 2 ] && [ "$(tr -cd N < mishand2.fastq | wc -c)" = 3 ] &&
  [ "$(diff mishand2.fastq misclean.fastq | sed -n 's/^< //p' | grep -c '^.....N...N')" = 1 ]
ok $? "two mismatches in one read: both bases are changed"
mkdir bad44 && (cd bad44 && tar xf ../misclean.fqz && zraw '\001\002\002\007\000\002\011\005\002NN' mismatch.zst &&
  tar cf ../misorder.fqz fqzip nametok.zst contigmx.raw seqpos.zst mismatch.zst qualcm.raw order.zst blocks.raw && listed ../misorder.fqz)
rejects misorder.fqz "mismatches: those of a read are not in order" "two mismatches of a read in the wrong order"
mkdir bad45 && (cd bad45 && tar xf ../misclean.fqz && zraw '\001\002\002\007\000\002\005\005\002NN' mismatch.zst &&
  tar cf ../missame.fqz fqzip nametok.zst contigmx.raw seqpos.zst mismatch.zst qualcm.raw order.zst blocks.raw && listed ../missame.fqz)
rejects missame.fqz "mismatches: those of a read are not in order" "two mismatches at the same place of a read"
# Archives with sorted parts.
unpack() { mkdir "$1" && (cd "$1" && tar xf ../adapt.sorted.fqz); }
repack() { (cd "$1" && tar cf "../$2" ./* && listed "../$2"); }
unpack bad24 && rm -r bad24/a00001 && repack bad24 sortedgap.fqz
rejects sortedgap.fqz "sorted parts are out of order" "a missing sorted part"
unpack bad25 && last=$(ls -d bad25/a* | tail -n 1) && rm -r "$last" && repack bad25 sortedshort.fqz
rejects sortedshort.fqz "do not hold every read once" "the last sorted part missing"
unpack bad26 && rm -r bad26/a* && repack bad26 nosorted.fqz
rejects nosorted.fqz "in sorted parts, which the archive does not have" "blocks without the sorted parts they need"
unpack bad27 && cp -r bad27/a00000 bad27/c00000 && (cd bad27 && tar cf ../sortedlate.fqz fqzip a* c00000 b* blocks.raw)
rejects sortedlate.fqz "unknown member" "a part under another name"
unpack bad28 && (cd bad28 && tar cf ../sortedafter.fqz fqzip b00000 a* b0000[1-9] b0001* blocks.raw)
rejects sortedafter.fqz "the sorted parts come before the blocks" "a sorted part after a block"
unpack bad29 && (cd bad29 && tar xf ../oddids.fqz contigmx.raw seqpos.zst order.zst && mv contigmx.raw seqpos.zst order.zst b00000/) && repack bad29 sortedtwice.fqz
rejects sortedtwice.fqz "sequences are stored more than once" "a block with sequences of its own and in the sorted parts"
unpack bad30 && printf '\001\003' > bad30/b00000/sorted.raw && repack bad30 sortedcount.fqz
rejects sortedcount.fqz "reads than there are sequences" "a block that counts its reads wrongly"
unpack bad31 && printf '\002\003' > bad31/b00000/sorted.raw && repack bad31 sortedv2.fqz
rejects sortedv2.fqz "sorted.raw: unknown format version" "a block marker of an unknown version"
unpack bad32 && (cd bad32 && tar xf ../oddids.fqz order.zst && mv order.zst a00000/) && repack bad32 sortedorder.fqz
rejects sortedorder.fqz "order stream of a sorted part does not match" "a sorted part with the order of other reads"
unpack bad33 && (cd bad33 && tar xf ../oddids.fqz qualcm.raw && mv qualcm.raw a00000/) && repack bad33 sortedextra.fqz
rejects sortedextra.fqz "does not belong in a sorted part" "a sorted part with a stream that has no place there"
unpack bad34 && cp bad34/a00000/order.zst bad34/a00001/order.zst 2> /dev/null && repack bad34 sorteddup.fqz
rejects sorteddup.fqz "sorted part" "sorted parts that name the same reads twice"
"$F" -R -o x.fastq plusname.fastq 2> /dev/null; [ $? = 1 ]; ok $? "-R without .fqz output"
"$F" -R -o x.fastq.gz plusname.fastq 2> /dev/null; [ $? = 1 ]; ok $? "-R with .gz output"
"$F" -r -o x.fastq plusname.fastq 2> /dev/null; [ $? = 1 ]; ok $? "-r without .fqz output"
"$F" -r -R -o x.fqz plusname.fastq 2> /dev/null; [ $? = 1 ]; ok $? "-r together with -R"
"$F" -1 -o x.fastq plusname.fastq 2> /dev/null; [ $? = 1 ]; ok $? "-1 without .fqz output"
"$F" -1 -d plusname.fqz > /dev/null 2>&1; [ $? = 1 ]; ok $? "-1 with -d"
"$F" -2 -o x.fastq plusname.fastq 2> /dev/null; [ $? = 1 ]; ok $? "-2 without .fqz output"
"$F" -2 -d plusname.fqz > /dev/null 2>&1; [ $? = 1 ]; ok $? "-2 with -d"
"$F" -1 -2 -o x12.fqz plusname.fastq 2> /dev/null; [ $? = 1 ] && [ ! -e x12.fqz ]; ok $? "-1 together with -2"
"$F" -2 -o tiled.d2.fqz tiled.fastq 2> /dev/null && "$F" -o tiled.d.fqz tiled.fastq 2> /dev/null && cmp -s tiled.d2.fqz tiled.d.fqz
ok $? "-2 is the default: the same archive with and without it"
printf '@r1\nACGT\n+\nIII\n' | "$F" > /dev/null 2>&1; [ $? = 1 ]; ok $? "sequence and quality of different lengths"
"$F" -o y.fqz plusname.fqz 2> /dev/null; [ $? = 1 ]; ok $? "a .fqz given as input without -d"

echo "=== streams that are written for unusual input, put together by hand"
# Sequences and qualities as lines, with an order stream.
tar xf plusname.fqz fqzip
awk 'NR%4==2' plusname.plain | zstd -q > seq.zst
awk 'NR%4==3' plusname.plain | zstd -q > plus.zst
printf "$(awk 'NR == FNR { if (FNR % 4 == 1) at[$0] = n++; next } FNR % 4 == 1 { o[m++] = at[$0] }
  END { for (p = 0; p < 4; p++) for (j = 0; j < m; j++) printf "\\%03o", int(o[j] / 256 ^ p) % 256 }' plusname.fastq plusname.plain)" | zstd -q > order.zst
mkdir v3 && (cd v3 && cp ../seq.zst ../plus.zst ../order.zst . &&
  tar xf ../plusname.fqz nametok.zst &&
  awk 'NR%4==0' ../plusname.plain | zstd -q > qual.zst &&
  endraw 2 blocks.raw && cp ../fqzip . && tar cf ../v3.fqz fqzip nametok.zst seq.zst qual.zst plus.zst order.zst blocks.raw && listed ../v3.fqz)
"$F" -d v3.fqz 2> /dev/null | cmp -s - plusname.fastq; ok $? "nametok.zst/seq.zst/qual.zst/order.zst"
# Members of earlier versions of fqzip are refused: IDs as plain lines, gzip.
mkdir v3n && (cd v3n && tar xf ../v3.fqz && awk 'NR%4==1' ../plusname.fastq | sed 's/^@//' | zstd -q > names.zst &&
  tar cf ../v3names.fqz fqzip names.zst seq.zst qual.zst plus.zst order.zst blocks.raw && listed ../v3names.fqz &&
  zstd -dqc seq.zst | gzip > seq.gz && tar cf ../v3gz.fqz fqzip nametok.zst seq.gz qual.zst plus.zst order.zst blocks.raw && listed ../v3gz.fqz)
rejects v3names.fqz "unknown member names.zst" "IDs as plain lines (names.zst) are no member"
rejects v3gz.fqz "unknown member seq.gz" "a member through gzip is no member"
# Token-coded IDs, qualities joined and stored with zstd.
mkdir v4 && (cd v4 && tar xf ../plusname.fqz nametok.zst && cp ../seq.zst ../plus.zst ../order.zst . &&
  awk 'NR%4==0' ../plusname.plain | tr -d '\n' | zstd -q > qualcat.zst &&
  endraw 2 blocks.raw && cp ../fqzip . && tar cf ../v4.fqz fqzip nametok.zst seq.zst qualcat.zst plus.zst order.zst blocks.raw && listed ../v4.fqz)
"$F" -d v4.fqz 2> /dev/null | cmp -s - plusname.fastq; ok $? "nametok.zst/seq.zst/qualcat.zst/order.zst"
# Quality coder, sequences one per line: what is written for reads with
# lines that end in a carriage return.
[ "$(members crlf_long.fqz)" = "fqzip nametok.zst seq.zst qualcm.raw plus.zst order.zst " ] && "$F" -d crlf_long.fqz 2> /dev/null | cmp -s - crlf_long.fastq
ok $? "nametok.zst/seq.zst/qualcm.raw/order.zst"

if [ ! -e "$big" ]; then
  echo "=== no large file ($big not found); skipping the large tests"
else
  echo "=== large file: $big"
  case $big in *.gz) gzip -dc "$big" > big.fastq ;; *) cp "$big" big.fastq ;; esac
  "$F" -o big.plain big.fastq 2> /dev/null
  [ "$(records < big.fastq)" = "$(records < big.plain)" ]; ok $? "plain output holds exactly the input records"
  "$F" -o big.fastq.gz big.fastq 2> /dev/null && gzip -t big.fastq.gz && gzip -dc big.fastq.gz | cmp -s - big.plain
  ok $? ".gz is valid gzip and equals the plain output"
  "$F" -o big.fqz big.fastq 2> /dev/null && "$F" -d big.fqz -o back.fastq 2> /dev/null && cmp -s back.fastq big.fastq
  ok $? ".fqz decompresses to the original file"
  # tailcm.raw is there if the reads hold adapters, mismatch.zst if some
  # differ from their contig in a base.
  [ "$(tar tf big.fqz | grep -v -e '^tailcm.raw$' -e '^mismatch.zst$' -e '^letters.zst$' -e '^blocks.raw$' | tr '\n' ' ')" = "fqzip nametok.zst contigmx.raw seqpos.zst qualcm.raw order.zst " ]; ok $? ".fqz holds the expected streams"
  "$F" -t 1 -o big1.fqz big.fastq 2> /dev/null && cmp -s big.fqz big1.fqz; ok $? ".fqz identical with 1 thread"
  "$F" -t 1 -o big1.fastq.gz big.fastq 2> /dev/null && cmp -s big.fastq.gz big1.fastq.gz; ok $? ".gz identical with 1 thread"
  gzip -1 -c big.fastq > orig.fastq.gz
  "$F" -o bigz.fqz orig.fastq.gz 2> /dev/null && cmp -s big.fqz bigz.fqz; ok $? ".fqz identical from .gz input"
  "$F" -d big.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-d to stdout"
  "$F" -d - < big.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-d from stdin"
  "$F" -d big.fqz -o back.fastq.gz 2> /dev/null && gzip -dc back.fastq.gz | cmp -s - big.fastq; ok $? "-d to .gz"
  "$F" -R -o bigR.fqz big.fastq 2> /dev/null && "$F" -d bigR.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-R: .fqz round trip"
  "$F" -R -t 1 -o bigR1.fqz big.fastq 2> /dev/null && cmp -s bigR.fqz bigR1.fqz; ok $? "-R: .fqz identical with 1 thread"
  [ "$(stat -c %s big.fqz)" -lt "$(stat -c %s bigR.fqz)" ]; ok $? "the default (both strands) is smaller than the -R .fqz"
  "$F" -R -n 3 -k 25 -o bigR3.fqz big.fastq 2> /dev/null && "$F" -d bigR3.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-R with 3 minimums, k=25: .fqz round trip"
  "$F" -1 -o bigone.fqz big.fastq 2> /dev/null && "$F" -d bigone.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-1: .fqz round trip"
  "$F" -1 -t 1 -o bigone1.fqz big.fastq 2> /dev/null && cmp -s bigone.fqz bigone1.fqz; ok $? "-1: .fqz identical with 1 thread"
  [ "$(stat -c %s big.fqz)" -lt "$(stat -c %s bigone.fqz)" ]; ok $? "the default, with its further rounds: smaller than the -1 .fqz"
  "$F" -1 -R -o bigoneR.fqz big.fastq 2> /dev/null && "$F" -d bigoneR.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-1 -R: .fqz round trip"
  "$F" -1 -R -t 1 -o bigoneR1.fqz big.fastq 2> /dev/null && cmp -s bigoneR.fqz bigoneR1.fqz; ok $? "-1 -R: .fqz identical with 1 thread"
  [ "$(stat -c %s bigR.fqz)" -lt "$(stat -c %s bigoneR.fqz)" ]; ok $? "-R: smaller than the -1 -R .fqz"
  "$F" -1 -R -n 3 -k 25 -o bigoneR3.fqz big.fastq 2> /dev/null && "$F" -d bigoneR3.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "-1 -R with 3 minimums, k=25: .fqz round trip"
  # Reads of every length from 0 to 150, some shorter than k.
  head -n 400000 big.fastq | awk 'BEGIN{srand(7)} NR%4==1{n=int(rand()*151); if(rand()<0.02) n=int(rand()*25)} NR%4==2||NR%4==0{$0=substr($0,1,n)} {print}' > var.fastq
  "$F" -o var.fqz var.fastq 2> /dev/null && "$F" -d var.fqz 2> /dev/null | cmp -s - var.fastq &&
    "$F" -R -o var.R.fqz var.fastq 2> /dev/null && "$F" -d var.R.fqz 2> /dev/null | cmp -s - var.fastq &&
    "$F" -1 -o var.one.fqz var.fastq 2> /dev/null && "$F" -d var.one.fqz 2> /dev/null | cmp -s - var.fastq &&
    "$F" -1 -R -o var.oneR.fqz var.fastq 2> /dev/null && "$F" -d var.oneR.fqz 2> /dev/null | cmp -s - var.fastq
  ok $? "reads of mixed lengths: .fqz, -R, -1 and -1 -R .fqz round trip"
  numbered big.fastq > big.numbered
  "$F" -i -o bigi.fqz big.fastq 2> /dev/null && "$F" -d bigi.fqz 2> /dev/null | cmp -s - big.numbered; ok $? "-i: .fqz gives the input with numbers as IDs"
  "$F" -i -R -o bigiR.fqz big.fastq 2> /dev/null && "$F" -d bigiR.fqz 2> /dev/null | cmp -s - big.numbered; ok $? "-i -R: .fqz gives the input with numbers as IDs"
  "$F" -i -o bigi.plain big.fastq 2> /dev/null && [ "$(records < bigi.plain)" = "$(records < big.numbered)" ]; ok $? "-i: plain output holds the numbered records"
  "$F" -b 100M -o bigb.fqz big.fastq 2> /dev/null && "$F" -d bigb.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "blocks of 100M: .fqz round trip"
  "$F" -b 100M -t 1 -o bigb1.fqz big.fastq 2> /dev/null && cmp -s bigb.fqz bigb1.fqz; ok $? "blocks of 100M: .fqz identical with 1 thread"
  gzip -1 -c big.fastq | "$F" -b 100M -f fqz 2> /dev/null | cmp -s - bigb.fqz; ok $? "blocks of 100M: the same archive from gzip on a pipe"
  "$F" -b 100M -R -i -o bigbRi.fqz big.fastq 2> /dev/null && "$F" -d bigbRi.fqz 2> /dev/null | cmp -s - big.numbered; ok $? "blocks of 100M with -R -i: numbers run on across blocks"
  "$F" -b 100M -1 -R -i -o bigboneRi.fqz big.fastq 2> /dev/null && "$F" -d bigboneRi.fqz 2> /dev/null | cmp -s - big.numbered; ok $? "blocks of 100M with -1 -R -i"
  "$F" -b 100M -o bigb.plain big.fastq 2> /dev/null && cmp -s bigb.plain big.plain; ok $? "blocks of 100M: plain output is the same text as of one block"
  "$F" -n 5 -o big5.fqz big.fastq 2> /dev/null && "$F" -d big5.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "5 minimums: .fqz round trip"
  "$F" -k 31 -l 3 -o big31.fqz big.fastq 2> /dev/null && "$F" -d big31.fqz 2> /dev/null | cmp -s - big.fastq; ok $? "k=31, level 3: .fqz round trip"
  # Every read cut to 30 bases: the short-read path on many reads.
  awk 'NR % 2 == 0 { $0 = substr($0, 1, 30) } { print }' big.fastq > short.fastq
  "$F" -o short.fqz short.fastq 2> /dev/null && "$F" -d short.fqz 2> /dev/null | cmp -s - short.fastq &&
    [ "$(members short.fqz)" = "fqzip nametok.zst seqcm.raw qualcm.raw " ]
  ok $? "reads cut to 30 bases: .fqz round trip, stored by the short-read coder without an order stream"
  "$F" -t 1 -o short1.fqz short.fastq 2> /dev/null && cmp -s short.fqz short1.fqz; ok $? "reads cut to 30 bases: .fqz identical with 1 thread"
  "$F" -b 20M -R -i -o shortb.fqz short.fastq 2> /dev/null && "$F" -d shortb.fqz 2> /dev/null | cmp -s - <(numbered short.fastq); ok $? "reads cut to 30 bases, blocks of 20M with -R -i"
  # Variable read lengths, 100000 reads.
  awk 'NR%4==1{print "@x" NR} NR%4==2{print substr($0,1,60+NR%50)} NR%4==3{print "+"} NR%4==0{print substr($0,1,60+(NR-2)%50)}' big.fastq | head -400000 > var.fastq
  "$F" -o var.fqz var.fastq 2> /dev/null && "$F" -d var.fqz 2> /dev/null | cmp -s - var.fastq; ok $? "variable read lengths: .fqz round trip"
  ls -l big.fastq big.fastq.gz big.fqz | awk '{printf "  size %-14s %d\n", $9, $5}'
  tar tvf big.fqz | awk '{printf "       %-12s %d\n", $6, $3}'
  ls -l bigR.fqz | awk '{printf "  size %-14s %d  (made with -R)\n", $9, $5}'
  tar tvf bigR.fqz | awk '{printf "       %-12s %d\n", $6, $3}'
  ls -l bigone.fqz bigoneR.fqz | awk '{printf "  size %-14s %d  (made with -1; bigoneR with -1 -R)\n", $9, $5}'
  ls -l bigb.fqz | awk '{printf "  size %-14s %d  (made with -b 100M)\n", $9, $5}'
  ls -l bigi.fqz bigiR.fqz | awk '{printf "  size %-14s %d  (made with -i; bigiR with -i -R)\n", $9, $5}'
fi

echo "=== $pass passed, $fail failed"
[ "$fail" = 0 ]
