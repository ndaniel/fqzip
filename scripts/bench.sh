#!/usr/bin/env bash
# Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>
#
# Compare how well standard compressors do on a FASTQ file before and after
# fqzip reordering. Prints a table of compressed sizes in bytes.
#
# usage: scripts/bench.sh in.fastq[.gz] workdir [variant ...]
#   a variant is "K:N" (k-mer length : number of hashes), default "21:1 21:5"
#
# environment:
#   PARTS        which streams to compress: any of "fastq names bases quals"
#                (default "bases names"; "fastq" is the whole file)
#   COMPRESSORS  any of "gzip bzip2 zstd xz" (default: all four)
#   JOBS         parallel compression jobs (default: number of cores)
#
# The run is resumable: files and results already in workdir are reused.
set -euo pipefail

in=$1
work=$2
shift 2
variants=("$@")
[ ${#variants[@]} -eq 0 ] && variants=(21:1 21:5)
read -r -a parts <<< "${PARTS:-bases names}"
read -r -a comps <<< "${COMPRESSORS:-gzip bzip2 zstd xz}"

here=$(cd "$(dirname "$0")/.." && pwd)
fqzip=$here/target/release/fqzip
jobs=${JOBS:-$(nproc)}
mkdir -p "$work"

if [ ! -s "$work/orig.fastq" ]; then
  case $in in
    *.gz) gzip -dc -- "$in" > "$work/orig.fastq.tmp" ;;
    *)    cp -- "$in" "$work/orig.fastq.tmp" ;;
  esac
  mv "$work/orig.fastq.tmp" "$work/orig.fastq"
fi

names=(orig)
for v in "${variants[@]}"; do
  k=${v%%:*} n=${v##*:}
  name=k${k}n${n}
  if [ ! -s "$work/$name.fastq" ]; then
    "$fqzip" -k "$k" -n "$n" -o "$work/$name.fastq.tmp" "$work/orig.fastq"
    mv "$work/$name.fastq.tmp" "$work/$name.fastq"
  fi
  names+=("$name")
done

# Same records in every file? Compare an order-independent digest.
ref=
for name in "${names[@]}"; do
  d=$(paste - - - - < "$work/$name.fastq" | LC_ALL=C sort | md5sum | cut -d' ' -f1)
  [ -z "$ref" ] && ref=$d
  [ "$d" = "$ref" ] || { echo "RECORDS DIFFER in $name" >&2; exit 1; }
done
echo "record check: all ${#names[@]} files hold the same records" >&2

# Split each file into its three streams.
for name in "${names[@]}"; do
  [ -s "$work/$name.quals" ] && continue
  awk -v p="$work/$name" '{ m = NR % 4
       if (m == 1) print > (p ".names"); else if (m == 2) print > (p ".bases"); else if (m == 0) print > (p ".quals") }' \
    "$work/$name.fastq"
done

# One compression job: writes the compressed size to <file>.<compressor>.size
run() {
  local c=$1 f=$2
  [ -s "$f.$c.size" ] && return 0
  case $c in
    gzip)  gzip -6 -c "$f" ;;
    bzip2) bzip2 -9 -c "$f" ;;
    zstd)  zstd -19 --long=31 -T1 -q -c "$f" ;;
    xz)    xz -9 -T1 -c "$f" ;;
    *)     echo "unknown compressor $c" >&2; return 1 ;;
  esac | wc -c > "$f.$c.size.tmp"
  mv "$f.$c.size.tmp" "$f.$c.size"
}
export -f run
for part in "${parts[@]}"; do
  for c in "${comps[@]}"; do
    for name in "${names[@]}"; do
      echo "$c $work/$name.$part"
    done
  done
done | xargs -P "$jobs" -L 1 bash -c 'run "$0" "$1"'

printf 'stream\tfile\traw'
printf '\t%s' "${comps[@]}"
printf '\n'
for part in "${parts[@]}"; do
  for name in "${names[@]}"; do
    f=$work/$name.$part
    printf '%s\t%s\t%s' "$part" "$name" "$(wc -c < "$f")"
    for c in "${comps[@]}"; do printf '\t%s' "$(cat "$f.$c.size")"; done
    printf '\n'
  done
done
