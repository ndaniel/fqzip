// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! fqzip: a compressor for FASTQ files.
//!
//! It works in three steps:
//!   1. Reorder. Every read gets a key made from its k-mers (see below) and
//!      the reads are sorted by key, so that reads sharing sequence end up
//!      next to each other.
//!   2. Split. IDs, sequences and qualities go into separate streams, and
//!      each kind is coded in its own way: the IDs are cut into tokens and
//!      stored as differences from the previous ID (idcodec.rs), neighbouring
//!      reads that overlap are merged into contigs (contigs.rs), which are
//!      coded base by base, each guessed from an earlier place that holds
//!      the same bases or, where there is none, from the bases just before
//!      it (basecodec.rs), and the qualities go through a
//!      context model and a range coder (qualcodec.rs). zstd does the final
//!      compression of the other streams.
//!   3. Pack. The streams go into one .fqz archive, together with the
//!      original read order, so that `-d` gives back the input file exactly.
//! The reordered reads can also be written as FASTQ text, plain or gzipped,
//! for use with other tools; that is the output when no .fqz is asked for.
//!
//! An input larger than the block size (-b; 12 GB, or 9 GB for each file of a
//! pair whose sequences are stored together) is read in blocks of whole
//! records, so that memory use follows the block size and not the file size.
//! For an archive the reads
//! are still sorted over the whole file, so that reads that share sequence
//! meet wherever they are in it: the sequences of each block are sorted and
//! written to a temporary file, the temporary files are merged, and the
//! sorted sequences of the whole file are then cut into parts of about one
//! block, each of which is merged into contigs (see sorting.rs). IDs and
//! qualities stay in file order, block by block. The reordered FASTQ text,
//! when that is the output, is sorted over the whole file in the same way,
//! with whole records in the temporary files.
//!
//! Key per read: for each of N hash functions, the minimum hash over all
//! k-mers of the read (MinHash; N = 1 is the classic "minimizer").
//! Reads are sorted by that key, then by where the first minimizer sits in
//! the read, so overlapping reads line up in genome order.
//! For an archive the canonical form of each k-mer is hashed (the smaller of
//! the k-mer and its reverse complement), which gives reads sequenced from
//! opposite strands of the same place the same key; reads are then sorted
//! by where the minimizer sits once the reads of the other strand are
//! reverse-complemented. With -R, and for FASTQ output, the k-mers are taken
//! as they are written, so the two strands get different keys.
//!
//! Whole records are moved; nothing inside a record is changed, unless -i
//! asks for the read IDs to be replaced by numbers.
//!
//! Letters. In an archive, a letter of a sequence that is not A, C, G or T
//! (an N most of all) is turned into an A before anything else looks at the
//! reads, and where those letters were is stored in a stream of its own
//! (nbases.rs): the reads are then text of four letters, a read with an N
//! merges like any other, and -d puts the letters back.
//!
//! The reads that merge with no other read are stored last, in the order of
//! the file: where they sit helps nothing, and in that order their numbers
//! cost next to nothing.
//!
//! Adapters. A read that runs into an adapter does not fit its neighbours,
//! and its smallest k-mer may lie in the adapter. So in an archive such a
//! read is cut where the adapter starts, before its key is made: only the
//! part before the cut is sorted and merged, and what was cut off is stored
//! in a stream of its own, so that -d still gives back the read as it was.
//! The adapters that are known are listed in adapters.txt; which of them the
//! input holds, if any, is found out from the first 5000 reads of each block
//! (see adapters.rs).
//!
//! Short reads are the exception. A block in which every read is shorter
//! than 35 bases (the barcode and UMI reads of 3' and single-cell RNA-seq,
//! small RNA) is not reordered in an archive: merging such reads into
//! contigs saves little (hardly more than the repeated reads), and storing
//! the order would cost more than that.
//! They stay in file order, no order stream is written, and their bases go
//! through a context model that learns the arrangement of the reads, e.g.
//! barcode then UMI, from the reads themselves (seqcodec.rs).
//!
//! Output is the reordered FASTQ as plain text, as .gz, or as .fqz. A .fqz is
//! a tar archive of separately compressed streams:
//!   fqzip      always the first member, so that every archive starts with
//!              the bytes "fqzip" (a tar file starts with the name of its
//!              first member). Holds the line "fqzip archive format 1".
//!   nametok.zst  read IDs without their leading '@', in the ORIGINAL file
//!              order, where neighbouring IDs are similar; cut into tokens
//!              and stored relative to the previous ID (see idcodec.rs)
//!   namenum.raw  instead of nametok, with -i: no IDs are stored. The ID of
//!              a read is its number in the original file, counted from 0
//!              and written with the digits 0-9A-Za-z; third lines are "+".
//!   contigmx.raw, seqpos.zst  the sequences. Consecutive reads (in the
//!              reordered order) that overlap and agree there (but for two
//!              bases at most, see mismatch.zst) are merged into contigs;
//!              seqpos says where each read starts in its contig and how long
//!              it is (see contigs.rs). Reads whose minimizer is on the
//!              other strand are reverse-complemented first, so both
//!              strands share contigs (not with -R). Then the contigs are
//!              merged again, round after round (not with -1): they are sorted by a minimizer of
//!              their own, in each round under another hash function (under
//!              the one of the reads a contig would only meet the contigs of
//!              its own run again), and those that overlap exactly become
//!              one; a contig that is a single read may differ in two bases.
//!              So a read gets one more minimizer per round to meet the
//!              others by. The rounds end when one gains less than 1%, or
//!              after 4. The reads then follow their new contigs, and the
//!              streams describe them as before, so reading them back is
//!              the same.
//!              If some sequence line ends in a carriage return, the
//!              sequences are stored one per line as seq.zst instead.
//!   mismatch.zst  only if some read lies on a contig although some of
//!              its bases differ from it (a read with a sequencing error
//!              stays on its contig; three or more differences close the
//!              contig, and so does one in an overlap of less than 17 bases
//!              or two in one of less than 21; a contig of three or more
//!              reads then gets the base that most of them have at each
//!              place, and its reads are compared with that):
//!              which reads, where in the read, and the read's base there
//!              (see contigs.rs).
//!   tailcm.raw  only if reads were cut at an adapter: what was cut off, in
//!              the reordered order, as a stream of the short-read coder
//!              (see seqcodec.rs); seqpos marks the reads it belongs to. If
//!              these tails hold more than 16 distinct characters, they are
//!              stored one per line as tail.zst instead.
//!   seqcm.raw  instead of contigs and seqpos, in a block of short reads:
//!              the reads in the ORIGINAL order, coded with a context model
//!              (see seqcodec.rs), read ends included. If they hold more
//!              than 16 distinct characters, or end in a carriage return,
//!              they are stored one per line as seq.zst, also in the
//!              original order.
//!   qualcm.raw  qualities in the reordered order, coded with a context
//!              model (see qualcodec.rs). No lengths or newlines are stored:
//!              each quality string is as long as its sequence line.
//!              Fallbacks: qualcat.zst (the qualities joined, zstd) if they
//!              hold more than 64 distinct characters, and qual.zst (one per
//!              line) if some quality line is not as long as its sequence
//!              line, e.g. with mixed line endings.
//!   plus.zst   third lines, reordered order; only if some are not a bare "+"
//!   order.zst  for each read in the reordered order, its index in the
//!              original file, as four byte planes (all lowest bytes first).
//!              Not written for a block of short reads: without it, all
//!              streams are in the original order.
//! `-d` uses the order stream to give back the original FASTQ in its original
//! order.
//! An input of more than one block gives an archive of sorted parts and
//! blocks. The sorted parts come first and hold the sequences of the whole
//! file in sorted order: part number N (from 0) has the members
//! aNNNNN/contigmx.raw, aNNNNN/seqpos.zst, aNNNNN/mismatch.zst (if a read
//! differs from its contig), aNNNNN/tailcm.raw (if reads were
//! cut at adapters) and aNNNNN/order.zst, which here gives the number that
//! each read of the part has in the whole file (as many byte planes as the
//! largest number needs, and at least four).
//! The blocks follow, in input order: the members of block number N are
//! named bNNNNN/<member> and hold its IDs, qualities and third lines, all in
//! file order, and sorted.raw (a version byte, 1, and the number of reads of
//! the block as a varint), which says that the sequences of the block are in
//! the sorted parts. A block of short reads, or one in which some sequence
//! line ends in a carriage return, has its sequences itself, in file order
//! (seqcm.raw or seq.zst), and no sorted.raw; if no block has sequences to
//! sort, the archive has no sorted parts.
//! Every archive ends with the member blocks.raw: a version byte (3), the
//! number of blocks (1 for an input of one block) and the number of reads
//! (both as varints), then a line for each of the other members: its name,
//! a tab and the CRC-32 of its bytes as eight hexadecimal digits; and a
//! last line with the CRC-32 of blocks.raw up to there, written the same
//! way. So a cut-off archive is noticed, and one that a member was taken
//! out of (the streams that a block does not need are left out, so a
//! missing one says nothing by itself), and one in which a byte of a
//! member is not the one that was written, whether the decoder would have
//! used that byte or not: that is what -t is for. The members must be the
//! ones named, each once, in any order. An archive without this member is
//! refused.
//! A member's extension names its outer codec (.zst: zstd; .raw: none).
//! Archives of earlier versions of the program are not read.
//!
//! The two files of a pair (-1 and -2) go into one archive: each is coded
//! as a file of its own, as above, and its members are named with 1/ or 2/
//! in front (1/nametok.zst, 2/b00003/qualcm.raw); those of the first file
//! come first. blocks.raw then counts the blocks and the reads of both
//! files together. The second file is read in step with the first: a block
//! of it holds reads of one block of the first file. Its IDs are made
//! from those of the first file, read by read, and only what differs is
//! stored; such a block has
//!   namemate.raw  in place of nametok: a version byte (1), the number of
//!              reads of the block and the rule that makes the IDs from
//!              those of the same reads of the first file: they are the
//!              same, or differ in one byte at a place counted from the
//!              end or from the first or last space of the ID
//!              (see `MateRule`). Then, if the rule does not make every
//!              ID: the reads for which it does not, each with the bytes
//!              that stand in its ID where the made one is wrong
//!              (see `MateDiff`).
//! A block whose IDs have little in common with those of the first file
//! has nametok, as in any file.
//! With -d the two files come out again, into the files that -1 and -2
//! name.

use std::env;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::sync::atomic::{AtomicU32, Ordering};
use std::time::{Duration, Instant};

use flate2::read::MultiGzDecoder;
use gzp::deflate::Mgzip;
use gzp::par::compress::{ParCompress, ParCompressBuilder};
use gzp::{Compression, ZWriter};
use rayon::prelude::*;

mod adapters;
mod basecodec;
mod contigs;
mod idcodec;
mod nbases;
mod pairs;
mod qualcodec;
mod seqcodec;
mod sorting;

const USAGE: &str = "\
fqzip - compress FASTQ files

A .fqz archive holds the IDs, sequences and qualities of a FASTQ file, or
of the two files of a pair; -d turns the archive back into the original
file or files, byte for byte. Two things are not kept: the CR of lines
that end with CR LF, and spaces at the ends of lines.

usage: fqzip [options] -o out.fqz [in.fastq | in.fastq.gz | -]    compress
       fqzip [options] -1 in_1.fastq -2 in_2.fastq -o out.fqz     compress a pair
       fqzip -d [options] [in.fqz | -] > out.fastq                decompress
       fqzip -d [options] in.fqz -1 out_1.fastq -2 out_2.fastq    decompress a pair
       fqzip -t [in.fqz | -]                                      test an archive
       fqzip [options] -f fastq [in.fastq | in.fastq.gz | -]      reorder only

Without an input file, or with -, the input is read from stdin; without -o,
or with -o -, the output goes to stdout: an archive, or FASTQ with -d.
Input and output must be different files. So fqzip works in a pipeline:
       zcat in.fastq.gz | fqzip - > out.fqz
       fqzip -d < in.fqz | next_tool
Gzip-compressed input is recognised by its content, also on stdin.

options:
  -o FILE  write output here instead of stdout. The name picks the format:
             *.fqz  fqzip archive (smallest; keeps the read order). The
                    file starts with the bytes \"fqzip\"
             *.gz   gzip-compressed FASTQ
             other  plain FASTQ
  -f FMT   output format, whatever the name: fqz, gz or fastq. Needed to
           write gzip, or reordered FASTQ, to stdout
  -1 FILE  the first file of a pair (paired-end reads, or barcodes in one
  -2 FILE  file and cDNA in the other), and the second. Both go into one
           archive, and with -d both come out of it: -1 and -2 then name
           the two output files (*.gz for gzip). The two files must hold
           the same number of reads, in the same order
  -P       for a pair: store the sequences of the two files apart. Without
           it they are stored together, which is smaller, unless one
           file holds barcodes or UMIs (reads shorter than 35 bases, or
           the mates of single-cell cDNA): those are always stored apart
  -d       decompress: turn a .fqz back into the original FASTQ
  -t       test a .fqz: decompress all of it and write nothing. It says
           whether an error was found; the exit status is 0 if none was
  -k INT   k-mer length, 1..31, or 0 (default): chosen from the length of
           the reads
  -K INT   k-mer length for reads of single-cell cDNA, which fqzip
           recognizes by itself, 1..31 (default 27); -k is not used for
           them
  -s       for fqz: take the reads as single-cell cDNA, so that -K and -C
           hold for them. fqzip recognizes such reads by itself; this is
           for reads that it does not recognize
  -n INT   number of hash functions, 1..16 (default 1)
  -R       for fqz: take the reads as coming from one strand. By default
           both strands are looked at (smaller for reads from both strands
           of a genome; the decompressed file is the same either way)
  -r       for fqz: both strands. This is the default; the option is kept
           for command lines that have it
  -F       for fqz: faster (by a tenth to a third) and with less memory (up
           to 0.7 times the block size less); the archive is larger, most
           of all for short reads (2% to 5% for reads of 62 bases); the
           decompressed file is the same
  -i       lossy: replace every read ID by the read's number in the input
           file, counted from 0 and written with the digits 0-9A-Za-z
           (@0, @1, ... @9, @A, ... @z, @10, ...); third lines become a bare +
  -b SIZE  block size, e.g. 500M or 16G (default 12G; 9G for a pair
           whose sequences are stored together). An input larger than
           this is read in blocks of this size, one after another, so
           that memory use stays at about 2 to 2.5 times the block size
           (1 to 1.6 times when the archive is decompressed later). For
           a pair it is the size for each file; when the sequences of the
           two files are stored together, memory use is about 3 to 3.5
           times the block size to compress and about 3 times to
           decompress. The defaults are made for 32G of free memory.
           An input that fits one block gives the smaller archive and
           the faster run
  -c INT   for fqz: megabytes of sequence that are coded as one piece: 8,
           16, 32, 64, 128 or 256 (default 64). Larger pieces give a
           smaller archive where the reads repeat each other far apart
           (long reads, deep coverage), and a slower run where they leave
           some cores idle
  -C INT   for fqz: the same for reads of single-cell cDNA, which fqzip
           recognizes by itself (default 128); -c is not used for them
  -T DIR   directory for temporary files (default: $TMPDIR, else the
           directory of the output file, else the current directory). They
           are needed if the input is larger than one block, also when such
           an archive is decompressed, and are gone when fqzip ends.
  -l INT   compression level: 1..19 for .fqz (default 9), 1..9 for .gz
           (default 6)
  -p INT   threads (default: all cores)
  -h       show this help (also --help)
  -v       show the version of fqzip (also --version)

In an archive, -k, -n, -R and -F have no effect on reads shorter than 35
bases.

Input must be 4-line FASTQ: one file, or the two files of a pair (-1 and
-2), which are read in turns. One block (-b) is held in memory at a time.
With -f fastq or -f gz, or with -o and a name that does not end in .fqz,
the output is FASTQ text with the reads in another order; it does not keep
the original read order. A .fqz does: decompressing it gives back the original file, byte for
byte (with -i: the original file but for the IDs and third lines).

Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>
";

#[derive(Clone)]
struct Opts {
    k: usize,
    /// No -k was given: k is chosen from the length of the reads.
    k_auto: bool,
    /// The read length that k was chosen for, by `k_auto` or for cDNA.
    k_for: usize,
    /// The reads are cDNA of a single-cell library (found when the first
    /// reads are in): k is `k_cdna` for them, whatever -k says, and their
    /// contigs are coded in pieces of `piece_cdna`.
    cdna: bool,
    k_cdna: usize,
    /// -s: the reads are to be taken as such cDNA, whatever they look like.
    cdna_asked: bool,
    n: usize,
    threads: usize,
    /// None means the default of the output format.
    level: Option<u32>,
    decompress: bool,
    /// -t: decompress, and write the output nowhere.
    test: bool,
    /// Merge reads of both strands into the same contigs: in a .fqz, unless
    /// -R says otherwise.
    both_strands: bool,
    /// Merge the contigs again, in further rounds (.fqz only; the default
    /// there, -F turns it off).
    two_rounds: bool,
    /// Replace the read IDs by numbers (lossy).
    number_ids: bool,
    /// Bytes of FASTQ text handled at a time.
    block: usize,
    /// The block size for each file of a pair whose sequences are stored
    /// together: -b, or PAIR_BLOCK without it.
    block_pair: usize,
    /// Megabytes of contigs coded as one piece: for reads in general, and
    /// for reads of single-cell cDNA.
    piece: usize,
    piece_cdna: usize,
    /// Directory for temporary files, if one was given.
    tmp: Option<String>,
    /// None: stdin.
    input: Option<String>,
    /// None: stdout.
    output: Option<String>,
    format: Format,
    /// -1 and -2: the two files of a pair. They are the input, or with -d
    /// the output.
    pair: Option<(String, String)>,
    /// The format was given with -f, not taken from a name.
    format_given: bool,
    /// What the names of the members start with in the archive: nothing,
    /// or "1/" and "2/" for the two files of a pair, or "12/" for a pair
    /// whose sequences are stored together.
    prefix: &'static str,
    /// -P: the sequences of the two files of a pair are stored apart,
    /// whatever the reads look like.
    apart: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum Format {
    /// Plain FASTQ text.
    Fastq,
    /// Gzip-compressed FASTQ text.
    Gzip,
    /// The .fqz archive.
    Fqz,
}

const GZIP_DEFAULT_LEVEL: u32 = 6;
/// The memory that a machine is taken to have free at the least: the
/// block sizes without -b are made for it.
const ASSUMED_FREE: u64 = 32 << 30;
/// The block size without -b. A block that is full takes
/// about 2.4 times its size: 29 GB.
const DEFAULT_BLOCK: usize = 12 << 30;
/// The block size without -b for each file of a pair whose sequences are
/// stored together: a block of both that is full takes about 3.4 times this
/// (measured: 28.5 GB for two files of 8.6 GiB), 31 GB.
const PAIR_BLOCK: usize = 9 << 30;

/// Memory that programs can still get, in bytes, as Linux reports it.
fn memory_available() -> Option<u64> {
    let info = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = info.lines().find(|l| l.starts_with("MemAvailable:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    kb.checked_mul(1024)
}
const ZSTD_DEFAULT_LEVEL: u32 = 9;
/// A block in which every read is shorter than this many bases is not
/// reordered when an archive is written. Such reads (barcodes and UMIs,
/// small RNA) gain little from being merged into contigs, and the order
/// stream would cost more than sorting saves.
const SHORT_READ: usize = 35;

/// Without -k, the k-mer length follows the length of the reads, between
/// K_MIN and K_MAX. What matters is how many k-mers a read has to take its
/// minimizer from: a short read has few, so two short reads that overlap
/// seldom share theirs. A shorter k gives them more, and a wrong base spoils
/// fewer of them. But below K_MIN, and for longer reads already above it, a
/// k-mer is found in too many places to say where a read comes from.
const K_MIN: usize = 11;
const K_MAX: usize = 31;
/// The k-mer length when there is no read to measure.
const K_DEFAULT: usize = 21;
/// The read length is the median of this many reads at the start of the file.
const K_SAMPLE: usize = 5000;

/// The k-mer length for reads of `len` bases: 7 + len / 11 (rounded), made
/// odd so that no k-mer is its own reverse complement, within K_MIN..=K_MAX.
/// 11 for reads of 36 bases (26 k-mers), 13 for 62 (50 k-mers), 21 for 150
/// (130 k-mers), 31 from 248 on.
fn auto_k(len: usize) -> usize {
    ((7 + (len + 5) / 11) | 1).clamp(K_MIN, K_MAX)
}

/// cDNA of a single-cell or spatial library (10x Genomics and the like) is
/// known by the end of the template-switch oligo, which a few reads in a
/// hundred begin with or hold; adapters.txt has it inside a longer primer.
/// Of the first 5,000 reads it was found in 3.3% (10x 3' v3, Read 2) and
/// 6.3% (Visium, Read 2), and in none of seven other files (genomes,
/// a metagenome, RNA-seq without it).
const CDNA_MARK: &[u8] = b"AAGCAGTGGTATCAACGCAGAG";
/// So many of the first K_SAMPLE reads, one in a hundred, must hold it.
const CDNA_READS: usize = K_SAMPLE / 100;
/// Such reads, if they are of these lengths, or any reads with -s, get
/// this k unless -K gives another (-k is for all other reads). Each transcript is covered by few reads, which seldom share a
/// minimizer by chance of place; a longer k-mer is found in fewer wrong
/// places. Measured on reads of 91 and of 90 bases (33.4 M and 11.7 M,
/// archive bytes): k = 15, by the length, 496,324,608 and 129,687,040;
/// 21: 489,313,280; 23: 488,436,224 and 129,354,240; 27: 487,950,336
/// (-1.7%) and 129,318,912; 31: 487,971,840 and 129,358,848; no more CPU
/// time. Reads of other kinds lose by it (a metagenome of 100 bases +0.29%
/// with 27, a genome of 150 bases +0.22%), so it is not the rule for all.
const CDNA_K: usize = 27;
const CDNA_LENGTHS: std::ops::RangeInclusive<usize> = 75..=120;

/// Do the first K_SAMPLE reads of a block look like such cDNA?
fn looks_like_cdna(block: &Block) -> bool {
    let holds = |r: &Rec| r.seq_line(&block.buf).windows(CDNA_MARK.len()).any(|w| w == CDNA_MARK);
    block.recs.iter().take(K_SAMPLE).filter(|r| holds(r)).count() >= CDNA_READS.max(1)
}

/// The median length of the first K_SAMPLE reads of a block; None without reads.
fn typical_length(block: &Block) -> Option<usize> {
    let mut lens: Vec<usize> = block.recs.iter().take(K_SAMPLE).map(|r| r.seq_line(&block.buf).len()).collect();
    lens.sort_unstable();
    lens.get(lens.len() / 2).copied()
}

/// The output files of this run (two when a pair is decompressed), each
/// from the moment it is made.
static OUTPUT_MADE: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// Note that the run has made (or emptied) the output file `path`.
fn made_output(path: &str) {
    OUTPUT_MADE.lock().unwrap_or_else(|e| e.into_inner()).push(path.to_string());
}

/// End the run with an error. The output file, if the run has made it, is
/// removed: a run that failed leaves no file that looks like a result.
fn die(msg: &str) -> ! {
    eprintln!("fqzip: {msg}");
    for path in std::mem::take(&mut *OUTPUT_MADE.lock().unwrap_or_else(|e| e.into_inner())) {
        // Only a file of its own: never /dev/stdout or the like.
        if std::fs::symlink_metadata(&path).map_or(false, |m| m.is_file()) {
            let _ = std::fs::remove_file(&path);
        }
    }
    process::exit(1);
}

/// Whether `a` and `b` are the same regular file, also when one is a link
/// to the other. A file that is not there is the same as none.
#[cfg(unix)]
fn same_file(a: &str, b: &str) -> bool {
    use std::os::unix::fs::MetadataExt;
    match (std::fs::metadata(a), std::fs::metadata(b)) {
        (Ok(a), Ok(b)) => a.is_file() && b.is_file() && a.dev() == b.dev() && a.ino() == b.ino(),
        _ => false,
    }
}

#[cfg(not(unix))]
fn same_file(a: &str, b: &str) -> bool {
    matches!((std::fs::canonicalize(a), std::fs::canonicalize(b)), (Ok(a), Ok(b)) if a == b)
}

fn parse_args() -> Opts {
    let mut o = Opts {
        k: K_DEFAULT,
        k_auto: true,
        k_for: 0,
        cdna: false,
        k_cdna: CDNA_K,
        cdna_asked: false,
        n: 1,
        threads: std::thread::available_parallelism().map(|x| x.get()).unwrap_or(1),
        level: None,
        decompress: false,
        test: false,
        both_strands: false,
        two_rounds: false,
        number_ids: false,
        block: DEFAULT_BLOCK,
        block_pair: PAIR_BLOCK,
        piece: basecodec::BLOCK >> 20,
        piece_cdna: basecodec::CDNA_BLOCK >> 20,
        tmp: None,
        input: None,
        output: None,
        format: Format::Fastq,
        pair: None,
        format_given: false,
        prefix: "",
        apart: false,
    };
    let mut format = None;
    let args: Vec<String> = env::args().skip(1).collect();
    let mut i = 0;
    let mut block_given = false;
    // -c or -C, whichever came last.
    let mut piece_given = None;
    // -r (both strands, the default in an archive) and -R (one strand).
    let (mut both_given, mut one_strand) = (false, false);
    // -F: one round of merging, not the further rounds.
    let mut one_round = false;
    // -1 and -2: the two files of a pair.
    let (mut first, mut second) = (None, None);
    // An input was named: a file, or - for stdin.
    let mut input_given = false;
    /// More threads than this are not started, whatever -p says.
    const MAX_THREADS: usize = 1024;
    let num = |args: &[String], i: usize, flag: &str| -> usize {
        args.get(i)
            .and_then(|s| s.parse().ok())
            .unwrap_or_else(|| die(&format!("{flag} needs a number")))
    };
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print!("{USAGE}");
                process::exit(0);
            }
            "-v" | "--version" => {
                println!(
                    "fqzip {}\n\
                     Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>\n\
                     License: GNU General Public License, version 3 <https://www.gnu.org/licenses/gpl-3.0.html>\n\
                     This is free software: you may change and redistribute it under that license.\n\
                     There is NO WARRANTY, to the extent permitted by law.",
                    env!("CARGO_PKG_VERSION")
                );
                process::exit(0);
            }
            "-k" => {
                i += 1;
                // 0 = chosen from the length of the reads, as without -k.
                o.k = num(&args, i, "-k");
                o.k_auto = o.k == 0;
            }
            "-s" => o.cdna_asked = true,
            "-K" => {
                i += 1;
                o.k_cdna = num(&args, i, "-K");
            }
            "-n" => {
                i += 1;
                o.n = num(&args, i, "-n");
            }
            "-d" => o.decompress = true,
            "-t" => {
                // Testing is decompressing to nowhere.
                o.test = true;
                o.decompress = true;
            }
            "-r" => both_given = true,
            "-R" => one_strand = true,
            "-F" => one_round = true,
            "-1" | "-2" => {
                let flag = args[i].clone();
                i += 1;
                let name = args.get(i).filter(|name| !name.is_empty() && *name != "-").cloned();
                let name = name.unwrap_or_else(|| die(&format!("{flag} needs a file: one of the two files of a pair")));
                let slot = if flag == "-1" { &mut first } else { &mut second };
                if slot.replace(name).is_some() {
                    die(&format!("{flag} is given more than once"));
                }
            }
            "-i" => o.number_ids = true,
            "-P" => o.apart = true,
            "-b" => {
                i += 1;
                o.block = args
                    .get(i)
                    .and_then(|s| parse_size(s))
                    .unwrap_or_else(|| die("-b needs a size such as 500M or 4G (at least 1)"));
                block_given = true;
            }
            "-c" => {
                i += 1;
                o.piece = num(&args, i, "-c");
                piece_given = Some("-c");
            }
            "-C" => {
                i += 1;
                o.piece_cdna = num(&args, i, "-C");
                piece_given = Some("-C");
            }
            "-l" => {
                i += 1;
                // A number too large for the type is too large for any
                // format, and must not come out as a small one.
                o.level = Some(u32::try_from(num(&args, i, "-l")).unwrap_or(u32::MAX));
            }
            "-p" => {
                i += 1;
                o.threads = num(&args, i, "-p").max(1);
                if o.threads > MAX_THREADS {
                    die(&format!("-p must be at most {MAX_THREADS}"));
                }
            }
            "-o" => {
                i += 1;
                let name = args.get(i).cloned().unwrap_or_else(|| die("-o needs a file"));
                o.output = (name != "-").then_some(name);
            }
            "-T" => {
                i += 1;
                o.tmp = Some(args.get(i).cloned().unwrap_or_else(|| die("-T needs a directory")));
            }
            "-f" => {
                i += 1;
                format = Some(match args.get(i).map(|s| s.as_str()) {
                    Some("fqz") => Format::Fqz,
                    Some("gz") => Format::Gzip,
                    Some("fastq") => Format::Fastq,
                    _ => die("-f needs a format: fqz, gz or fastq"),
                });
            }
            "-" => {
                if input_given {
                    die("only one input file is supported; the two files of a pair are given with -1 and -2");
                }
                o.input = None;
                input_given = true;
            }
            s if s.starts_with('-') => die(&format!("unknown option {s}\n\n{USAGE}")),
            s => {
                if input_given {
                    die("only one input file is supported; the two files of a pair are given with -1 and -2");
                }
                o.input = Some(s.to_string());
                input_given = true;
            }
        }
        i += 1;
    }
    if o.k_auto {
        // Until the reads are seen; it stays for an input without reads.
        o.k = K_DEFAULT;
    }
    // 31 at most: a k-mer then fits in 62 bits of a 64-bit word.
    if o.k < 1 || o.k > K_MAX {
        die("-k must be 0 (chosen from the read length) or between 1 and 31");
    }
    if o.k_cdna < 1 || o.k_cdna > K_MAX {
        die("-K must be between 1 and 31");
    }
    if o.n < 1 || o.n > 16 {
        die("-n must be between 1 and 16");
    }
    o.pair = match (first, second) {
        (Some(first), Some(second)) => Some((first, second)),
        (None, None) => None,
        (Some(_), None) => die("-1 needs -2: the two files of a pair go together"),
        (None, Some(_)) => die("-2 needs -1: the two files of a pair go together"),
    };
    o.format_given = format.is_some();
    o.format = format.unwrap_or(match o.output.as_deref() {
        Some(p) if p.ends_with(".fqz") => Format::Fqz,
        Some(p) if p.ends_with(".gz") => Format::Gzip,
        Some(_) => Format::Fastq,
        // To stdout: what fqzip is for, an archive; with -d, FASTQ.
        None if !o.decompress => Format::Fqz,
        None => Format::Fastq,
    });
    if o.test && (o.output.is_some() || o.pair.is_some() || o.format_given) {
        die("-t writes nothing: -o, -1, -2 and -f do not apply");
    }
    if let Some((first, second)) = &o.pair {
        if same_file(first, second) || first == second {
            die("-1 and -2 name the same file");
        }
        if o.decompress {
            // The pair is the output, each file in the format of its name.
            if o.output.is_some() {
                die("with -d, a pair is written to -1 and -2, not to -o");
            }
            if o.format == Format::Fqz || (!o.format_given && [first, second].iter().any(|name| name.ends_with(".fqz"))) {
                die("-d writes FASTQ; give -1 and -2 names that do not end in .fqz, or -f fastq or -f gz");
            }
        } else {
            // The pair is the input.
            if input_given {
                die("-1 and -2 are the input; another input cannot be given with them");
            }
            if o.format != Format::Fqz {
                die("a pair is written as a .fqz archive: give -o a name that ends in .fqz, or -f fqz");
            }
        }
    }
    if o.decompress && o.format == Format::Fqz {
        die("-d writes FASTQ; give -o a name that does not end in .fqz, or -f fastq or -f gz");
    }
    // (The two files of a pair that is decompressed are named with -1 and
    // -2: nothing of them goes to stdout, whatever their format.)
    if o.format != Format::Fastq && o.output.is_none() && !(o.decompress && o.pair.is_some()) && io::stdout().is_terminal() {
        die("compressed output is not written to a terminal; use -o FILE or send the output somewhere");
    }
    let fqz_out = o.format == Format::Fqz;
    if both_given && one_strand {
        die("-r and -R exclude each other");
    }
    if (both_given || one_strand) && !fqz_out {
        die(if one_strand { "-R only applies when writing a .fqz archive" } else { "-r only applies when writing a .fqz archive" });
    }
    o.both_strands = fqz_out && !one_strand;
    if one_round && !fqz_out {
        die("-F only applies when writing a .fqz archive");
    }
    o.two_rounds = fqz_out && !one_round;
    if o.cdna_asked && !fqz_out {
        die("-s only applies when writing a .fqz archive");
    }
    const PIECES: [usize; 6] = [8, 16, 32, 64, 128, 256];
    if !PIECES.contains(&o.piece) {
        die("-c must be 8, 16, 32, 64, 128 or 256");
    }
    if !PIECES.contains(&o.piece_cdna) {
        die("-C must be 8, 16, 32, 64, 128 or 256");
    }
    if let Some(flag) = piece_given.filter(|_| !fqz_out) {
        die(&format!("{flag} only applies when writing a .fqz archive"));
    }
    if o.number_ids && o.decompress {
        die("-i only applies when compressing");
    }
    if block_given && o.decompress {
        die("-b only applies when compressing");
    }
    o.block_pair = if block_given { o.block } else { PAIR_BLOCK };
    let max_level = if fqz_out { 19 } else { 9 };
    if o.level.map_or(false, |l| l < 1 || l > max_level) {
        die(&format!("-l must be between 1 and {max_level} for this output format"));
    }
    o
}

/// A size in bytes: digits, optionally followed by K, M or G (powers of 1024).
fn parse_size(text: &str) -> Option<usize> {
    let (digits, shift) = match text.as_bytes().last()? {
        b'K' | b'k' => (&text[..text.len() - 1], 10),
        b'M' | b'm' => (&text[..text.len() - 1], 20),
        b'G' | b'g' => (&text[..text.len() - 1], 30),
        _ => (text, 0),
    };
    let size = digits.parse::<usize>().ok()?.checked_mul(1 << shift)?;
    (size >= 1).then_some(size)
}

/// The input as a stream of bytes: a file or stdin, gzip-decompressed if it
/// is gzip (told by its first two bytes, not by its name).
struct Input {
    reader: Box<dyn Read>,
    name: String,
    /// Bytes still to come, if known.
    left: Option<u64>,
    /// The lines end with CR LF, as the first line shows (None: no line end
    /// was read yet). The CR of such a file is not kept: the reads are then
    /// coded like those of any other file, and the output of -d has LF.
    /// With the CR kept as a character of every line no read was merged
    /// (733,618 reads of 51 bases: 12,504,064 bytes, against 8,761,344
    /// without it).
    crlf: Option<bool>,
    /// A line that ends with spaces was seen: from then on they are taken
    /// off every line as it is read (`Blocks::found_blanks`).
    blanks: bool,
}

fn open_input(path: &Option<String>) -> Input {
    let (mut raw, name, size): (Box<dyn Read>, String, Option<u64>) = match path {
        None => (Box::new(io::stdin().lock()), "stdin".to_string(), None),
        Some(p) => {
            let file = File::open(p).unwrap_or_else(|e| die(&format!("{p}: {e}")));
            let size = file.metadata().ok().filter(|m| m.is_file()).map(|m| m.len());
            (Box::new(file), p.clone(), size)
        }
    };
    let mut start = Vec::new();
    (&mut raw).take(2).read_to_end(&mut start).unwrap_or_else(|e| die(&format!("{name}: {e}")));
    let gzip = start == [0x1f, 0x8b];
    // A zip file is not read: it may hold several files. (No FASTQ starts
    // with these two bytes: its first is '@'.)
    if start == *b"PK" {
        die(&format!("{name} is a zip file, which fqzip does not read; unzip it into fqzip: unzip -p FILE | fqzip - > out.fqz"));
    }
    let whole = io::Cursor::new(start).chain(raw);
    if gzip {
        // Multi: a gzip file may be several gzip streams one after another.
        let reader = Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, whole)));
        Input { reader, name, left: None, crlf: None, blanks: false }
    } else {
        Input { reader: Box::new(whole), name, left: size, crlf: None, blanks: false }
    }
}

impl Input {
    /// Append up to `want` more bytes to `buf`. False: the input has ended.
    fn fill(&mut self, buf: &mut Vec<u8>, want: usize) -> bool {
        let mut got = 0;
        while got < want {
            // The buffer is grown here, in steps that are filled before the
            // next one is made. Left to itself, read_to_end doubles the
            // buffer and touches all of it, which can cost a block's worth
            // of memory on an input of unknown size.
            let rest = want - got;
            let step = match self.left {
                Some(0) => rest.min(1 << 13), // only to see that the file has ended
                Some(left) => left.min(rest as u64) as usize,
                None => rest.min((buf.len() / 8).max(64 << 20)),
            };
            buf.reserve_exact(step);
            let before = buf.len();
            let n = (&mut self.reader)
                .take(step as u64)
                .read_to_end(buf)
                .unwrap_or_else(|e| die(&format!("{}: {e}", self.name)));
            self.drop_cr(buf, before, n < step);
            if self.blanks {
                // One byte back: a CR that ended the bytes before may just
                // have gone, and then the line before it ends here.
                drop_end_blanks(buf, before.saturating_sub(1).min(buf.len()), n < step);
            }
            got += n;
            self.left = match self.left {
                Some(0) if n == step => None, // longer than its size said
                Some(left) => Some(left.saturating_sub(n as u64)),
                None => None,
            };
            if n < step {
                return false;
            }
        }
        true
    }
}

impl Input {
    /// In a file whose lines end with CR LF, take the CR out of every CR LF
    /// in `buf[before..]`, which was just read; `ended`: the input ends
    /// there. Other files are left as they are, with any CR that they hold.
    fn drop_cr(&mut self, buf: &mut Vec<u8>, mut before: usize, ended: bool) {
        if self.crlf.is_none() {
            let Some(end) = buf.iter().position(|&c| c == b'\n') else { return };
            let crlf = end > 0 && buf[end - 1] == b'\r';
            if crlf {
                eprintln!("fqzip: the lines of {} end with CR LF; the CR is not kept", self.name);
            }
            self.crlf = Some(crlf);
            before = 0;
        }
        if self.crlf != Some(true) {
            return;
        }
        // The LF of a CR that ended the bytes before may have come now.
        let from = before.saturating_sub(1);
        let len = buf.len();
        let mut to = from;
        for at in from..len {
            let c = buf[at];
            let of_line_end = c == b'\r' && if at + 1 < len { buf[at + 1] == b'\n' } else { ended };
            if !of_line_end {
                buf[to] = c;
                to += 1;
            }
        }
        buf.truncate(to);
    }
}

#[inline]
fn is_blank(c: u8) -> bool {
    c == b' '
}

/// Take the spaces at the ends of the lines out of `buf`, from the line that
/// holds `buf[from]` on (spaces only: a tab stays). They are not kept, as the CR of CR LF is
/// not: the output of -d has the lines without them. A last line without a
/// newline is a whole line only if `ended`: the input ends there.
fn drop_end_blanks(buf: &mut Vec<u8>, from: usize, ended: bool) {
    let len = buf.len();
    let mut start = buf[..from].iter().rposition(|&c| c == b'\n').map_or(0, |i| i + 1);
    let mut to = start;
    while start < len {
        let end = line_end(buf, start);
        let mut keep = end;
        if end < len || ended {
            while keep > start && is_blank(buf[keep - 1]) {
                keep -= 1;
            }
        }
        buf.copy_within(start..keep, to);
        to += keep - start;
        if end < len {
            buf[to] = b'\n';
            to += 1;
        }
        start = end + 1;
    }
    buf.truncate(to);
}

/// A piece of the input made of whole records.
struct Block {
    buf: Vec<u8>,
    recs: Vec<Rec>,
    /// Number of this block, from 0.
    index: usize,
    /// Number of reads in the blocks before this one.
    first_read: u64,
    /// The input ends with this block.
    last: bool,
}

/// Cuts the input into blocks of about `size` bytes.
struct Blocks {
    input: Input,
    size: usize,
    /// Bytes read but not yet given out: the start of the next block.
    pending: Vec<u8>,
    ended: bool,
    index: usize,
    reads: u64,
}

impl Blocks {
    fn new(input: Input, size: usize) -> Blocks {
        Blocks { input, size, pending: Vec::new(), ended: false, index: 0, reads: 0 }
    }

    /// The first reads of the input, `most` at most, before any block was
    /// taken: they stay in the input, and the first block has them again.
    fn first_reads(&mut self, most: usize) -> Block {
        let mut want = 4 << 20;
        loop {
            if !self.ended && self.pending.len() < want {
                let more = want - self.pending.len();
                self.ended = !self.input.fill(&mut self.pending, more);
            }
            let (recs, used, blanks) = parse_fastq(&self.pending, self.ended, 0, most);
            if blanks {
                let mut pending = std::mem::take(&mut self.pending);
                self.found_blanks(&mut pending);
                self.pending = pending;
                continue;
            }
            if recs.len() >= most || self.ended {
                return Block { buf: self.pending[..used].to_vec(), recs, index: 0, first_read: 0, last: false };
            }
            want *= 2;
        }
    }

    /// The parser met a line that ends with a space, the first of this
    /// input: they are taken out of `buf`, all that was read so far,
    /// and out of what is read from now on as it comes. Looking for them
    /// only where the parser finds the end of a line anyway costs a file
    /// without them nothing.
    fn found_blanks(&mut self, buf: &mut Vec<u8>) {
        if !self.input.blanks {
            eprintln!("fqzip: lines of {} end with spaces; these are not kept", self.input.name);
        }
        self.input.blanks = true;
        drop_end_blanks(buf, 0, self.ended);
    }

    /// The next block, of at most `most` reads (at least 1). Dies if the
    /// input is not FASTQ.
    fn next(&mut self, most: usize) -> Block {
        let mut buf = std::mem::take(&mut self.pending);
        let mut size = self.size;
        loop {
            // One byte more than a block tells a last block that is exactly
            // full from a block with more to come.
            if !self.ended && buf.len() <= size {
                let want = size.saturating_add(1) - buf.len();
                self.ended = !self.input.fill(&mut buf, want);
            }
            let fits = self.ended && buf.len() <= size;
            let (recs, used, blanks) = parse_fastq(&buf[..buf.len().min(size)], fits, self.reads, most);
            if blanks {
                self.found_blanks(&mut buf);
                continue;
            }
            // The input ends with this block, unless the block is full of
            // reads and more than blank lines come after them.
            let last = fits && buf[used..].iter().all(|&c| c == b'\n' || c == b'\r');
            if !last && recs.is_empty() {
                // Not one whole record yet: it is longer than the block.
                size = size.saturating_mul(2);
                continue;
            }
            if !last {
                self.pending = buf[used..].to_vec();
                buf.truncate(used);
                // A block that was cut at a number of reads can be much
                // smaller than what was read for it: it does not keep the
                // room of the rest.
                if buf.capacity() - buf.len() > 1 << 20 {
                    buf.shrink_to_fit();
                }
            }
            let block = Block { buf, recs, index: self.index, first_read: self.reads, last };
            self.index += 1;
            self.reads += block.recs.len() as u64;
            return block;
        }
    }
}

/// One FASTQ record in the buffer of its block: where it starts, and the
/// lengths that lead to its lines. 24 bytes, where six offsets took 48 (2%
/// to 3.5% less memory to compress: 4.95 to 4.78 GB on 9.2 M reads of 62
/// bases), so a line is shorter than 2 GB.
#[derive(Clone, Copy)]
struct Rec {
    start: usize,
    /// From `start` to the sequence line: the ID line with its newline.
    to_seq: u32,
    /// The bases, without a '\r' at the end of their line.
    bases: u32,
    /// The third line with its newline; the top bit: a '\r' ends the
    /// sequence line.
    to_qual: u32,
    /// The quality line, without its newline.
    quals: u32,
}
const REC_CR: u32 = 1 << 31;

impl Rec {
    /// From the offsets: of the record, the sequence line, the end of the
    /// bases, the third line, the quality line and the end of that line.
    fn of(start: usize, seq_start: usize, seq_end: usize, plus_start: usize, qual_start: usize, end: usize) -> Rec {
        let small = |n: usize| u32::try_from(n).ok().filter(|&n| n < REC_CR).unwrap_or_else(|| die("a line of 2 GB or more is not supported"));
        // Between the bases and the third line: a newline, or '\r' and a newline.
        let cr = if plus_start - seq_end == 2 { REC_CR } else { 0 };
        debug_assert!(plus_start - seq_end == 1 || plus_start - seq_end == 2);
        Rec { start, to_seq: small(seq_start - start), bases: small(seq_end - seq_start), to_qual: small(qual_start - plus_start) | cr, quals: small(end - qual_start) }
    }
    #[inline(always)]
    fn seq_start(&self) -> usize {
        self.start + self.to_seq as usize
    }
    /// The end of the bases.
    #[inline(always)]
    fn seq_end(&self) -> usize {
        self.seq_start() + self.bases as usize
    }
    #[inline(always)]
    fn plus_start(&self) -> usize {
        self.seq_end() + 1 + (self.to_qual >> 31) as usize
    }
    #[inline(always)]
    fn qual_start(&self) -> usize {
        self.plus_start() + (self.to_qual & !REC_CR) as usize
    }
    /// Just past the quality line, without its newline.
    #[inline(always)]
    fn end(&self) -> usize {
        self.qual_start() + self.quals as usize
    }
    // The four lines of the record, without their newlines. A '\r' at the
    // end of a line stays part of the line (a file whose first line ends
    // with CR LF has lost them before it comes here: `Input::drop_cr`).
    fn id<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.start..self.seq_start() - 1]
    }
    fn seq_line<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.seq_start()..self.plus_start() - 1]
    }
    fn plus<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.plus_start()..self.qual_start() - 1]
    }
    fn qual<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.qual_start()..self.end()]
    }
}

/// Gives the memory that was freed back to the system. The allocator of
/// glibc keeps what it is given back in pieces that are not at the end of
/// its heap: after the sequences of a large pair were decoded that was 6 GB
/// of 25 GB (35.7 M pairs of 100 bases), which the next step then asked the
/// system for again. Nothing on other systems.
fn give_back_memory() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        extern "C" {
            fn malloc_trim(pad: usize) -> i32;
        }
        // SAFETY: a call of the C library that takes a number and touches
        // no memory that is in use.
        unsafe {
            malloc_trim(0);
        }
    }
}

/// Asks for the memory at `at` before it is used (a prefetch: it reads
/// nothing that the program can see, and an address of no memory is ignored).
#[inline(always)]
fn ask_for<T>(at: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: a prefetch does not fault, whatever the address.
    unsafe {
        std::arch::x86_64::_mm_prefetch(at as *const i8, std::arch::x86_64::_MM_HINT_T0)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let _ = at;
}

/// Offset of the next '\n' at or after `from`, or the buffer length.
#[inline]
fn line_end(buf: &[u8], from: usize) -> usize {
    match memchr::memchr(b'\n', &buf[from..]) {
        Some(i) => from + i,
        None => buf.len(),
    }
}

#[inline]
fn strip_cr(buf: &[u8], start: usize, end: usize) -> usize {
    if end > start && buf[end - 1] == b'\r' {
        end - 1
    } else {
        end
    }
}

/// The records at the start of `buf`, and how many bytes they take.
/// `at_end`: the input ends where `buf` ends. Otherwise more may follow, and
/// parsing stops before a record that is not all there yet. A last line
/// without a newline and blank lines after the last record are accepted only
/// at the end of the input. `reads_before` counts the records before `buf`,
/// for error messages. No more than `most` records are taken. The third
/// value: parsing stopped before a record with a line that ends with a
/// space, which the caller is to take out.
fn parse_fastq(buf: &[u8], at_end: bool, reads_before: u64, most: usize) -> (Vec<Rec>, usize, bool) {
    let mut recs = Vec::new();
    let mut p = 0;
    let n = buf.len();
    while p < n {
        if recs.len() == most {
            // As many reads as were asked for: the rest is for the next block.
            return (recs, p, false);
        }
        let bad = |what: &str| -> ! { die(&format!("record {}: {what}", reads_before + recs.len() as u64 + 1)) };
        // What to do when `buf` ends inside a record.
        macro_rules! cut_off {
            () => {{
                if at_end {
                    bad("file ends inside a record");
                }
                return (recs, p, false);
            }};
        }
        // Allow blank lines only at the very end of the file.
        if buf[p] == b'\n' || buf[p] == b'\r' {
            if buf[p..].iter().all(|&c| c == b'\n' || c == b'\r') {
                if at_end {
                    break;
                }
                // Whether this is the end shows in the next block.
                return (recs, p, false);
            }
            bad("unexpected blank line");
        }
        if buf[p] != b'@' {
            bad("header line does not start with '@' (multi-line FASTQ is not supported)");
        }
        let e1 = line_end(buf, p);
        if e1 >= n {
            cut_off!();
        }
        let s2 = e1 + 1;
        let e2 = line_end(buf, s2);
        if e2 >= n {
            cut_off!();
        }
        let s3 = e2 + 1;
        if s3 >= n {
            cut_off!();
        }
        if buf[s3] != b'+' {
            bad("third line does not start with '+' (multi-line FASTQ is not supported)");
        }
        let e3 = line_end(buf, s3);
        if e3 >= n {
            cut_off!();
        }
        let s4 = e3 + 1;
        let e4 = line_end(buf, s4);
        if e4 >= n && !at_end {
            // The quality line may go on in the next block.
            return (recs, p, false);
        }
        // A line of this record ends with a space. Such spaces are not
        // kept: who reads the input takes them out of all of it and parses
        // again from here. (Every index is that of a byte of the record:
        // a line starts after a newline, or with '@' or '+'.)
        if is_blank(buf[e1 - 1]) || is_blank(buf[e2 - 1]) || is_blank(buf[e3 - 1]) || is_blank(buf[e4 - 1]) {
            return (recs, p, true);
        }
        let seq_end = strip_cr(buf, s2, e2);
        if seq_end - s2 != strip_cr(buf, s4, e4) - s4 {
            bad("sequence and quality lengths differ");
        }
        recs.push(Rec::of(p, s2, seq_end, s3, s4, e4));
        p = e4 + 1;
    }
    (recs, n, false)
}

/// splitmix64 finalizer: a cheap, well-mixed 64-bit hash.
#[inline]
fn mix(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// The seed of hash function number `i`.
fn seed(i: u64) -> u64 {
    mix((i + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)) | 1
}

const NO_KMER: u64 = u64::MAX;
const LOW40: u64 = (1 << 40) - 1;

fn base_table() -> [u8; 256] {
    let mut t = [4u8; 256];
    for (c, v) in [(b'A', 0), (b'C', 1), (b'G', 2), (b'T', 3)] {
        t[c as usize] = v;
        t[c.to_ascii_lowercase() as usize] = v;
    }
    t
}

/// Fill `mins` with the minimum hash of the read's k-mers under each seed.
/// Returns the tie-break value taken from the first seed's minimizer: the
/// offset inverted, so that an ascending sort puts reads in order of their
/// start position on the genome, and below it one bit that says whether the
/// read is to be reverse-complemented.
/// That bit is only ever set with `both_strands`: then the canonical form of
/// each k-mer is hashed, so a read and its reverse complement get the same
/// minimums, and a read whose minimizer is on the other strand is marked; its
/// offset is the one it has after reverse-complementing.
/// K-mers containing anything but A/C/G/T are skipped; a read with no valid
/// k-mer keeps NO_KMER and sorts last.
fn read_key(seq: &[u8], k: usize, seeds: &[u64], tab: &[u8; 256], mins: &mut [u64], both_strands: bool) -> u64 {
    for m in mins.iter_mut() {
        *m = NO_KMER;
    }
    let mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let (mut fwd, mut rev) = (0u64, 0u64);
    let mut valid = 0usize;
    let (mut best_pos, mut best_strand) = (0u64, 0u64);
    for (i, &c) in seq.iter().enumerate() {
        let b = tab[c as usize];
        if b > 3 {
            valid = 0;
            fwd = 0;
            rev = 0;
            continue;
        }
        fwd = ((fwd << 2) | b as u64) & mask;
        rev = (rev >> 2) | ((3 - b as u64) << rc_shift);
        valid += 1;
        if valid < k {
            continue;
        }
        let (canon, strand) = if !both_strands || fwd <= rev { (fwd, 0u64) } else { (rev, 1u64) };
        let h0 = mix(canon.wrapping_add(seeds[0]));
        if h0 < mins[0] {
            mins[0] = h0;
            best_pos = (i + 1 - k) as u64;
            best_strand = strand;
        }
        for j in 1..seeds.len() {
            let h = mix(canon.wrapping_add(seeds[j]));
            if h < mins[j] {
                mins[j] = h;
            }
        }
    }
    // In a flipped read the minimizer starts k + offset before the end.
    let oriented = if best_strand == 1 { seq.len() as u64 - k as u64 - best_pos } else { best_pos };
    (LOW40 - oriented.min(LOW40)) << 1 | best_strand
}

fn gzp_err(e: gzp::GzpError) -> io::Error {
    io::Error::new(io::ErrorKind::Other, e.to_string())
}

/// A gzip writer that compresses blocks on `threads` threads (gzp library,
/// with libdeflate). The output is a gzip file of many members, one for
/// each block, which gzip, zcat and this program read as one; it does not
/// depend on `threads`.
fn par_gzip<W: Write + Send + 'static>(writer: W, level: u32, threads: usize) -> io::Result<ParCompress<Mgzip>> {
    Ok(ParCompressBuilder::new()
        .num_threads(threads)
        .map_err(gzp_err)?
        .compression_level(Compression::new(level))
        .from_writer(writer))
}

/// FASTQ text output to `path` (stdout if none): gzip-compressed when the name
/// ends in .gz, plain otherwise. It is opened at the first use, so that a run
/// that fails before it has anything to write leaves no file behind.
struct TextOut<'a> {
    /// None: stdout.
    path: Option<&'a str>,
    /// What is written goes nowhere (-t).
    nowhere: bool,
    gzip: bool,
    level: u32,
    threads: usize,
    open: Option<OpenOut>,
}

enum OpenOut {
    Plain(BufWriter<Box<dyn Write + Send>>),
    Gzip(ParCompress<Mgzip>),
}

impl<'a> TextOut<'a> {
    fn new(o: &'a Opts) -> TextOut<'a> {
        TextOut::to(o, o.output.as_deref(), o.format == Format::Gzip)
    }

    fn to(o: &Opts, path: Option<&'a str>, gzip: bool) -> TextOut<'a> {
        TextOut { path, nowhere: o.test, gzip, level: o.level.unwrap_or(GZIP_DEFAULT_LEVEL), threads: o.threads, open: None }
    }

    fn writer(&mut self) -> io::Result<&mut dyn Write> {
        if self.open.is_none() {
            let raw: Box<dyn Write + Send> = match self.path {
                _ if self.nowhere => Box::new(io::sink()),
                Some(p) => {
                    let file = File::create(p).map_err(|e| io::Error::new(e.kind(), format!("{p}: {e}")))?;
                    made_output(p);
                    Box::new(file)
                }
                None => Box::new(io::stdout()),
            };
            self.open = Some(if self.gzip {
                OpenOut::Gzip(par_gzip(raw, self.level, self.threads)?)
            } else {
                OpenOut::Plain(BufWriter::with_capacity(1 << 22, raw))
            });
        }
        Ok(match self.open.as_mut().unwrap() {
            OpenOut::Plain(out) => out as &mut dyn Write,
            OpenOut::Gzip(out) => out as &mut dyn Write,
        })
    }

    /// Give up on the output: remove what was written of the file, if any.
    fn discard(mut self) {
        if let (Some(open), Some(path)) = (self.open.take(), self.path) {
            drop(open);
            // Only a file of its own: never /dev/stdout or the like.
            if std::fs::symlink_metadata(path).map_or(false, |m| m.is_file()) {
                let _ = std::fs::remove_file(path);
            }
        }
    }

    fn finish(mut self) -> io::Result<()> {
        self.writer()?; // an output with nothing in it is still made
        match self.open.take().unwrap() {
            OpenOut::Plain(mut out) => out.flush(),
            // finish() writes the gzip trailer; without it the file is truncated.
            OpenOut::Gzip(mut out) => out.finish().map_err(gzp_err),
        }
    }
}

/// The first member of an archive: its name is the first bytes of the file
/// and so tells what the file is; its content tells the version of the format.
const FQZ_MAGIC: &str = "fqzip";
const FQZ_MAGIC_TEXT: &[u8] = b"fqzip archive format 1\n";

// Streams inside a .fqz archive. A member is named <stream>.<codec>, so the
// codec of one stream can change later without breaking old readers silently.
/// IDs without '@', token-coded (idcodec).
const FQZ_NAME_TOKENS: &str = "nametok";
/// No IDs stored: the reads are numbered (number_id). One byte, a version.
const FQZ_NAME_NUMBERS: &str = "namenum";
const NAME_NUMBERS_VERSION: u8 = 1;
/// In a block of the second file of a pair, in place of the IDs: they are
/// made from those of the same reads of the first file. A version byte, the
/// number of reads of the block as a varint, the rule (see `MateRule`: the
/// same ID, or one byte of it changed), and if the rule does not make the
/// ID of every read, those reads with what differs (see `MateDiff`).
/// Measured on single-cell reads (10x 3' v3, 33.4 M pairs): the IDs of the
/// second file take 54 MB of its 470 MB when stored; on spatial reads
/// (Visium, 11.7 M pairs) 20 MB of 122 MB.
const FQZ_NAME_MATE: &str = "namemate";
/// Where no rule makes every ID of a block: a rule is looked for in the
/// first reads, this many, at the first places where the two IDs differ,
/// this many, and the one kept is the one that leaves the least to store
/// for the first reads, this many.
const MATE_RULE_TRIED: usize = 16;
const MATE_RULE_PLACES: usize = 4;
const MATE_RULE_SAMPLE: usize = 1000;
/// The IDs of a block are made from those of the first file if the bytes
/// that have to be stored for it are at most one in this many of the
/// block's ID bytes; else they are stored as those of any file. (Set by
/// thought, not by measurement: IDs that share less than three quarters
/// are not the IDs of the same reads.)
const MATE_DIFF_MOST: usize = 4;
const NAME_MATE_VERSION: u8 = 1;
/// What the names of the members of the two files of a pair start with.
const MATE_PREFIX: [&str; 2] = ["1/", "2/"];
/// What the names of the members start with when the sequences of the two
/// files of a pair are stored together (pairs.rs): the sequences of a block
/// are those of both files, and what else a block holds of each file is
/// named with the prefix of the file after the name of the block.
const PAIR_PREFIX: &str = "12/";
/// Which pairs of a block are stored as one sequence, and how such a
/// sequence is cut into its two reads (pairs.rs).
const FQZ_PAIRS: &str = "pairs";
/// How many of the first pairs are looked at to see whether one of the
/// two files holds barcodes or UMIs: only then are the sequences of a
/// pair stored apart.
const PAIR_SAMPLE: usize = 10_000;
/// Where each read sits in the contigs (FQZ_CONTIG_MIX; see contigs.rs).
const FQZ_SEQ_LAYOUT: &str = "seqpos";
/// What was cut off the reads before they were merged into contigs (adapters
/// and what follows them; see adapters.rs): these tails as a stream of the
/// short-read coder.
const FQZ_TAIL_MODEL: &str = "tailcm";
/// The same tails one per line, if that coder cannot take them.
const FQZ_TAIL: &str = "tail";
/// The reads that lie on a contig although one of their bases differs from
/// it: which reads, where, and the base (see contigs.rs).
const FQZ_MISMATCH: &str = "mismatch";
/// Sequences one per line: files whose sequence lines end in a carriage
/// return, and short reads that the context model cannot take.
const FQZ_SEQ: &str = "seq";
/// The reads of a block of short reads, coded with a context model
/// (seqcodec), in the original order.
const FQZ_SEQ_MODEL: &str = "seqcm";
/// Qualities coded with the context model (qualcodec); lengths come from the
/// sequences.
const FQZ_QUAL_MODEL: &str = "qualcm";
/// Qualities joined without separators; lengths come from the sequences.
/// Written when the context model cannot take them.
const FQZ_QUAL_JOINED: &str = "qualcat";
/// Qualities one per line: files where a quality line is not as long as its
/// sequence line.
const FQZ_QUAL: &str = "qual";
/// Third lines of the records; only stored when some are not a bare "+".
const FQZ_PLUS: &str = "plus";
/// Original index of each stored read. Without it (a block of short reads)
/// the IDs are in the same order as the other streams. It may hold
/// fewer reads than there are: the last reads of the layout, which are
/// alone in their contigs, are then the ones it does not name, in rising
/// order.
const FQZ_ORDER: &str = "order";
/// The read numbers of the last reads of the layout, which are alone in
/// their contigs and in rising order: the first as a varint, then each one's step from the one
/// before. The order stream then holds the reads before them only. Written
/// for a sorted part, whose reads are some of the file's; where the reads
/// are all those of a block (an archive of one block), the numbers are the
/// ones that the order stream lacks, and the stream is left out.
const FQZ_ORDER_UP: &str = "orderup";
/// For the sequences of the two files of a pair: one number a sequence that
/// the order stream describes (a varint). 0: its number in the file is the
/// next of the order stream. t > 0: its mate is t / 2 sequences before it,
/// and its own number is the mate's plus 1 (t even) or minus 1 (t odd). The
/// contigs follow the mates (contigs::follow_mates), so the mate is often
/// near, and this number takes a byte or two where the read's own takes
/// three.
const FQZ_ORDER_MATE: &str = "ordermate";
/// A mate further back than this has its number written: the distance
/// would take as many bytes.
const MATE_FAR: usize = 1 << 13;
/// The contigs of one file are written in an order that follows what they
/// have in common (contigs::Follow::Alike) only when their text is more
/// than one and a half blocks of the contig coder: this many half blocks.
/// With little text beyond the first block the order gains little: with
/// 1.1 and 1.3 blocks (3' cDNA) the archive got 0.06% and 0.27% smaller,
/// for 2 to 3 s more of 21 and 4% more CPU seconds. Above that it depends
/// on the reads: of a genome, with 2.0, 2.9 and 4.2 blocks, 2.0%, 3.6% and
/// 4.2%; single-cell cDNA with 5.0 blocks 1.6%; 2.85 M reads of 301 bases
/// with 4.7 blocks nothing.
const ALIKE_HALF_BLOCKS: usize = 3;

/// The order stream of the sequences of a pair of files, and FQZ_ORDER_MATE.
/// `order`: the number of each sequence, in the order of the layout; of the
/// last `lone` nothing is stored. `kinds`: what each is, by its number.
fn mate_order(order: &[u32], lone: usize, kinds: &[u8]) -> (Vec<u32>, Vec<u8>) {
    let described = &order[..order.len() - lone];
    let mut place = vec![u32::MAX; order.len()];
    described.iter().enumerate().for_each(|(p, &x)| place[x as usize] = p as u32);
    let (mut numbers, mut tokens) = (Vec::new(), Vec::with_capacity(described.len()));
    for (p, &x) in described.iter().enumerate() {
        let mate = match kinds[x as usize] {
            pairs::FIRST => Some(x + 1),
            pairs::SECOND => Some(x - 1),
            _ => None,
        };
        match mate.map(|y| (y, place[y as usize] as usize)).filter(|&(_, q)| q < p && p - q < MATE_FAR) {
            Some((y, q)) => push_varint(&mut tokens, (2 * (p - q) + (y > x) as usize) as u64),
            None => {
                tokens.push(0);
                numbers.push(x);
            }
        }
    }
    (numbers, tokens)
}

/// Inverse of `mate_order`: the numbers of the described sequences, as the
/// byte planes that the order stream has without FQZ_ORDER_MATE.
fn mate_order_planes(planes: &[u8], mut tokens: &[u8]) -> io::Result<Vec<u8>> {
    let bad = || corrupt("the order of the sequences of a pair is damaged");
    if planes.len() % 4 != 0 {
        return Err(bad());
    }
    let m = planes.len() / 4;
    let mut written = (0..m).map(|j| u32::from_le_bytes([planes[j], planes[m + j], planes[2 * m + j], planes[3 * m + j]]));
    let mut all: Vec<u32> = Vec::with_capacity(tokens.len());
    while !tokens.is_empty() {
        let (t, rest) = take_varint(tokens).ok_or_else(bad)?;
        tokens = rest;
        let x = match t {
            0 => written.next(),
            t => {
                let back = usize::try_from(t >> 1).ok().filter(|&d| d >= 1 && d <= all.len()).ok_or_else(bad)?;
                let mate = all[all.len() - back];
                if t & 1 == 0 { mate.checked_add(1) } else { mate.checked_sub(1) }
            }
        };
        all.push(x.ok_or_else(bad)?);
    }
    if written.next().is_some() {
        return Err(bad());
    }
    Ok(order_to_planes(&all))
}
/// Where the letters of the block's reads were that are not A, C, G or T,
/// and which: they are stored as A (nbases.rs). In the order of the file.
const FQZ_N_PLACES: &str = "letters";
/// Sequences merged into contigs, one contig per line as text, coded by
/// following earlier places on either strand and,
/// where there is none, by two mixed contexts (basecodec.rs).
const FQZ_CONTIG_MIX: &str = "contigmx";
/// Last member of every archive: a version byte, the number of blocks (1 if
/// the members have no block names) and the number of reads; of the two
/// files together if the archive holds a pair. Then the names of all other
/// members, each followed by a newline.
const FQZ_BLOCKS_END: &str = "blocks.raw";
const BLOCKS_END_VERSION: u8 = 3;

/// The members of block number `block` are named with this in front.
fn block_prefix(block: usize) -> String {
    format!("b{block:05}/")
}

/// In a block whose sequences are not stored with it but in the sorted parts
/// of the archive (the sequences were sorted over the whole file): a version
/// byte and the number of reads of the block, as a varint.
const FQZ_SORTED: &str = "sorted";
const SORTED_VERSION: u8 = 1;

/// The members of sorted part number `part` are named with this in front.
/// The parts come before the blocks, also when the members of an archive are
/// put in the order of their names.
fn part_prefix(part: usize) -> String {
    format!("a{part:05}/")
}

/// Where temporary files go: the directory given with -T, else $TMPDIR, else
/// the directory of the output file (of the first one, with -d on a pair),
/// else the current directory.
fn temp_dir(o: &Opts) -> PathBuf {
    let from_env = || env::var_os("TMPDIR").filter(|dir| !dir.is_empty()).map(PathBuf::from);
    let by_output = || {
        // A pair that is decompressed has two output files: the first.
        let output = o.output.as_deref().or(o.pair.as_ref().filter(|_| o.decompress).map(|(first, _)| first.as_str()));
        let parent = Path::new(output?).parent()?;
        Some(if parent.as_os_str().is_empty() { PathBuf::from(".") } else { parent.to_path_buf() })
    };
    (o.tmp.as_deref().map(PathBuf::from)).or_else(from_env).or_else(by_output).unwrap_or_else(|| PathBuf::from("."))
}

/// How many bytes the number of a read takes in the order stream of a sorted
/// part, for a file of `reads` reads: as many as the largest number needs,
/// and at least the 4 that the order stream of a block has.
fn index_planes(reads: u64) -> usize {
    let bits = 64 - reads.saturating_sub(1).leading_zeros() as usize;
    ((bits + 7) / 8).max(4)
}

/// Read numbers as byte planes, like `order_to_planes`, `planes` bytes each.
fn index_to_planes(index: &[u64], planes: usize) -> Vec<u8> {
    let n = index.len();
    let mut out = vec![0u8; planes * n];
    for (j, &x) in index.iter().enumerate() {
        for (p, b) in x.to_le_bytes().into_iter().take(planes).enumerate() {
            out[p * n + j] = b;
        }
    }
    out
}

fn push_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8 & 0x7f) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

/// The varint at the start of `data`, and what follows it.
fn take_varint(data: &[u8]) -> Option<(u64, &[u8])> {
    let mut v = 0u64;
    for (i, &b) in data.iter().enumerate().take(10) {
        v |= ((b & 0x7f) as u64) << (7 * i);
        if b < 0x80 {
            return Some((v, &data[i + 1..]));
        }
    }
    None
}

/// Window for zstd's long-distance matching on the sequences, as a power of
/// two (128 MB). 27 is the largest that plain `zstd -d` accepts without flags.
const SEQ_WINDOW_LOG: u32 = 27;

/// Compress what `body` writes with zstd and return the result. At least one
/// worker thread is always used, so the output does not depend on `threads`.
fn zstd_to_vec(
    level: u32,
    threads: usize,
    long_range: bool,
    body: impl FnOnce(&mut dyn Write) -> io::Result<()>,
) -> io::Result<Vec<u8>> {
    let mut out = zstd::stream::write::Encoder::new(Vec::new(), level as i32)?;
    out.multithread(threads.max(1) as u32)?;
    out.include_checksum(true)?;
    if long_range {
        out.long_distance_matching(true)?;
        out.window_log(SEQ_WINDOW_LOG)?;
    }
    body(&mut out)?;
    out.finish()
}

/// Decompress one archive member according to its extension.
fn unpack_member(name: &str, data: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    if name.ends_with(".zst") {
        zstd::stream::read::Decoder::new(data)?.read_to_end(&mut out)?;
    } else if name.ends_with(".raw") {
        // The contigs come out as text, one per line: decoded here, on this
        // member's thread, beside the other streams.
        match name.rsplit('/').next().unwrap_or(name).strip_suffix(".raw") {
            Some(FQZ_CONTIG_MIX) => out = basecodec::decode(data)?,
            _ => out.extend_from_slice(data),
        }
    } else {
        return Err(corrupt(&format!("unknown member {name} (made by a newer fqzip?)")));
    }
    Ok(out)
}

/// The order as four byte planes: the lowest byte of every index, then the
/// next byte of every index, and so on. The high planes are nearly constant
/// and the low ones nearly random, which gzip handles better apart.
fn order_to_planes(order: &[u32]) -> Vec<u8> {
    let n = order.len();
    let mut planes = vec![0u8; 4 * n];
    for (j, &x) in order.iter().enumerate() {
        for (p, b) in x.to_le_bytes().into_iter().enumerate() {
            planes[p * n + j] = b;
        }
    }
    planes
}

/// Rising numbers as varints: the first, then each one's step from the one
/// before it.
fn rising_numbers(numbers: impl Iterator<Item = u64>) -> Vec<u8> {
    let mut out = Vec::new();
    let mut prev = 0;
    for x in numbers {
        push_varint(&mut out, x - prev);
        prev = x;
    }
    out
}

/// Inverse of `rising_numbers`; after the first, a step of 0 is an error.
fn read_rising(mut data: &[u8]) -> io::Result<Vec<u64>> {
    let bad = || corrupt("the stream of rising read numbers is damaged");
    let mut out: Vec<u64> = Vec::new();
    while !data.is_empty() {
        let (step, rest) = take_varint(data).ok_or_else(bad)?;
        let x = match out.last() {
            Some(_) if step == 0 => return Err(bad()),
            Some(&prev) => prev.checked_add(step).ok_or_else(bad)?,
            None => step,
        };
        out.push(x);
        data = rest;
    }
    Ok(out)
}

/// Inverse of `order_to_planes`, also checking that the result is a
/// permutation of 0..n. The planes may hold fewer than n reads: the last
/// reads are then the ones that they do not name, in rising order. Returns,
/// for each original index, the stored position.
fn planes_to_positions(planes: &[u8], n: usize) -> io::Result<Vec<u32>> {
    let m = planes.len() / 4;
    if n.checked_sub(m).filter(|_| planes.len() % 4 == 0).is_none() {
        return Err(corrupt("the order stream does not match the number of reads"));
    }
    const UNSET: u32 = u32::MAX;
    let mut pos = vec![UNSET; n];
    let stored = (0..m).map(|j| u32::from_le_bytes([planes[j], planes[m + j], planes[2 * m + j], planes[3 * m + j]]) as u64);
    for (j, x) in stored.enumerate() {
        if x >= n as u64 || pos[x as usize] != UNSET {
            return Err(corrupt("the order stream is not a valid read order"));
        }
        pos[x as usize] = j as u32;
    }
    // The reads not named: in the order of their numbers, after the others.
    for (place, at) in pos.iter_mut().filter(|at| **at == UNSET).enumerate() {
        *at = (m + place) as u32;
    }
    Ok(pos)
}

/// Append the ID that -i gives to the read with index `i` in the input file:
/// `i` written with the digits 0-9, A-Z, a-z (base 62).
fn push_number_id(out: &mut Vec<u8>, mut i: u64) {
    const DIGITS: &[u8; 62] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
    let mut digits = [0u8; 11]; // 62^11 > 2^64
    let mut at = digits.len();
    loop {
        at -= 1;
        digits[at] = DIGITS[(i % 62) as usize];
        i /= 62;
        if i == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[at..]);
}

/// Write the given lines, each followed by a newline.
fn write_lines<'a>(out: &mut dyn Write, lines: impl Iterator<Item = &'a [u8]>) -> io::Result<()> {
    let mut out = BufWriter::with_capacity(1 << 16, out);
    for line in lines {
        out.write_all(line)?;
        out.write_all(b"\n")?;
    }
    out.flush()
}

/// What the contig merging needs to know about the j-th read of the order.
struct Groups<'a> {
    /// Does it belong to the same run as the read before it.
    same_group: &'a (dyn Fn(usize) -> bool + Sync),
    /// Where the minimizer starts in it (after flipping).
    offset: &'a (dyn Fn(usize) -> usize + Sync),
    /// Is it to be reverse-complemented.
    flip: &'a (dyn Fn(usize) -> bool + Sync),
    /// The key of a contig in a round, if the contigs are to be merged again.
    /// `again(round, contig)`: the rounds are counted from 0, and each has a
    /// hash function of its own.
    again: Option<&'a (dyn Fn(u64, &[u8]) -> contigs::Key + Sync)>,
    /// For the sequences of the two files of a pair, which are numbered
    /// one after another: what each is (pairs::FIRST, SECOND or JOINED), by
    /// its number. The contigs are then put in an order that follows the
    /// mates.
    mates: Option<&'a [u8]>,
}

/// How the sequences of a block are stored.
#[derive(Clone, Copy)]
enum SeqMode<'a> {
    /// Reordered, merged into contigs as the groups say, and stored with
    /// their order (one per line if some line ends in a carriage return).
    Merge(&'a Groups<'a>),
    /// In file order: by the short-read coder, or one per line.
    InOrder,
    /// Not with the block: the whole-file sort has them (see sorting.rs).
    /// The other streams of the block are then in file order.
    Elsewhere,
}

/// How the IDs of a block are stored.
#[derive(Clone, Copy)]
enum IdsAs<'a> {
    /// Token-coded (idcodec).
    Coded,
    /// Not at all: -d makes numbers (-i). The third lines go with them.
    Numbers,
    /// As a rule that makes them from the IDs of the other file of the pair:
    /// the content of the member that says so.
    OfMate(&'a [u8]),
    /// There are none: the block holds sequences and nothing else, those of
    /// the two files of a pair. No qualities and third lines either.
    None,
}

/// How the IDs of the second file of a pair follow from those of the first:
/// they are the same, or the same but for one byte, which is `byte` in the
/// second file and stands at the same place in every ID of the block. The
/// place is counted from where IDs of different lengths agree: the end
/// (`.../1` and `.../2`), the last space (`... 1:N:0:ACGT` and
/// `... 2:N:0:ACGT`, with any index after it) or the first space
/// (`run.7.1 length=100` and `run.7.2 length=100`).
#[derive(Clone, Copy, PartialEq, Debug)]
enum MateRule {
    Same,
    /// The byte this far before the end; 1 is the last byte.
    FromEnd(usize, u8),
    /// The byte this far after the last space; 0 is the byte next to it.
    AfterLastSpace(usize, u8),
    /// The byte this far before the first space; 1 is the byte next to it.
    BeforeFirstSpace(usize, u8),
    /// The same from the other space of an ID with more than one: after
    /// the first (`name 1:N:0:ACGT length=28`) and before the last
    /// (`name/1 length=28`).
    AfterFirstSpace(usize, u8),
    BeforeLastSpace(usize, u8),
}

impl MateRule {
    /// Where the byte that differs is in `id`, if the ID has that place.
    #[inline]
    fn place(&self, id: &[u8]) -> Option<usize> {
        match *self {
            MateRule::Same => None,
            MateRule::FromEnd(d, _) => id.len().checked_sub(d),
            MateRule::AfterLastSpace(d, _) => id.iter().rposition(|&c| c == b' ').and_then(|s| (s + 1).checked_add(d)),
            MateRule::BeforeFirstSpace(d, _) => id.iter().position(|&c| c == b' ').and_then(|s| s.checked_sub(d)),
            MateRule::AfterFirstSpace(d, _) => id.iter().position(|&c| c == b' ').and_then(|s| (s + 1).checked_add(d)),
            MateRule::BeforeLastSpace(d, _) => id.iter().rposition(|&c| c == b' ').and_then(|s| s.checked_sub(d)),
        }
        .filter(|&at| at < id.len())
    }

    fn byte(&self) -> u8 {
        match *self {
            MateRule::Same => 0,
            MateRule::FromEnd(_, b)
            | MateRule::AfterLastSpace(_, b)
            | MateRule::BeforeFirstSpace(_, b)
            | MateRule::AfterFirstSpace(_, b)
            | MateRule::BeforeLastSpace(_, b) => b,
        }
    }

    /// Does the rule make `second` from `first`.
    #[inline]
    fn holds(&self, first: &[u8], second: &[u8]) -> bool {
        if *self == MateRule::Same {
            return first == second;
        }
        match self.place(first) {
            Some(at) => first.len() == second.len() && second[at] == self.byte() && first[..at] == second[..at] && first[at + 1..] == second[at + 1..],
            None => false,
        }
    }

    /// The rules that make `second` from `first`: those to try on a block.
    fn candidates(first: &[u8], second: &[u8]) -> Vec<MateRule> {
        if first == second {
            return vec![MateRule::Same];
        }
        if first.len() != second.len() {
            return Vec::new();
        }
        let mut differ = (0..first.len()).filter(|&at| first[at] != second[at]);
        let (Some(at), None) = (differ.next(), differ.next()) else { return Vec::new() };
        MateRule::at(first, at, second[at])
    }

    /// The rules that put `byte` at place `at` of `first`, one for each way
    /// of counting that the ID allows.
    fn at(first: &[u8], at: usize, byte: u8) -> Vec<MateRule> {
        let mut rules = vec![MateRule::FromEnd(first.len() - at, byte)];
        let (first_space, last_space) = (first.iter().position(|&c| c == b' '), first.iter().rposition(|&c| c == b' '));
        if let Some(space) = last_space.filter(|&space| space < at) {
            rules.push(MateRule::AfterLastSpace(at - space - 1, byte));
        }
        if let Some(space) = first_space.filter(|&space| space > at) {
            rules.push(MateRule::BeforeFirstSpace(space - at, byte));
        }
        if first_space != last_space {
            if let Some(space) = first_space.filter(|&space| space < at) {
                rules.push(MateRule::AfterFirstSpace(at - space - 1, byte));
            }
            if let Some(space) = last_space.filter(|&space| space > at) {
                rules.push(MateRule::BeforeLastSpace(space - at, byte));
            }
        }
        rules
    }

    /// The content of the member that holds the rule, for a block of so
    /// many reads.
    fn to_member(&self, reads: usize) -> Vec<u8> {
        let mut member = vec![NAME_MATE_VERSION];
        push_varint(&mut member, reads as u64);
        let (kind, d) = match *self {
            MateRule::Same => (0, 0),
            MateRule::FromEnd(d, _) => (1, d),
            MateRule::AfterLastSpace(d, _) => (2, d),
            MateRule::BeforeFirstSpace(d, _) => (3, d),
            MateRule::AfterFirstSpace(d, _) => (4, d),
            MateRule::BeforeLastSpace(d, _) => (5, d),
        };
        member.push(kind);
        if kind != 0 {
            push_varint(&mut member, d as u64);
            member.push(self.byte());
        }
        member
    }

    /// The rule of a member, the number of reads of its block, and the
    /// reads whose ID the rule does not make, if there are any.
    fn from_member(member: &[u8]) -> io::Result<(MateRule, usize, Option<MateDiff>)> {
        let bad = || io::Error::new(io::ErrorKind::InvalidData, "the rule is damaged");
        let rest = match member.split_first() {
            Some((&NAME_MATE_VERSION, rest)) => rest,
            _ => return Err(io::Error::new(io::ErrorKind::InvalidData, "unknown format version (made by a newer fqzip?)")),
        };
        let (reads, rest) = take_varint(rest).filter(|&(reads, _)| reads <= u32::MAX as u64).ok_or_else(bad)?;
        let (&kind, rest) = rest.split_first().ok_or_else(bad)?;
        let (rule, rest) = if kind == 0 {
            (MateRule::Same, rest)
        } else {
            let (d, byte, rest) = match take_varint(rest) {
                Some((d, [byte, rest @ ..])) if d <= u32::MAX as u64 => (d as usize, *byte, rest),
                _ => return Err(bad()),
            };
            // A newline would cut an ID in two.
            if byte == b'\n' {
                return Err(bad());
            }
            let rule = match kind {
                1 if d >= 1 => MateRule::FromEnd(d, byte),
                2 => MateRule::AfterLastSpace(d, byte),
                3 if d >= 1 => MateRule::BeforeFirstSpace(d, byte),
                4 => MateRule::AfterFirstSpace(d, byte),
                5 if d >= 1 => MateRule::BeforeLastSpace(d, byte),
                _ => return Err(bad()),
            };
            (rule, rest)
        };
        let diff = if rest.is_empty() { None } else { Some(MateDiff::unpack(rest, reads as usize)?) };
        Ok((rule, reads as usize, diff))
    }

    /// The IDs of the second file, one per line, from those of the first
    /// (`ids`, one per line): those of `reads` reads, of which the first is
    /// line number `skip`. The other lines are those of reads of other
    /// blocks of the second file, which may have a rule of their own.
    /// `diff`: the reads whose ID is not what the rule makes.
    fn make(&self, mut ids: Vec<u8>, skip: usize, reads: usize, diff: Option<&MateDiff>) -> io::Result<Vec<u8>> {
        let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidData, msg.to_string());
        let no_place = || invalid("an ID of the first file does not have the place that the rule names");
        let too_few = || invalid("the first file does not have the IDs of these reads");
        let (mut start, mut line) = (0, 0);
        while line < skip && start < ids.len() {
            start = line_end(&ids, start) + 1;
            line += 1;
        }
        let from = start.min(ids.len());
        let Some(diff) = diff else {
            // The IDs are changed where they are.
            let mut made = 0;
            while made < reads && start < ids.len() {
                let end = line_end(&ids, start);
                if *self != MateRule::Same {
                    let at = self.place(&ids[start..end]).ok_or_else(no_place)?;
                    ids[start + at] = self.byte();
                }
                made += 1;
                start = end + 1;
            }
            if made < reads {
                return Err(too_few());
            }
            let to = start.min(ids.len());
            if from == 0 && to == ids.len() {
                return Ok(ids);
            }
            return Ok(ids[from..to].to_vec());
        };
        // Some IDs are of another length: they are written anew.
        let mut out = Vec::with_capacity(ids.len() - from + diff.mids.len());
        let (mut next, mut mid_at) = (0, 0);
        for i in 0..reads {
            if start >= ids.len() {
                return Err(too_few());
            }
            let end = line_end(&ids, start);
            let at = self.place(&ids[start..end]);
            if let Some(at) = at {
                ids[start + at] = self.byte();
            }
            let made = &ids[start..end];
            if diff.at.get(next) == Some(&(i as u32)) {
                // What the rule makes, with the middle of it replaced; an
                // ID without the place of the rule is taken as it is.
                let mid = diff.mid[next] as usize;
                let (head, tail) = diff.edges(next, made.len()).ok_or_else(|| invalid("the difference of an ID does not fit the ID of the first file"))?;
                out.extend_from_slice(&made[..head]);
                out.extend_from_slice(&diff.mids[mid_at..mid_at + mid]);
                out.extend_from_slice(&made[made.len() - tail..]);
                mid_at += mid;
                next += 1;
            } else {
                if at.is_none() && *self != MateRule::Same {
                    return Err(no_place());
                }
                out.extend_from_slice(made);
            }
            out.push(b'\n');
            start = end + 1;
        }
        Ok(out)
    }
}

/// The reads of a block of the second file of a pair whose ID is not what
/// the rule makes from the ID of the first file. For each: its number in
/// the block, how many bytes at the start and at the end of the made ID are
/// right, how many bytes of it between them are wrong, and the bytes that
/// stand there in the ID of the second file. One odd ID costs a few bytes
/// then, and IDs that all differ in the same way (`length=28` and
/// `length=91` after the same name) cost next to nothing: each kind of
/// number is stored together, and of the bytes right at the start and at
/// the end only the one that changes less from read to read (the other
/// follows from the length of the ID), so zstd has runs to follow.
/// Measured on 1 M pairs (21 + 62 bases; the IDs of a file take 1.92 MB),
/// with made-up differences: 100 IDs with a byte more, evenly spaced, 49
/// bytes (the whole 1.92 MB again before this); 100,000 with another
/// letter, 91 bytes; ` length=21` after every ID of the first file and
/// ` length=62` after those of the second, 379 bytes; a length drawn from
/// 30 to 62 for every read of the second, 949 KB, where the IDs coded as
/// those of a file of their own take 2.55 MB. No more time in any of them
/// than where every ID follows (4.4 to 5.5 s against 5.0 s to compress).
#[derive(Default, Debug, PartialEq)]
struct MateDiff {
    at: Vec<u32>,
    /// Bytes right at the start and at the end. Read from an archive,
    /// only one of the two lists is there.
    head: Vec<u32>,
    tail: Vec<u32>,
    cut: Vec<u32>,
    mid: Vec<u32>,
    mids: Vec<u8>,
}

impl MateDiff {
    /// How `second` differs from what `rule` makes of `first`, as bytes
    /// right at the start, bytes right at the end, and the middle of `second`.
    #[inline]
    fn of(rule: &MateRule, first: &[u8], second: &[u8]) -> (usize, usize, std::ops::Range<usize>) {
        let at = rule.place(first);
        let made = |j: usize| if Some(j) == at { rule.byte() } else { first[j] };
        let most = first.len().min(second.len());
        let head = (0..most).take_while(|&j| made(j) == second[j]).count();
        let tail = (0..most - head).take_while(|&j| made(first.len() - 1 - j) == second[second.len() - 1 - j]).count();
        (head, tail, head..second.len() - tail)
    }

    /// One more read: its number, the bytes of the made ID (of `made`
    /// bytes) that are right at the start and at the end, and the middle.
    fn push(&mut self, i: usize, made: usize, head: usize, tail: usize, mid: &[u8]) {
        self.at.push(i as u32);
        self.head.push(head as u32);
        self.tail.push(tail as u32);
        self.cut.push((made - head - tail) as u32);
        self.mid.push(mid.len() as u32);
        self.mids.extend_from_slice(mid);
    }

    /// As bytes: how many reads, and 0 or 1 for which of the two lists of
    /// right bytes is stored (start, end); then the numbers of the reads
    /// (each as the distance from the one before), that list, the bytes
    /// cut out and the lengths of the middles, each list with its length
    /// in bytes in front; then the middles. All of it through zstd.
    fn pack(&self, level: u32) -> io::Result<Vec<u8>> {
        let changes = |list: &[u32]| list.windows(2).filter(|pair| pair[0] != pair[1]).count();
        let by_tail = changes(&self.tail) < changes(&self.head);
        let mut body = Vec::new();
        push_varint(&mut body, self.at.len() as u64);
        body.push(by_tail as u8);
        let mut gaps = Vec::with_capacity(self.at.len());
        let mut before = 0u32;
        for &at in &self.at {
            gaps.push(at - before);
            before = at + 1;
        }
        for list in [&gaps, if by_tail { &self.tail } else { &self.head }, &self.cut, &self.mid] {
            let mut bytes = Vec::with_capacity(list.len());
            list.iter().for_each(|&v| push_varint(&mut bytes, v as u64));
            push_varint(&mut body, bytes.len() as u64);
            body.extend_from_slice(&bytes);
        }
        body.extend_from_slice(&self.mids);
        zstd_to_vec(level, 1, false, |out| out.write_all(&body))
    }

    /// Back from the bytes, for a block of `reads` reads.
    fn unpack(packed: &[u8], reads: usize) -> io::Result<MateDiff> {
        let bad = || io::Error::new(io::ErrorKind::InvalidData, "the differences of the IDs are damaged");
        let mut body = Vec::new();
        zstd::stream::read::Decoder::new(packed)?.read_to_end(&mut body).map_err(|_| bad())?;
        let (n, rest) = take_varint(&body).filter(|&(n, _)| n >= 1 && n <= reads as u64).ok_or_else(bad)?;
        let (by_tail, mut rest) = match rest.split_first() {
            Some((&by_tail @ 0..=1, rest)) => (by_tail == 1, rest),
            _ => return Err(bad()),
        };
        let mut lists: [Vec<u32>; 4] = Default::default();
        for list in &mut lists {
            let (len, after) = take_varint(rest).filter(|&(len, after)| len <= after.len() as u64).ok_or_else(bad)?;
            let (mut bytes, after) = after.split_at(len as usize);
            list.reserve(n as usize);
            while !bytes.is_empty() {
                let (v, left) = take_varint(bytes).filter(|&(v, _)| v <= u32::MAX as u64).ok_or_else(bad)?;
                list.push(v as u32);
                bytes = left;
            }
            if list.len() != n as usize {
                return Err(bad());
            }
            rest = after;
        }
        let [gaps, edge, cut, mid] = lists;
        // The numbers of the reads rise and stay in the block.
        let mut at = Vec::with_capacity(gaps.len());
        let mut next = 0u64;
        for gap in gaps {
            next += gap as u64;
            if next >= reads as u64 {
                return Err(bad());
            }
            at.push(next as u32);
            next += 1;
        }
        // A newline in a middle would cut an ID in two.
        if mid.iter().map(|&m| m as u64).sum::<u64>() != rest.len() as u64 || rest.contains(&b'\n') {
            return Err(bad());
        }
        let (head, tail) = if by_tail { (Vec::new(), edge) } else { (edge, Vec::new()) };
        Ok(MateDiff { at, head, tail, cut, mid, mids: rest.to_vec() })
    }

    /// The bytes of a made ID of `made` bytes that are right at the start
    /// and at the end, for the read that is number `next` of the list.
    fn edges(&self, next: usize, made: usize) -> Option<(usize, usize)> {
        let cut = self.cut[next] as usize;
        match (self.head.get(next), self.tail.get(next)) {
            (Some(&head), _) => made.checked_sub(head as usize + cut).map(|tail| (head as usize, tail)),
            (None, Some(&tail)) => made.checked_sub(tail as usize + cut).map(|head| (head, tail as usize)),
            (None, None) => None,
        }
    }
}

/// The IDs of a block of the first file of a pair, without the '@', kept
/// until the same reads of the second file are in: `ends[i]` is where the
/// ID of read i ends in `bytes`.
struct MateIds {
    bytes: Vec<u8>,
    ends: Vec<usize>,
}

impl MateIds {
    fn of(block: &Block) -> MateIds {
        let total: usize = block.recs.iter().map(|r| r.seq_start() - r.start - 2).sum();
        let mut bytes = Vec::with_capacity(total);
        let mut ends = Vec::with_capacity(block.recs.len());
        for r in &block.recs {
            bytes.extend_from_slice(&r.id(&block.buf)[1..]);
            ends.push(bytes.len());
        }
        MateIds { bytes, ends }
    }

    fn id(&self, i: usize) -> &[u8] {
        &self.bytes[if i == 0 { 0 } else { self.ends[i - 1] }..self.ends[i]]
    }

    /// The rule that makes the IDs of `block`, of the second file, from the
    /// IDs here from number `from` on, if one does for every read.
    fn rule(&self, from: usize, block: &Block) -> Option<MateRule> {
        let second = |i: usize| &block.recs[i].id(&block.buf)[1..];
        if block.recs.is_empty() || from + block.recs.len() > self.ends.len() {
            return None;
        }
        MateRule::candidates(self.id(from), second(0))
            .into_iter()
            .find(|rule| (0..block.recs.len()).into_par_iter().with_min_len(1 << 12).all(|i| rule.holds(self.id(from + i), second(i))))
    }

    /// The member that stands for the IDs of `block`, of the second file:
    /// the rule that makes them from the IDs here from number `from` on,
    /// and the reads for which it does not, with what differs. Also how
    /// many such reads there are. None if the IDs of the two files have too
    /// little in common: they are stored as those of any file then.
    fn member(&self, from: usize, block: &Block, level: u32) -> io::Result<Option<(Vec<u8>, usize)>> {
        let reads = block.recs.len();
        if reads == 0 || from + reads > self.ends.len() {
            return Ok(None);
        }
        if let Some(rule) = self.rule(from, block) {
            return Ok(Some((rule.to_member(reads), 0)));
        }
        let second = |i: usize| &block.recs[i].id(&block.buf)[1..];
        // The rule that leaves the least to store for the first reads. It
        // is looked for at the first places where the IDs of a pair differ:
        // the first read may be an odd one, and the IDs may differ in more
        // than the byte of the rule (`... 1:N:0:ACGT length=28` and
        // `... 2:N:0:ACGT length=91`).
        let mut rules = vec![MateRule::Same];
        for i in 0..reads.min(MATE_RULE_TRIED) {
            let (first, second) = (self.id(from + i), second(i));
            let differ = (0..first.len().min(second.len())).filter(|&at| first[at] != second[at]).take(MATE_RULE_PLACES);
            for rule in differ.flat_map(|at| MateRule::at(first, at, second[at])) {
                if !rules.contains(&rule) {
                    rules.push(rule);
                }
            }
        }
        let left = |rule: &MateRule| -> usize {
            (0..reads.min(MATE_RULE_SAMPLE)).map(|i| MateDiff::of(rule, self.id(from + i), second(i))).map(|(_, _, mid)| mid.len()).sum()
        };
        let exact = |rule: &MateRule| (0..reads.min(MATE_RULE_SAMPLE)).filter(|&i| rule.holds(self.id(from + i), second(i))).count();
        // Bytes to store, then reads that are not made as they are.
        let cost = |rule: &MateRule| (left(rule), reads.min(MATE_RULE_SAMPLE) - exact(rule));
        let mut rule = MateRule::Same;
        let mut least = cost(&rule);
        for tried in &rules[1..] {
            let c = cost(tried);
            if c < least {
                (rule, least) = (*tried, c);
            }
        }
        // What differs, read by read, on all threads.
        const PIECE: usize = 1 << 14;
        let pieces: Vec<MateDiff> = (0..reads.div_ceil(PIECE))
            .into_par_iter()
            .map(|piece| {
                let mut diff = MateDiff::default();
                for i in piece * PIECE..((piece + 1) * PIECE).min(reads) {
                    let (first, second) = (self.id(from + i), second(i));
                    if !rule.holds(first, second) {
                        let (head, tail, mid) = MateDiff::of(&rule, first, second);
                        diff.push(i, first.len(), head, tail, &second[mid]);
                    }
                }
                diff
            })
            .collect();
        let mut diff = MateDiff::default();
        for piece in pieces {
            diff.at.extend(piece.at);
            diff.head.extend(piece.head);
            diff.tail.extend(piece.tail);
            diff.cut.extend(piece.cut);
            diff.mid.extend(piece.mid);
            diff.mids.extend(piece.mids);
        }
        let all: usize = block.recs.iter().map(|r| r.seq_start() - r.start - 2).sum();
        if diff.mids.len() * MATE_DIFF_MOST > all {
            return Ok(None);
        }
        let mut member = rule.to_member(reads);
        // Only a list that holds something: the reader takes the bytes
        // after the rule as the list, and refuses one of no reads. (The
        // rule can hold for every read and still not be among those made
        // from read 0, which `rule` tried first.)
        if !diff.at.is_empty() {
            member.extend(diff.pack(level)?);
        }
        Ok(Some((member, diff.at.len())))
    }
}

/// The archive members of one block, and what the contig merging did.
struct Packed {
    members: Vec<(String, Vec<u8>)>,
    /// Reads merged onto a contig and bases stored; none if the sequences
    /// were not merged here.
    contigs: Option<(usize, usize)>,
    /// Reads that were cut at an adapter, and the bases cut off.
    tails: (usize, usize),
    /// Reads that lie on a contig although some of their bases differ.
    mismatches: usize,
}

/// Pack the records of a block as the members of a .fqz archive: IDs in the
/// original order (as `ids` says), the other streams in the given order, plus that order
/// itself if the reads were reordered (see `SeqMode`).
/// `heads` is empty, or says for each record how many bases of its sequence
/// come before an adapter: only those are merged into contigs.
/// The streams are compressed one after another, each on all threads;
/// the IDs are token-coded on a thread of their own meanwhile.
fn fqz_members(
    level: u32,
    threads: usize,
    buf: &[u8],
    recs: &[Rec],
    order: &[u32],
    seqs: SeqMode,
    heads: &[u32],
    ids: IdsAs,
) -> io::Result<Packed> {
    let pack = |long_range: bool, body: &mut dyn FnMut(&mut dyn Write) -> io::Result<()>| {
        zstd_to_vec(level, threads, long_range, |out| body(out))
    };
    let mut members = match ids {
        // The IDs and third lines are dropped; -d makes numbers.
        IdsAs::Numbers => vec![(format!("{FQZ_NAME_NUMBERS}.raw"), vec![NAME_NUMBERS_VERSION])],
        // The IDs are those of the other file; the third lines are stored.
        IdsAs::OfMate(rule) => vec![(format!("{FQZ_NAME_MATE}.raw"), rule.to_vec())],
        IdsAs::Coded | IdsAs::None => Vec::new(),
    };
    let lines = !matches!(ids, IdsAs::None);
    let (names, rest) = std::thread::scope(|s| -> io::Result<_> {
        if !matches!(ids, IdsAs::Coded) {
            return Ok((None, write_fqz_streams(&pack, buf, recs, order, seqs, heads, lines, lines && !matches!(ids, IdsAs::Numbers))?));
        }
        // Every ID starts with '@' (the parser checked), so it is not stored.
        let names = s.spawn(|| idcodec::encode_of(recs, |r| &r.id(buf)[1..], level as i32));
        let rest = write_fqz_streams(&pack, buf, recs, order, seqs, heads, true, true)?;
        let names = names.join().expect("ID coding thread panicked");
        Ok((Some(pack(false, &mut |out| out.write_all(&names))?), rest))
    })?;
    members.extend(names.map(|names| (format!("{FQZ_NAME_TOKENS}.zst"), names)));
    members.extend(rest.members);
    Ok(Packed { members, ..rest })
}

/// Add one member to the archive.
/// The archive that is being written, and the names of its members so far,
/// each with the CRC-32 of its bytes: the end member lists them.
struct FqzOut {
    tar: tar::Builder<Box<dyn Write>>,
    names: Vec<(String, u32)>,
}

fn append_member(out: &mut FqzOut, name: &str, data: &[u8]) -> io::Result<()> {
    if name != FQZ_BLOCKS_END {
        out.names.push((name.to_string(), crc32fast::hash(data)));
    }
    let tar = &mut out.tar;
    let mut header = tar::Header::new_gnu();
    header.set_size(data.len() as u64);
    header.set_mode(0o644);
    header.set_mtime(0); // same input gives the same archive, byte for byte
    tar.append_data(&mut header, name, data)
}

type Pack<'a> = dyn Fn(bool, &mut dyn FnMut(&mut dyn Write) -> io::Result<()>) -> io::Result<Vec<u8>> + Sync + 'a;

/// Unless -F is given: at most this many rounds of merging after the first one, and a
/// round that makes the contigs less than 1/ROUND_GAIN smaller is the last.
/// Four, for speed: measured on four files, the first four rounds give 81%
/// to 100% of what up to 16 gave (the limit before), for 40% to 65% of the
/// extra CPU time.
const MORE_ROUNDS: u64 = 4;
const ROUND_GAIN: u64 = 100;

/// Reads merged into contigs, as archive members.
struct Merged {
    /// The contigs, the layout and, if reads have tails, the tails.
    members: Vec<(String, Vec<u8>)>,
    /// Reads merged onto a contig and bases stored.
    contigs: (usize, usize),
    /// Reads with a tail, and the bases in the tails.
    tails: (usize, usize),
    /// Reads that lie on a contig although some of their bases differ.
    mismatches: usize,
}

/// Merge reads, given in sorted order, into contigs. `heads` are the reads
/// without what was cut off them at an adapter; `tails` is empty, or holds
/// what was cut off each read (nothing, for most).
/// `rank(j)`: the number of read j in the file. `meanwhile(places, lone)`
/// is run on a thread of its own while the contigs are coded, once the
/// order of the reads is known, and what it returns comes back. `places`:
/// the new order of the reads, for each its place in the order they were
/// given in (none: as given). The last `lone` reads are alone in their
/// contigs and in the order of the file.
fn pack_contigs<R: Send>(
    pack: &Pack,
    heads: &[&[u8]],
    tails: &[&[u8]],
    groups: &Groups,
    rank: &(dyn Fn(usize) -> u64 + Sync),
    meanwhile: impl FnOnce(Option<&[u32]>, usize) -> io::Result<R> + Send,
) -> io::Result<(Merged, R)> {
    let tail_len = |j: usize| tails.get(j).map_or(0, |tail| tail.len());
    let mut merged = contigs::encode(heads, groups.same_group, groups.offset, groups.flip, &tail_len, &|_| true);
    // Further rounds of merging give the reads a new order.
    let mut places = None;
    if let Some(key) = groups.again {
        // Round after round, each under another hash function, as long as it
        // is worth it: what one hash does not bring together, another may.
        for round in 0..MORE_ROUNDS {
            let before = merged.contigs.len();
            // The reads are now in the order of the round before.
            let prev: Option<Vec<u32>> = places.take();
            let tail_now = |j: usize| tail_len(prev.as_ref().map_or(j, |prev| prev[j] as usize));
            let (next, new) = contigs::again(merged, &|contig| key(round, contig), &tail_now);
            merged = next;
            places = Some(match &prev {
                Some(prev) => new.iter().map(|&j| prev[j as usize]).collect(),
                None => new,
            });
            // Less than 1 in ROUND_GAIN of the contigs gone: stop.
            if (before - merged.contigs.len()) as u64 * ROUND_GAIN < before as u64 {
                break;
            }
        }
    }
    // The reads that are alone in their contig: last, in the order of the
    // file, where their numbers cost next to nothing. And every contig
    // turned to the strand that its reads have in the file.
    let prev: Option<Vec<u32>> = places.take();
    let rank_now = |j: usize| rank(prev.as_ref().map_or(j, |prev| prev[j] as usize));
    // The mate of a read: the read with the number after or before its own.
    // `by_rank`: the read that has each number.
    let kinds = groups.mates.filter(|kinds| kinds.len() == heads.len());
    let by_rank: Vec<AtomicU32> = (0..kinds.map_or(0, |kinds| kinds.len())).map(|_| AtomicU32::new(0)).collect();
    (0..by_rank.len()).into_par_iter().for_each(|j| by_rank[rank_now(j) as usize].store(j as u32, Ordering::Relaxed));
    let mate = |j: usize| -> Option<usize> {
        let x = rank_now(j) as usize;
        match kinds?[x] {
            pairs::FIRST => Some(by_rank[x + 1].load(Ordering::Relaxed) as usize),
            pairs::SECOND => Some(by_rank[x - 1].load(Ordering::Relaxed) as usize),
            _ => None,
        }
    };
    // What the order of the contigs follows: the mates, where there are
    // mates. In one file what the contigs have in common, if their text is
    // more than ALIKE_HALF_BLOCKS half blocks of the contig coder: in one
    // block the coder finds what is alike wherever it is, and the order
    // gains nothing (1.55 M reads of 150 bases, 24 MB of text: 0.05%
    // smaller).
    let follow = match kinds {
        Some(_) => contigs::Follow::Mates(&mate),
        None if 2 * merged.contigs.len() > ALIKE_HALF_BLOCKS * basecodec::block() => contigs::Follow::Alike,
        None => contigs::Follow::Nothing,
    };
    let (next, new, lone) = contigs::lone_last(merged, &rank_now, &|j| tail_len(prev.as_ref().map_or(j, |prev| prev[j] as usize)), follow);
    merged = next;
    places = Some(match &prev {
        Some(prev) => new.iter().map(|&j| prev[j as usize]).collect(),
        None => new,
    });
    let contigs = (merged.merged, merged.contigs.len() + merged.merged - heads.len());
    // The contigs are text of four letters (other letters were taken out
    // of the reads), which the coder of basecodec.rs is made for.
    // The layout, the mismatches and the tails, with the number of reads
    // that have a mismatch, the number that have a tail and the bases in
    // the tails. They need the contigs no more than the caller's streams
    // do, so they too are packed while the contigs are coded.
    let small = || -> io::Result<(Vec<(String, Vec<u8>)>, usize, (usize, usize))> {
        let mut members = vec![(format!("{FQZ_SEQ_LAYOUT}.zst"), pack(false, &mut |out| out.write_all(&merged.layout))?)];
        // Counted in reads: one may have two.
        let mismatches = merged.mismatches.iter().zip(std::iter::once(None).chain(merged.mismatches.iter().map(Some))).filter(|&(m, prev)| prev.map_or(true, |p| p.read != m.read)).count();
        if mismatches > 0 {
            let stream = contigs::mismatch_stream(&merged.mismatches);
            members.push((format!("{FQZ_MISMATCH}.zst"), pack(false, &mut |out| out.write_all(&stream))?));
        }
        // What was cut off the reads, in the order the layout has them in.
        let place = |j: usize| places.as_ref().map_or(j, |places: &Vec<u32>| places[j] as usize);
        let cut: Vec<&[u8]> = (0..tails.len()).map(|j| tails[place(j)]).filter(|tail| !tail.is_empty()).collect();
        if !cut.is_empty() {
            // They are much alike, and short: work for the short-read coder.
            match seqcodec::encode(&cut) {
                Some(coded) => members.push((format!("{FQZ_TAIL_MODEL}.raw"), coded)),
                None => members.push((format!("{FQZ_TAIL}.zst"), pack(false, &mut |out| write_lines(out, cut.iter().copied()))?)),
            }
        }
        Ok((members, mismatches, (cut.len(), cut.iter().map(|tail| tail.len()).sum())))
    };
    let (coded, others, small) = std::thread::scope(|s| {
        let others = s.spawn(|| meanwhile(places.as_deref(), lone));
        let small = s.spawn(small);
        let coded = (format!("{FQZ_CONTIG_MIX}.raw"), basecodec::encode(&merged.contigs));
        (coded, others.join().expect("packing thread panicked"), small.join().expect("packing thread panicked"))
    });
    let others = others?;
    let (small, mismatches, tails) = small?;
    let mut members = vec![coded];
    members.extend(small);
    Ok((Merged { members, contigs, tails, mismatches }, others))
}

/// The compressed streams of a .fqz other than the IDs. `quals`: store the
/// qualities. `third_lines`: store the third lines if some of them are more
/// than a "+".
#[allow(clippy::too_many_arguments)]
fn write_fqz_streams(
    pack: &Pack,
    buf: &[u8],
    recs: &[Rec],
    order: &[u32],
    seqs: SeqMode,
    heads: &[u32],
    quals: bool,
    third_lines: bool,
) -> io::Result<Packed> {
    let zst = |stream: &str| format!("{stream}.zst");
    let no_cr = recs.iter().all(|r| r.seq_line(buf).len() == r.seq_end() - r.seq_start());
    // The streams other than contigs, for the reads in `order`, of which the
    // last `lone` are in the order of the file.
    let others = |order: &[u32], lone: usize, have_contigs: bool| -> io::Result<Vec<(String, Vec<u8>)>> {
        // The order of the reads, if they did not keep theirs. It is packed
        // on a thread of its own while the qualities are coded.
        let numbers = || -> io::Result<Vec<(String, Vec<u8>)>> {
            let mut members = Vec::new();
            if matches!(seqs, SeqMode::Merge(_)) {
                // The last `lone` reads are in the order of the file, and
                // the reads are all those of the block: their numbers are
                // the ones that the others do not have, so nothing is
                // stored for them.
                let sorted = &order[..order.len() - lone];
                match seqs {
                    // The sequences of a pair of files: where the mate is.
                    SeqMode::Merge(Groups { mates: Some(kinds), .. }) if kinds.len() == order.len() => {
                        let (numbers, tokens) = mate_order(order, lone, kinds);
                        members.push((zst(FQZ_ORDER), pack(false, &mut |out| out.write_all(&order_to_planes(&numbers)))?));
                        members.push((zst(FQZ_ORDER_MATE), pack(false, &mut |out| out.write_all(&tokens))?));
                    }
                    _ => members.push((zst(FQZ_ORDER), pack(false, &mut |out| out.write_all(&order_to_planes(sorted)))?)),
                }
            }
            Ok(members)
        };
        std::thread::scope(|s| {
            let numbers = s.spawn(numbers);
            let mut members = Vec::new();
            let ordered = || order.iter().map(|&i| &recs[i as usize]);
            // Short reads go through a coder of their own, if it can take them.
            let mut modelled = false;
            if matches!(seqs, SeqMode::InOrder) && no_cr {
                let reads: Vec<&[u8]> = ordered().map(|r| &buf[r.seq_start()..r.seq_end()]).collect();
                if let Some(coded) = seqcodec::encode(&reads) {
                    members.push((format!("{FQZ_SEQ_MODEL}.raw"), coded));
                    modelled = true;
                }
            }
            if !have_contigs && !modelled && !matches!(seqs, SeqMode::Elsewhere) {
                members.push((zst(FQZ_SEQ), pack(true, &mut |out| write_lines(out, ordered().map(|r| r.seq_line(buf))))?));
            }
            if !quals {
                // Sequences alone.
            } else if recs.iter().all(|r| r.qual(buf).len() == r.seq_line(buf).len()) {
                let quals: Vec<&[u8]> = ordered().map(|r| r.qual(buf)).collect();
                match qualcodec::encode(&quals) {
                    Some(coded) => members.push((format!("{FQZ_QUAL_MODEL}.raw"), coded)),
                    None => {
                        let joined = &mut |out: &mut dyn Write| {
                            let mut out = BufWriter::with_capacity(1 << 16, out);
                            quals.iter().try_for_each(|q| out.write_all(q))?;
                            out.flush()
                        };
                        members.push((zst(FQZ_QUAL_JOINED), pack(false, joined)?));
                    }
                }
            } else {
                members.push((zst(FQZ_QUAL), pack(false, &mut |out| write_lines(out, ordered().map(|r| r.qual(buf))))?));
            }
            if third_lines && recs.iter().any(|r| r.plus(buf) != b"+") {
                members.push((zst(FQZ_PLUS), pack(false, &mut |out| write_lines(out, ordered().map(|r| r.plus(buf))))?));
            }
            members.extend(numbers.join().expect("packing thread panicked")?);
            Ok(members)
        })
    };
    let (SeqMode::Merge(groups), true) = (seqs, no_cr) else {
        return Ok(Packed { members: others(order, 0, false)?, contigs: None, tails: (0, 0), mismatches: 0 });
    };
    // Where the part of record i ends that is merged into contigs.
    let head_end = |i: u32| {
        let r = &recs[i as usize];
        heads.get(i as usize).map_or(r.seq_end(), |&head| r.seq_start() + head as usize)
    };
    let reads: Vec<&[u8]> = order.iter().map(|&i| &buf[recs[i as usize].seq_start()..head_end(i)]).collect();
    let cut: Vec<&[u8]> = if heads.is_empty() {
        Vec::new()
    } else {
        order.iter().map(|&i| &buf[head_end(i)..recs[i as usize].seq_end()]).collect()
    };
    // Merging gives the reads a new order; the other streams follow it, and
    // are packed while the contigs are coded.
    let (merged, rest) = pack_contigs(pack, &reads, &cut, groups, &|j| order[j] as u64, |places, lone| {
        let reordered: Option<Vec<u32>> = places.map(|places| places.iter().map(|&j| order[j as usize]).collect());
        others(reordered.as_deref().unwrap_or(order), lone, true)
    })?;
    let (contigs, tails, mismatches) = (Some(merged.contigs), merged.tails, merged.mismatches);
    let mut members = merged.members;
    members.extend(rest);
    Ok(Packed { members, contigs, tails, mismatches })
}

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("not a valid .fqz: {msg}"))
}

/// The lines of a decompressed .fqz stream (every line ends in a newline).
struct Lines<'a> {
    rest: &'a [u8],
}

impl<'a> Iterator for Lines<'a> {
    type Item = &'a [u8];
    fn next(&mut self) -> Option<&'a [u8]> {
        if self.rest.is_empty() {
            return None;
        }
        let e = line_end(self.rest, 0);
        let line = &self.rest[..e];
        self.rest = &self.rest[(e + 1).min(self.rest.len())..];
        Some(line)
    }
}

/// Turn a .fqz archive back into FASTQ text, block after block: one file,
/// or the two files of a pair.
fn decompress(o: &Opts) -> io::Result<()> {
    let mut outs = match &o.pair {
        // A test: an archive of one file is written to the first of two
        // outputs that lead nowhere, an archive of a pair to both.
        None if o.test => vec![TextOut::to(o, None, false), TextOut::to(o, None, false)],
        // Each file in the format of its name, unless -f says one.
        Some((first, second)) => [first, second]
            .iter()
            .map(|name| TextOut::to(o, Some(name.as_str()), if o.format_given { o.format == Format::Gzip } else { name.ends_with(".gz") }))
            .collect(),
        None => vec![TextOut::new(o)],
    };
    match decompress_to(o, &mut outs) {
        Ok(()) => {
            outs.into_iter().try_for_each(|out| out.finish())?;
            if o.test {
                eprintln!("fqzip: {}: no error found", o.input.as_deref().unwrap_or("stdin"));
            }
            Ok(())
        }
        Err(e) => {
            // Blocks before a damaged one may be written already.
            outs.into_iter().for_each(|out| out.discard());
            Err(e)
        }
    }
}

/// The coded IDs of a block of the first file of a pair, kept while the
/// archive is read: a block of the second file may take its IDs from them.
struct MateBlock {
    /// The member, as it is in the archive.
    name: String,
    data: Vec<u8>,
    /// The number of the block's first read in the file, and of its reads.
    first: u64,
    reads: u64,
    /// The IDs decoded, one per line, while blocks of the second file that
    /// hold a part of this block's reads are being read: they are decoded
    /// once for all of them. Measured, decompressing a pair whose first
    /// file is 2 blocks and whose second is 3 or 5: 52.9 s against 55.3 s
    /// (Visium, blocks of 1 GB) and 123 s against 132 to 138 s (10x, blocks
    /// of 2 GB), for 2% more memory.
    decoded: std::sync::Mutex<Option<Vec<u8>>>,
}

/// What is read of one file of an archive: the only one, or one of a pair.
#[derive(Default)]
struct Unpacking {
    /// The members of the block being read, named without the block prefix.
    packed: Vec<(String, Vec<u8>)>,
    /// Block number of those members; Some(None): the file has no blocks.
    current: Option<Option<usize>>,
    /// The sequences, if they were sorted over the whole file.
    sorted: Option<Sorted>,
    /// Reads decoded so far.
    reads: u64,
    /// For the first file of a pair: the IDs of its blocks.
    ids: Vec<MateBlock>,
    /// The sequences of the two files of a pair are stored together: what
    /// is read is both files, `reads` counts the pairs, and `sequences`
    /// the sequences that they are stored as.
    joint: bool,
    sequences: u64,
}

impl Unpacking {
    /// The number of blocks, once all members are read.
    fn blocks(&self) -> u64 {
        match self.current {
            None | Some(None) => 1,
            Some(Some(last)) => last as u64 + 1,
        }
    }
}

fn decompress_to(o: &Opts, outs: &mut [TextOut]) -> io::Result<()> {
    let t0 = Instant::now();
    let input: Box<dyn Read> = match &o.input {
        Some(p) => Box::new(File::open(p).map_err(|e| io::Error::new(e.kind(), format!("{p}: {e}")))?),
        None => Box::new(io::stdin().lock()),
    };
    // The file of the archive, or the two files of a pair.
    let mut files = [Unpacking::default(), Unpacking::default()];
    // The archive holds a pair: known when a member of a file was read.
    let mut pair: Option<bool> = None;
    // The file whose members are being read.
    let mut at = 0;
    // What blocks.raw says: number of blocks and of reads, and the names of
    // the other members, each with the CRC-32 of its bytes.
    let mut end: Option<(u64, u64, Vec<(String, u32)>)> = None;
    // The names of the members that are there, with the CRC-32 of the bytes
    // that were read.
    let mut seen: Vec<(String, u32)> = Vec::new();
    // The archive has a member, whatever it is.
    let mut any = false;
    let mut times = (Duration::ZERO, Duration::ZERO);
    let misplaced = |name: &str| corrupt(&format!("{name} is not where it belongs: the sorted parts come before the blocks"));
    let mut archive = tar::Archive::new(BufReader::with_capacity(1 << 20, input));
    for entry in archive.entries().map_err(|e| corrupt(&e.to_string()))? {
        // What does not even start as an archive (a FASTQ file given to -d
        // or -t) is said so, and not with the words of the tar reader,
        // which holds the first bytes of the input for the name of a member.
        let mut entry = entry.map_err(|e| corrupt(&if any { e.to_string() } else { "the input is not a .fqz archive".to_string() }))?;
        if entry.header().entry_type().is_dir() {
            continue;
        }
        let path = entry.path()?.to_string_lossy().into_owned();
        // tar adds "./" when an archive is packed again from its directory.
        let name = path.strip_prefix("./").unwrap_or(&path);
        let mut data = Vec::new();
        entry.read_to_end(&mut data)?;
        any = true;
        if name != FQZ_BLOCKS_END {
            seen.push((name.to_string(), crc32fast::hash(&data)));
        }
        if name == FQZ_MAGIC {
            // Wherever it is: tar puts it elsewhere when an archive is packed again.
            if data != FQZ_MAGIC_TEXT {
                return Err(corrupt("unknown archive format version (made by a newer fqzip?)"));
            }
            continue;
        }
        // Members without a block name may follow the end member: tar puts
        // it before them when an archive of one block is packed again.
        if end.is_some() && (name == FQZ_BLOCKS_END || name.contains('/')) {
            return Err(corrupt(&format!("{name} comes after the end of the archive")));
        }
        if name == FQZ_BLOCKS_END {
            let numbers = match data.split_first() {
                Some((&BLOCKS_END_VERSION, rest)) => take_varint(rest).and_then(|(blocks, rest)| Some((blocks, take_varint(rest)?))),
                _ => return Err(corrupt(&format!("{name}: unknown format version (made by a newer fqzip?)"))),
            };
            // Eight hexadecimal digits: a CRC-32.
            let sum = |text: &str| (text.len() == 8 && text.bytes().all(|c| c.is_ascii_hexdigit())).then(|| u32::from_str_radix(text, 16).ok()).flatten();
            // Then a line for each member, its name and its checksum, and a
            // last line with the checksum of this member up to there.
            let names = numbers.and_then(|(blocks, (reads, rest))| {
                let (lines, own) = rest.split_at(rest.len().checked_sub(9)?);
                if sum(std::str::from_utf8(own).ok()?.strip_suffix('\n')?)? != crc32fast::hash(&data[..data.len() - 9]) {
                    return None;
                }
                let lines = std::str::from_utf8(lines).ok()?;
                let listed: Vec<(String, u32)> = match lines.strip_suffix('\n') {
                    Some(lines) => lines.split('\n').map(|line| line.split_once('\t').and_then(|(name, crc)| Some((name.to_string(), sum(crc)?)))).collect::<Option<_>>()?,
                    None if lines.is_empty() => Vec::new(),
                    None => return None,
                };
                listed.iter().all(|(name, _)| !name.is_empty()).then_some((blocks, reads, listed))
            });
            match names {
                Some(numbers) => end = Some(numbers),
                None => return Err(corrupt(&format!("{name} is damaged"))),
            }
            continue;
        }
        // The members of the two files of a pair are named as those of
        // a file, with the number of the file in front; or, if the
        // sequences of the two files are stored together, with a prefix
        // that says so.
        let together = name.strip_prefix(PAIR_PREFIX);
        let (file, own) = match (together, MATE_PREFIX.iter().position(|prefix| name.starts_with(prefix))) {
            (Some(own), _) => (0, own),
            (None, Some(file)) => (file, &name[MATE_PREFIX[file].len()..]),
            (None, None) => (0, name),
        };
        let of_pair = own.len() != name.len();
        if pair.is_some() && files[0].joint != together.is_some() {
            return Err(corrupt(&format!("{name} is not where it belongs: the archive holds a pair stored in two ways")));
        }
        files[0].joint = together.is_some();
        match pair {
            None => {
                if !o.test && of_pair != (outs.len() == 2) {
                    let msg = match of_pair {
                        true => "the archive holds the two files of a pair: name the two output files with -1 and -2",
                        false => "the archive holds one file, not a pair: -1 and -2 do not apply to it",
                    };
                    return Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
                }
                pair = Some(of_pair);
            }
            Some(pair) if pair != of_pair => return Err(corrupt(&format!("{name} is not where it belongs: the archive holds a pair and a single file"))),
            Some(_) => {}
        }
        if file < at {
            return Err(corrupt(&format!("{name} is not where it belongs: the first file of a pair comes before the second")));
        }
        if file > at {
            if files[at].current.is_none() && files[at].sorted.is_none() {
                return Err(corrupt(&format!("{name} is not where it belongs: the first file of a pair comes before the second")));
            }
            // The first file is all there: its last block is written, and
            // what is kept of it is its IDs.
            finish_block(&mut files, at, &mut times, outs)?;
            sorted_used_up(&mut files[at])?;
            at = file;
        }
        let unpacking = &mut files[file];
        let numbered = |dir: &str, letter: char, prefix: fn(usize) -> String| {
            let number = dir.strip_prefix(letter).and_then(|digits| digits.parse::<usize>().ok());
            number.filter(|&number| prefix(number) == own[..dir.len() + 1])
        };
        let (block, member) = match own.split_once('/') {
            Some((dir, member)) => match (numbered(dir, 'a', part_prefix), numbered(dir, 'b', block_prefix)) {
                (Some(part), _) => {
                    // The sorted parts come before the blocks.
                    if unpacking.current.is_some() {
                        return Err(misplaced(name));
                    }
                    let sorted = unpacking.sorted.get_or_insert_with(|| Sorted::new(o));
                    sorted.member(part, member, data).map_err(|e| corrupt(&format!("{name}: {e}")))?;
                    continue;
                }
                (None, Some(block)) => (Some(block), member),
                // Of one file, in an archive without block names that
                // holds the sequences of both files together.
                (None, None) if together.is_some() && MATE_PREFIX.iter().any(|prefix| prefix[..prefix.len() - 1] == *dir) => (None, own),
                (None, None) => return Err(corrupt(&format!("unknown member {name} (made by a newer fqzip?)"))),
            },
            None => (None, own),
        };
        match (unpacking.current, block) {
            (None, None) | (None, Some(0)) => unpacking.current = Some(block),
            (Some(now), _) if now == block => {}
            (Some(Some(now)), Some(next)) if next == now + 1 => {
                finish_block(&mut files, file, &mut times, outs)?;
                files[file].current = Some(block);
            }
            _ => return Err(corrupt(&format!("{name} is not where it belongs: the blocks are out of order"))),
        }
        files[file].packed.push((member.to_string(), data));
    }
    // An archive that is cut off where a member starts looks whole, and a
    // stream that is not there looks like one that was not needed: only the
    // end member tells. Without it the last block is not decoded.
    if end.is_none() && any {
        return Err(corrupt("the archive is cut short: its last member is missing"));
    }
    // A member that was taken out, wherever it was, looks like a stream that
    // was not needed too: the end member names every member. In any order:
    // tar orders them anew when an archive of one block is packed again.
    // This is before the last block is decoded, the only one if the archive
    // has no blocks: nothing of it is written.
    if let Some((_, _, sums)) = &mut end {
        sums.sort_unstable();
        seen.sort_unstable();
        let names = |list: &[(String, u32)]| list.iter().map(|(name, _)| name.clone()).collect::<Vec<_>>();
        let (listed, there) = (names(sums), names(&seen));
        if let Some(name) = listed.iter().zip(&there).find(|(a, b)| a != b).map(|(a, b)| a.min(b)).or(listed.get(there.len())).or(there.get(listed.len())) {
            let (has, wants) = (there.iter().filter(|x| *x == name).count(), listed.iter().filter(|x| *x == name).count());
            let what = if has < wants { "is missing" } else if wants == 0 { "is not one of the members that the last member names" } else { "is there more than once" };
            return Err(corrupt(&format!("the archive does not hold the members that its last member names: {name} {what}")));
        }
        // The same members: every byte of each must be the one that was
        // written. Most of a damaged member is found by the decoder of its
        // stream, but not all: the last bytes of a coded stream are not
        // read, and the rule for the IDs of the second file of a pair has
        // no check of its own (of 2,311 archives with one byte changed, 126
        // were taken as whole before this, 5 of them with other IDs).
        if let Some(((name, _), _)) = sums.iter().zip(&seen).find(|(a, b)| a.1 != b.1) {
            return Err(corrupt(&format!("{name} is damaged: its checksum does not match")));
        }
    }
    // Every archive starts with it; one that was put together without it is
    // not of this format version.
    if any && !seen.iter().any(|(name, _)| name == FQZ_MAGIC) {
        return Err(corrupt("the archive has no fqzip member"));
    }
    // An archive without a member of a file is taken as one of the kind
    // that was asked for, and its missing streams are reported.
    let joint = files[0].joint;
    let in_use = if pair.unwrap_or(outs.len() == 2) && !joint { 2 } else { 1 };
    for file in at..in_use {
        finish_block(&mut files, file, &mut times, outs)?;
        if file + 1 < in_use {
            sorted_used_up(&mut files[file])?;
        }
    }
    let files = &mut files[..in_use];
    // Stored together, a block is of both files, and a pair is two reads.
    let (blocks, reads) = (files.iter().map(|file| file.blocks()).sum::<u64>(), files.iter().map(|file| file.reads).sum::<u64>() * if joint { 2 } else { 1 });
    if !matches!(end, Some((b, r, _)) if b == blocks && r == reads) {
        return Err(corrupt("the archive does not hold the blocks and reads that its last member counts"));
    }
    if files.iter().any(|file| file.reads != files[0].reads) {
        return Err(corrupt("the two files of the pair hold different numbers of reads"));
    }
    sorted_used_up(&mut files[in_use - 1])?;
    // Before the summary, so that it is not printed if this fails.
    for out in outs.iter_mut() {
        out.writer()?.flush()?;
    }
    if sorting::written() > 0 {
        eprintln!("fqzip: temporary files: {} bytes in {}", sorting::written(), temp_dir(o).display());
    }
    eprintln!(
        "fqzip: reads={}{}  unpack {:.2}s  write {:.2}s  total {:.2}s",
        files[0].reads,
        if in_use == 2 || joint { " in each of the two files" } else { "" },
        times.0.as_secs_f64(),
        times.1.as_secs_f64(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

/// All blocks of a file of the archive were decoded: see that its sorted
/// parts, if it has them, are used up. Their temporary files go with them.
fn sorted_used_up(file: &mut Unpacking) -> io::Result<()> {
    if let Some(mut sorted) = file.sorted.take() {
        if !sorted.at_end()? {
            return Err(corrupt("the sorted parts hold sequences that no block takes"));
        }
    }
    Ok(())
}

/// Decode a block of file number `file` whose members were read, and write
/// its records. A block that says so takes its sequences from the sorted
/// parts, and one of the second file of a pair its IDs from the first file.
fn finish_block(files: &mut [Unpacking; 2], file: usize, times: &mut (Duration, Duration), outs: &mut [TextOut]) -> io::Result<()> {
    let (first, rest) = files.split_at_mut(1);
    let (unpacking, mates): (&mut Unpacking, &[MateBlock]) = if file == 0 { (&mut first[0], &[]) } else { (&mut rest[0], &first[0].ids) };
    let mut packed = std::mem::take(&mut unpacking.packed);
    let stem = |name: &str| name.rsplit_once('.').map_or(name.len(), |(stem, _)| stem.len());
    if let Some(at) = packed.iter().position(|(name, _)| &name[..stem(name)] == FQZ_SORTED) {
        let (name, marker) = packed.remove(at);
        let want = match unpack_member(&name, &marker)?.split_first() {
            Some((&SORTED_VERSION, rest)) => match take_varint(rest) {
                Some((want, [])) => want,
                _ => return Err(corrupt(&format!("{name} is damaged"))),
            },
            _ => return Err(corrupt(&format!("{name}: unknown format version (made by a newer fqzip?)"))),
        };
        let own = |(name, _): &(String, Vec<u8>)| {
            [FQZ_SEQ, FQZ_CONTIG_MIX, FQZ_SEQ_LAYOUT, FQZ_SEQ_MODEL, FQZ_SORTED].contains(&&name[..stem(name)])
        };
        if packed.iter().any(own) {
            return Err(corrupt("the sequences are stored more than once"));
        }
        let sorted = unpacking.sorted.as_mut().ok_or_else(|| corrupt("the sequences of a block are in sorted parts, which the archive does not have"))?;
        // As if the block had them, one per line.
        let first = if unpacking.joint { unpacking.sequences } else { unpacking.reads };
        packed.push((format!("{FQZ_SEQ}.raw"), sorted.sequences(first, want)?));
    }
    if unpacking.joint {
        return finish_joint(unpacking, packed, times, outs);
    }
    // The first file of a pair: its IDs are kept as they are in the archive,
    // which is small, and decoded again for the second file.
    let keep = (outs.len() == 2 && file == 0).then(|| packed.iter().find(|(name, _)| &name[..stem(name)] == FQZ_NAME_TOKENS).cloned()).flatten();
    // The block of the first file that holds the reads of this one, and how
    // many reads of that block come before them.
    let mate = mates
        .iter()
        .find(|mate| mate.first <= unpacking.reads && unpacking.reads - mate.first < mate.reads)
        .map(|mate| (mate, (unpacking.reads - mate.first) as usize));
    let (n, unpack, write) = decompress_block(packed, unpacking.reads, Out::Text(&mut outs[file.min(outs.len() - 1)]), mate, None)?;
    if let Some((name, data)) = keep {
        unpacking.ids.push(MateBlock { name, data, first: unpacking.reads, reads: n as u64, decoded: Default::default() });
    }
    unpacking.reads += n as u64;
    // Decoded IDs of the first file that no later block can need: a block
    // that stores its IDs in full does not give them back itself.
    for mate in mates.iter().filter(|mate| mate.first + mate.reads <= unpacking.reads) {
        *mate.decoded.lock().unwrap_or_else(|e| e.into_inner()) = None;
    }
    times.0 += unpack;
    times.1 += write;
    Ok(())
}

/// Decode a block that holds the same pairs of both files, with their
/// sequences stored together (`packed`: its members, and the sequences as
/// lines if they came from sorted parts), and write the records of each
/// file. The sequences are decoded first, as those of one file; the pairs
/// that are one sequence are cut into their two reads; then each file is
/// decoded as a block whose sequences are given: side by side when the
/// files are small (see fits_at_once), one after the other when not.
fn finish_joint(unpacking: &mut Unpacking, packed: Vec<(String, Vec<u8>)>, times: &mut (Duration, Duration), outs: &mut [TextOut]) -> io::Result<()> {
    let t0 = Instant::now();
    let stem = |name: &str| name.rsplit_once('.').map_or(name.len(), |(stem, _)| stem.len());
    let mut own: [Vec<(String, Vec<u8>)>; 2] = Default::default();
    let (mut sequences, mut pairs) = (Vec::new(), None);
    for (name, data) in packed {
        match MATE_PREFIX.iter().position(|prefix| name.starts_with(prefix)) {
            Some(file) => own[file].push((name[MATE_PREFIX[file].len()..].to_string(), data)),
            None if &name[..stem(&name)] == FQZ_PAIRS && pairs.is_none() => {
                let member = unpack_member(&name, &data).map_err(|e| corrupt(&format!("{name}: {e}")))?;
                pairs = Some(pairs::Pairs::read(&member).map_err(|e| corrupt(&format!("{name}: {e}")))?);
            }
            None => sequences.push((name, data)),
        }
    }
    let pairs = pairs.ok_or_else(|| corrupt(&format!("the {FQZ_PAIRS} stream is missing")))?;
    // The qualities of the two files wait for nothing but the lengths of
    // their reads, and those are known long before the sequences: so they
    // are decoded beside the sequences, not after them, where most threads
    // had nothing to do while the contigs were laid out (the first 8 M
    // pairs of the metagenome, side by side: 43.8 s to 39.3 s; all 35.7 M
    // pairs, one file after the other, run once: 240 to 174 s). Of large files
    // (see fits_at_once) only those of the first file here, and those of
    // the second beside the block of the first, for the memory.
    let qual_of = |file: usize| own[file].iter().find(|(name, _)| &name[..stem(name)] == FQZ_QUAL_MODEL);
    let (tell, told) = std::sync::mpsc::channel::<Vec<usize>>();
    let tell = std::sync::Mutex::new(Some(tell));
    type Early = Option<(Vec<usize>, Vec<u8>)>;
    // The qualities of a file for reads of these lengths; an error shows
    // again where the block is decoded.
    fn early_quals(member: Option<&(String, Vec<u8>)>, lens: Vec<usize>) -> Early {
        let (name, data) = member?;
        let quals = match name.ends_with(".raw") {
            true => qualcodec::decode(data, &lens),
            false => unpack_member(name, data).and_then(|coded| qualcodec::decode(&coded, &lens)),
        };
        Some((lens, quals.ok()?))
    }
    // With the lengths of the reads of the second file, if its qualities
    // were left for later.
    let (lines, mut early, later) = std::thread::scope(|s| -> io::Result<(Vec<u8>, [Early; 2], Option<Vec<usize>>)> {
        let (pairs, qual_of) = (&pairs, &qual_of);
        let early = s.spawn(move || -> ([Early; 2], Option<Vec<usize>>) {
            let Some(lens) = told.recv().ok() else { return ([None, None], None) };
            let bytes = lens.iter().sum::<usize>() + lens.len();
            let Some((one, two)) = pairs.lengths(&lens) else { return ([None, None], None) };
            drop(lens);
            let one = early_quals(qual_of(0), one);
            match fits_at_once(bytes, AT_ONCE_DECODE, 2 * bytes) {
                true => ([one, early_quals(qual_of(1), two)], None),
                false => ([one, None], Some(two)),
            }
        });
        let lines = match sequences.as_slice() {
            // From sorted parts: they are lines already.
            [(name, _)] if *name == format!("{FQZ_SEQ}.raw") => Ok(sequences.pop().expect("there is one").1),
            _ => {
                let mut lines = Vec::new();
                let known = |lens: Vec<usize>| {
                    if let Some(tell) = tell.lock().unwrap_or_else(|e| e.into_inner()).take() {
                        let _ = tell.send(lens);
                    }
                };
                decompress_block(sequences, 0, Out::Lines(&mut lines, Some(&known)), None, None).map(|_| lines)
            }
        };
        // Nobody was told: the thread ends.
        drop(tell.lock().unwrap_or_else(|e| e.into_inner()).take());
        let (early, later) = early.join().expect("decompression thread panicked");
        Ok((lines?, early, later))
    })?;
    let (ones, twos) = pairs.split(&lines).map_err(|e| corrupt(&e.to_string()))?;
    let at_once = fits_at_once(lines.len(), AT_ONCE_DECODE, 2 * lines.len());
    drop(lines);
    give_back_memory();
    let (reads, first_read) = (pairs.pairs(), unpacking.reads);
    // The IDs of the second file are made from those of the first, which
    // are in this block.
    let mate = own[0].iter().find(|(name, _)| &name[..stem(name)] == FQZ_NAME_TOKENS).map(|(name, data)| MateBlock {
        name: name.clone(),
        data: data.clone(),
        first: first_read,
        reads: reads as u64,
        decoded: Default::default(),
    });
    let mate = mate.filter(|_| own[1].iter().any(|(name, _)| &name[..stem(name)] == FQZ_NAME_MATE));
    let [mut first, mut second] = own;
    first.push((format!("{FQZ_SEQ}.raw"), ones));
    second.push((format!("{FQZ_SEQ}.raw"), twos));
    let t_split = t0.elapsed();
    let (out_one, out_two) = outs.split_at_mut(1);
    let (out_one, out_two) = (&mut out_one[0], out_two.first_mut().ok_or_else(|| corrupt("the archive holds a pair"))?);
    // Small files side by side. Large ones one after the other: the text
    // of the first is written and gone before that of the second is made
    // (8 M pairs of 100 bases: 5.4 GB where the two side by side take 7.0
    // GB, in 42.9 s where that takes 39.3 s).
    let (early_one, early_two) = (early[0].take(), early[1].take());
    let (one, two) = match at_once {
        true => std::thread::scope(|s| {
            let one = s.spawn(move || decompress_block(first, first_read, Out::Text(out_one), None, early_one));
            let two = decompress_block(second, first_read, Out::Text(out_two), mate.as_ref().map(|mate| (mate, 0)), early_two);
            (one.join().expect("decompression thread panicked"), two)
        }),
        false => std::thread::scope(|s| {
            // The qualities of the second file beside the block of the
            // first, which has its own already and leaves most threads
            // free: its member goes to that thread and comes back.
            let at = second.iter().position(|(name, _)| &name[..stem(name)] == FQZ_QUAL_MODEL);
            let beside = later.zip(at).map(|(lens, at)| {
                let member = second.swap_remove(at);
                s.spawn(move || {
                    let quals = early_quals(Some(&member), lens);
                    (member, quals)
                })
            });
            let one = decompress_block(first, first_read, Out::Text(out_one), None, early_one);
            give_back_memory();
            let early_two = match beside {
                Some(beside) => {
                    let (member, quals) = beside.join().expect("decompression thread panicked");
                    second.push(member);
                    quals
                }
                None => early_two,
            };
            (one, decompress_block(second, first_read, Out::Text(out_two), mate.as_ref().map(|mate| (mate, 0)), early_two))
        }),
    };
    let ((n1, unpack1, write1), (n2, unpack2, write2)) = (one?, two?);
    if n1 != reads || n2 != reads {
        return Err(corrupt("the two files of the pair do not hold the reads that their sequences are of"));
    }
    unpacking.reads += reads as u64;
    unpacking.sequences += pairs.sequences() as u64;
    match at_once {
        true => {
            times.0 += t_split + unpack1.max(unpack2);
            times.1 += write1.max(write2);
        }
        false => {
            times.0 += t_split + unpack1 + unpack2;
            times.1 += write1 + write2;
        }
    }
    Ok(())
}

/// The IDs of a block of the second file of a pair, one per line: made by
/// the rule that the block holds from the IDs of a block of the first file,
/// `mate`: that block, and the number of its reads that come before those
/// of this block.
fn ids_of_mate(rule: &[u8], mate: Option<(&MateBlock, usize)>) -> io::Result<Vec<u8>> {
    let (rule, reads, diff) = MateRule::from_member(rule)?;
    let diff = diff.as_ref();
    let (mate, skip) =
        mate.ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "the IDs are those of the first file of a pair, which does not have them"))?;
    let decode = || idcodec::decode(&unpack_member(&mate.name, &mate.data)?);
    let last = (skip + reads) as u64 >= mate.reads;
    let mut kept = mate.decoded.lock().unwrap_or_else(|e| e.into_inner());
    let ids = match kept.take() {
        Some(ids) => ids,
        // The block holds all the reads of the other: nothing to keep,
        // and the IDs are changed where they are.
        None if skip == 0 && last => return rule.make(decode()?, 0, reads, diff),
        None => decode()?,
    };
    // The lines of the reads of this block.
    let (mut from, mut line) = (0, 0);
    while line < skip && from < ids.len() {
        from = line_end(&ids, from) + 1;
        line += 1;
    }
    let (mut to, mut line) = (from.min(ids.len()), 0);
    while line < reads && to < ids.len() {
        to = (line_end(&ids, to) + 1).min(ids.len());
        line += 1;
    }
    let made = rule.make(ids[from.min(to)..to].to_vec(), 0, reads, diff);
    // Kept for the next block, unless this one has the last of the reads.
    if !last {
        *kept = Some(ids);
    }
    made
}

/// Reading an archive whose sequences were sorted over the whole file: the
/// sorted parts come first and give the sequences in sorted order; the
/// blocks, which follow, want them in file order. So the sequences are
/// sorted back, by the number of each read in the file, with temporary files
/// (see sorting.rs).
struct Sorted {
    /// The sorted parts read so far, as runs sorted by read number. None
    /// once they are being merged.
    runs: Option<sorting::Runs>,
    /// Number and members of the sorted part being read.
    part: Option<usize>,
    members: Vec<(String, Vec<u8>)>,
    /// All sequences in file order, once every part was read.
    merged: Option<sorting::Merged>,
}

impl Sorted {
    fn new(o: &Opts) -> Sorted {
        let runs = Some(sorting::Runs::new(&temp_dir(o), 0, o.threads));
        Sorted { runs, part: None, members: Vec::new(), merged: None }
    }

    /// A member of sorted part number `part` was read.
    fn member(&mut self, part: usize, member: &str, data: Vec<u8>) -> io::Result<()> {
        match self.part {
            None if part == 0 => {}
            Some(now) if now == part => {}
            Some(now) if now + 1 == part => self.finish_part()?,
            _ => return Err(io::Error::new(io::ErrorKind::InvalidData, "the sorted parts are out of order")),
        }
        self.part = Some(part);
        self.members.push((member.to_string(), data));
        Ok(())
    }

    /// Decode the sorted part whose members were read, and keep its
    /// sequences as a run sorted by read number.
    fn finish_part(&mut self) -> io::Result<()> {
        let packed = std::mem::take(&mut self.members);
        let streams: Vec<(String, io::Result<Vec<u8>>)> = std::thread::scope(|s| {
            let handles: Vec<_> = packed.iter().map(|(name, data)| (name.clone(), s.spawn(move || unpack_member(name, data)))).collect();
            handles.into_iter().map(|(name, h)| (name, h.join().expect("decompression thread panicked"))).collect()
        });
        let (mut contigs, mut layout, mut tails, mut order, mut mismatches, mut rising) = (None, None, None, None, None, None);
        for (name, data) in streams {
            let data = data.map_err(|e| corrupt(&format!("{name}: {e}")))?;
            match name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem) {
                FQZ_CONTIG_MIX if contigs.is_none() => contigs = Some(data),
                FQZ_ORDER_UP if rising.is_none() => rising = Some(read_rising(&data)?),
                FQZ_SEQ_LAYOUT if layout.is_none() => layout = Some(data),
                FQZ_TAIL if tails.is_none() && data.last().map_or(true, |&c| c == b'\n') => tails = Some(data),
                FQZ_TAIL_MODEL if tails.is_none() => {
                    tails = Some(seqcodec::decode(&data).map_err(|e| corrupt(&format!("{FQZ_TAIL_MODEL}: {e}")))?)
                }
                FQZ_ORDER if order.is_none() => order = Some(data),
                FQZ_MISMATCH if mismatches.is_none() && !data.is_empty() => mismatches = Some(data),
                _ => return Err(corrupt(&format!("{name} does not belong in a sorted part, or is there twice, or is damaged"))),
            }
        }
        let missing = |stream: &str| corrupt(&format!("the {stream} stream of a sorted part is missing"));
        let contigs = contigs.ok_or_else(|| missing(FQZ_CONTIG_MIX))?;
        let layout = layout.ok_or_else(|| missing(FQZ_SEQ_LAYOUT))?;
        let order = order.ok_or_else(|| missing(FQZ_ORDER))?;
        let mut rebuilt = Vec::new();
        let reads = contigs::decode(&contigs, &layout, tails.as_deref().unwrap_or(&[]), mismatches.as_deref().unwrap_or(&[]), &mut rebuilt)
            .map_err(|e| corrupt(&e.to_string()))?;
        let n = reads.len();
        // The number of each read in the file, as byte planes; of the last
        // reads perhaps as rising numbers instead.
        let rising = rising.unwrap_or_default();
        let bad = || corrupt("the order stream of a sorted part does not match its reads");
        let m = n.checked_sub(rising.len()).filter(|_| n > 0).ok_or_else(bad)?;
        let planes = if m == 0 { 0 } else { order.len() / m };
        if order.len() != planes * m || (m > 0 && !(4..=8).contains(&planes)) {
            return Err(bad());
        }
        let mut index: Vec<u64> = (0..m).map(|j| (0..planes).fold(0u64, |x, p| x | (order[p * m + j] as u64) << (8 * p))).collect();
        index.extend_from_slice(&rising);
        let mut by_number: Vec<usize> = (0..n).collect();
        by_number.par_sort_unstable_by_key(|&j| index[j]);
        let runs = self.runs.as_mut().ok_or_else(|| corrupt("a sorted part comes after the blocks"))?;
        let mut run = runs.start()?;
        for &j in &by_number {
            run.put(&[], index[j], 0, reads[j])?;
        }
        runs.add(run)
    }

    /// All parts were read: start to merge them, unless that was done.
    fn merged(&mut self) -> io::Result<&mut sorting::Merged> {
        if self.part.is_some() && !self.members.is_empty() {
            self.finish_part()?;
        }
        if let Some(runs) = self.runs.take() {
            self.merged = Some(runs.merge()?);
        }
        Ok(self.merged.as_mut().expect("made above"))
    }

    /// The sequences of `want` reads, numbers `first` and up, one per line.
    fn sequences(&mut self, first: u64, want: u64) -> io::Result<Vec<u8>> {
        let merged = self.merged()?;
        let mut lines = Vec::new();
        for number in first..first.saturating_add(want) {
            match merged.peek() {
                Some(read) if read.index == number => {
                    lines.extend_from_slice(&read.seq);
                    lines.push(b'\n');
                }
                _ => return Err(corrupt("the sorted parts do not hold every read once")),
            }
            merged.advance()?;
        }
        Ok(lines)
    }

    /// Has every sequence been taken.
    fn at_end(&mut self) -> io::Result<bool> {
        Ok(self.merged()?.peek().is_none())
    }
}

/// Decode the members of one block (or of an archive without blocks) and
/// write its records. `first_read`: number of reads in the blocks before it.
/// Returns the number of reads and the time taken to unpack and to write.
fn decompress_block(
    packed: Vec<(String, Vec<u8>)>,
    first_read: u64,
    out: Out,
    mate: Option<(&MateBlock, usize)>,
    // The qualities of the block, decoded already for reads of these
    // lengths (see finish_joint).
    ready_qual: Option<(Vec<usize>, Vec<u8>)>,
) -> io::Result<(usize, Duration, Duration)> {
    let t0 = Instant::now();
    // The qualities need the lengths of the reads and no more, and those the
    // layout has: so they are decoded while the contigs are, not after.
    let find = |stream: &str| packed.iter().find(|(name, _)| name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem) == stream);
    let early = find(FQZ_SEQ_LAYOUT).zip(find(FQZ_QUAL_MODEL));
    // Decompress the streams in parallel, one thread each.
    // These two members are unpacked there, and not a second time with the
    // others: the layout comes back from that thread, and the coded
    // qualities are read where they lie.
    let early_names = early.map(|((layout, _), (qual, _))| (layout.as_str(), qual.as_str()));
    let qual_ready = ready_qual.is_some();
    // The sequences of a pair: the lengths of their lines in the order of
    // the file follow from the layout and the order alone. Who asked for
    // the lines is told them at once: the qualities of the two files are
    // decoded from them while the contigs are (see finish_joint).
    let lens_known = match &out {
        Out::Lines(_, known) => *known,
        Out::Text(_) => None,
    };
    let (streams, early_done, told): (Vec<(String, io::Result<Vec<u8>>)>, _, _) = std::thread::scope(|s| {
        let told = lens_known.zip(find(FQZ_SEQ_LAYOUT)).map(|(known, (layout, layout_data))| {
            let (order, order_mate) = (find(FQZ_ORDER), find(FQZ_ORDER_MATE));
            // The place of each line among the stored reads comes back,
            // for the lines themselves.
            s.spawn(move || -> io::Result<Option<Vec<u32>>> {
                let lens = contigs::read_lengths(&unpack_member(layout, layout_data)?)?;
                let unpack = |member: Option<&(String, Vec<u8>)>| member.map(|(name, data)| unpack_member(name, data)).transpose();
                let planes = match (unpack(order)?, unpack(order_mate)?) {
                    (Some(planes), Some(tokens)) => Some(mate_order_planes(&planes, &tokens)?),
                    (None, Some(_)) => return Err(corrupt("no order")),
                    (order, None) => order,
                };
                let position = planes.as_deref().map(|planes| planes_to_positions(planes, lens.len())).transpose()?;
                known(match &position {
                    Some(position) => position.iter().map(|&j| lens.get(j as usize).copied()).collect::<Option<_>>().ok_or_else(|| corrupt("bad order"))?,
                    None => lens,
                });
                Ok(position)
            })
        });
        let early = early.map(|((layout, layout_data), (qual, qual_data))| {
            s.spawn(move || -> (io::Result<Vec<u8>>, Option<(Vec<usize>, Vec<u8>)>) {
                let unpacked = match unpack_member(layout, layout_data) {
                    Ok(unpacked) => unpacked,
                    Err(e) => return (Err(e), None),
                };
                let decoded = (|| -> io::Result<(Vec<usize>, Vec<u8>)> {
                    let lens = contigs::read_lengths(&unpacked)?;
                    let quals = match qual.ends_with(".raw") {
                        true => qualcodec::decode(qual_data, &lens)?,
                        false => qualcodec::decode(&unpack_member(qual, qual_data)?, &lens)?,
                    };
                    Ok((lens, quals))
                })();
                // An error shows again where the streams are put together.
                (Ok(unpacked), decoded.ok())
            })
        });
        let handles: Vec<_> = packed
            .iter()
            .map(|(name, data)| {
                // The IDs are put together again on this thread too, beside
                // the other streams and not after them.
                let stem = name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem);
                let (tokens, of_mate) = (stem == FQZ_NAME_TOKENS, stem == FQZ_NAME_MATE);
                let elsewhere = early_names.map_or(false, |(layout, qual)| name == layout || name == qual) || (qual_ready && stem == FQZ_QUAL_MODEL);
                let h = s.spawn(move || match (!elsewhere).then(|| unpack_member(name, data)) {
                    // Unpacked by the thread above: a place holder here.
                    None => Ok(Vec::new()),
                    Some(Ok(data)) if tokens => idcodec::decode(&data),
                    Some(Ok(rule)) if of_mate => ids_of_mate(&rule, mate),
                    Some(unpacked) => unpacked,
                });
                (name.clone(), h)
            })
            .collect();
        let streams = handles.into_iter().map(|(name, h)| (name, h.join().expect("decompression thread panicked"))).collect();
        let told = told.and_then(|h| h.join().expect("decompression thread panicked").ok());
        (streams, early.map(|h| h.join().expect("decompression thread panicked")), told)
    });
    let mut ids = None;
    let mut mate_ids = None;
    let mut seq = None;
    let mut seq_contigs = None;
    let mut seq_layout = None;
    let mut tails = None;
    let mut tail_model = None;
    let mut mismatches = None;
    let mut seq_model = None;
    let mut qual = None;
    let mut qual_joined = None;
    let mut qual_model = None;
    let mut plus = None;
    let mut order = None;
    let mut order_mate = None;
    let mut n_places = None;
    let mut numbered = false;
    let (mut early_layout, early_qual) = match early_done {
        Some((layout, decoded)) => (Some(layout), decoded),
        None => (None, ready_qual),
    };
    let mut given: Vec<String> = Vec::new();
    for (name, data) in streams {
        let data = match early_names {
            Some((layout, _)) if name == layout => early_layout.take().unwrap_or(data),
            _ => data,
        };
        let data = data.map_err(|e| corrupt(&format!("{name}: {e}")))?;
        let stream = name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem);
        let is_lines =
            ![FQZ_ORDER, FQZ_ORDER_UP, FQZ_ORDER_MATE, FQZ_NAME_TOKENS, FQZ_NAME_NUMBERS, FQZ_QUAL_JOINED, FQZ_QUAL_MODEL, FQZ_SEQ_LAYOUT, FQZ_TAIL_MODEL]
                .contains(&stream)
                && ![FQZ_SEQ_MODEL, FQZ_MISMATCH, FQZ_CONTIG_MIX, FQZ_N_PLACES, FQZ_NAME_MATE].contains(&stream);
        if is_lines && !data.is_empty() && data.last() != Some(&b'\n') {
            return Err(corrupt(&format!("{name} does not end with a newline")));
        }
        // A stream is there once, whatever it is packed with.
        if given.iter().any(|g| g == stream) {
            return Err(corrupt(&format!("{name}: the block holds this stream twice")));
        }
        given.push(stream.to_string());
        match stream {
            // Decoded where it was unpacked.
            FQZ_NAME_TOKENS => ids = Some(data),
            // Made where the rule was unpacked.
            FQZ_NAME_MATE => mate_ids = Some(data),
            FQZ_NAME_NUMBERS if data == [NAME_NUMBERS_VERSION] => numbered = true,
            FQZ_NAME_NUMBERS => return Err(corrupt(&format!("{name}: unknown format version (made by a newer fqzip?)"))),
            FQZ_SEQ => seq = Some(data),
            FQZ_CONTIG_MIX => seq_contigs = Some(data),
            FQZ_SEQ_LAYOUT => seq_layout = Some(data),
            FQZ_TAIL => tails = Some(data),
            FQZ_TAIL_MODEL => tail_model = Some(data),
            FQZ_MISMATCH if data.is_empty() => return Err(corrupt(&format!("{name} is empty"))),
            FQZ_MISMATCH => mismatches = Some(data),
            FQZ_SEQ_MODEL => seq_model = Some(data),
            FQZ_QUAL => qual = Some(data),
            FQZ_QUAL_JOINED => qual_joined = Some(data),
            FQZ_QUAL_MODEL => qual_model = Some(data),
            FQZ_PLUS => plus = Some(data),
            FQZ_ORDER => order = Some(data),
            FQZ_ORDER_MATE => order_mate = Some(data),
            FQZ_N_PLACES => n_places = Some(nbases::places(&data).map_err(|e| corrupt(&e.to_string()))?),
            _ => return Err(corrupt(&format!("unknown member {name} (made by a newer fqzip?)"))),
        }
    }
    let missing = |stream: &str| corrupt(&format!("the {stream} stream is missing"));
    if let Some(coded) = tail_model {
        if tails.is_some() {
            return Err(corrupt("what was cut off the reads is stored more than once"));
        }
        // The tails as lines, as in the tail stream.
        tails = Some(seqcodec::decode(&coded).map_err(|e| corrupt(&format!("{FQZ_TAIL_MODEL}: {e}")))?);
    }
    if tails.is_some() && seq_contigs.is_none() {
        return Err(corrupt("what was cut off the reads is stored, but there are no contigs"));
    }
    if mismatches.is_some() && seq_contigs.is_none() {
        return Err(corrupt("mismatches with contigs are stored, but there are no contigs"));
    }
    if let Some(coded) = seq_model {
        if seq.is_some() || seq_contigs.is_some() || seq_layout.is_some() {
            return Err(corrupt("the sequences are stored more than once"));
        }
        // The reads as lines, as in the seq stream.
        seq = Some(seqcodec::decode(&coded).map_err(|e| corrupt(&e.to_string()))?);
    }
    // The reads that are not a plain piece of a contig: those that were
    // reverse-complemented or cut at an adapter.
    let mut rebuilt_reads = Vec::new();
    // The reads that had an N, with it.
    let mut with_n: Vec<u8> = Vec::new();
    let mut seq: Vec<&[u8]> = match (&seq, &seq_contigs, &seq_layout) {
        (Some(lines), None, None) => Lines { rest: lines }.collect(),
        (None, Some(contigs), Some(layout)) => {
            contigs::decode(contigs, layout, tails.as_deref().unwrap_or(&[]), mismatches.as_deref().unwrap_or(&[]), &mut rebuilt_reads)
                .map_err(|e| corrupt(&e.to_string()))?
        }
        (None, None, None) => return Err(missing(FQZ_CONTIG_MIX)),
        (None, Some(_), None) => return Err(missing(FQZ_SEQ_LAYOUT)),
        (None, None, Some(_)) => return Err(missing(FQZ_CONTIG_MIX)),
        _ => return Err(corrupt("the sequences are stored more than once")),
    };
    let out = match out {
        Out::Text(out) => out,
        Out::Lines(lines, _) => {
            // The block holds sequences and nothing else.
            let others = [ids.is_some(), mate_ids.is_some(), numbered, qual.is_some(), qual_joined.is_some(), qual_model.is_some(), plus.is_some(), n_places.is_some()];
            if others.contains(&true) {
                return Err(corrupt("the sequences of a pair come with members that belong to one of its files"));
            }
            let position = match told.filter(|position| position.as_ref().map_or(true, |p| p.len() == seq.len())) {
                // Made already, beside the streams.
                Some(position) => position,
                None => {
                    let order = match (order, order_mate) {
                        (Some(planes), Some(tokens)) => Some(mate_order_planes(&planes, &tokens)?),
                        (None, Some(_)) => return Err(missing(FQZ_ORDER)),
                        (order, None) => order,
                    };
                    order.as_deref().map(|planes| planes_to_positions(planes, seq.len())).transpose()?
                }
            };
            let stored = |i: usize| position.as_ref().map_or(i, |p| p[i] as usize);
            if position.as_ref().map_or(false, |p| p.iter().any(|&j| j as usize >= seq.len())) {
                return Err(corrupt("the order stream does not match the number of reads"));
            }
            // The lines in the order of the file, on all threads: a line is
            // fetched from anywhere among the stored reads, and one thread
            // waits for the memory at every line (16 M sequences of up to
            // 100 bases took 3.4 s that way, a fifth of the time for the
            // sequences of the pair).
            const PIECE: usize = 1 << 16;
            let sizes: Vec<usize> = (0..seq.len()).step_by(PIECE).map(|from| (from..seq.len().min(from + PIECE)).map(|i| seq[stored(i)].len() + 1).sum()).collect();
            lines.clear();
            lines.resize(sizes.iter().sum(), b'\n');
            let mut pieces = Vec::with_capacity(sizes.len());
            let mut rest = lines.as_mut_slice();
            for &size in &sizes {
                let (piece, after) = rest.split_at_mut(size);
                pieces.push(piece);
                rest = after;
            }
            pieces.into_par_iter().enumerate().for_each(|(piece, text)| {
                let mut at = 0;
                for i in piece * PIECE..seq.len().min((piece + 1) * PIECE) {
                    let line = seq[stored(i)];
                    text[at..at + line.len()].copy_from_slice(line);
                    at += line.len() + 1;
                }
            });
            return Ok((seq.len(), t0.elapsed(), Duration::ZERO));
        }
    };
    if [qual.is_some(), qual_joined.is_some(), qual_model.is_some()].iter().filter(|&&x| x).count() > 1 {
        return Err(corrupt("the qualities are stored more than once"));
    }
    if let Some(coded) = qual_model {
        let lens: Vec<usize> = seq.iter().map(|s| s.len()).collect();
        qual_joined = Some(match early_qual {
            // Decoded already, for these lengths.
            Some((early_lens, quals)) if early_lens == lens => quals,
            // Not decoded yet, or not for these lengths, or with an error:
            // here, from the member itself if it was left for the early
            // decoding and so not unpacked with the others.
            _ => {
                let coded = match find(FQZ_QUAL_MODEL).filter(|_| early_names.is_some() || qual_ready) {
                    Some((name, data)) => unpack_member(name, data).map_err(|e| corrupt(&format!("{name}: {e}")))?,
                    None => coded,
                };
                qualcodec::decode(&coded, &lens).map_err(|e| corrupt(&e.to_string()))?
            }
        });
    }
    let qual: Vec<&[u8]> = match (&qual, &qual_joined) {
        (Some(lines), _) => Lines { rest: lines }.collect(),
        (None, Some(joined)) => {
            // Cut the joined qualities at the lengths of the sequence lines.
            if seq.iter().map(|s| s.len()).sum::<usize>() != joined.len() {
                return Err(corrupt("the qualities do not match the sequences in length"));
            }
            let mut rest = joined.as_slice();
            seq.iter()
                .map(|s| {
                    let (q, tail) = rest.split_at(s.len());
                    rest = tail;
                    q
                })
                .collect()
        }
        (None, None) => return Err(missing(FQZ_QUAL_MODEL)),
    };
    let plus: Option<Vec<&[u8]>> = plus.as_deref().map(|rest| Lines { rest }.collect());
    let reads = seq.len();
    if order_mate.is_some() {
        return Err(corrupt("the order by mates belongs to the sequences of a pair, not to a file"));
    }
    let ids_twice = ids.is_some() && mate_ids.is_some();
    // Stored position of each original read; none means IDs are stored in the
    // same order as the other streams.
    let position = order.as_deref().map(|planes| planes_to_positions(planes, reads)).transpose()?;
    // A line made here (a number as ID, a "+") ends like its sequence line.
    let cr = |j: usize| numbered && seq[j].last() == Some(&b'\r');
    let ids: Vec<u8> = match ids.xor(mate_ids) {
        None if ids_twice => return Err(corrupt("the IDs are stored more than once")),
        Some(_) if numbered => return Err(corrupt("the IDs are stored more than once")),
        Some(stored) => stored,
        None if numbered => {
            let mut made = Vec::with_capacity(reads * 6);
            for i in 0..reads {
                push_number_id(&mut made, first_read + i as u64);
                if cr(position.as_ref().map_or(i, |p| p[i] as usize)) {
                    made.push(b'\r');
                }
                made.push(b'\n');
            }
            made
        }
        None => return Err(missing(FQZ_NAME_TOKENS)),
    };
    let ids: Vec<&[u8]> = Lines { rest: &ids }.collect();
    if ids.len() != reads || qual.len() != reads || plus.as_ref().map_or(false, |p| p.len() != reads) {
        return Err(corrupt("the streams hold different numbers of reads"));
    }
    // The letters that were stored as A: back in their places. A read is
    // copied for it: as it is, it may be a piece of a contig that other
    // reads share.
    if let Some(places) = n_places {
        let bad = || corrupt("the letters that are not A, C, G or T do not match the reads");
        // Where the copy of a read starts (the read as it is stored).
        let mut copies: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
        let mut put = |j: usize, from: usize, len: usize, letter: u8| -> io::Result<()> {
            let start = *copies.entry(j).or_insert_with(|| {
                with_n.extend_from_slice(seq[j]);
                with_n.len() - seq[j].len()
            });
            let end = from.checked_add(len).filter(|&end| end <= seq[j].len()).ok_or_else(bad)?;
            let run = &mut with_n[start + from..start + end];
            if run.iter().any(|&c| c != b'A') {
                return Err(bad());
            }
            run.fill(letter);
            Ok(())
        };
        if let Some(mark) = places.by_quality {
            for j in 0..reads {
                if !qual[j].contains(&mark) {
                    continue;
                }
                if qual[j].len() != seq[j].len() {
                    return Err(bad());
                }
                for at in (0..qual[j].len()).filter(|&at| qual[j][at] == mark) {
                    put(j, at, 1, b'N')?;
                }
            }
        }
        for (read, start, len, letter) in places.listed {
            // The runs count the reads as they are in the file.
            let j = match &position {
                _ if read >= reads as u64 => return Err(bad()),
                Some(position) => position[read as usize] as usize,
                None => read as usize,
            };
            put(j, start as usize, len as usize, letter)?;
        }
        for (&j, &start) in &copies {
            seq[j] = &with_n[start..start + seq[j].len()];
        }
    }
    let cr = |j: usize| numbered && seq[j].last() == Some(&b'\r');
    let t_unpack = t0.elapsed();

    let t1 = Instant::now();
    let out = out.writer()?;
    // The text of the reads from number `first` on, one for each ID given.
    let text = |first: usize, ids: &[&[u8]]| -> Vec<u8> {
        let mut text = Vec::new();
        for (i, id) in (first..).zip(ids) {
            // The reads lie in the order they were stored in, anywhere in
            // memory for the order of the file: what the reads a little
            // further on need is asked for now, first where each lies, then
            // its first bytes. This, the numbers of the IDs written two
            // digits at a time (idcodec.rs) and the contig coder that does
            // not load its table while it follows a match (basecodec.rs)
            // are each too small to measure alone; together, to decompress
            // 9.2 M reads of 62 bases: 11.91 to 11.52 s, 38.8 to 36.4 CPU s,
            // this stage 2.70 to 2.36 s.
            if let Some(p) = position.as_ref() {
                if let Some(&j) = p.get(i + 16) {
                    ask_for(seq.as_ptr().wrapping_add(j as usize));
                    ask_for(qual.as_ptr().wrapping_add(j as usize));
                }
                if let Some((s, q)) = p.get(i + 8).and_then(|&j| seq.get(j as usize).zip(qual.get(j as usize))) {
                    ask_for(s.as_ptr());
                    ask_for(q.as_ptr());
                }
            }
            let j = position.as_ref().map_or(i, |p| p[i] as usize);
            let pl: &[u8] = match &plus {
                Some(p) => p[j],
                None if cr(j) => b"+\r",
                None => b"+",
            };
            text.reserve(id.len() + seq[j].len() + pl.len() + qual[j].len() + 5);
            text.push(b'@');
            for line in [id, seq[j], pl, qual[j]] {
                text.extend_from_slice(line);
                text.push(b'\n');
            }
        }
        text
    };
    // The reads are put together in pieces, as many at a time as there are
    // threads, and a piece is written at once: four lines a read, each
    // handed to the output on its own, took a large part of the time.
    let side_by_side = TEXT_READS * rayon::current_num_threads().max(1);
    for (group, ids) in ids.chunks(side_by_side).enumerate() {
        let pieces: Vec<Vec<u8>> =
            ids.par_chunks(TEXT_READS).enumerate().map(|(piece, ids)| text(group * side_by_side + piece * TEXT_READS, ids)).collect();
        for piece in &pieces {
            out.write_all(piece)?;
        }
    }
    Ok((reads, t_unpack, t1.elapsed()))
}

/// Where a decoded block goes.
enum Out<'a, 'b> {
    /// Its records, to the output.
    Text(&'a mut TextOut<'b>),
    /// Its sequences, one per line, in the order of the file: the block
    /// holds nothing else. And who is told the lengths of these lines as
    /// soon as they are known, which is long before the lines are there.
    Lines(&'a mut Vec<u8>, Option<&'a (dyn Fn(Vec<usize>) + Sync)>),
}

/// When decompressing, the text of this many reads is put together at a
/// time, on one thread.
const TEXT_READS: usize = 1 << 14;

/// Where the compressed or reordered records go.
enum Sink<'a> {
    Fqz(FqzOut),
    Text(TextOut<'a>),
}

/// What one block added to the run's summary.
#[derive(Default)]
struct BlockStats {
    reads: u64,
    /// Reads of a block of short reads, which was not reordered.
    short: u64,
    distinct_keys: u64,
    no_kmer: u64,
    /// Reads merged onto a contig and bases stored, if contigs were made.
    contigs: Option<(usize, usize)>,
    /// The adapter seeds that reads were cut at.
    adapters: Vec<adapters::Found>,
    /// Reads cut at an adapter, and the bases cut off.
    tails: (usize, usize),
    /// Reads that lie on a contig although some of their bases differ.
    mismatches: usize,
    /// Reads with a letter that is not A, C, G or T; the N and the other
    /// such letters, all stored as A; and whether where the N were follows
    /// from the qualities.
    ns: Option<(u64, u64, u64, bool)>,
    t_hash: Duration,
    t_sort: Duration,
    t_write: Duration,
}

/// The summary of a run, over all blocks.
#[derive(Default)]
struct Totals {
    blocks: usize,
    /// Sorted parts written, when the sequences were sorted over the whole file.
    parts: usize,
    reads: u64,
    /// Reads in blocks of short reads, which were not reordered.
    short: u64,
    distinct_keys: u64,
    no_kmer: u64,
    /// Reads that went through the contig merging, of which merged, and bases stored.
    contigs: Option<(u64, u64, u64)>,
    /// The adapter seeds that reads were cut at, with the number of blocks
    /// each was used in.
    adapters: Vec<(String, usize)>,
    /// Reads cut at an adapter, and the bases cut off.
    tails: (u64, u64),
    /// Reads that lie on a contig although some of their bases differ.
    mismatches: u64,
    /// Reads with a letter that is not A, C, G or T; the N; the other such
    /// letters. All stored as A.
    ns: (u64, u64, u64),
    /// Blocks where the places of the N follow from the qualities, and
    /// blocks where they are listed.
    ns_blocks: (u64, u64),
    t_hash: Duration,
    t_sort: Duration,
    t_write: Duration,
}

impl Totals {
    fn add(&mut self, b: BlockStats) {
        self.blocks += 1;
        self.reads += b.reads;
        self.short += b.short;
        self.distinct_keys += b.distinct_keys;
        self.no_kmer += b.no_kmer;
        if let Some((merged, bases)) = b.contigs {
            let (r, m, s) = self.contigs.unwrap_or((0, 0, 0));
            self.contigs = Some((r + b.reads, m + merged as u64, s + bases as u64));
        }
        for found in b.adapters {
            match self.adapters.iter_mut().find(|(name, _)| *name == found.name) {
                Some((_, blocks)) => *blocks += 1,
                None => self.adapters.push((found.name, 1)),
            }
        }
        self.tails = (self.tails.0 + b.tails.0 as u64, self.tails.1 + b.tails.1 as u64);
        self.mismatches += b.mismatches as u64;
        if let Some((reads, n, other, by_quality)) = b.ns {
            self.ns = (self.ns.0 + reads, self.ns.1 + n, self.ns.2 + other);
            if n > 0 {
                self.ns_blocks = (self.ns_blocks.0 + by_quality as u64, self.ns_blocks.1 + !by_quality as u64);
            }
        }
        self.t_hash += b.t_hash;
        self.t_sort += b.t_sort;
        self.t_write += b.t_write;
    }

    /// Summary on stderr.
    fn report(&self, o: &Opts, t_read: Duration, t_total: Duration) {
        if let Some((reads, merged, bases)) = self.contigs {
            eprintln!("fqzip: {merged} of {reads} reads merged into contigs; {bases} bases stored");
            if self.mismatches > 0 {
                eprintln!("fqzip: {} of the merged reads differ from their contig in some bases", self.mismatches);
            }
        }
        for (name, blocks) in &self.adapters {
            // Over the whole file when it was sorted as a whole.
            let per_block = self.blocks > 1 && self.parts == 0;
            let blocks = if per_block { format!(" (in {blocks} of {} blocks)", self.blocks) } else { String::new() };
            eprintln!("fqzip: adapter found: {name}{blocks}");
        }
        if !self.adapters.is_empty() {
            eprintln!(
                "fqzip: {} reads cut where an adapter starts; {} bases stored apart from the contigs",
                self.tails.0, self.tails.1
            );
        }
        if self.ns.0 > 0 {
            let places = match self.ns_blocks {
                (0, 0) => "",
                (_, 0) => "; where the N were follows from the qualities",
                (0, _) => "; where the N were is listed",
                _ => "; where the N were follows from the qualities in some blocks and is listed in the others",
            };
            eprintln!("fqzip: {} N and {} other letters that are not A, C, G or T, in {} reads, stored as A{places}", self.ns.1, self.ns.2, self.ns.0);
        }
        if self.short > 0 {
            eprintln!(
                "fqzip: {} of {} reads are in blocks where every read is shorter than {SHORT_READ} bases: kept in their order, not merged",
                self.short, self.reads
            );
        }
        let mut blocks = if self.blocks > 1 { format!(" blocks={} block_size={}", self.blocks, o.block) } else { String::new() };
        if self.parts > 0 {
            blocks += &format!(" sorted_parts={}", self.parts);
        }
        if self.short == self.reads && self.reads > 0 {
            // Nothing was hashed: there are no keys to report.
            eprintln!("fqzip: reads={}{}", self.reads, blocks);
        } else {
            if o.cdna {
                let kind = if o.cdna_asked { "taken as single-cell cDNA (-s)" } else { "of single-cell cDNA" };
                eprintln!("fqzip: k={} chosen for reads of {} bases {kind} (the median of the first {K_SAMPLE}); -K sets it", o.k, o.k_for);
                if o.format == Format::Fqz {
                    eprintln!("fqzip: single-cell cDNA: the sequence is coded in pieces of {} MB; -C sets it", o.piece_cdna);
                }
            } else if o.k_auto {
                eprintln!("fqzip: k={} chosen for reads of {} bases (the median of the first {K_SAMPLE}); -k sets it", o.k, o.k_for);
            }
            eprintln!(
                "fqzip: k={} n={} reads={} distinct_keys={} reads_per_key={:.2} no_valid_kmer={}{}",
                o.k,
                o.n,
                self.reads,
                self.distinct_keys,
                (self.reads - self.short) as f64 / self.distinct_keys.max(1) as f64,
                self.no_kmer,
                blocks
            );
        }
        if sorting::written() > 0 {
            eprintln!("fqzip: temporary files: {} bytes in {}", sorting::written(), temp_dir(o).display());
        }
        eprintln!(
            "fqzip: read {:.2}s  hash {:.2}s  sort {:.2}s  write {:.2}s  total {:.2}s",
            t_read.as_secs_f64(),
            self.t_hash.as_secs_f64(),
            self.t_sort.as_secs_f64(),
            self.t_write.as_secs_f64(),
            t_total.as_secs_f64()
        );
    }
}

/// What the whole-file sort (sorting.rs) keeps while the input is read.
struct Sorting {
    /// The sequences read so far, sorted block by block.
    runs: sorting::Runs,
    /// The archive members of the blocks made so far, in a temporary file:
    /// they come after the sorted parts in the archive, which can only be
    /// made when the input has ended. Per member: the length of its name
    /// (u32), the name, the length of its data (u64), the data.
    /// None when the output is FASTQ text: then the runs hold whole records.
    stash: Option<BufWriter<sorting::Counted>>,
    /// Number of reads read so far.
    reads: u64,
    /// The adapter seeds to cut at: those found in the first block whose
    /// reads are merged, for the whole file.
    adapters: Option<Vec<u32>>,
}

impl Sorting {
    fn new(o: &Opts) -> io::Result<Sorting> {
        let dir = temp_dir(o);
        let stash = match o.format {
            Format::Fqz => Some(BufWriter::with_capacity(1 << 20, sorting::Counted::new(&dir)?)),
            _ => None,
        };
        Ok(Sorting {
            runs: sorting::Runs::new(&dir, o.n + 1, o.threads),
            stash,
            reads: 0,
            adapters: None,
        })
    }

    fn stash(&mut self, name: &str, data: &[u8]) -> io::Result<()> {
        let stash = self.stash.as_mut().expect("an archive is being written");
        stash.write_all(&(name.len() as u32).to_le_bytes())?;
        stash.write_all(name.as_bytes())?;
        stash.write_all(&(data.len() as u64).to_le_bytes())?;
        stash.write_all(data)
    }

    /// The input has ended and the output is FASTQ text: write the records
    /// of the whole file in sorted order.
    fn finish_text(self, out: &mut dyn Write) -> io::Result<()> {
        let mut merged = self.runs.merge()?;
        while let Some(record) = merged.peek() {
            out.write_all(&record.seq)?;
            merged.advance()?;
        }
        Ok(())
    }

    /// The input has ended: write the sorted parts, if any sequences were
    /// sorted, and then the blocks.
    fn finish(self, o: &Opts, tab: &[u8; 256], tar: &mut FqzOut, totals: &mut Totals) -> io::Result<()> {
        if !self.runs.is_empty() {
            write_sorted_parts(o, tab, self.runs, self.reads, tar, totals)?;
        }
        let stash = self.stash.expect("an archive is being written").into_inner().map_err(|e| e.into_error())?;
        let mut stash = BufReader::with_capacity(1 << 20, stash.written()?);
        let (mut name, mut data) = (Vec::new(), Vec::new());
        loop {
            let mut len = [0u8; 4];
            match stash.read_exact(&mut len) {
                Ok(()) => {}
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Ok(()),
                Err(e) => return Err(e),
            }
            name.resize(u32::from_le_bytes(len) as usize, 0);
            stash.read_exact(&mut name)?;
            let mut len = [0u8; 8];
            stash.read_exact(&mut len)?;
            data.resize(u64::from_le_bytes(len) as usize, 0);
            stash.read_exact(&mut data)?;
            append_member(tar, &String::from_utf8_lossy(&name), &data)?;
        }
    }
}

/// The second half of the whole-file sort: merge the runs, cut the reads,
/// now in sorted order, into parts of about one block, and write each part
/// as contigs, with the number that each of its reads has in the file.
/// A part ends where a run of reads with the same minimums ends, so no part
/// border keeps reads apart that would have been merged, unless one such run
/// is larger than a part can be.
fn write_sorted_parts(
    o: &Opts,
    tab: &[u8; 256],
    runs: sorting::Runs,
    reads_in_file: u64,
    tar: &mut FqzOut,
    totals: &mut Totals,
) -> io::Result<()> {
    let t0 = Instant::now();
    let (n, w) = (o.n, o.n + 1);
    let level = o.level.unwrap_or(ZSTD_DEFAULT_LEVEL);
    let pack = |long_range: bool, body: &mut dyn FnMut(&mut dyn Write) -> io::Result<()>| {
        zstd_to_vec(level, o.threads, long_range, |out| body(out))
    };
    let planes = index_planes(reads_in_file);
    let mut merged = runs.merge()?;
    let mut t_merge = Duration::ZERO;
    // The minimums of the read before, over all parts.
    let mut prev: Option<Vec<u64>> = None;
    let (mut reads_merged, mut contigs, mut tails, mut mismatches) = (0u64, (0u64, 0u64), (0u64, 0u64), 0u64);
    for part in 0.. {
        let t1 = Instant::now();
        // The reads of this part: keys, numbers in the file, bases before an
        // adapter, and all bases one after another, with where each read ends.
        let (mut keys, mut index, mut heads) = (Vec::<u64>::new(), Vec::<u64>::new(), Vec::<usize>::new());
        let (mut bases, mut ends) = (Vec::<u8>::new(), vec![0usize]);
        while let Some(read) = merged.peek() {
            let reads = index.len();
            if reads > 0 {
                // Memory that the part takes, more or less.
                let size = bases.len() + reads * (8 * w + 28);
                let new_run = keys[(reads - 1) * w..(reads - 1) * w + n] != read.key[..n];
                if (size >= o.block && new_run) || size >= o.block.saturating_add(o.block / 4) || reads == u32::MAX as usize {
                    break;
                }
            }
            if prev.as_deref() != Some(&read.key[..n]) {
                totals.distinct_keys += 1;
                prev = Some(read.key[..n].to_vec());
            }
            totals.no_kmer += (read.key[0] == NO_KMER) as u64;
            keys.extend_from_slice(&read.key);
            index.push(read.index);
            heads.push((read.head as usize).min(read.seq.len()));
            bases.extend_from_slice(&read.seq);
            ends.push(bases.len());
            merged.advance()?;
        }
        t_merge += t1.elapsed();
        let reads = index.len();
        if reads == 0 {
            break;
        }
        let key = |j: usize| &keys[j * w..(j + 1) * w];
        let same_group = |j: usize| key(j - 1)[..n] == key(j)[..n];
        let offset = |j: usize| (LOW40 - (key(j)[n] >> 1)) as usize;
        let flip = |j: usize| key(j)[n] & 1 == 1;
        let again = contig_key(o, tab);
        let again: Option<&(dyn Fn(u64, &[u8]) -> contigs::Key + Sync)> = if o.two_rounds { Some(&again) } else { None };
        let groups = Groups { same_group: &same_group, offset: &offset, flip: &flip, again, mates: None };
        let head: Vec<&[u8]> = (0..reads).map(|j| &bases[ends[j]..ends[j] + heads[j]]).collect();
        let cut: Vec<&[u8]> = if (0..reads).all(|j| ends[j] + heads[j] == ends[j + 1]) {
            Vec::new()
        } else {
            (0..reads).map(|j| &bases[ends[j] + heads[j]..ends[j + 1]]).collect()
        };
        // The numbers of the reads in the file, while the contigs are coded.
        let order_members = |places: Option<&[u32]>, lone: usize| -> io::Result<Vec<(&str, Vec<u8>)>> {
            let made: Option<Vec<u64>> = places.map(|places| places.iter().map(|&j| index[j as usize]).collect());
            let order = made.as_deref().unwrap_or(&index);
            // The last `lone` reads are in the order of the file.
            let (sorted, rising) = order.split_at(order.len() - lone);
            let mut members = vec![(FQZ_ORDER, pack(false, &mut |out| out.write_all(&index_to_planes(sorted, planes)))?)];
            if !rising.is_empty() {
                members.push((FQZ_ORDER_UP, pack(false, &mut |out| out.write_all(&rising_numbers(rising.iter().copied())))?));
            }
            Ok(members)
        };
        let (packed, order_members) = pack_contigs(&pack, &head, &cut, &groups, &|j| index[j], order_members)?;
        let prefix = format!("{}{}", o.prefix, part_prefix(part));
        for (name, data) in &packed.members {
            append_member(tar, &format!("{prefix}{name}"), data)?;
        }
        for (name, data) in &order_members {
            append_member(tar, &format!("{prefix}{name}.zst"), data)?;
        }
        reads_merged += reads as u64;
        contigs = (contigs.0 + packed.contigs.0 as u64, contigs.1 + packed.contigs.1 as u64);
        tails = (tails.0 + packed.tails.0 as u64, tails.1 + packed.tails.1 as u64);
        mismatches += packed.mismatches as u64;
        totals.parts += 1;
    }
    totals.contigs = Some((reads_merged, contigs.0, contigs.1));
    totals.tails = tails;
    totals.mismatches = mismatches;
    totals.t_sort += t_merge;
    totals.t_write += t0.elapsed() - t_merge;
    Ok(())
}

/// The key of a contig for a further round of merging. It is the minimizer
/// under a hash function of its own: under the first one, a contig has the
/// minimizer of its reads, and would only meet the contigs of its own run
/// again.
fn contig_key<'a>(o: &'a Opts, tab: &'a [u8; 256]) -> impl Fn(u64, &[u8]) -> contigs::Key + Sync + 'a {
    move |round: u64, contig: &[u8]| {
        let mut hash = [NO_KMER];
        let tie = read_key(contig, o.k, &[seed(o.n as u64 + round)], tab, &mut hash, o.both_strands);
        contigs::Key { hash: hash[0], offset: (LOW40 - (tie >> 1)) as usize, flip: tie & 1 == 1 }
    }
}

/// For a block that holds sequences and nothing else: those of the two
/// files of a pair, where a pair whose reads overlap is one sequence.
struct Bare<'a> {
    /// The adapter seeds to cut at: they were looked for in the reads,
    /// before the pairs were joined.
    adapters: &'a [u32],
    /// What else the block holds: these members are written after those of
    /// the sequences. Asked for once.
    more: &'a mut dyn FnMut() -> io::Result<Vec<(String, Vec<u8>)>>,
    /// What each sequence is: of pairs::Joined.
    kinds: &'a [u8],
}

/// Reorder the reads of one block and send them to the sink: as the members
/// of block number `number` of the archive (named as a block unless the input
/// is `one_block`), or as text.
/// `mate_rule`: the block is of the second file of a pair and its IDs follow
/// from those of the first file by this rule (the content of the member that
/// says so), so they are not stored.
/// With `sorting`, the input has more than one block and is sorted over the
/// whole file. For an archive the sequences are given to that sort, and what
/// else the block holds is kept for later, in file order; for text the
/// records are.
/// With `bare`, the block holds sequences and nothing else (see `Bare`).
#[allow(clippy::too_many_arguments)]
fn compress_block(
    o: &Opts,
    seeds: &[u64],
    tab: &[u8; 256],
    known: &adapters::Known,
    block: &mut Block,
    number: usize,
    one_block: bool,
    sink: &mut Sink,
    mut sorting: Option<&mut Sorting>,
    mate_rule: Option<&[u8]>,
    bare: Option<Bare>,
) -> io::Result<BlockStats> {
    let (buf, recs) = (&block.buf, &block.recs);
    let (given, mut more, mates) = match bare {
        Some(bare) => (Some(bare.adapters), Some(bare.more), Some(bare.kinds)),
        None => (None, None, None),
    };
    let ids = match mate_rule {
        _ if given.is_some() => IdsAs::None,
        _ if o.number_ids => IdsAs::Numbers,
        Some(rule) => IdsAs::OfMate(rule),
        None => IdsAs::Coded,
    };
    let n = o.n;
    // Per read: n minimum hashes, then one tie-break word.
    let w = n + 1;
    let archive = matches!(sink, Sink::Fqz(_));
    // A block of short reads keeps its order in an archive (see SHORT_READ).
    let short = archive && !recs.is_empty() && recs.iter().all(|r| r.seq_end() - r.seq_start() < SHORT_READ);
    // Reads are merged into contigs in an archive, in a block that is not one
    // of short reads and has no sequence line that ends in a carriage return.
    let plain = |r: &Rec| r.seq_line(buf).len() == r.seq_end() - r.seq_start() && r.seq_end() - r.seq_start() <= u32::MAX as usize;
    let merging = archive && !short && recs.iter().all(plain);
    // Where reads are merged, a letter that is not A, C, G or T (an N most
    // of all) is stored as an A, and where those were is stored apart. First
    // of all: the adapters are looked for, and the k-mers hashed, in reads
    // of four letters. (The block is not written as text after this.)
    // (In sequences alone they were taken out before the pairs were joined.)
    let ns = match merging && given.is_none() {
        true => nbases::take(&mut block.buf, recs.len(), &|i| (recs[i].seq_start()..recs[i].seq_end(), recs[i].qual_start()..recs[i].end())),
        false => None,
    };
    let buf = &block.buf;
    // When the sequences are sorted over the whole file, those of a block
    // whose reads cannot be merged stay with their block, in file order.
    let in_order = short || (archive && sorting.is_some() && !merging);
    let mut keys = vec![0u64; if in_order { 0 } else { recs.len() * w }];
    let t1 = Instant::now();
    // Adapters are looked for where reads are merged: in the first reads of
    // the block or, when the whole file is sorted, of the file.
    let mut found = Vec::new();
    let adapters: Vec<u32> = match sorting.as_ref().and_then(|sorting| sorting.adapters.clone()) {
        _ if !merging => Vec::new(),
        _ if given.is_some() => given.unwrap_or_default().to_vec(),
        Some(seeds) => seeds,
        None => {
            found = known.detect(recs.iter().map(|r| &buf[r.seq_start()..r.seq_end()]));
            found.iter().map(|f| f.code).collect()
        }
    };
    if let (Some(sorting), true) = (sorting.as_mut(), merging) {
        sorting.adapters.get_or_insert_with(|| adapters.clone());
    }
    // Per read, how many of its bases come before the adapter: the read is
    // handled as if it ended there. Empty if no adapter was found.
    let mut heads = vec![0u32; if adapters.is_empty() { 0 } else { recs.len() }];
    let per = (recs.len() / o.threads + 1).max(1);
    std::thread::scope(|s| {
        let mut heads = heads.chunks_mut(per);
        for (rchunk, kchunk) in recs.chunks(per).zip(keys.chunks_mut(per * w)) {
            let (k, both_strands, adapters) = (o.k, o.both_strands, &adapters);
            let hchunk: &mut [u32] = heads.next().unwrap_or_default();
            s.spawn(move || {
                for (j, (r, key)) in rchunk.iter().zip(kchunk.chunks_mut(w)).enumerate() {
                    let mut seq = &buf[r.seq_start()..r.seq_end()];
                    if let Some(head) = hchunk.get_mut(j) {
                        *head = adapters::cut(seq, adapters).unwrap_or(seq.len()) as u32;
                        seq = &seq[..*head as usize];
                    }
                    let (mins, tie) = key.split_at_mut(n);
                    tie[0] = read_key(seq, k, seeds, tab, mins, both_strands);
                }
            });
        }
    });
    let t_hash = t1.elapsed();

    let t2 = Instant::now();
    if recs.len() > u32::MAX as usize {
        die("more than 4 billion reads in one block is not supported; use a smaller block size (-b)");
    }
    // Sort (first hash, read index) pairs: most comparisons are settled by the
    // first hash without touching the key table. Ties fall through to the rest
    // of the key, then to the original index, so the order is fully determined.
    let order: Vec<u32> = if in_order {
        (0..recs.len() as u32).collect()
    } else {
        let mut items: Vec<(u64, u32)> = (0..recs.len()).map(|i| (keys[i * w], i as u32)).collect();
        items.par_sort_unstable_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| {
                    let (x, y) = (a.1 as usize, b.1 as usize);
                    keys[x * w + 1..(x + 1) * w].cmp(&keys[y * w + 1..(y + 1) * w])
                })
                .then(a.1.cmp(&b.1))
        });
        items.iter().map(|it| it.1).collect()
    };
    let t_sort = t2.elapsed();

    let t3 = Instant::now();
    let mut contigs = None;
    let mut tails = (0, 0);
    let mut mismatches = 0;
    match sink {
        Sink::Fqz(tar) => {
            let level = o.level.unwrap_or(ZSTD_DEFAULT_LEVEL);
            if let Some(sorting) = sorting.as_mut() {
                let seqs = if in_order {
                    SeqMode::InOrder
                } else {
                    // The sequences, sorted, become a run of the whole-file sort.
                    let mut run = sorting.runs.start()?;
                    for &i in &order {
                        let (i, r) = (i as usize, &recs[i as usize]);
                        let seq = &buf[r.seq_start()..r.seq_end()];
                        let head = heads.get(i).copied().unwrap_or(seq.len() as u32);
                        run.put(&keys[i * w..(i + 1) * w], block.first_read + i as u64, head, seq)?;
                    }
                    sorting.runs.add(run)?;
                    SeqMode::Elsewhere
                };
                // Everything else stays in file order.
                let file_order: Vec<u32> = (0..recs.len() as u32).collect();
                let mut packed = fqz_members(level, o.threads, buf, recs, &file_order, seqs, &[], ids)?;
                if let Some(ns) = &ns {
                    packed.members.push((format!("{FQZ_N_PLACES}.zst"), zstd_to_vec(level, o.threads, false, |out| out.write_all(&ns.stream))?));
                }
                if matches!(seqs, SeqMode::Elsewhere) {
                    // After the IDs, where the sequences would be.
                    let mut marker = vec![SORTED_VERSION];
                    push_varint(&mut marker, recs.len() as u64);
                    packed.members.insert(packed.members.len().min(1), (format!("{FQZ_SORTED}.raw"), marker));
                }
                if let Some(more) = more.as_mut() {
                    packed.members.extend(more()?);
                }
                let prefix = format!("{}{}", o.prefix, block_prefix(number));
                for (name, data) in &packed.members {
                    sorting.stash(&format!("{prefix}{name}"), data)?;
                }
                sorting.reads += recs.len() as u64;
            } else {
                // The key of a read: n hashes, then one word made by read_key.
                let key = |j: usize| &keys[order[j] as usize * w..(order[j] as usize + 1) * w];
                // A run is the reads with the same minimums.
                let same_group = |j: usize| key(j - 1)[..n] == key(j)[..n];
                let offset = |j: usize| (LOW40 - (key(j)[n] >> 1)) as usize;
                let flip = |j: usize| key(j)[n] & 1 == 1;
                let again = contig_key(o, tab);
                let again: Option<&(dyn Fn(u64, &[u8]) -> contigs::Key + Sync)> = if o.two_rounds { Some(&again) } else { None };
                let groups = Groups { same_group: &same_group, offset: &offset, flip: &flip, again, mates };
                let seqs = if short { SeqMode::InOrder } else { SeqMode::Merge(&groups) };
                let mut packed = fqz_members(level, o.threads, buf, recs, &order, seqs, &heads, ids)?;
                if let Some(ns) = &ns {
                    packed.members.push((format!("{FQZ_N_PLACES}.zst"), zstd_to_vec(level, o.threads, false, |out| out.write_all(&ns.stream))?));
                }
                if let Some(more) = more.as_mut() {
                    packed.members.extend(more()?);
                }
                let prefix = if one_block { o.prefix.to_string() } else { format!("{}{}", o.prefix, block_prefix(number)) };
                for (name, data) in &packed.members {
                    append_member(tar, &format!("{prefix}{name}"), data)?;
                }
                contigs = packed.contigs;
                tails = packed.tails;
                mismatches = packed.mismatches;
            }
        }
        Sink::Text(out) => {
            // Record i as it is written, with its last newline.
            let write = |i: usize, out: &mut dyn Write| -> io::Result<()> {
                let r = recs[i];
                if o.number_ids {
                    // The lines made here end like the sequence line.
                    let eol: &[u8] = if r.seq_line(buf).last() == Some(&b'\r') { b"\r\n" } else { b"\n" };
                    let mut id = vec![b'@'];
                    push_number_id(&mut id, block.first_read + i as u64);
                    for part in [&id[..], eol, r.seq_line(buf), b"\n+", eol, r.qual(buf)] {
                        out.write_all(part)?;
                    }
                } else {
                    out.write_all(&buf[r.start..r.end()])?;
                }
                out.write_all(b"\n")
            };
            match sorting.as_mut() {
                Some(sorting) => {
                    // The records, sorted, become a run of the whole-file sort.
                    let mut run = sorting.runs.start()?;
                    let mut record = Vec::new();
                    for &i in &order {
                        let i = i as usize;
                        record.clear();
                        write(i, &mut record)?;
                        run.put(&keys[i * w..(i + 1) * w], block.first_read + i as u64, 0, &record)?;
                    }
                    sorting.runs.add(run)?;
                }
                None => {
                    let out = out.writer()?;
                    for &i in &order {
                        write(i as usize, out)?;
                    }
                }
            }
        }
    }
    let t_write = t3.elapsed();

    let mut stats =
        BlockStats { reads: recs.len() as u64, contigs, adapters: found, tails, mismatches, t_hash, t_sort, t_write, ..Default::default() };
    stats.ns = ns.map(|ns| (ns.reads, ns.n, ns.other, ns.by_quality));
    if short {
        stats.short = stats.reads;
    }
    // Reads that kept their order have no keys; those of an archive sorted
    // over the whole file are counted when the runs are merged.
    if in_order || (archive && sorting.is_some()) {
        return Ok(stats);
    }
    let mut prev: Option<&[u64]> = None;
    for &i in &order {
        let key = &keys[i as usize * w..i as usize * w + n];
        if key[0] == NO_KMER {
            stats.no_kmer += 1;
        }
        if prev != Some(key) {
            stats.distinct_keys += 1;
            prev = Some(key);
        }
    }
    Ok(stats)
}

/// One input file while it is compressed: the only one, or one of a pair.
struct Feed {
    /// The options as they hold for this file: k, the kind of reads and what
    /// the names of its members start with are its own.
    o: Opts,
    blocks: Blocks,
    /// The file is one block: its members have no block names.
    one_block: bool,
    /// More than one block: the sequences are sorted over the whole file.
    sorting: Option<Sorting>,
    total: Totals,
    t_read: Duration,
}

impl Feed {
    fn new(o: &Opts, path: &Option<String>, prefix: &'static str) -> Feed {
        let o = Opts { prefix, ..o.clone() };
        let blocks = Blocks::new(open_input(path), o.block);
        Feed { o, blocks, one_block: true, sorting: None, total: Totals::default(), t_read: Duration::ZERO }
    }

    /// The next block, of at most `most` reads.
    fn read(&mut self, most: usize) -> Block {
        let t = Instant::now();
        let block = self.blocks.next(most);
        if block.index == 0 {
            // The k-mer length is chosen once, for the whole file: the keys
            // of all its reads are sorted together.
            // So is what kind of reads they are: single-cell cDNA has a k
            // (-K) and a size of the pieces (-C) of its own, and -k and -c
            // are for all other reads.
            let o = &mut self.o;
            let length = typical_length(&block);
            o.cdna = o.cdna_asked || length.map_or(false, |len| CDNA_LENGTHS.contains(&len) && looks_like_cdna(&block));
            if let Some(len) = length.filter(|_| o.cdna || o.k_auto) {
                o.k = if o.cdna { o.k_cdna } else { auto_k(len) };
                o.k_for = len;
            }
            // An input of one block gives an archive without block names.
            self.one_block = block.last;
        }
        self.t_read += t.elapsed();
        block
    }

    /// The size of the pieces that the contigs of this file are coded in:
    /// set before anything of the file is coded, as the two files of a pair
    /// take turns.
    fn set_piece(&self) {
        basecodec::set_block(if self.o.cdna { self.o.piece_cdna } else { self.o.piece } << 20);
    }

    /// Compress a block of the file into the sink (see `compress_block`).
    fn compress(&mut self, seeds: &[u64], tab: &[u8; 256], known: &adapters::Known, block: &mut Block, sink: &mut Sink, mate_rule: Option<&[u8]>) {
        // Blank lines after the last record can leave an empty last block.
        if block.recs.is_empty() && block.index != 0 {
            return;
        }
        // An input of more than one block: its sequences are sorted over
        // the whole file, with temporary files.
        if block.index == 0 && !self.one_block {
            self.sorting = Some(Sorting::new(&self.o).unwrap_or_else(|e| die(&e.to_string())));
        }
        self.set_piece();
        let done = compress_block(&self.o, seeds, tab, known, block, self.total.blocks, self.one_block, sink, self.sorting.as_mut(), mate_rule, None);
        self.total.add(done.unwrap_or_else(|e| die(&format!("write: {e}"))));
    }

    /// The input has ended: write what the whole-file sort kept, if the
    /// file had more than one block.
    fn finish(&mut self, tab: &[u8; 256], tar: &mut FqzOut) -> io::Result<()> {
        let t = Instant::now();
        if let Some(sorting) = self.sorting.take() {
            self.set_piece();
            sorting.finish(&self.o, tab, tar, &mut self.total)?;
        }
        if self.total.parts == 0 {
            self.total.t_write += t.elapsed();
        }
        Ok(())
    }
}

/// Are the sequences of the two files of a pair stored together, with the
/// pairs whose reads overlap joined (pairs.rs)? Yes, unless one file holds
/// barcodes or UMIs: reads shorter than SHORT_READ (such a read does not
/// lie on its mate), or a file that looks like cDNA of single cells (its
/// mate is the barcode). Found from the first PAIR_SAMPLE pairs, which
/// stay in the inputs.
///
/// The reads of a pair need not overlap for this (the rule was "one pair
/// in ten of the sample overlaps" before): the reads of the two
/// files come from the same molecules, so they merge with each other, and
/// the contigs follow the mates. Measured on pairs that the old rule kept
/// apart: 733,618 pairs of 51 bases, of which 2% overlap, 3.0% smaller;
/// 8 M pairs of a metagenome at 100 bases, 0.4% overlap, 6.0% smaller in
/// 2% more CPU time; both with about twice the memory (the two files are
/// in memory at once, not one after the other).
fn pair_together(one: &mut Feed, two: &mut Feed) -> bool {
    let t = Instant::now();
    let (first, second) = (one.blocks.first_reads(PAIR_SAMPLE), two.blocks.first_reads(PAIR_SAMPLE));
    one.t_read += t.elapsed();
    let pairs = first.recs.len().min(second.recs.len());
    let long = |block: &Block| typical_length(block).map_or(false, |len| len >= SHORT_READ);
    let cdna = |block: &Block| typical_length(block).map_or(false, |len| CDNA_LENGTHS.contains(&len) && looks_like_cdna(block));
    pairs > 0 && long(&first) && long(&second) && !cdna(&first) && !cdna(&second)
}

/// The two files of a pair while their sequences are compressed together.
/// A block is the same pairs of both files. Its sequences, with the pairs
/// that overlap joined, are compressed as those of one file are: merged
/// into contigs in the block, or sorted over the whole input if it has more
/// than one block. The IDs, qualities and third lines of each file are
/// stored in the block as they are for a file whose sequences are sorted
/// elsewhere, in file order, and with them how the joined pairs are cut.
/// The sequence lines of a block, and nothing else of it.
struct Seqs {
    text: Vec<u8>,
    /// Where the line of each read ends in `text`.
    ends: Vec<usize>,
}

impl Seqs {
    fn of(block: &Block) -> Seqs {
        let total = block.recs.iter().map(|r| r.plus_start() - 1 - r.seq_start()).sum();
        let (mut text, mut ends) = (Vec::with_capacity(total), Vec::with_capacity(block.recs.len()));
        for r in &block.recs {
            text.extend_from_slice(r.seq_line(&block.buf));
            ends.push(text.len());
        }
        Seqs { text, ends }
    }

    fn get(&self, i: usize) -> &[u8] {
        &self.text[if i == 0 { 0 } else { self.ends[i - 1] }..self.ends[i]]
    }

    /// Every letter that is not A, C, G or T becomes an A, as nbases::take
    /// leaves the sequence lines of a block.
    fn four_letters(&mut self) {
        self.text.par_chunks_mut(1 << 20).for_each(|chunk| {
            for c in chunk {
                if !matches!(*c, b'A' | b'C' | b'G' | b'T') {
                    *c = b'A';
                }
            }
        });
    }
}

/// What else a block of one file of a pair stored together holds than its
/// sequences, packed, in file order.
fn pack_rest(o: &Opts, block: &Block, ids: IdsAs) -> io::Result<Vec<(String, Vec<u8>)>> {
    let order: Vec<u32> = (0..block.recs.len() as u32).collect();
    Ok(fqz_members(o.level.unwrap_or(ZSTD_DEFAULT_LEVEL), o.threads, &block.buf, &block.recs, &order, SeqMode::Elsewhere, &[], ids)?.members)
}

/// A block of the first file of a pair stored together, when the same reads
/// of the second file have been read: whole (see Joint::at_once), or what
/// was kept of it.
enum First {
    Whole(Block),
    Kept(Half),
}

/// What the two files of a pair stored together still take in memory when
/// they are compressed at once, in tenths of the block of the first file,
/// which is in memory by then: 5.4 times that block in all was measured at
/// 100 bases, 4.6 at 301, 4.1 at 150.
const AT_ONCE_COMPRESS: u64 = 45;
/// The same when they are decoded side by side, in tenths of the bytes of
/// their sequences, which are in memory twice by then: 4.1 to 5.1 times
/// those bytes in all were measured.
const AT_ONCE_DECODE: u64 = 30;
/// Of the memory that is free, so many tenths may be taken by handling the
/// two files of a pair at once.
const AT_ONCE_OF_FREE: u64 = 8;

/// Are the two files of a pair handled at once, which is faster, and not
/// one after the other, which takes less memory? What is small is
/// decided by the size of the files and the memory that is free. The size
/// is that of what was read, so it is known for a pipe and for gzip too.
/// The free memory is measured, and taken as ASSUMED_FREE at the least:
/// less what is in memory already, `held`.
/// `bytes * tenths / 10`: the memory that handling them at once still takes.
fn fits_at_once(bytes: usize, tenths: u64, held: usize) -> bool {
    let free = memory_available().unwrap_or(0).max(ASSUMED_FREE.saturating_sub(held as u64));
    match std::env::var("FQZIP_AT_ONCE").ok().as_deref() {
        // For the tests: both ways on small files.
        Some("0") => false,
        Some("1") => true,
        _ => (bytes as u64).saturating_mul(tenths) <= free.saturating_mul(AT_ONCE_OF_FREE),
    }
}

/// What stays of a block of the first file of a pair stored together while
/// the same reads of the second file are read.
struct Half {
    seqs: Seqs,
    /// See Joint::plain.
    plain: bool,
    /// The letters taken out of the sequence lines, if `plain`.
    ns: Option<nbases::Taken>,
    /// The IDs, to make those of the second file from; not with -i.
    ids: Option<MateIds>,
    /// What else the block holds, packed.
    members: Vec<(String, Vec<u8>)>,
    index: usize,
    last: bool,
}

struct Joint {
    /// The options as they hold for the sequences: k and the kind of reads
    /// are those of the first file.
    o: Opts,
    one_block: bool,
    sorting: Option<Sorting>,
    total: Totals,
    /// Sequences compressed so far, and the pairs they are of.
    sequences: u64,
    pairs: u64,
    /// Pairs stored as one sequence, and those of them where read 2 differs
    /// from the sequence in one or two bases.
    joined: u64,
    differ: u64,
    /// The adapter seeds to cut at: those found in the first block.
    adapters: Option<Vec<u32>>,
    /// Blocks where the IDs of the second file are made from those of the
    /// first, and the IDs that differ from what is made.
    ids_follow: usize,
    ids_differ: u64,
}

impl Joint {
    fn new(one: &Feed) -> Joint {
        Joint {
            o: Opts { prefix: PAIR_PREFIX, ..one.o.clone() },
            one_block: one.one_block,
            sorting: None,
            total: Totals::default(),
            sequences: 0,
            pairs: 0,
            joined: 0,
            differ: 0,
            adapters: None,
            ids_follow: 0,
            ids_differ: 0,
        }
    }

    fn set_piece(&self) {
        basecodec::set_block(if self.o.cdna { self.o.piece_cdna } else { self.o.piece } << 20);
    }

    /// Is no sequence line of the block one that ends in a carriage return,
    /// or too long? Pairs are joined where reads are merged (see
    /// compress_block): in such blocks of both files.
    fn plain(block: &Block) -> bool {
        block.recs.iter().all(|r| r.seq_line(&block.buf).len() == r.seq_end() - r.seq_start() && r.seq_end() - r.seq_start() <= u32::MAX as usize)
    }

    fn pack(&self, block: &Block, ids: IdsAs) -> io::Result<Vec<(String, Vec<u8>)>> {
        pack_rest(&self.o, block, ids)
    }

    /// A block of the first file: keep its sequences and its IDs, pack what
    /// else it holds, and let its text go before the same reads of the
    /// second file are read. The two files are so never in memory together
    /// but for their sequences: measured on 8 M pairs of 100 bases, 6.9 GB
    /// at most where holding both took 10.9 GB. The packing no longer runs
    /// beside the compression of the sequences: 75 s where it was 70 s, in
    /// the same CPU time.
    fn first(&mut self, mut one: Block) -> io::Result<Half> {
        let t = Instant::now();
        let seqs = Seqs::of(&one);
        let plain = Joint::plain(&one);
        // Letters that are not A, C, G or T are taken out of each file
        // before the pairs are joined: a joined pair is made of the four
        // letters. Here for what is stored of them; the kept sequences
        // follow when the second file allows joining too.
        let ns = match plain {
            true => {
                let Block { buf, recs, .. } = &mut one;
                nbases::take(buf, recs.len(), &|i| (recs[i].seq_start()..recs[i].seq_end(), recs[i].qual_start()..recs[i].end()))
            }
            false => None,
        };
        let ids = (!self.o.number_ids).then(|| MateIds::of(&one));
        let members = self.pack(&one, if self.o.number_ids { IdsAs::Numbers } else { IdsAs::Coded })?;
        self.total.t_write += t.elapsed();
        Ok(Half { seqs, plain, ns, ids, members, index: one.index, last: one.last })
    }

    /// Is a block of the first file small enough for the two files to be
    /// compressed at once: both in memory, their IDs and qualities packed
    /// beside the compression of the sequences? That is the faster way
    /// (measured on 8 M pairs of 100 bases: 70 s where one file after the
    /// other takes 76 s)
    /// and takes 5.4 times the block of one file (11.0 GB for 2.05 GB)
    /// where one after the other takes 3.4 times. With 32 GB free, a file
    /// of up to 4.8 GB is small.
    fn at_once(block: &Block) -> bool {
        fits_at_once(block.buf.len(), AT_ONCE_COMPRESS, block.buf.len())
    }

    /// Compress a block: the block of the first file, or what `first` kept
    /// of it, and the same reads of the second file.
    fn compress(&mut self, seeds: &[u64], tab: &[u8; 256], known: &adapters::Known, first: First, mut two: Block, sink: &mut Sink) -> io::Result<()> {
        let t = Instant::now();
        let (index, last, pairs) = match &first {
            First::Kept(half) => (half.index, half.last, half.seqs.ends.len()),
            First::Whole(one) => (one.index, one.last, one.recs.len()),
        };
        if pairs > u32::MAX as usize / 2 {
            die("more than 2 billion pairs in one block is not supported; use a smaller block size (-b)");
        }
        if index == 0 && !self.one_block {
            self.sorting = Some(Sorting::new(&self.o)?);
        }
        self.set_piece();
        let level = self.o.level.unwrap_or(ZSTD_DEFAULT_LEVEL);
        // The IDs of the second file, made from those of the first.
        let made = match &first {
            _ if self.o.number_ids => None,
            First::Kept(half) => half.ids.as_ref().expect("kept without -i").member(0, &two, level)?,
            First::Whole(one) => MateIds::of(one).member(0, &two, level)?,
        };
        self.ids_follow += made.is_some() as usize;
        self.ids_differ += made.as_ref().map_or(0, |&(_, differ)| differ as u64);
        // Pairs are joined where both blocks allow it, and letters that
        // are not A, C, G or T are taken out of each file first: a joined
        // pair is made of the four letters. Without joining they stay.
        let join = Joint::plain(&two)
            && match &first {
                First::Kept(half) => half.plain,
                First::Whole(one) => Joint::plain(one),
            };
        let take = |block: &mut Block| {
            let Block { buf, recs, .. } = block;
            nbases::take(buf, recs.len(), &|i| (recs[i].seq_start()..recs[i].seq_end(), recs[i].qual_start()..recs[i].end()))
        };
        let ns_two = if join { take(&mut two) } else { None };
        let rule = made.as_ref().map(|(member, _)| member.as_slice());
        let (ids_one, ids_two) = match rule {
            _ if self.o.number_ids => (IdsAs::Numbers, IdsAs::Numbers),
            Some(rule) => (IdsAs::Coded, IdsAs::OfMate(rule)),
            None => (IdsAs::Coded, IdsAs::Coded),
        };
        // Either the sequence lines of both files and what else they hold,
        // packed, with the text of the second file gone as that of the
        // first is; or both blocks whole, to be packed later.
        let (ns_one, kept, whole) = match first {
            First::Kept(mut half) => {
                if join {
                    half.seqs.four_letters();
                }
                let other = Seqs::of(&two);
                let members_two = self.pack(&two, ids_two)?;
                drop(two);
                (half.ns.filter(|_| join), Some((half.seqs, other, [half.members, members_two])), None)
            }
            First::Whole(mut one) => (if join { take(&mut one) } else { None }, None, Some((one, two))),
        };
        let ns = [ns_one, ns_two];
        let ns_found: Vec<(u64, u64, u64, bool)> = ns.iter().flatten().map(|ns: &nbases::Taken| (ns.reads, ns.n, ns.other, ns.by_quality)).collect();
        let lines = |i: usize| -> (&[u8], &[u8]) {
            match (&kept, &whole) {
                (Some((one, two, _)), _) => (one.get(i), two.get(i)),
                (_, Some((one, two))) => (one.recs[i].seq_line(&one.buf), two.recs[i].seq_line(&two.buf)),
                _ => unreachable!("one of the two"),
            }
        };
        // Adapters are looked for in the first reads of the files, and the
        // reads are cut there before they are laid on each other.
        let mut found = Vec::new();
        if self.adapters.is_none() {
            if join {
                found = known.detect((0..pairs).flat_map(|i| <[&[u8]; 2]>::from(lines(i))));
            }
            self.adapters = Some(found.iter().map(|f| f.code).collect());
        }
        let adapters = self.adapters.clone().unwrap_or_default();
        let pairs::Joined { text, lens, kinds, member, joined, differ } = pairs::join(pairs, &lines, &adapters, join.then_some(pairs::MIN_OVERLAP), level as i32)?;
        let packed = kept.map(|(_, _, packed)| packed);
        // The sequences as a block of records that have nothing else.
        let mut recs = Vec::with_capacity(lens.len());
        let mut at = 0usize;
        for &len in &lens {
            let end = at + len as usize;
            let seq_end = strip_cr(&text, at, end);
            recs.push(Rec::of(at, at, seq_end, end + 1, end + 1, end + 1));
            at = end + 1;
        }
        drop(lens);
        let mut sequences = Block { buf: text, recs, index, first_read: self.sequences, last };
        let o = &self.o;
        // What else the block holds, of each file, in file order: these
        // members are written after those of the sequences.
        let rest = move |packed: [Vec<(String, Vec<u8>)>; 2]| -> io::Result<Vec<(String, Vec<u8>)>> {
            let mut members = vec![(format!("{FQZ_PAIRS}.raw"), member)];
            for ((file, packed), ns) in packed.into_iter().enumerate().zip(ns) {
                members.extend(packed.into_iter().map(|(name, data)| (format!("{}{name}", MATE_PREFIX[file]), data)));
                if let Some(ns) = &ns {
                    let letters = zstd_to_vec(level, o.threads, false, |out| out.write_all(&ns.stream))?;
                    members.push((format!("{}{FQZ_N_PLACES}.zst", MATE_PREFIX[file]), letters));
                }
            }
            Ok(members)
        };
        let (number, one_block) = (self.total.blocks, self.one_block);
        let mut stats = match (packed, whole) {
            (Some(packed), _) => {
                let mut members = Some(rest(packed)?);
                self.total.t_write += t.elapsed();
                let mut more = || Ok(members.take().expect("asked for once"));
                let bare = Bare { adapters: &adapters, more: &mut more, kinds: &kinds };
                compress_block(o, seeds, tab, known, &mut sequences, number, one_block, sink, self.sorting.as_mut(), None, Some(bare))?
            }
            // Packed while the sequences are compressed. The two blocks
            // stay until that is done: they are small. Freeing each when
            // it was packed saved little and took more CPU time on 12.3 M
            // pairs of 150 bases (18.0 against 19.4 GB; against a build
            // that held both, 5.8% more CPU time with the freeing and
            // 0.7% less without).
            (None, Some((one, two))) => {
                let sorting = self.sorting.as_mut();
                let (one, two) = (&one, &two);
                std::thread::scope(|s| {
                    let others = move || -> io::Result<Vec<(String, Vec<u8>)>> { rest([pack_rest(o, one, ids_one)?, pack_rest(o, two, ids_two)?]) };
                    let mut others = Some(s.spawn(others));
                    let mut more = || others.take().expect("asked for once").join().expect("packing thread panicked");
                    let bare = Bare { adapters: &adapters, more: &mut more, kinds: &kinds };
                    compress_block(o, seeds, tab, known, &mut sequences, number, one_block, sink, sorting, None, Some(bare))
                })?
            }
            (None, None) => unreachable!("one of the two"),
        };
        stats.adapters = found;
        self.sequences += sequences.recs.len() as u64;
        self.pairs += pairs as u64;
        self.joined += joined as u64;
        self.differ += differ as u64;
        self.total.add(stats);
        // The letters taken out, of each file.
        for (reads, n, other, by_quality) in ns_found {
            let total = &mut self.total;
            total.ns = (total.ns.0 + reads, total.ns.1 + n, total.ns.2 + other);
            if n > 0 {
                total.ns_blocks = (total.ns_blocks.0 + by_quality as u64, total.ns_blocks.1 + !by_quality as u64);
            }
        }
        Ok(())
    }

    /// The inputs have ended: write what the whole-file sort kept.
    fn finish(&mut self, tab: &[u8; 256], tar: &mut FqzOut) -> io::Result<()> {
        let t = Instant::now();
        if let Some(sorting) = self.sorting.take() {
            self.set_piece();
            sorting.finish(&self.o, tab, tar, &mut self.total)?;
        }
        if self.total.parts == 0 {
            self.total.t_write += t.elapsed();
        }
        Ok(())
    }
}

fn main() {
    let o = parse_args();
    // Making the output would empty the input, read or not.
    let (first, second) = match &o.pair {
        Some((first, second)) => (Some(first.as_str()), Some(second.as_str())),
        None => (None, None),
    };
    let (inputs, outputs) = match o.decompress {
        true => ([o.input.as_deref().or(Some("/dev/stdin")), None], [first.or(o.output.as_deref()).or(Some("/dev/stdout")), second]),
        false => ([first.or(o.input.as_deref()).or(Some("/dev/stdin")), second], [o.output.as_deref().or(Some("/dev/stdout")), None]),
    };
    for input in inputs.iter().flatten() {
        if outputs.iter().flatten().any(|output| same_file(input, output)) {
            die("input and output are the same file");
        }
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(o.threads)
        .build_global()
        .unwrap_or_else(|e| die(&format!("thread pool: {e}")));
    if o.decompress {
        decompress(&o).unwrap_or_else(|e| die(&e.to_string()));
        return;
    }
    if inputs.iter().flatten().any(|p| p.ends_with(".fqz")) {
        die("the input is a .fqz archive; use -d to decompress it");
    }
    let t0 = Instant::now();
    let seeds: Vec<u64> = (0..o.n as u64).map(seed).collect();
    let tab = base_table();
    let known = adapters::Known::load();
    // Both files of a pair are opened before anything is read: a file that
    // is not there ends the run at once.
    let mut one = match &o.pair {
        Some((first, _)) => Feed::new(&o, &Some(first.clone()), MATE_PREFIX[0]),
        None => Feed::new(&o, &o.input, ""),
    };
    let mut two = o.pair.as_ref().map(|(_, second)| Feed::new(&o, &Some(second.clone()), MATE_PREFIX[1]));
    // Whether the sequences of the two files of a pair are stored together.
    // -b is the limit for each file then too: a block is so many
    // bytes of the first file and the same reads of the second. Without -b
    // the blocks are smaller than those of a file alone, since the
    // sequences of both files are in memory at once.
    let together = match two.as_mut() {
        Some(two) if !o.apart && !o.cdna_asked => pair_together(&mut one, two),
        _ => false,
    };
    if together {
        for feed in [Some(&mut one), two.as_mut()].into_iter().flatten() {
            feed.blocks.size = o.block_pair;
            feed.o.block = o.block_pair;
        }
    }
    // Bad input in the first block ends the run before any output is made.
    let first = one.read(usize::MAX);
    let mut sink = if o.format == Format::Fqz {
        let raw: Box<dyn Write> = match &o.output {
            Some(p) => {
                let file = File::create(p).unwrap_or_else(|e| die(&format!("{p}: {e}")));
                made_output(p);
                Box::new(file)
            }
            None => Box::new(io::stdout().lock()),
        };
        let buffered: Box<dyn Write> = Box::new(BufWriter::with_capacity(1 << 20, raw));
        let mut tar = FqzOut { tar: tar::Builder::new(buffered), names: Vec::new() };
        append_member(&mut tar, FQZ_MAGIC, FQZ_MAGIC_TEXT).unwrap_or_else(|e| die(&format!("write: {e}")));
        Sink::Fqz(tar)
    } else {
        Sink::Text(TextOut::new(&o))
    };
    // Of the second file of a pair: the blocks whose IDs follow from those
    // of the first file, and whether the file has ended.
    let (mut ids_follow, mut ids_differ, mut two_ended) = (0usize, 0u64, false);
    let unequal = |more: bool| -> ! {
        let (first, second) = o.pair.as_ref().expect("a pair is being read");
        die(&format!("{second} holds {} reads than {first}: the two files of a pair hold the same reads, in the same order", if more { "more" } else { "fewer" }))
    };
    let mut next = Some(first);
    let mut joint = together.then(|| Joint::new(&one));
    if let (Some(joint), Some(two)) = (joint.as_mut(), two.as_mut()) {
        while let Some(block) = next.take() {
            let (reads, last) = (block.recs.len(), block.last);
            // Blank lines after the last record can leave an empty last block.
            // A small block stays whole; of a large one only what is kept,
            // and its text goes before the second file is read.
            let first = (reads > 0 || block.index == 0).then(|| match Joint::at_once(&block) {
                true => First::Whole(block),
                false => First::Kept(joint.first(block).unwrap_or_else(|e| die(&format!("write: {e}")))),
            });
            // The same reads of the second file, however many bytes they
            // take: the two reads of a pair are looked at together.
            let t = Instant::now();
            let mut mate = two.blocks.next(reads.max(1));
            while mate.recs.len() < reads && !mate.last {
                let more = two.blocks.next(reads - mate.recs.len());
                let shift = mate.buf.len();
                mate.buf.extend_from_slice(&more.buf);
                mate.recs.extend(more.recs.iter().map(|r| Rec { start: r.start + shift, ..*r }));
                mate.last = more.last;
            }
            one.t_read += t.elapsed();
            if mate.recs.len() != reads {
                unequal(mate.recs.len() > reads);
            }
            if last && !mate.last && !two.blocks.next(1).recs.is_empty() {
                unequal(true);
            }
            two_ended = last;
            if let Some(first) = first {
                joint.compress(&seeds, &tab, &known, first, mate, &mut sink).unwrap_or_else(|e| die(&format!("write: {e}")));
            }
            if !last {
                next = Some(one.read(usize::MAX));
            }
        }
    }
    while let Some(mut block) = next.take() {
        one.compress(&seeds, &tab, &known, &mut block, &mut sink, None);
        let last = block.last;
        match two.as_mut() {
            // One block in memory at a time.
            None => drop(block),
            Some(two) => {
                // The second file is read in step with the first: a block
                // of it holds reads of one block of the first file, all of
                // them unless they take more than the block size. Of the
                // first file the IDs stay until then, and no more: the two
                // blocks are not in memory together.
                let mut ids = (!o.number_ids).then(|| MateIds::of(&block));
                let reads = block.recs.len();
                drop(block);
                let mut from = 0;
                // A first file without reads: the second has none either.
                while from < reads || two.blocks.index == 0 {
                    let mut block = two.read((reads - from).max(1));
                    // The members of a file of one block are written at
                    // once, those of a file of several when it has ended.
                    // So the second file is one block only if the first
                    // is: else it would stand before the first in the
                    // archive, which the reader refuses. (The first file
                    // can be of several blocks with all its reads in the
                    // first: blank lines after them reach past the block.)
                    if block.index == 0 && !one.one_block {
                        two.one_block = false;
                    }
                    if block.recs.len() > reads - from {
                        unequal(true);
                    }
                    let made = match ids.as_ref().map(|ids| ids.member(from, &block, o.level.unwrap_or(ZSTD_DEFAULT_LEVEL))) {
                        Some(Ok(made)) => made,
                        Some(Err(e)) => die(&format!("cannot store the IDs of {}: {e}", two.o.input.as_deref().unwrap_or("-2"))),
                        None => None,
                    };
                    let rule = made.as_ref().map(|(member, _)| member);
                    ids_follow += rule.is_some() as usize;
                    ids_differ += made.as_ref().map_or(0, |&(_, differ)| differ as u64);
                    // The IDs go when the last of their reads are in,
                    // before those are compressed.
                    if from + block.recs.len() >= reads {
                        ids = None;
                    }
                    two.compress(&seeds, &tab, &known, &mut block, &mut sink, rule.map(|member| member.as_slice()));
                    from += block.recs.len();
                    two_ended = block.last;
                    if two_ended && from < reads {
                        unequal(false);
                    }
                }
            }
        }
        if !last {
            next = Some(one.read(usize::MAX));
        }
    }
    if let Some(two) = two.as_mut().filter(|_| !two_ended) {
        if !two.read(1).recs.is_empty() {
            unequal(true);
        }
    }
    let finished = match sink {
        Sink::Fqz(mut tar) => (|| {
            let (mut blocks, mut reads) = (0, 0);
            for feed in [Some(&mut one), two.as_mut()].into_iter().flatten() {
                feed.finish(&tab, &mut tar)?;
                blocks += feed.total.blocks as u64;
                reads += feed.total.reads;
            }
            if let Some(joint) = joint.as_mut() {
                // The blocks are of both files, and so are the reads.
                joint.finish(&tab, &mut tar)?;
                blocks = joint.total.blocks as u64;
                reads = 2 * joint.pairs;
            }
            let mut end = vec![BLOCKS_END_VERSION];
            push_varint(&mut end, blocks);
            push_varint(&mut end, reads);
            for (name, sum) in &tar.names {
                end.extend_from_slice(format!("{name}\t{sum:08x}\n").as_bytes());
            }
            // And of the end member itself, so that a byte changed in a
            // name or in a checksum is not taken for a damaged member.
            let own = crc32fast::hash(&end);
            end.extend_from_slice(format!("{own:08x}\n").as_bytes());
            append_member(&mut tar, FQZ_BLOCKS_END, &end)?;
            tar.tar.into_inner()?.flush()
        })(),
        Sink::Text(mut out) => (|| {
            let t = Instant::now();
            if let Some(sorting) = one.sorting.take() {
                sorting.finish_text(out.writer()?)?;
            }
            out.finish()?;
            one.total.t_write += t.elapsed();
            Ok(())
        })(),
    };
    finished.unwrap_or_else(|e| die(&format!("write: {e}")));
    // How the IDs of the second file are stored: in `follow` of `blocks`
    // blocks they are made from those of the first, but for `odd` of them.
    let ids_stored = |follow: usize, odd: u64, blocks: usize| -> String {
        let differ = format!("{odd} of them differ{} from what is made", if odd == 1 { "s" } else { "" });
        match follow {
            _ if o.number_ids => "the IDs are not stored (-i)".to_string(),
            0 => "the IDs of -2 do not follow from those of -1 and are stored too".to_string(),
            n if n == blocks && odd == 0 => "the IDs of -2 follow from those of -1 and are not stored".to_string(),
            n if n == blocks => format!("the IDs of -2 are made from those of -1; {differ}, and what differs is stored"),
            n => format!("the IDs of -2 are made from those of -1 in {n} of {blocks} blocks ({differ}, and what differs is stored) and are stored as they are in the others"),
        }
    };
    match (&o.pair, &two) {
        (Some((first, second)), Some(_)) if joint.is_some() => {
            let joint = joint.as_ref().expect("checked");
            eprintln!("fqzip: -1 {first} and -2 {second}: the sequences of the two files are stored together");
            eprintln!(
                "fqzip: {} of {} pairs are stored as one sequence: their reads overlap by {} bases or more ({} of them with one or two bases of read 2 that differ)",
                joint.joined,
                joint.pairs,
                pairs::MIN_OVERLAP,
                joint.differ
            );
            joint.total.report(&joint.o, one.t_read, t0.elapsed());
            eprintln!("fqzip: pair: {} reads in each file; {}", joint.pairs, ids_stored(joint.ids_follow, joint.ids_differ, joint.total.blocks));
        }
        (Some((first, second)), Some(two)) => {
            eprintln!("fqzip: -1 {first}:");
            one.total.report(&one.o, one.t_read, t0.elapsed());
            eprintln!("fqzip: -2 {second}:");
            two.total.report(&two.o, two.t_read, t0.elapsed());
            eprintln!("fqzip: pair: {} reads in each file; {}", one.total.reads, ids_stored(ids_follow, ids_differ, two.total.blocks));
        }
        _ => one.total.report(&one.o, one.t_read, t0.elapsed()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_order_by_mates_round_trips() {
        // Pairs 0 to 5: pair 1 and pair 4 are joined, the others are two
        // sequences each. The numbers: 0 1 | 2 | 3 4 | 5 6 | 7 | 8 9.
        use pairs::{FIRST as F, JOINED as J, SECOND as S};
        let kinds = [F, S, J, F, S, F, S, J, F, S];
        // The last two are alone and get nothing stored.
        let order = [4u32, 3, 2, 9, 0, 7, 8, 1, 5, 6];
        let (numbers, tokens) = mate_order(&order, 2, &kinds);
        // 3 is the mate of 4, one before it, and one below it; 8 is the mate
        // of 9, three before it; 1 is that of 0.
        assert_eq!(numbers, [4, 2, 9, 0, 7]);
        assert_eq!(tokens, [0, 2 + 1, 0, 0, 0, 0, 6 + 1, 6]);
        let planes = mate_order_planes(&order_to_planes(&numbers), &tokens).unwrap();
        assert_eq!(planes, order_to_planes(&order[..8]));
        let position = planes_to_positions(&planes, 10).unwrap();
        assert_eq!(position, [4, 7, 2, 1, 0, 8, 9, 5, 6, 3]);
        // Without mates near: every number is written.
        let (numbers, tokens) = mate_order(&[0, 2, 4, 6, 8, 1, 3, 5, 7, 9], 0, &[J; 10]);
        assert_eq!((numbers.len(), tokens), (10, vec![0; 10]));
        // A mate too far back has its number written.
        let n = 2 * MATE_FAR as u32 + 2;
        let far: Vec<u32> = (0..n).step_by(2).chain((1..n).step_by(2)).collect();
        let kinds: Vec<u8> = (0..n).map(|x| if x % 2 == 0 { F } else { S }).collect();
        let (numbers, tokens) = mate_order(&far, 0, &kinds);
        assert_eq!(numbers.len(), n as usize);
        assert_eq!(mate_order_planes(&order_to_planes(&numbers), &tokens).unwrap(), order_to_planes(&far));
        // Two nearer (MATE_FAR - 1 before): the distance.
        let near: Vec<u32> = (0..n - 4).step_by(2).chain((1..n - 4).step_by(2)).collect();
        let (numbers, tokens) = mate_order(&near, 0, &kinds[..near.len()]);
        assert_eq!(numbers.len(), near.len() / 2);
        assert_eq!(mate_order_planes(&order_to_planes(&numbers), &tokens).unwrap(), order_to_planes(&near));
        // Damage is an error: a mate before the first sequence, a distance of
        // nothing, a number too few or too many, a number below 0, planes cut.
        let planes = order_to_planes(&[4, 2, 9, 0, 7]);
        for tokens in [&[2u8, 0, 0, 0, 0, 0][..], &[0, 1, 0, 0, 0, 0], &[0, 0, 0, 0, 0, 0], &[0, 0, 0, 0], &[0, 0, 0, 0, 3, 0], &[0, 0, 0, 0, 0, 0x80]] {
            assert!(mate_order_planes(&planes, tokens).is_err(), "{tokens:?}");
        }
        assert!(mate_order_planes(&planes[..19], &[0, 0, 0, 0, 0]).is_err());
        // What cannot be an order is found when the places are made.
        let twice = mate_order_planes(&order_to_planes(&[4, 4]), &[0, 2, 0]).unwrap();
        assert!(planes_to_positions(&twice, 10).is_err());
    }

    /// The rule found for a pair of IDs, checked on the pair and on a second
    /// pair of other lengths, written as a member, read back and applied.
    fn rule_for(first: &[&str], second: &[&str]) -> Option<MateRule> {
        let rule = MateRule::candidates(first[0].as_bytes(), second[0].as_bytes())
            .into_iter()
            .find(|rule| first.iter().zip(second).all(|(a, b)| rule.holds(a.as_bytes(), b.as_bytes())))?;
        assert_eq!(MateRule::from_member(&rule.to_member(first.len())).unwrap(), (rule, first.len(), None));
        let ids: Vec<u8> = first.iter().flat_map(|id| id.bytes().chain([b'\n'])).collect();
        let want: Vec<u8> = second.iter().flat_map(|id| id.bytes().chain([b'\n'])).collect();
        assert_eq!(rule.make(ids, 0, first.len(), None).unwrap(), want);
        Some(rule)
    }

    #[test]
    fn mate_rules() {
        assert_eq!(rule_for(&["a:1:22", "a:1:333"], &["a:1:22", "a:1:333"]), Some(MateRule::Same));
        assert_eq!(rule_for(&["r.7 x:1:22/1", "r.88 x:1:333/1"], &["r.7 x:1:22/2", "r.88 x:1:333/2"]), Some(MateRule::FromEnd(1, b'2')));
        // The index is of one length: counted from the end.
        assert_eq!(rule_for(&["m:1:9 1:N:0:ACGT", "m:1:10 1:N:0:TTTT"], &["m:1:9 2:N:0:ACGT", "m:1:10 2:N:0:TTTT"]), Some(MateRule::FromEnd(10, b'2')));
        // Of several lengths: counted from the last space.
        assert_eq!(rule_for(&["m:1:9 1:N:0:ACGT", "m:1:10 1:N:0:T"], &["m:1:9 2:N:0:ACGT", "m:1:10 2:N:0:T"]), Some(MateRule::AfterLastSpace(0, b'2')));
        // Before the first space, with text of several lengths after it.
        assert_eq!(rule_for(&["run.7.1 5 length=9", "run.88.1 66 length=10"], &["run.7.2 5 length=9", "run.88.2 66 length=10"]), Some(MateRule::BeforeFirstSpace(1, b'2')));
        assert_eq!(rule_for(&["x_F", "yy_F"], &["x_R", "yy_R"]), Some(MateRule::FromEnd(1, b'R')));
        // Two bytes differ, the lengths differ, or the rule of the first pair does not hold for the second.
        assert_eq!(rule_for(&["a/1 1"], &["a/2 2"]), None);
        assert_eq!(rule_for(&["a/1"], &["a/12"]), None);
        assert_eq!(rule_for(&["a/1", "b/1"], &["a/2", "b/3"]), None);
        assert_eq!(rule_for(&["a/1", "b/1"], &["a/1", "b/2"]), None);
    }

    #[test]
    fn mate_rule_members() {
        // An unknown version, an unknown kind, a place that is none, bytes after the rule.
        // After the version, the number of reads (5 here), then the rule.
        assert_eq!(MateRule::FromEnd(1, b'2').to_member(5), [1, 5, 1, 1, b'2']);
        assert_eq!(MateRule::Same.to_member(300), [1, 0xAC, 2, 0]);
        // An unknown version, an unknown kind, a place that is none, bytes after the rule or too few.
        for bad in [&[2u8, 5, 0][..], &[1, 5, 9, 1, b'2'], &[1, 5, 1, 0, b'2'], &[1, 5, 3, 0, b'2'], &[1, 5, 0, 0], &[1, 5, 1, 1], &[1, 5, 1, 1, b'\n'], &[1, 5], &[1], &[]] {
            assert!(MateRule::from_member(bad).is_err(), "{bad:?}");
        }
        // A place that an ID of the first file does not have.
        assert!(MateRule::FromEnd(3, b'2').make(b"abc\nab\n".to_vec(), 0, 2, None).is_err());
        assert!(MateRule::AfterLastSpace(0, b'2').make(b"abc\n".to_vec(), 0, 1, None).is_err());
        // The IDs of the reads of the block, and no others: an ID outside
        // them need not have the place.
        assert_eq!(MateRule::FromEnd(2, b'2').make(b"x\ny1.\nz1.\nw\n".to_vec(), 1, 2, None).unwrap(), b"y2.\nz2.\n");
        assert_eq!(MateRule::Same.make(b"x\ny\nz\n".to_vec(), 2, 1, None).unwrap(), b"z\n");
        assert_eq!(MateRule::Same.make(b"x\ny\n".to_vec(), 0, 2, None).unwrap(), b"x\ny\n");
        // More reads than the first file has IDs for.
        assert!(MateRule::Same.make(b"x\ny\n".to_vec(), 1, 2, None).is_err());
        assert!(MateRule::Same.make(b"x\ny\n".to_vec(), 5, 1, None).is_err());
    }

    /// The IDs of the second file made from those of the first through
    /// the member, as the two programs do it: the member, the number of
    /// reads that differ, and the IDs that come back.
    fn through_member(first: &[&str], second: &[&str]) -> Option<(Vec<u8>, usize, Vec<u8>)> {
        let fastq = |ids: &[&str]| ids.iter().flat_map(|id| format!("@{id}\nA\n+\nI\n").into_bytes()).collect::<Vec<u8>>();
        let block = |ids: &[&str]| {
            let buf = fastq(ids);
            let (recs, _, blanks) = parse_fastq(&buf, true, 0, usize::MAX);
            assert!(!blanks, "an ID that ends with a space: the input would not have it");
            Block { buf, recs, index: 0, first_read: 0, last: true }
        };
        let (first, block) = (block(first), block(second));
        let (member, differ) = MateIds::of(&first).member(0, &block, 3).unwrap()?;
        let (rule, reads, diff) = MateRule::from_member(&member).unwrap();
        assert_eq!((reads, diff.as_ref().map_or(0, |d| d.at.len())), (second.len(), differ));
        let ids: Vec<u8> = first.recs.iter().flat_map(|r| r.id(&first.buf)[1..].iter().copied().chain([b'\n'])).collect();
        Some((member, differ, rule.make(ids, 0, reads, diff.as_ref()).unwrap()))
    }

    #[test]
    fn mate_differences() {
        let lines = |ids: &[&str]| ids.iter().flat_map(|id| id.bytes().chain([b'\n'])).collect::<Vec<u8>>();
        let back = |first: &[&str], second: &[&str]| {
            let (member, differ, made) = through_member(first, second).expect("made from the first file");
            assert_eq!(made, lines(second), "{first:?} {second:?}");
            (member, differ)
        };
        // Every ID follows: the rule alone, as before.
        assert_eq!(back(&["a/1", "bb/1"], &["a/2", "bb/2"]), (vec![1, 2, 1, 1, b'2'], 0));
        // One odd ID among those that follow, also as the first read, the
        // last one, longer, shorter, empty, and without the place of the rule.
        let first = ["m:1:9 1:N:0:ACGT", "m:1:10 1:N:0:ACGT", "m:1:11 1:N:0:ACGT", "m:1:12 1:N:0:ACGT", "m:1:13 1:N:0:ACGT"];
        let follows = ["m:1:9 2:N:0:ACGT", "m:1:10 2:N:0:ACGT", "m:1:11 2:N:0:ACGT", "m:1:12 2:N:0:ACGT", "m:1:13 2:N:0:ACGT"];
        for at in 0..first.len() {
            for odd in ["m:1:10 2:N:0:ACGTT", "m:1:1 2:N:0:ACGT", "x", "", "m:1:10 2:Y:0:ACGT", "m:1:10 1:N:0:ACGT", "m:1:102:N:0:ACGT", "  ."] {
                let mut second = follows;
                second[at] = odd;
                let differ = back(&first, &second).1;
                assert_eq!(differ, (odd != follows[at]) as usize, "{at} {odd:?}");
            }
        }
        // The byte of the rule after the first of two spaces, or before the
        // last, with an ending of several lengths: every ID follows.
        assert_eq!(back(&["m:9 1:N:0:AC len=5", "m:10 1:N:0:A len=100"], &["m:9 2:N:0:AC len=5", "m:10 2:N:0:A len=100"]), (vec![1, 2, 4, 0, b'2'], 0));
        assert_eq!(back(&["r 5 m:9/1 len=5", "r 66 m:10/1 len=10"], &["r 5 m:9/2 len=5", "r 66 m:10/2 len=10"]), (vec![1, 2, 5, 1, b'2'], 0));
        // The byte of the rule and an ending that differs too: the rule is
        // found, and what is stored is the ending.
        let (member, differ) = back(&["m:9 1:N:0:AC length=28", "m:10 1:N:0:A length=28"], &["m:9 2:N:0:AC length=91", "m:10 2:N:0:A length=101"]);
        assert_eq!((&member[..5], differ), (&[1, 2, 4, 0, b'2'][..], 2));
        // All differ in the same way, in more than one byte.
        let first = ["r.1 x:9 length=28", "r.2 x:10 length=28", "r.3 x:11 length=28"];
        assert_eq!(back(&first, &["r.1 x:9 length=91", "r.2 x:10 length=91", "r.3 x:11 length=91"]).1, 3);
        assert_eq!(back(&first, &["r.1 x:9 length=91", "r.2 x:10 length=101", "r.3 x:11 length=5"]).1, 3);
        // The rule is not among those made from read 0, but is found in
        // the first reads and then holds for every read: nothing differs,
        // and no list is stored (an empty one was, which the reader refuses).
        assert_eq!(back(&["a 1", "b 1 x"], &["a 2", "b 2 x"]).1, 0);
        assert_eq!(back(&["r0/2", "r1/1"], &["r0/2", "r1/2"]).1, 0);
        // An ID of the first file without the place, where the second follows the others.
        assert_eq!(back(&["a/1", "", "c/1"], &["a/2", "", "c/2"]).1, 1);
        // IDs that have nothing in common are not made from the first file.
        assert!(through_member(&["abcdefgh", "ijklmnop"], &["qrstuvwx", "yzABCDEF"]).is_none());
        // What differs, as numbers.
        assert_eq!(MateDiff::of(&MateRule::Same, b"abcdef", b"abXYef"), (2, 2, 2..4));
        assert_eq!(MateDiff::of(&MateRule::Same, b"aaa", b"aaaa"), (3, 0, 3..4));
        assert_eq!(MateDiff::of(&MateRule::Same, b"aaaa", b"aaa"), (3, 0, 3..3));
        assert_eq!(MateDiff::of(&MateRule::FromEnd(1, b'2'), b"ab/1", b"xb/2"), (0, 3, 0..1));
        assert_eq!(MateDiff::of(&MateRule::Same, b"", b"abc"), (0, 0, 0..3));
        // The member of the differences, and damaged. Of the bytes right
        // at the start and at the end, the list that changes less is stored.
        let mut diff = MateDiff::default();
        diff.push(1, 9, 2, 3, b"xy");
        diff.push(4, 5, 0, 3, b"");
        diff.push(5, 7, 1, 3, b"z");
        let packed = diff.pack(3).unwrap();
        let back = MateDiff::unpack(&packed, 6).unwrap();
        assert_eq!((&back.at, &back.tail, &back.cut, &back.mid, &back.mids), (&diff.at, &diff.tail, &diff.cut, &diff.mid, &diff.mids));
        assert!(back.head.is_empty());
        assert_eq!((back.edges(0, 9), back.edges(1, 5), back.edges(2, 7), back.edges(0, 6)), (Some((2, 3)), Some((0, 3)), Some((1, 3)), None));
        assert!(MateDiff::unpack(&packed, 5).is_err());
        assert!(MateDiff::unpack(&packed[..packed.len() - 1], 6).is_err());
        assert!(MateDiff::unpack(b"not zstd", 6).is_err());
        let mut newline = MateDiff::default();
        newline.push(0, 0, 0, 0, b"a\nb");
        assert!(MateDiff::unpack(&newline.pack(3).unwrap(), 5).is_err());
        // Differences that do not fit the ID of the first file.
        let mut long = MateDiff::default();
        long.push(0, 9, 2, 2, b"");
        assert!(MateRule::Same.make(b"abc\n".to_vec(), 0, 1, Some(&long)).is_err());
    }

    #[test]
    fn blocks_of_so_many_reads() {
        let text = b"@a\nAC\n+\nII\n@b\nG\n+\nI\n@c\nTT\n+\nII\n\n\n";
        let path = std::env::temp_dir().join(format!("fqzip-test-{}.fastq", process::id()));
        std::fs::write(&path, text).unwrap();
        let mut blocks = Blocks::new(open_input(&Some(path.to_string_lossy().into_owned())), 1 << 20);
        let block = blocks.next(2);
        assert_eq!((block.recs.len(), block.last, block.first_read), (2, false, 0));
        // The blank lines after the last read do not make another block.
        let block = blocks.next(1);
        assert_eq!((block.recs.len(), block.last, block.first_read), (1, true, 2));
        assert_eq!(block.recs[0].id(&block.buf), b"@c");
        let _ = std::fs::remove_file(&path);
    }
}
