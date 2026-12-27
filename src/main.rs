// This code was written by Claude (Anthropic). The project was directed by Daniel Nicorici.
// The compression method was designed by Daniel Nicorici.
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
//! An input larger than the block size (-b; 8 GB, or 16 GB on a machine with
//! 30 GB of memory free) is read in blocks of whole records, so that memory
//! use follows the block size and not the file size. For an archive the reads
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
//!   mismatch.zst  only if some read lies on a contig although one or two
//!              of its bases differ from it (a read with a sequencing error
//!              stays on its contig; three or more differences close the
//!              contig, and so does one in an overlap of less than 17 bases
//!              or two in one of less than 21):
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
//! Every archive ends with the member blocks.raw: a version byte (2), the
//! number of blocks (1 for an input of one block) and the number of reads
//! (both as varints), then the names of all the other members, each
//! followed by a newline. So a cut-off archive is noticed, and one that a
//! member was taken out of: the streams that a block does not need are left
//! out, so a missing one says nothing by itself. The members must be the
//! ones named, each once, in any order. An archive without this member is
//! refused, and so is the version (1) without the names.
//! A member's extension names its outer codec (.zst: zstd; .raw: none).
//! Archives of earlier versions of the program are not read.

use std::env;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::time::{Duration, Instant};

use flate2::read::MultiGzDecoder;
use gzp::deflate::Gzip;
use gzp::par::compress::{ParCompress, ParCompressBuilder};
use gzp::{Compression, ZWriter};
use rayon::iter::{IndexedParallelIterator, ParallelIterator};
use rayon::slice::{ParallelSlice, ParallelSliceMut};

mod adapters;
mod basecodec;
mod contigs;
mod idcodec;
mod nbases;
mod qualcodec;
mod seqcodec;
mod sorting;

const USAGE: &str = "\
fqzip - compress FASTQ files

A .fqz archive holds the IDs, sequences and qualities of a FASTQ file; -d
turns the archive back into the original file, byte for byte.

usage: fqzip [options] -o out.fqz [in.fastq | in.fastq.gz | -]    compress
       fqzip -d [options] [in.fqz | -] > out.fastq                decompress
       fqzip [options] [in.fastq | in.fastq.gz | -] > out.fastq   reorder only

Without an input file, or with -, the input is read from stdin; without -o,
or with -o -, the output goes to stdout. Input and output must be different
files. So fqzip works in a pipeline:
       zcat in.fastq.gz | fqzip -f fqz > out.fqz
       fqzip -d < in.fqz | next_tool
Gzip-compressed input is recognised by its content, also on stdin.

options:
  -o FILE  write output here instead of stdout. The name picks the format:
             *.fqz  fqzip archive (smallest; keeps the read order). The
                    file starts with the bytes \"fqzip\"
             *.gz   gzip-compressed FASTQ
             other  plain FASTQ
  -f FMT   output format, whatever the name: fqz, gz or fastq. Needed to
           write an archive or gzip to stdout
  -d       decompress: turn a .fqz back into the original FASTQ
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
  -1       for fqz: faster (by a tenth to a third) and with less memory (up
           to 0.7 times the block size less); the archive is larger, most
           of all for short reads (2% to 5% for reads of 62 bases); the
           decompressed file is the same
  -2       for fqz: the opposite of -1. This is the default; the option is
           kept for command lines that have it
  -i       lossy: replace every read ID by the read's number in the input
           file, counted from 0 and written with the digits 0-9A-Za-z
           (@0, @1, ... @9, @A, ... @z, @10, ...); third lines become a bare +
  -b SIZE  block size, e.g. 500M or 16G (default 8G, or 16G if the machine
           has 30G of memory free). An input larger than this is read in
           blocks of this size, one after another, so that memory use stays
           at about 2 to 2.5 times the block size (1 to 1.6 times when the
           archive is decompressed later). The block size hardly changes
           the size of the archive.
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
  -t INT   threads (default: all cores)
  -h       show this help (also --help)
  -v       show the version of fqzip (also --version)

In an archive, -k, -n, -R and -1 have no effect on reads shorter than 35
bases.

Input must be 4-line FASTQ, single-end. One block (-b) is held in memory at a
time. Without -o, or with a name that does not end in .fqz, the output is
FASTQ text with the reads in another order; it does not keep the original
read order. A .fqz does: decompressing it gives back the original file, byte
for byte (with -i: the original file but for the IDs and third lines).

Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>
";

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
    /// Merge reads of both strands into the same contigs: in a .fqz, unless
    /// -R says otherwise.
    both_strands: bool,
    /// Merge the contigs again, in further rounds (.fqz only; the default
    /// there, -1 turns it off).
    two_rounds: bool,
    /// Replace the read IDs by numbers (lossy).
    number_ids: bool,
    /// Bytes of FASTQ text handled at a time.
    block: usize,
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
const DEFAULT_BLOCK: usize = 8 << 30;
/// The block size used instead when no -b is given and at least
/// `LARGE_BLOCK_NEEDS` bytes of memory are free.
const LARGE_BLOCK: usize = 16 << 30;
const LARGE_BLOCK_NEEDS: u64 = 30 << 30;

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

/// The output file of this run, from the moment it is made.
static OUTPUT_MADE: std::sync::Mutex<Option<String>> = std::sync::Mutex::new(None);

/// Note that the run has made (or emptied) the output file `path`.
fn made_output(path: &str) {
    *OUTPUT_MADE.lock().unwrap_or_else(|e| e.into_inner()) = Some(path.to_string());
}

/// End the run with an error. The output file, if the run has made it, is
/// removed: a run that failed leaves no file that looks like a result.
fn die(msg: &str) -> ! {
    eprintln!("fqzip: {msg}");
    if let Some(path) = OUTPUT_MADE.lock().unwrap_or_else(|e| e.into_inner()).take() {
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
        both_strands: false,
        two_rounds: false,
        number_ids: false,
        block: DEFAULT_BLOCK,
        piece: basecodec::BLOCK >> 20,
        piece_cdna: basecodec::CDNA_BLOCK >> 20,
        tmp: None,
        input: None,
        output: None,
        format: Format::Fastq,
    };
    let mut format = None;
    let args: Vec<String> = env::args().skip(1).collect();
    let mut i = 0;
    let mut block_given = false;
    // -c or -C, whichever came last.
    let mut piece_given = None;
    // -r (both strands, the default in an archive) and -R (one strand).
    let (mut both_given, mut one_strand) = (false, false);
    // -2 (further rounds, the default in an archive) and -1 (one round).
    let (mut more_given, mut one_round) = (false, false);
    /// More threads than this are not started, whatever -t says.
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
            "-r" => both_given = true,
            "-R" => one_strand = true,
            "-2" => more_given = true,
            "-1" => one_round = true,
            "-i" => o.number_ids = true,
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
            "-t" => {
                i += 1;
                o.threads = num(&args, i, "-t").max(1);
                if o.threads > MAX_THREADS {
                    die(&format!("-t must be at most {MAX_THREADS}"));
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
            "-" => o.input = None,
            s if s.starts_with('-') => die(&format!("unknown option {s}\n\n{USAGE}")),
            s => {
                if o.input.is_some() {
                    die("only one input file is supported");
                }
                o.input = Some(s.to_string());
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
    o.format = format.unwrap_or(match o.output.as_deref() {
        Some(p) if p.ends_with(".fqz") => Format::Fqz,
        Some(p) if p.ends_with(".gz") => Format::Gzip,
        _ => Format::Fastq,
    });
    if o.decompress && o.format == Format::Fqz {
        die("-d writes FASTQ; give -o a name that does not end in .fqz, or -f fastq or -f gz");
    }
    if o.format != Format::Fastq && o.output.is_none() && io::stdout().is_terminal() {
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
    if more_given && one_round {
        die("-1 and -2 exclude each other");
    }
    if (more_given || one_round) && !fqz_out {
        die(if one_round { "-1 only applies when writing a .fqz archive" } else { "-2 only applies when writing a .fqz archive" });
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
    if !block_given && memory_available().map_or(false, |free| free >= LARGE_BLOCK_NEEDS) {
        o.block = LARGE_BLOCK;
    }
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
    let whole = io::Cursor::new(start).chain(raw);
    if gzip {
        // Multi: a gzip file may be several gzip streams one after another.
        let reader = Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, whole)));
        Input { reader, name, left: None, crlf: None }
    } else {
        Input { reader: Box::new(whole), name, left: size, crlf: None }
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

    /// The next block. Dies if the input is not FASTQ.
    fn next(&mut self) -> Block {
        let mut buf = std::mem::take(&mut self.pending);
        let mut size = self.size;
        loop {
            // One byte more than a block tells a last block that is exactly
            // full from a block with more to come.
            if !self.ended && buf.len() <= size {
                let want = size + 1 - buf.len();
                self.ended = !self.input.fill(&mut buf, want);
            }
            let last = self.ended && buf.len() <= size;
            let (recs, used) = parse_fastq(&buf[..buf.len().min(size)], last, self.reads);
            if !last && recs.is_empty() {
                // Not one whole record yet: it is longer than the block.
                size = size.saturating_mul(2);
                continue;
            }
            if !last {
                self.pending = buf[used..].to_vec();
                buf.truncate(used);
            }
            let block = Block { buf, recs, index: self.index, first_read: self.reads, last };
            self.index += 1;
            self.reads += block.recs.len() as u64;
            return block;
        }
    }
}

/// One FASTQ record as byte offsets into the buffer of its block.
/// `end` is the offset just past the quality line, without its newline.
#[derive(Clone, Copy)]
struct Rec {
    start: usize,
    seq_start: usize,
    seq_end: usize,
    plus_start: usize,
    qual_start: usize,
    end: usize,
}

impl Rec {
    // The four lines of the record, without their newlines. A '\r' at the
    // end of a line stays part of the line (a file whose first line ends
    // with CR LF has lost them before it comes here: `Input::drop_cr`).
    fn id<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.start..self.seq_start - 1]
    }
    fn seq_line<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.seq_start..self.plus_start - 1]
    }
    fn plus<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.plus_start..self.qual_start - 1]
    }
    fn qual<'a>(&self, buf: &'a [u8]) -> &'a [u8] {
        &buf[self.qual_start..self.end]
    }
}

/// Offset of the next '\n' at or after `from`, or the buffer length.
#[inline]
fn line_end(buf: &[u8], from: usize) -> usize {
    match buf[from..].iter().position(|&c| c == b'\n') {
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
/// for error messages.
fn parse_fastq(buf: &[u8], at_end: bool, reads_before: u64) -> (Vec<Rec>, usize) {
    let mut recs = Vec::new();
    let mut p = 0;
    let n = buf.len();
    while p < n {
        let bad = |what: &str| -> ! { die(&format!("record {}: {what}", reads_before + recs.len() as u64 + 1)) };
        // What to do when `buf` ends inside a record.
        macro_rules! cut_off {
            () => {{
                if at_end {
                    bad("file ends inside a record");
                }
                return (recs, p);
            }};
        }
        // Allow blank lines only at the very end of the file.
        if buf[p] == b'\n' || buf[p] == b'\r' {
            if buf[p..].iter().all(|&c| c == b'\n' || c == b'\r') {
                if at_end {
                    break;
                }
                // Whether this is the end shows in the next block.
                return (recs, p);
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
            return (recs, p);
        }
        let seq_end = strip_cr(buf, s2, e2);
        if seq_end - s2 != strip_cr(buf, s4, e4) - s4 {
            bad("sequence and quality lengths differ");
        }
        recs.push(Rec { start: p, seq_start: s2, seq_end, plus_start: s3, qual_start: s4, end: e4 });
        p = e4 + 1;
    }
    (recs, n)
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

/// A gzip writer that compresses blocks on `threads` threads (gzp library).
/// The output is an ordinary gzip stream and does not depend on `threads`.
fn par_gzip<W: Write + Send + 'static>(writer: W, level: u32, threads: usize) -> io::Result<ParCompress<Gzip>> {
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
    path: &'a Option<String>,
    gzip: bool,
    level: u32,
    threads: usize,
    open: Option<OpenOut>,
}

enum OpenOut {
    Plain(BufWriter<Box<dyn Write + Send>>),
    Gzip(ParCompress<Gzip>),
}

impl<'a> TextOut<'a> {
    fn new(o: &'a Opts) -> TextOut<'a> {
        let level = o.level.unwrap_or(GZIP_DEFAULT_LEVEL);
        TextOut { path: &o.output, gzip: o.format == Format::Gzip, level, threads: o.threads, open: None }
    }

    fn writer(&mut self) -> io::Result<&mut dyn Write> {
        if self.open.is_none() {
            let raw: Box<dyn Write + Send> = match self.path {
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
/// Where the letters of the block's reads were that are not A, C, G or T,
/// and which: they are stored as A (nbases.rs). In the order of the file.
const FQZ_N_PLACES: &str = "letters";
/// Sequences merged into contigs, one contig per line as text, coded by
/// following earlier places on either strand and,
/// where there is none, by two mixed contexts (basecodec.rs).
const FQZ_CONTIG_MIX: &str = "contigmx";
/// Last member of every archive: a version byte, the number of blocks (1 if
/// the members have no block names) and the number of reads.
const FQZ_BLOCKS_END: &str = "blocks.raw";
const BLOCKS_END_VERSION: u8 = 2;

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
/// the directory of the output file, else the current directory.
fn temp_dir(o: &Opts) -> PathBuf {
    let from_env = || env::var_os("TMPDIR").filter(|dir| !dir.is_empty()).map(PathBuf::from);
    let by_output = || {
        let parent = Path::new(o.output.as_deref()?).parent()?;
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

/// The archive members of one block, and what the contig merging did.
struct Packed {
    members: Vec<(String, Vec<u8>)>,
    /// Reads merged onto a contig and bases stored; none if the sequences
    /// were not merged here.
    contigs: Option<(usize, usize)>,
    /// Reads that were cut at an adapter, and the bases cut off.
    tails: (usize, usize),
    /// Reads that lie on a contig with one or two bases that differ.
    mismatches: usize,
}

/// Pack the records of a block as the members of a .fqz archive: IDs in the
/// original order, the other streams in the given order, plus that order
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
    number_ids: bool,
) -> io::Result<Packed> {
    let pack = |long_range: bool, body: &mut dyn FnMut(&mut dyn Write) -> io::Result<()>| {
        zstd_to_vec(level, threads, long_range, |out| body(out))
    };
    let mut members = if number_ids {
        // The IDs and third lines are dropped; -d makes numbers.
        vec![(format!("{FQZ_NAME_NUMBERS}.raw"), vec![NAME_NUMBERS_VERSION])]
    } else {
        Vec::new()
    };
    let (names, rest) = std::thread::scope(|s| -> io::Result<_> {
        if number_ids {
            return Ok((None, write_fqz_streams(&pack, buf, recs, order, seqs, heads, false)?));
        }
        // Every ID starts with '@' (the parser checked), so it is not stored.
        let names = s.spawn(|| idcodec::encode_of(recs, |r| &r.id(buf)[1..], level as i32));
        let rest = write_fqz_streams(&pack, buf, recs, order, seqs, heads, true)?;
        let names = names.join().expect("ID coding thread panicked");
        Ok((Some(pack(false, &mut |out| out.write_all(&names))?), rest))
    })?;
    members.extend(names.map(|names| (format!("{FQZ_NAME_TOKENS}.zst"), names)));
    members.extend(rest.members);
    Ok(Packed { members, ..rest })
}

/// Add one member to the archive.
/// The archive that is being written, and the names of its members so far:
/// the end member lists them.
struct FqzOut {
    tar: tar::Builder<Box<dyn Write>>,
    names: Vec<String>,
}

fn append_member(out: &mut FqzOut, name: &str, data: &[u8]) -> io::Result<()> {
    if name != FQZ_BLOCKS_END {
        out.names.push(name.to_string());
    }
    let tar = &mut out.tar;
    let mut header = tar::Header::new_gnu();
    header.set_size(data.len() as u64);
    header.set_mode(0o644);
    header.set_mtime(0); // same input gives the same archive, byte for byte
    tar.append_data(&mut header, name, data)
}

type Pack<'a> = dyn Fn(bool, &mut dyn FnMut(&mut dyn Write) -> io::Result<()>) -> io::Result<Vec<u8>> + Sync + 'a;

/// Unless -1 is given: at most this many rounds of merging after the first one, and a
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
    /// Reads that lie on a contig with one or two bases that differ.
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
    let (next, new, lone) = contigs::lone_last(merged, &|j| rank(prev.as_ref().map_or(j, |prev| prev[j] as usize)), &|j| tail_len(prev.as_ref().map_or(j, |prev| prev[j] as usize)));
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

/// The compressed streams of a .fqz other than the IDs. `third_lines`: store
/// the third lines if some of them are more than a "+".
fn write_fqz_streams(
    pack: &Pack,
    buf: &[u8],
    recs: &[Rec],
    order: &[u32],
    seqs: SeqMode,
    heads: &[u32],
    third_lines: bool,
) -> io::Result<Packed> {
    let zst = |stream: &str| format!("{stream}.zst");
    let no_cr = recs.iter().all(|r| r.seq_line(buf).len() == r.seq_end - r.seq_start);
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
                members.push((zst(FQZ_ORDER), pack(false, &mut |out| out.write_all(&order_to_planes(sorted)))?));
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
                let reads: Vec<&[u8]> = ordered().map(|r| &buf[r.seq_start..r.seq_end]).collect();
                if let Some(coded) = seqcodec::encode(&reads) {
                    members.push((format!("{FQZ_SEQ_MODEL}.raw"), coded));
                    modelled = true;
                }
            }
            if !have_contigs && !modelled && !matches!(seqs, SeqMode::Elsewhere) {
                members.push((zst(FQZ_SEQ), pack(true, &mut |out| write_lines(out, ordered().map(|r| r.seq_line(buf))))?));
            }
            if recs.iter().all(|r| r.qual(buf).len() == r.seq_line(buf).len()) {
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
        heads.get(i as usize).map_or(r.seq_end, |&head| r.seq_start + head as usize)
    };
    let reads: Vec<&[u8]> = order.iter().map(|&i| &buf[recs[i as usize].seq_start..head_end(i)]).collect();
    let cut: Vec<&[u8]> = if heads.is_empty() {
        Vec::new()
    } else {
        order.iter().map(|&i| &buf[head_end(i)..recs[i as usize].seq_end]).collect()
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

/// Turn a .fqz archive back into FASTQ text, block after block.
fn decompress(o: &Opts) -> io::Result<()> {
    let mut out = TextOut::new(o);
    match decompress_to(o, &mut out) {
        Ok(()) => out.finish(),
        Err(e) => {
            // Blocks before a damaged one may be written already.
            out.discard();
            Err(e)
        }
    }
}

fn decompress_to(o: &Opts, out: &mut TextOut) -> io::Result<()> {
    let t0 = Instant::now();
    let input: Box<dyn Read> = match &o.input {
        Some(p) => Box::new(File::open(p).map_err(|e| io::Error::new(e.kind(), format!("{p}: {e}")))?),
        None => Box::new(io::stdin().lock()),
    };
    // The members of the block being read, named without the block prefix.
    let mut packed: Vec<(String, Vec<u8>)> = Vec::new();
    // Block number of those members; Some(None): the archive has no blocks.
    let mut current: Option<Option<usize>> = None;
    // The sequences, if they were sorted over the whole file.
    let mut sorted: Option<Sorted> = None;
    // What blocks.raw says: number of blocks and of reads, and the names of
    // the other members.
    let mut end: Option<(u64, u64, Vec<String>)> = None;
    // The names of the members that are there.
    let mut seen: Vec<String> = Vec::new();
    // The archive has a member, whatever it is.
    let mut any = false;
    let mut reads = 0u64;
    let mut times = (Duration::ZERO, Duration::ZERO);
    let misplaced = |name: &str| corrupt(&format!("{name} is not where it belongs: the sorted parts come before the blocks"));
    let mut archive = tar::Archive::new(BufReader::with_capacity(1 << 20, input));
    for entry in archive.entries().map_err(|e| corrupt(&e.to_string()))? {
        let mut entry = entry.map_err(|e| corrupt(&e.to_string()))?;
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
            seen.push(name.to_string());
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
            // Then the names, each followed by a newline.
            let names = numbers.and_then(|(blocks, (reads, rest))| {
                let rest = std::str::from_utf8(rest).ok()?;
                let listed: Vec<String> = match rest.strip_suffix('\n') {
                    Some(lines) => lines.split('\n').map(str::to_string).collect(),
                    None if rest.is_empty() => Vec::new(),
                    None => return None,
                };
                listed.iter().all(|name| !name.is_empty()).then_some((blocks, reads, listed))
            });
            match names {
                Some(numbers) => end = Some(numbers),
                None => return Err(corrupt(&format!("{name} is damaged"))),
            }
            continue;
        }
        let numbered = |dir: &str, letter: char, prefix: fn(usize) -> String| {
            let number = dir.strip_prefix(letter).and_then(|digits| digits.parse::<usize>().ok());
            number.filter(|&number| prefix(number) == name[..dir.len() + 1])
        };
        let (block, member) = match name.split_once('/') {
            Some((dir, member)) => match (numbered(dir, 'a', part_prefix), numbered(dir, 'b', block_prefix)) {
                (Some(part), _) => {
                    // The sorted parts come before the blocks.
                    if current.is_some() {
                        return Err(misplaced(name));
                    }
                    let sorted = sorted.get_or_insert_with(|| Sorted::new(o));
                    sorted.member(part, member, data).map_err(|e| corrupt(&format!("{name}: {e}")))?;
                    continue;
                }
                (None, Some(block)) => (Some(block), member),
                (None, None) => return Err(corrupt(&format!("unknown member {name} (made by a newer fqzip?)"))),
            },
            None => (None, name),
        };
        match (current, block) {
            (None, None) | (None, Some(0)) => current = Some(block),
            (Some(now), _) if now == block => {}
            (Some(Some(now)), Some(next)) if next == now + 1 => {
                finish_block(&mut packed, sorted.as_mut(), &mut reads, &mut times, out)?;
                current = Some(block);
            }
            _ => return Err(corrupt(&format!("{name} is not where it belongs: the blocks are out of order"))),
        }
        packed.push((member.to_string(), data));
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
    if let Some((_, _, listed)) = &mut end {
        listed.sort_unstable();
        seen.sort_unstable();
        if let Some(name) = listed.iter().zip(&seen).find(|(a, b)| a != b).map(|(a, b)| a.min(b)).or(listed.get(seen.len())).or(seen.get(listed.len())) {
            let (has, wants) = (seen.iter().filter(|x| *x == name).count(), listed.iter().filter(|x| *x == name).count());
            let what = if has < wants { "is missing" } else if wants == 0 { "is not one of the members that the last member names" } else { "is there more than once" };
            return Err(corrupt(&format!("the archive does not hold the members that its last member names: {name} {what}")));
        }
    }
    // Every archive starts with it; one that was put together without it is
    // not of this format version.
    if any && !seen.iter().any(|name| name == FQZ_MAGIC) {
        return Err(corrupt("the archive has no fqzip member"));
    }
    // With no member at all this reports the missing streams.
    finish_block(&mut packed, sorted.as_mut(), &mut reads, &mut times, out)?;
    match (current, end) {
        (None | Some(None), Some((1, total, _))) if total == reads => {}
        (Some(Some(last)), Some((blocks, total, _))) if blocks == last as u64 + 1 && total == reads => {}
        _ => return Err(corrupt("the archive does not hold the blocks and reads that its last member counts")),
    }
    if let Some(sorted) = sorted.as_mut() {
        if !sorted.at_end()? {
            return Err(corrupt("the sorted parts hold sequences that no block takes"));
        }
    }
    // Before the summary, so that it is not printed if this fails.
    out.writer()?.flush()?;
    if sorting::written() > 0 {
        eprintln!("fqzip: temporary files: {} bytes in {}", sorting::written(), temp_dir(o).display());
    }
    eprintln!(
        "fqzip: reads={}  unpack {:.2}s  write {:.2}s  total {:.2}s",
        reads,
        times.0.as_secs_f64(),
        times.1.as_secs_f64(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

/// Decode a block whose members were read, and write its records.
/// `reads`: the number of reads before it, which this adds to. A block that
/// says so takes its sequences from the sorted parts.
fn finish_block(
    packed: &mut Vec<(String, Vec<u8>)>,
    sorted: Option<&mut Sorted>,
    reads: &mut u64,
    times: &mut (Duration, Duration),
    out: &mut TextOut,
) -> io::Result<()> {
    let mut packed = std::mem::take(packed);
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
        let sorted = sorted.ok_or_else(|| corrupt("the sequences of a block are in sorted parts, which the archive does not have"))?;
        // As if the block had them, one per line.
        packed.push((format!("{FQZ_SEQ}.raw"), sorted.sequences(*reads, want)?));
    }
    let (n, unpack, write) = decompress_block(packed, *reads, out)?;
    *reads += n as u64;
    times.0 += unpack;
    times.1 += write;
    Ok(())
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
fn decompress_block(packed: Vec<(String, Vec<u8>)>, first_read: u64, out: &mut TextOut) -> io::Result<(usize, Duration, Duration)> {
    let t0 = Instant::now();
    // The qualities need the lengths of the reads and no more, and those the
    // layout has: so they are decoded while the contigs are, not after.
    let find = |stream: &str| packed.iter().find(|(name, _)| name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem) == stream);
    let early = find(FQZ_SEQ_LAYOUT).zip(find(FQZ_QUAL_MODEL));
    // Decompress the streams in parallel, one thread each.
    let (streams, early_qual): (Vec<(String, io::Result<Vec<u8>>)>, _) = std::thread::scope(|s| {
        let early = early.map(|((layout, layout_data), (qual, qual_data))| {
            s.spawn(move || -> io::Result<(Vec<usize>, Vec<u8>)> {
                let lens = contigs::read_lengths(&unpack_member(layout, layout_data)?)?;
                let quals = qualcodec::decode(&unpack_member(qual, qual_data)?, &lens)?;
                Ok((lens, quals))
            })
        });
        let handles: Vec<_> = packed
            .iter()
            .map(|(name, data)| {
                // The IDs are put together again on this thread too, beside
                // the other streams and not after them.
                let tokens = name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem) == FQZ_NAME_TOKENS;
                let h = s.spawn(move || match unpack_member(name, data) {
                    Ok(data) if tokens => idcodec::decode(&data),
                    unpacked => unpacked,
                });
                (name.clone(), h)
            })
            .collect();
        let streams = handles.into_iter().map(|(name, h)| (name, h.join().expect("decompression thread panicked"))).collect();
        (streams, early.map(|h| h.join().expect("decompression thread panicked")))
    });
    let mut ids = None;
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
    let mut n_places = None;
    let mut numbered = false;
    for (name, data) in streams {
        let data = data.map_err(|e| corrupt(&format!("{name}: {e}")))?;
        let stream = name.rsplit_once('.').map_or(name.as_str(), |(stem, _)| stem);
        let is_lines =
            ![FQZ_ORDER, FQZ_ORDER_UP, FQZ_NAME_TOKENS, FQZ_NAME_NUMBERS, FQZ_QUAL_JOINED, FQZ_QUAL_MODEL, FQZ_SEQ_LAYOUT, FQZ_TAIL_MODEL]
                .contains(&stream)
                && ![FQZ_SEQ_MODEL, FQZ_MISMATCH, FQZ_CONTIG_MIX, FQZ_N_PLACES].contains(&stream);
        if is_lines && !data.is_empty() && data.last() != Some(&b'\n') {
            return Err(corrupt(&format!("{name} does not end with a newline")));
        }
        match stream {
            // Decoded where it was unpacked.
            FQZ_NAME_TOKENS => ids = Some(data),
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
    if [qual.is_some(), qual_joined.is_some(), qual_model.is_some()].iter().filter(|&&x| x).count() > 1 {
        return Err(corrupt("the qualities are stored more than once"));
    }
    if let Some(coded) = qual_model {
        let lens: Vec<usize> = seq.iter().map(|s| s.len()).collect();
        qual_joined = Some(match early_qual {
            // Decoded already, for these lengths.
            Some(Ok((early_lens, quals))) if early_lens == lens => quals,
            _ => qualcodec::decode(&coded, &lens).map_err(|e| corrupt(&e.to_string()))?,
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
    // Stored position of each original read; none means IDs are stored in the
    // same order as the other streams.
    let position = order.as_deref().map(|planes| planes_to_positions(planes, reads)).transpose()?;
    // A line made here (a number as ID, a "+") ends like its sequence line.
    let cr = |j: usize| numbered && seq[j].last() == Some(&b'\r');
    let ids: Vec<u8> = match ids {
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
    /// Reads that lie on a contig with one or two bases that differ.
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
    /// Reads that lie on a contig with one or two bases that differ.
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
                eprintln!("fqzip: {} of the merged reads differ from their contig in one or two bases", self.mismatches);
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
        let groups = Groups { same_group: &same_group, offset: &offset, flip: &flip, again };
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
        let prefix = part_prefix(part);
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

/// Reorder the reads of one block and send them to the sink: as the members
/// of block number `number` of the archive (named as a block unless the input
/// is `one_block`), or as text.
/// With `sorting`, the input has more than one block and is sorted over the
/// whole file. For an archive the sequences are given to that sort, and what
/// else the block holds is kept for later, in file order; for text the
/// records are.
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
) -> io::Result<BlockStats> {
    let (buf, recs) = (&block.buf, &block.recs);
    let n = o.n;
    // Per read: n minimum hashes, then one tie-break word.
    let w = n + 1;
    let archive = matches!(sink, Sink::Fqz(_));
    // A block of short reads keeps its order in an archive (see SHORT_READ).
    let short = archive && !recs.is_empty() && recs.iter().all(|r| r.seq_end - r.seq_start < SHORT_READ);
    // Reads are merged into contigs in an archive, in a block that is not one
    // of short reads and has no sequence line that ends in a carriage return.
    let plain = |r: &Rec| r.seq_line(buf).len() == r.seq_end - r.seq_start && r.seq_end - r.seq_start <= u32::MAX as usize;
    let merging = archive && !short && recs.iter().all(plain);
    // Where reads are merged, a letter that is not A, C, G or T (an N most
    // of all) is stored as an A, and where those were is stored apart. First
    // of all: the adapters are looked for, and the k-mers hashed, in reads
    // of four letters. (The block is not written as text after this.)
    let ns = match merging {
        true => nbases::take(&mut block.buf, recs.len(), &|i| (recs[i].seq_start..recs[i].seq_end, recs[i].qual_start..recs[i].end)),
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
        Some(seeds) => seeds,
        None => {
            found = known.detect(recs.iter().map(|r| &buf[r.seq_start..r.seq_end]));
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
                    let mut seq = &buf[r.seq_start..r.seq_end];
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
                        let seq = &buf[r.seq_start..r.seq_end];
                        let head = heads.get(i).copied().unwrap_or(seq.len() as u32);
                        run.put(&keys[i * w..(i + 1) * w], block.first_read + i as u64, head, seq)?;
                    }
                    sorting.runs.add(run)?;
                    SeqMode::Elsewhere
                };
                // Everything else stays in file order.
                let file_order: Vec<u32> = (0..recs.len() as u32).collect();
                let mut packed = fqz_members(level, o.threads, buf, recs, &file_order, seqs, &[], o.number_ids)?;
                if let Some(ns) = &ns {
                    packed.members.push((format!("{FQZ_N_PLACES}.zst"), zstd_to_vec(level, o.threads, false, |out| out.write_all(&ns.stream))?));
                }
                if matches!(seqs, SeqMode::Elsewhere) {
                    // After the IDs, where the sequences would be.
                    let mut marker = vec![SORTED_VERSION];
                    push_varint(&mut marker, recs.len() as u64);
                    packed.members.insert(1, (format!("{FQZ_SORTED}.raw"), marker));
                }
                let prefix = block_prefix(number);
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
                let groups = Groups { same_group: &same_group, offset: &offset, flip: &flip, again };
                let seqs = if short { SeqMode::InOrder } else { SeqMode::Merge(&groups) };
                let mut packed = fqz_members(level, o.threads, buf, recs, &order, seqs, &heads, o.number_ids)?;
                if let Some(ns) = &ns {
                    packed.members.push((format!("{FQZ_N_PLACES}.zst"), zstd_to_vec(level, o.threads, false, |out| out.write_all(&ns.stream))?));
                }
                let prefix = if one_block { String::new() } else { block_prefix(number) };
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
                    out.write_all(&buf[r.start..r.end])?;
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

fn main() {
    let mut o = parse_args();
    // Making the output would empty the input, read or not.
    if same_file(o.input.as_deref().unwrap_or("/dev/stdin"), o.output.as_deref().unwrap_or("/dev/stdout")) {
        die("input and output are the same file");
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(o.threads)
        .build_global()
        .unwrap_or_else(|e| die(&format!("thread pool: {e}")));
    if o.decompress {
        decompress(&o).unwrap_or_else(|e| die(&e.to_string()));
        return;
    }
    if o.input.as_deref().map_or(false, |p| p.ends_with(".fqz")) {
        die("the input is a .fqz archive; use -d to decompress it");
    }
    let t0 = Instant::now();
    let seeds: Vec<u64> = (0..o.n as u64).map(seed).collect();
    let tab = base_table();
    let known = adapters::Known::load();
    let mut blocks = Blocks::new(open_input(&o.input), o.block);
    // Bad input in the first block ends the run before any output is made.
    let first = blocks.next();
    // The k-mer length is chosen once, for the whole file: the keys of all
    // its reads are sorted together.
    // So is what kind of reads they are: single-cell cDNA has a k (-K) and
    // a size of the pieces (-C) of its own, and -k and -c are for all
    // other reads.
    let length = typical_length(&first);
    o.cdna = o.cdna_asked || length.map_or(false, |len| CDNA_LENGTHS.contains(&len) && looks_like_cdna(&first));
    if let Some(len) = length.filter(|_| o.cdna || o.k_auto) {
        o.k = if o.cdna { o.k_cdna } else { auto_k(len) };
        o.k_for = len;
    }
    basecodec::set_block(if o.cdna { o.piece_cdna } else { o.piece } << 20);
    // An input of one block gives an archive without block names.
    let one_block = first.last;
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
    // An input of more than one block, into an archive: its sequences are
    // sorted over the whole file, with temporary files.
    let mut sorting = match one_block {
        true => None,
        false => Some(Sorting::new(&o).unwrap_or_else(|e| die(&e.to_string()))),
    };
    let mut total = Totals::default();
    let mut t_read = t0.elapsed();
    let mut next = Some(first);
    while let Some(mut block) = next.take() {
        // Blank lines after the last record can leave an empty last block.
        if !block.recs.is_empty() || block.index == 0 {
            let done = compress_block(&o, &seeds, &tab, &known, &mut block, total.blocks, one_block, &mut sink, sorting.as_mut());
            total.add(done.unwrap_or_else(|e| die(&format!("write: {e}"))));
        }
        let last = block.last;
        drop(block); // before the next one is read: one block in memory at a time
        if !last {
            let t = Instant::now();
            next = Some(blocks.next());
            t_read += t.elapsed();
        }
    }
    let t = Instant::now();
    let finished = match sink {
        Sink::Fqz(mut tar) => (|| {
            if let Some(sorting) = sorting {
                sorting.finish(&o, &tab, &mut tar, &mut total)?;
            }
            let mut end = vec![BLOCKS_END_VERSION];
            push_varint(&mut end, total.blocks as u64);
            push_varint(&mut end, total.reads);
            for name in &tar.names {
                end.extend_from_slice(name.as_bytes());
                end.push(b'\n');
            }
            append_member(&mut tar, FQZ_BLOCKS_END, &end)?;
            tar.tar.into_inner()?.flush()
        })(),
        Sink::Text(mut out) => (|| {
            if let Some(sorting) = sorting {
                sorting.finish_text(out.writer()?)?;
            }
            out.finish()
        })(),
    };
    finished.unwrap_or_else(|e| die(&format!("write: {e}")));
    if total.parts == 0 {
        total.t_write += t.elapsed();
    }
    total.report(&o, t_read, t0.elapsed());
}
