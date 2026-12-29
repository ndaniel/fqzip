// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! The two reads of a pair that overlap, stored as one sequence.
//!
//! The way of FusionCatcher (`merge-reads.py`;
//! https://github.com/ndaniel/fusioncatcher): read 2 is
//! turned to the strand of read 1 and the two are laid on each other. Here
//! every shift is tried, and the rule for an overlap is that of a read on a
//! contig (contigs.rs): no base may differ in an overlap of up to 16 bases,
//! one in 17 to 20, two in 21 or more; an overlap has at least MIN_OVERLAP
//! bases. Of the shifts that pass, the one with the most bases that agree
//! is taken.
//!
//! Two ways of lying on each other: read 2, turned, starts inside read 1
//! (the fragment is longer than a read), or read 1 starts inside the turned
//! read 2 (the fragment is shorter, and both reads run into the adapter).
//!
//! A pair that is joined gives one sequence where it gave two: the bases of
//! read 1, and of the turned read 2 where read 1 has none. What is needed to
//! cut it into the two reads again is kept in a member of its own:
//!   - which pairs are joined, one bit a pair;
//!   - for a joined pair: which read the sequence starts with; the length of
//!     each read, and how much of it is in the sequence (all of it, or as
//!     much as the sequence is long, which is so for a fragment shorter than
//!     the reads that were cut at the adapter; any other number is written
//!     out); and how far before the end of the sequence the read ends that
//!     does not start it (0, unless it lies inside the other);
//!   - the bases of read 2 that differ from the sequence in the overlap (at
//!     most two), in the form of the mismatches of the contigs;
//!   - what was cut off each read at an adapter before the two were laid on
//!     each other: the reads are joined without it.
//! The lengths are stored because nothing else has them: the qualities are
//! cut by the lengths of the reads, not the other way round.

use crate::contigs::{self, Mismatch};

/// The fewest bases of an overlap (FusionCatcher takes 11 or 13). The
/// size of the archive hardly depends on it: on 12.3 M pairs of
/// 150 bases, 12, 21, 31 and 41 give 461.47, 461.35, 461.22 and 461.35 MB.
pub const MIN_OVERLAP: usize = 12;
use crate::{adapters, seqcodec};
use rayon::prelude::*;
use std::io::{self, Read};

const VERSION: u8 = 1;

/// Pairs handled at a time on one thread.
const PIECE: usize = 1 << 14;

/// The most bases that may differ in an overlap of `n` bases.
#[inline]
fn most(n: usize) -> u32 {
    if n >= contigs::TWO_OVERLAP {
        2
    } else if n >= contigs::ONE_OVERLAP {
        1
    } else {
        0
    }
}

/// The code of a base: 0 to 3 for A, C, G, T, and 4 for any other byte. The
/// complement of a code below 4 is 3 minus it.
const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
};

const COMPLEMENT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    t[b'A' as usize] = b'T';
    t[b'C' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'T' as usize] = b'A';
    t
};

/// Bit 0 of every base of a word.
const LOW: u64 = 0x5555_5555_5555_5555;

/// A read packed for the search: two bits a base, 32 bases a word, the first
/// base in the lowest bits. It ends with a word of zeros, so that 32 bases
/// can be taken from any place of the read.
#[derive(Default)]
struct Packed {
    len: usize,
    bases: Vec<u64>,
    /// The read has a byte that is not A, C, G or T.
    other: bool,
}

impl Packed {
    fn clear(&mut self, len: usize) {
        self.len = len;
        self.other = false;
        self.bases.clear();
        self.bases.resize(len.div_ceil(32) + 1, 0);
    }

    /// The read as it is.
    fn set(&mut self, seq: &[u8]) {
        self.clear(seq.len());
        let mut other = 0u8;
        for (w, chunk) in seq.chunks(32).enumerate() {
            let mut bases = 0u64;
            for (i, &b) in chunk.iter().enumerate() {
                let c = CODE[b as usize];
                other |= c;
                bases |= ((c & 3) as u64) << (2 * i);
            }
            self.bases[w] = bases;
        }
        self.other = other > 3;
    }

    /// The read on the other strand: backwards, every base complemented.
    fn set_turned(&mut self, seq: &[u8]) {
        self.clear(seq.len());
        let mut other = 0u8;
        for (w, chunk) in seq.rchunks(32).enumerate() {
            let mut bases = 0u64;
            for (i, &b) in chunk.iter().rev().enumerate() {
                let c = CODE[b as usize];
                other |= c;
                bases |= ((3 - (c & 3)) as u64) << (2 * i);
            }
            self.bases[w] = bases;
        }
        self.other = other > 3;
    }
}

/// The 32 bases that start at base `pos`.
#[inline(always)]
fn window(words: &[u64], pos: usize) -> u64 {
    let (q, r) = (pos / 32, 2 * (pos % 32));
    if r == 0 {
        words[q]
    } else {
        (words[q] >> r) | (words[q + 1] << (64 - r))
    }
}

/// How many of `n` bases of `x` from base `ix` on differ from the first `n`
/// bases of `y`; None as soon as they are more than `limit`.
#[inline(always)]
fn differing(x: &Packed, ix: usize, y: &Packed, n: usize, limit: u32) -> Option<u32> {
    let mut differ = 0u32;
    let mut done = 0;
    while done < n {
        let take = (n - done).min(32);
        let d = window(&x.bases, ix + done) ^ y.bases[done / 32];
        let mut m = (d | (d >> 1)) & LOW;
        if take < 32 {
            m &= (1u64 << (2 * take)) - 1;
        }
        differ += m.count_ones();
        if differ > limit {
            return None;
        }
        done += take;
    }
    Some(differ)
}

/// The best place of `y` in `x`: the base of `x` that the first base of `y`
/// lies on, and the bases that agree there. None if no shift with an
/// overlap of `min` bases or more passes the rule. A wrong shift is left in
/// its first 32 bases, as a rule.
fn search(x: &Packed, y: &Packed, min: usize) -> Option<(usize, u32)> {
    let mut best: Option<(usize, u32, u32)> = None;
    for ix in 0..x.len {
        let n = y.len.min(x.len - ix);
        // The overlaps only get shorter from here on, and a shift has at
        // most as many bases that agree as its overlap has bases.
        let agree = best.map_or(0, |b| b.1);
        if n < min || (n as u32) < agree {
            break;
        }
        // A shift where fewer bases agree than at the best one cannot win.
        let limit = most(n).min(n as u32 - agree);
        if let Some(differ) = differing(x, ix, y, n, limit) {
            let now = n as u32 - differ;
            if best.map_or(true, |b| now > b.1 || (now == b.1 && differ < b.2)) {
                best = Some((ix, now, differ));
            }
        }
    }
    best.map(|b| (b.0, b.1))
}

/// How the two reads of a pair lie on each other: the base of the sequence
/// made of both that each one starts on. One of them is 0.
#[derive(Clone, Copy, PartialEq, Debug)]
struct Lie {
    one: usize,
    two: usize,
}

/// What a thread keeps between pairs.
struct Finder {
    /// The fewest bases of an overlap.
    min: usize,
    one: Packed,
    two: Packed,
}

impl Finder {
    fn new(min: usize) -> Finder {
        Finder { min: min.max(1), one: Packed::default(), two: Packed::default() }
    }

    /// How `one` and `two`, the two reads of a pair as they are in the
    /// files, overlap; None if they do not by the rule, or if one of them
    /// has a byte that is not A, C, G or T.
    fn find(&mut self, one: &[u8], two: &[u8]) -> Option<Lie> {
        if one.len() < self.min || two.len() < self.min {
            return None;
        }
        self.one.set(one);
        self.two.set_turned(two);
        if self.one.other || self.two.other {
            return None;
        }
        // The turned read 2 in read 1, and read 1 in the turned read 2.
        let inside = search(&self.one, &self.two, self.min);
        let before = search(&self.two, &self.one, self.min);
        match (inside, before) {
            (Some((shift, a)), Some((_, b))) if a >= b => Some(Lie { one: 0, two: shift }),
            (Some((shift, _)), None) => Some(Lie { one: 0, two: shift }),
            (_, Some((shift, _))) => Some(Lie { one: shift, two: 0 }),
            (None, None) => None,
        }
    }
}

/// Where the part of a read ends that comes before an adapter.
#[inline]
fn head(read: &[u8], adapters: &[u32]) -> usize {
    match adapters.is_empty() {
        true => read.len(),
        false => adapters::cut(read, adapters).unwrap_or(read.len()),
    }
}

fn put_varint(out: &mut Vec<u8>, mut x: u64) {
    while x >= 0x80 {
        out.push(x as u8 | 0x80);
        x >>= 7;
    }
    out.push(x as u8);
}

fn take_varint(data: &mut &[u8]) -> Option<u64> {
    let mut x = 0u64;
    for (i, &b) in data.iter().enumerate().take(10) {
        x |= ((b & 0x7f) as u64) << (7 * i);
        if b < 0x80 {
            if i == 9 && b > 1 {
                return None;
            }
            *data = &data[i + 1..];
            return Some(x);
        }
    }
    None
}

/// How much of a read is in the sequence of its pair: all of it; as many
/// bases as the sequence has; or a number that is written out.
const WHOLE_READ: u8 = 0;
const WHOLE_SEQUENCE: u8 = 1;
const WRITTEN: u8 = 2;
/// In the byte of a joined pair: the sequence starts with the turned read 2.
const TWO_FIRST: u8 = 16;

/// The byte for a read of `len` bases of which `head` are in a sequence of
/// `sequence` bases.
fn part(len: usize, head: usize, sequence: usize) -> u8 {
    if head == len {
        WHOLE_READ
    } else if head == sequence {
        WHOLE_SEQUENCE
    } else {
        WRITTEN
    }
}

/// The numbers of the joined pairs, one list for each kind.
#[derive(Default)]
struct Lists {
    /// A byte a pair: how much of read 1 is in the sequence, the same for
    /// read 2 (times 4), and TWO_FIRST.
    kind: Vec<u8>,
    /// The lengths of the two reads, as varints, like what follows.
    one: Vec<u8>,
    two: Vec<u8>,
    /// How far before the end of the sequence the read ends that does not
    /// start it.
    short: Vec<u8>,
    /// The parts of reads that are WRITTEN.
    written: Vec<u8>,
}

/// What a piece of the pairs gives.
#[derive(Default)]
struct Piece<'a> {
    text: Vec<u8>,
    lens: Vec<u32>,
    /// Is the pair joined.
    joined: Vec<bool>,
    lists: Lists,
    /// `read`: the number of the pair among the joined ones of the piece.
    mismatches: Vec<Mismatch>,
    tails: Vec<&'a [u8]>,
}

/// What a sequence of a block of pairs is.
pub const JOINED: u8 = 0;
pub const FIRST: u8 = 1;
pub const SECOND: u8 = 2;

/// The sequences of a block of pairs, with the pairs that overlap joined.
pub struct Joined {
    /// The sequences, each followed by '\n': of a joined pair one, of any
    /// other pair read 1 and then read 2.
    pub text: Vec<u8>,
    /// Their lengths.
    pub lens: Vec<u32>,
    /// What each is: JOINED a joined pair, FIRST read 1 of a pair that is
    /// not joined (read 2, a SECOND, is the next sequence).
    pub kinds: Vec<u8>,
    /// What it takes to cut the joined pairs again: the content of a member.
    pub member: Vec<u8>,
    /// Pairs that are joined, and those of them where read 2 differs from
    /// the sequence in one or two bases.
    pub joined: usize,
    pub differ: usize,
}

/// Join the pairs whose reads overlap. `read(i)`: the two reads of pair i,
/// of `pairs`; no read has a '\n'. The reads are cut where one of `adapters`
/// starts before they are laid on each other. `min`: the fewest bases of an
/// overlap; with None no pair is joined, and the reads may then hold any
/// byte. `level`: of zstd.
pub fn join<'a>(
    pairs: usize,
    read: &(dyn Fn(usize) -> (&'a [u8], &'a [u8]) + Sync),
    adapters: &[u32],
    min: Option<usize>,
    level: i32,
) -> io::Result<Joined> {
    let pieces: Vec<Piece> = (0..pairs.div_ceil(PIECE))
        .into_par_iter()
        .map(|piece| {
            let mut out = Piece::default();
            let mut finder = Finder::new(min.unwrap_or(1));
            let mut differ: Vec<Mismatch> = Vec::new();
            for i in piece * PIECE..pairs.min((piece + 1) * PIECE) {
                let (one, two) = read(i);
                let (h1, h2) = (head(one, adapters), head(two, adapters));
                let lie = if min.is_some() { finder.find(&one[..h1], &two[..h2]) } else { None };
                let start = out.text.len();
                if let Some(lie) = lie {
                    let len = (lie.one + h1).max(lie.two + h2);
                    // The turned read 2, base by base.
                    let turned = |q: usize| COMPLEMENT[two[h2 - 1 - q] as usize];
                    differ.clear();
                    for p in 0..len {
                        let base = if p >= lie.one && p < lie.one + h1 {
                            let base = one[p - lie.one];
                            if p >= lie.two && p < lie.two + h2 && turned(p - lie.two) != base {
                                let at = h2 - 1 - (p - lie.two);
                                differ.push(Mismatch { read: out.lists.kind.len() as u32, at: at as u32, base: two[at] });
                            }
                            base
                        } else {
                            turned(p - lie.two)
                        };
                        out.text.push(base);
                    }
                    if differ.len() <= 2 {
                        out.text.push(b'\n');
                        out.lens.push(len as u32);
                        out.joined.push(true);
                        // From left to right in read 2.
                        out.mismatches.extend(differ.iter().rev());
                        let lists = &mut out.lists;
                        let (part1, part2) = (part(one.len(), h1, len), part(two.len(), h2, len));
                        lists.kind.push(part1 | part2 << 2 | if lie.one > 0 { TWO_FIRST } else { 0 });
                        put_varint(&mut lists.one, one.len() as u64);
                        put_varint(&mut lists.two, two.len() as u64);
                        let end = if lie.one > 0 { lie.one + h1 } else { lie.two + h2 };
                        put_varint(&mut lists.short, (len - end) as u64);
                        for (part, head) in [(part1, h1), (part2, h2)] {
                            if part == WRITTEN {
                                put_varint(&mut lists.written, head as u64);
                            }
                        }
                        out.tails.extend([&one[h1..], &two[h2..]].into_iter().filter(|tail| !tail.is_empty()));
                        continue;
                    }
                    // The search counts as this loop does, so this is not
                    // reached; if it were, the pair is stored as two reads.
                    out.text.truncate(start);
                }
                for read in [one, two] {
                    out.text.extend_from_slice(read);
                    out.text.push(b'\n');
                    out.lens.push(read.len() as u32);
                }
                out.joined.push(false);
            }
            out
        })
        .collect();

    let mut text = Vec::with_capacity(pieces.iter().map(|p| p.text.len()).sum());
    let mut lens = Vec::with_capacity(pieces.iter().map(|p| p.lens.len()).sum());
    let mut kinds = Vec::with_capacity(lens.capacity());
    let mut flags = vec![0u8; pairs.div_ceil(8)];
    let mut lists = Lists::default();
    let mut mismatches: Vec<Mismatch> = Vec::new();
    let mut tails: Vec<&[u8]> = Vec::new();
    let (mut pair, mut joined) = (0usize, 0usize);
    for piece in &pieces {
        text.extend_from_slice(&piece.text);
        lens.extend_from_slice(&piece.lens);
        for &is in &piece.joined {
            flags[pair / 8] |= (is as u8) << (pair % 8);
            pair += 1;
            match is {
                true => kinds.push(JOINED),
                false => kinds.extend([FIRST, SECOND]),
            }
        }
        mismatches.extend(piece.mismatches.iter().map(|m| Mismatch { read: m.read + joined as u32, ..*m }));
        joined += piece.lists.kind.len();
        for (all, own) in [
            (&mut lists.kind, &piece.lists.kind),
            (&mut lists.one, &piece.lists.one),
            (&mut lists.two, &piece.lists.two),
            (&mut lists.short, &piece.lists.short),
            (&mut lists.written, &piece.lists.written),
        ] {
            all.extend_from_slice(own);
        }
        tails.extend_from_slice(&piece.tails);
    }
    let differ = mismatches.iter().zip(std::iter::once(None).chain(mismatches.iter().map(Some))).filter(|&(m, prev)| prev.map_or(true, |p| p.read != m.read)).count();

    // The member: the number of pairs and of joined ones; the bits and the
    // lists, each with its length before it, through zstd; the mismatches,
    // through zstd; the tails, by the coder for short reads if it takes them.
    let mut member = vec![VERSION];
    put_varint(&mut member, pairs as u64);
    put_varint(&mut member, joined as u64);
    let mut body = flags;
    for list in [&lists.kind, &lists.one, &lists.two, &lists.short, &lists.written] {
        put_varint(&mut body, list.len() as u64);
        body.extend_from_slice(list);
    }
    let packed = zstd::bulk::compress(&body, level)?;
    put_varint(&mut member, packed.len() as u64);
    member.extend_from_slice(&packed);
    let packed = match mismatches.is_empty() {
        true => Vec::new(),
        false => zstd::bulk::compress(&contigs::mismatch_stream(&mismatches), level)?,
    };
    put_varint(&mut member, packed.len() as u64);
    member.extend_from_slice(&packed);
    let (kind, packed) = match (tails.is_empty(), seqcodec::encode(&tails)) {
        (true, _) => (TAILS_NONE, Vec::new()),
        (false, Some(coded)) => (TAILS_MODEL, coded),
        (false, None) => {
            let lines: Vec<u8> = tails.iter().flat_map(|tail| tail.iter().copied().chain([b'\n'])).collect();
            (TAILS_ZSTD, zstd::bulk::compress(&lines, level)?)
        }
    };
    member.push(kind);
    put_varint(&mut member, packed.len() as u64);
    member.extend_from_slice(&packed);
    Ok(Joined { text, lens, kinds, member, joined, differ })
}

const TAILS_NONE: u8 = 0;
const TAILS_MODEL: u8 = 1;
const TAILS_ZSTD: u8 = 2;

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("the joined pairs: {msg}"))
}

fn unzstd(packed: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    zstd::stream::read::Decoder::new(packed)?.read_to_end(&mut out).map_err(|_| corrupt("the member is damaged"))?;
    Ok(out)
}

/// What the member holds, read back.
pub struct Pairs {
    pairs: usize,
    /// One bit a pair: joined.
    flags: Vec<u8>,
    /// Per joined pair: see `Lists`.
    kind: Vec<u8>,
    one: Vec<u32>,
    two: Vec<u32>,
    short: Vec<u32>,
    written: Vec<u32>,
    mismatches: Vec<Mismatch>,
    /// The tails, each followed by '\n'.
    tails: Vec<u8>,
}

impl Pairs {
    /// Inverse of the member that `join` makes.
    pub fn read(member: &[u8]) -> io::Result<Pairs> {
        let cut = || corrupt("the member is damaged");
        let mut data = match member.split_first() {
            Some((&VERSION, rest)) => rest,
            _ => return Err(corrupt("unknown format version (made by a newer fqzip?)")),
        };
        let pairs = take_varint(&mut data).and_then(|n| usize::try_from(n).ok()).filter(|&n| n <= u32::MAX as usize / 2).ok_or_else(cut)?;
        let joined = take_varint(&mut data).and_then(|n| usize::try_from(n).ok()).filter(|&n| n <= pairs).ok_or_else(cut)?;
        let section = |data: &mut &[u8]| -> io::Result<Vec<u8>> {
            let len = take_varint(data).and_then(|n| usize::try_from(n).ok()).filter(|&n| n <= data.len()).ok_or_else(cut)?;
            let (packed, rest) = data.split_at(len);
            *data = rest;
            Ok(packed.to_vec())
        };
        let body = unzstd(&section(&mut data)?)?;
        let mismatches = section(&mut data)?;
        let (&tails_kind, mut rest) = data.split_first().ok_or_else(cut)?;
        let tails = section(&mut rest)?;
        if !rest.is_empty() {
            return Err(cut());
        }
        if body.len() < pairs.div_ceil(8) {
            return Err(cut());
        }
        let (flags, mut body) = body.split_at(pairs.div_ceil(8));
        let set: usize = flags.iter().map(|b| b.count_ones() as usize).sum();
        if set != joined || (pairs % 8 != 0 && flags[pairs / 8] >> (pairs % 8) != 0) {
            return Err(cut());
        }
        let list = |body: &mut &[u8]| -> io::Result<Vec<u8>> {
            let len = take_varint(body).and_then(|n| usize::try_from(n).ok()).filter(|&n| n <= body.len()).ok_or_else(cut)?;
            let (list, rest) = body.split_at(len);
            *body = rest;
            Ok(list.to_vec())
        };
        let numbers = |list: Vec<u8>, count: usize| -> io::Result<Vec<u32>> {
            let mut data = list.as_slice();
            let mut numbers = Vec::with_capacity(count);
            while !data.is_empty() {
                numbers.push(take_varint(&mut data).and_then(|n| u32::try_from(n).ok()).ok_or_else(cut)?);
            }
            if numbers.len() != count {
                return Err(cut());
            }
            Ok(numbers)
        };
        let kind = list(&mut body)?;
        if kind.len() != joined || kind.iter().any(|&k| k & 3 > WRITTEN || k >> 2 & 3 > WRITTEN || k > TWO_FIRST | 15) {
            return Err(cut());
        }
        let one = numbers(list(&mut body)?, joined)?;
        let two = numbers(list(&mut body)?, joined)?;
        let short = numbers(list(&mut body)?, joined)?;
        let written = numbers(list(&mut body)?, kind.iter().map(|&k| (k & 3 == WRITTEN) as usize + (k >> 2 & 3 == WRITTEN) as usize).sum())?;
        if !body.is_empty() {
            return Err(cut());
        }
        let mismatches = match mismatches.is_empty() {
            true => Vec::new(),
            false => contigs::read_mismatches(&unzstd(&mismatches)?, joined as u64)?,
        };
        let tails = match tails_kind {
            TAILS_NONE if tails.is_empty() => Vec::new(),
            TAILS_MODEL => seqcodec::decode(&tails).map_err(|e| corrupt(&e.to_string()))?,
            TAILS_ZSTD => unzstd(&tails)?,
            _ => return Err(cut()),
        };
        if tails.last().map_or(false, |&c| c != b'\n') {
            return Err(cut());
        }
        Ok(Pairs { pairs, flags: flags.to_vec(), kind, one, two, short, written, mismatches, tails })
    }

    /// The number of pairs, and of sequences that they are stored as.
    pub fn pairs(&self) -> usize {
        self.pairs
    }
    pub fn sequences(&self) -> usize {
        2 * self.pairs - self.kind.len()
    }

    #[inline]
    fn joined(&self, pair: usize) -> bool {
        self.flags[pair / 8] >> (pair % 8) & 1 == 1
    }

    /// The lengths of the reads of the two files, from the lengths of the
    /// sequences (as `split` cuts them); none if the sequences are not the
    /// ones of these pairs.
    pub fn lengths(&self, sequences: &[usize]) -> Option<(Vec<usize>, Vec<usize>)> {
        if sequences.len() != self.sequences() {
            return None;
        }
        let (mut one, mut two) = (Vec::with_capacity(self.pairs), Vec::with_capacity(self.pairs));
        let (mut seq, mut joined) = (0, 0);
        for pair in 0..self.pairs {
            if self.joined(pair) {
                one.push(*self.one.get(joined)? as usize);
                two.push(*self.two.get(joined)? as usize);
                joined += 1;
                seq += 1;
            } else {
                one.push(*sequences.get(seq)?);
                two.push(*sequences.get(seq + 1)?);
                seq += 2;
            }
        }
        Some((one, two))
    }

    /// The reads 1 of the pairs and their reads 2, each read followed by
    /// '\n', from their sequences `lines` (each followed by '\n').
    pub fn split(&self, lines: &[u8]) -> io::Result<(Vec<u8>, Vec<u8>)> {
        let bad = || corrupt("they do not match the sequences");
        if lines.last().map_or(false, |&c| c != b'\n') {
            return Err(bad());
        }
        let seqs: Vec<&[u8]> = lines.split(|&c| c == b'\n').take(self.sequences() + 1).collect();
        // After the last '\n' comes an empty piece.
        if seqs.len() != self.sequences() + 1 || !seqs[self.sequences()].is_empty() || lines.len() != seqs.iter().map(|s| s.len() + 1).sum::<usize>() - 1 {
            return Err(bad());
        }
        let tails: Vec<&[u8]> = match self.tails.is_empty() {
            true => Vec::new(),
            false => self.tails[..self.tails.len() - 1].split(|&c| c == b'\n').collect(),
        };
        // Where each piece starts: its first sequence, joined pair and tail.
        // And, per joined pair, how much of each read is in the sequence.
        let mut starts = Vec::with_capacity(self.pairs / PIECE + 1);
        // The bytes of each piece in the first file and in the second.
        let mut sizes: Vec<(usize, usize)> = Vec::with_capacity(self.pairs / PIECE + 1);
        let mut heads: Vec<(u32, u32)> = Vec::with_capacity(self.kind.len());
        let mut written = self.written.iter();
        let (mut seq, mut joined, mut tail) = (0usize, 0usize, 0usize);
        for pair in 0..self.pairs {
            if pair % PIECE == 0 {
                starts.push((seq, joined, tail));
                sizes.push((0, 0));
            }
            let size = sizes.last_mut().expect("a piece was started");
            if self.joined(pair) {
                size.0 += *self.one.get(joined).ok_or_else(bad)? as usize + 1;
                size.1 += *self.two.get(joined).ok_or_else(bad)? as usize + 1;
                let mut head = |part: u8, len: u32| -> io::Result<u32> {
                    let head = match part {
                        WHOLE_READ => len,
                        WHOLE_SEQUENCE => seqs[seq].len() as u32,
                        _ => *written.next().ok_or_else(bad)?,
                    };
                    tail += (head < len) as usize;
                    Some(head).filter(|&head| head <= len).ok_or_else(bad)
                };
                let kind = self.kind[joined];
                heads.push((head(kind & 3, self.one[joined])?, head(kind >> 2 & 3, self.two[joined])?));
                joined += 1;
                seq += 1;
            } else {
                size.0 += seqs.get(seq).ok_or_else(bad)?.len() + 1;
                size.1 += seqs.get(seq + 1).ok_or_else(bad)?.len() + 1;
                seq += 2;
            }
        }
        if tail != tails.len() {
            return Err(bad());
        }
        let heads = &heads;
        // Each file is written once, where it stays, by all threads: every
        // piece has its place, as its size is known. (Pieces that were made
        // apart and then copied together held the sequences a third time
        // beside the lines and the two files: 7 GB for 35.7 M pairs of 100
        // bases, at the point where the decoder needs the most memory.)
        let (mut ones, mut twos) = (vec![b'\n'; sizes.iter().map(|s| s.0).sum()], vec![b'\n'; sizes.iter().map(|s| s.1).sum()]);
        let mut places = Vec::with_capacity(sizes.len());
        let (mut rest_one, mut rest_two) = (ones.as_mut_slice(), twos.as_mut_slice());
        for &(one, two) in &sizes {
            let (place_one, after_one) = rest_one.split_at_mut(one);
            let (place_two, after_two) = rest_two.split_at_mut(two);
            places.push((place_one, place_two));
            (rest_one, rest_two) = (after_one, after_two);
        }
        // `text` at `at`, which then is after it and the newline that is
        // there already.
        fn put<'a>(out: &'a mut [u8], at: &mut usize, text: &[u8]) -> Option<&'a mut [u8]> {
            let place = out.get_mut(*at..*at + text.len())?;
            place.copy_from_slice(text);
            *at += text.len();
            Some(place)
        }
        starts.par_iter().zip(places).enumerate().try_for_each(|(piece, (&(mut seq, mut joined, mut tail), (out, second)))| -> io::Result<()> {
            let (mut at_one, mut at_two) = (0, 0);
            let mut differ = self.mismatches[self.mismatches.partition_point(|m| (m.read as usize) < joined)..].iter().peekable();
            for pair in piece * PIECE..self.pairs.min((piece + 1) * PIECE) {
                if !self.joined(pair) {
                    put(out, &mut at_one, seqs[seq]).ok_or_else(bad)?;
                    put(second, &mut at_two, seqs[seq + 1]).ok_or_else(bad)?;
                    (at_one, at_two, seq) = (at_one + 1, at_two + 1, seq + 2);
                    continue;
                }
                let whole = seqs[seq];
                let (h1, h2, short) = (heads[joined].0 as usize, heads[joined].1 as usize, self.short[joined] as usize);
                let two_first = self.kind[joined] & TWO_FIRST != 0;
                // The read that starts the sequence, and the other one.
                let (starts_it, other) = if two_first { (h2, h1) } else { (h1, h2) };
                let at = whole.len().checked_sub(other).and_then(|rest| rest.checked_sub(short));
                let at = at.filter(|_| starts_it <= whole.len() && (short == 0 || starts_it == whole.len())).ok_or_else(bad)?;
                let (a1, a2) = if two_first { (at, 0) } else { (0, at) };
                let mut next_tail = |cut: usize| -> io::Result<&[u8]> {
                    if cut == 0 {
                        return Ok(&[]);
                    }
                    let found = tails.get(tail).filter(|t| t.len() == cut).ok_or_else(bad)?;
                    tail += 1;
                    Ok(found)
                };
                put(out, &mut at_one, &whole[a1..a1 + h1]).ok_or_else(bad)?;
                put(out, &mut at_one, next_tail(self.one[joined] as usize - h1)?).ok_or_else(bad)?;
                at_one += 1;
                let mate = second.get_mut(at_two..at_two + h2).ok_or_else(bad)?;
                for (to, &c) in mate.iter_mut().zip(whole[a2..a2 + h2].iter().rev()) {
                    *to = COMPLEMENT[c as usize];
                }
                while let Some(m) = differ.next_if(|m| m.read as usize == joined) {
                    *mate.get_mut(m.at as usize).ok_or_else(bad)? = m.base;
                }
                at_two += h2;
                put(second, &mut at_two, next_tail(self.two[joined] as usize - h2)?).ok_or_else(bad)?;
                at_two += 1;
                joined += 1;
                seq += 1;
            }
            // Each piece fills its place and no more.
            if at_one != out.len() || at_two != second.len() {
                return Err(bad());
            }
            Ok(())
        })?;
        Ok((ones, twos))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sequence of `len` bases that is the same for the same `seed`.
    fn bases(seed: u64, len: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize & 3]
            })
            .collect()
    }

    fn turned(seq: &[u8]) -> Vec<u8> {
        seq.iter().rev().map(|&c| COMPLEMENT[c as usize]).collect()
    }

    /// Join and split again; returns the sequences and the number joined.
    fn round_trip(pairs: &[(Vec<u8>, Vec<u8>)], adapters: &[u32], on: bool) -> (Vec<Vec<u8>>, usize) {
        let made = join(pairs.len(), &|i| (&pairs[i].0[..], &pairs[i].1[..]), adapters, on.then_some(12), 3).unwrap();
        let read = Pairs::read(&made.member).unwrap();
        assert_eq!(read.pairs(), pairs.len());
        assert_eq!(read.sequences(), made.lens.len());
        assert_eq!(made.text.len(), made.lens.iter().map(|&l| l as usize + 1).sum::<usize>());
        let lines = |reads: Vec<&Vec<u8>>| -> Vec<u8> { reads.into_iter().flat_map(|r| r.iter().copied().chain([b'\n'])).collect() };
        let want = (lines(pairs.iter().map(|p| &p.0).collect()), lines(pairs.iter().map(|p| &p.1).collect()));
        assert_eq!(read.split(&made.text).unwrap(), want);
        let seqs = made.text[..made.text.len().saturating_sub(1)].split(|&c| c == b'\n').map(|s| s.to_vec()).collect();
        (seqs, made.joined)
    }

    #[test]
    fn the_rule_of_the_contigs() {
        let mut finder = Finder::new(12);
        let fragment = bases(1, 200);
        // Read 1 is the start of the fragment, read 2 its end, turned.
        let pair = |len: usize, overlap: usize| (fragment[..len].to_vec(), turned(&fragment[len - overlap..2 * len - overlap]));
        for overlap in [12, 16, 17, 30, 80] {
            let (one, two) = pair(80, overlap);
            assert_eq!(finder.find(&one, &two), Some(Lie { one: 0, two: 80 - overlap }), "overlap {overlap}");
        }
        // Too short.
        let (one, two) = pair(80, 11);
        assert_eq!(finder.find(&one, &two), None);
        let (one, two) = pair(80, 20);
        assert_eq!(Finder::new(21).find(&one, &two), None);
        assert_eq!(Finder::new(20).find(&one, &two), Some(Lie { one: 0, two: 60 }));
        // Bases that differ: none in 16, one in 17 to 20, two from 21 on.
        let with = |overlap: usize, differ: usize| {
            let (one, mut two) = pair(80, overlap);
            for d in 0..differ {
                // In the overlap, which is the end of the turned read 2.
                let at = two.len() - 1 - 3 * d - 2;
                two[at] = COMPLEMENT[two[at] as usize];
            }
            Finder::new(12).find(&one, &two)
        };
        assert_eq!(with(16, 1), None);
        assert_eq!(with(17, 1), Some(Lie { one: 0, two: 63 }));
        assert_eq!(with(20, 2), None);
        assert_eq!(with(21, 2), Some(Lie { one: 0, two: 59 }));
        assert_eq!(with(60, 3), None);
        // A letter that is not a base: not joined.
        let (mut one, two) = pair(80, 40);
        one[5] = b'N';
        assert_eq!(finder.find(&one, &two), None);
    }

    #[test]
    fn pairs_join_and_split() {
        let fragment = bases(7, 400);
        let mut pairs = Vec::new();
        // Overlaps of many lengths, reads of several lengths.
        for (i, overlap) in (12..100).enumerate() {
            let (l1, l2) = (100 + i % 3, 100 - i % 5);
            pairs.push((fragment[..l1].to_vec(), turned(&fragment[l1 - overlap..l1 - overlap + l2])));
        }
        let joined_so_far = pairs.len();
        // No overlap.
        pairs.push((bases(100, 90), bases(101, 90)));
        // One and two bases of read 2 differ.
        for differ in 1..=2 {
            let mut two = turned(&fragment[60..160]);
            for d in 0..differ {
                two[70 + 9 * d] = COMPLEMENT[two[70 + 9 * d] as usize];
            }
            pairs.push((fragment[..100].to_vec(), two));
        }
        // Read 2 inside read 1, not reaching its end; and the same reads.
        pairs.push((fragment[..100].to_vec(), turned(&fragment[20..70])));
        pairs.push((fragment[..100].to_vec(), turned(&fragment[..100])));
        // A fragment shorter than the reads: both run on into other bases.
        let (a1, a2) = (bases(200, 9), bases(201, 9));
        let one: Vec<u8> = fragment[..80].iter().chain(&a1).copied().collect();
        let two: Vec<u8> = turned(&fragment[..80]).into_iter().chain(a2).collect();
        pairs.push((one, two));
        // An empty read, and a pair of empty reads.
        pairs.push((Vec::new(), bases(300, 50)));
        pairs.push((Vec::new(), Vec::new()));
        let (seqs, joined) = round_trip(&pairs, &[], true);
        assert_eq!(joined, joined_so_far + 5);
        assert_eq!(seqs.len(), 2 * pairs.len() - joined);
        // The first pair: 100 bases and 100, 12 of them shared.
        assert_eq!(seqs[0], fragment[..188].to_vec());
        // The short fragment: the turned read 2 comes first.
        assert_eq!(seqs[seqs.len() - 5].len(), 98);
        // Without joining, the reads are the sequences.
        let (seqs, joined) = round_trip(&pairs, &[], false);
        assert_eq!((seqs.len(), joined), (2 * pairs.len(), 0));
        // More pairs than a piece holds.
        let many: Vec<(Vec<u8>, Vec<u8>)> = (0..2 * PIECE + 77)
            .map(|i| {
                let fragment = bases(1000 + i as u64, 150);
                match i % 3 {
                    0 => (fragment[..60].to_vec(), turned(&fragment[90..])),
                    _ => (fragment[..60 + i % 7].to_vec(), turned(&fragment[30 + i % 11..100])),
                }
            })
            .collect();
        let (_, joined) = round_trip(&many, &[], true);
        assert_eq!(joined, many.len() - many.len().div_ceil(3));
    }

    #[test]
    fn pairs_cut_at_an_adapter() {
        const TRUSEQ: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
        let seed = TRUSEQ[..adapters::SEED].iter().fold(0u32, |code, &c| code << 2 | CODE[c as usize] as u32);
        let fragment = bases(9, 300);
        let mut pairs = Vec::new();
        for len in [40, 55, 70] {
            // Both reads run through the fragment into the adapter.
            let one: Vec<u8> = fragment[..len].iter().chain(&TRUSEQ[..100 - len.max(67)]).copied().collect();
            let two: Vec<u8> = turned(&fragment[..len]).into_iter().chain(TRUSEQ[..30].iter().copied()).collect();
            pairs.push((one, two));
        }
        pairs.push((fragment[..100].to_vec(), turned(&fragment[50..150])));
        let (seqs, joined) = round_trip(&pairs, &[seed], true);
        assert_eq!(joined, 4);
        // The fragment alone is the sequence: the adapters are kept apart.
        assert_eq!(seqs[0], fragment[..40].to_vec());
        assert_eq!(seqs[2], fragment[..70].to_vec());
    }

    #[test]
    fn damaged_members() {
        let fragment = bases(3, 300);
        let pairs: Vec<(Vec<u8>, Vec<u8>)> = (0..40).map(|i| (fragment[i..i + 100].to_vec(), turned(&fragment[i + 50..i + 150]))).collect();
        let made = join(pairs.len(), &|i| (&pairs[i].0[..], &pairs[i].1[..]), &[], Some(12), 3).unwrap();
        assert!(Pairs::read(&[]).is_err());
        assert!(Pairs::read(&[9]).is_err());
        for cut in 1..made.member.len() {
            assert!(Pairs::read(&made.member[..cut]).is_err(), "cut at {cut}");
        }
        let read = Pairs::read(&made.member).unwrap();
        // Sequences that are not those of the member.
        assert!(read.split(b"ACGT\n").is_err());
        assert!(read.split(&made.text[..made.text.len() - 1]).is_err());
        let short: Vec<u8> = made.text.split(|&c| c == b'\n').take(40).flat_map(|s| s[..60].iter().copied().chain([b'\n'])).collect();
        assert!(read.split(&short).is_err());
    }
}
