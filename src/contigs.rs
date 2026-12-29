// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Merging of consecutive reads into contigs.
//!
//! After sorting, reads that share a minimizer sit next to each other, and the
//! difference between their minimizer offsets says how far one read is shifted
//! against the other. So a read can often be laid onto the previous ones:
//!
//!   contig   ACGTTGCAGGCTA
//!   read 1   ACGTTGCAG          start 0
//!   read 2     GTTGCAGGC        start 2
//!   read 3        GCAGGCTA      start 5
//!
//! Only the contig is stored, plus where each read starts in it and how long
//! it is. A read joins the open contig if the part that overlaps matches
//! exactly, base for base, or differs in one or two bases only (most often
//! sequencing errors; the overlap must then be at least 17 bases long for
//! one, 21 for two). In the second case the contig is left as it is, and it
//! is noted where the read differs and which base it has there. A read that
//! differs in three or more bases closes the contig and starts a new one. No search is done: the shift
//! comes from the offsets alone. Because the overlap is always checked,
//! whatever the offsets say, every read can be cut out of its contig again.
//!
//! When a contig of reads is closed, each of its places gets the base that
//! most of its reads have there (`Settling`), and the differences of its
//! reads are noted again against that. Until then the contig has the bases
//! of the read that came there first, with its errors.
//!
//! Optionally a read whose minimizer lies on the other strand is first
//! reverse-complemented ("flipped"), so that both strands of a region end up
//! in the same contigs; one bit per read records the flip.
//!
//! A read may also have a tail: bases at its end that are kept out of the
//! contigs, because they would spoil the merging (an adapter and what follows
//! it; see adapters.rs). Only the part before the tail is laid onto a contig,
//! and only that part is flipped. The tails themselves are stored elsewhere,
//! one per line in the order of the reads; here it is only marked which reads
//! have one.
//!
//! Three streams come out:
//!   contigs  the contigs, one per line
//!   layout   byte    format version: 1; 2 if some read is flipped; 3 if some
//!                    read has a tail; 4 if both
//!            varint  number of reads
//!            varint + bytes  per read a varint: 0 = the read starts the next
//!                            contig; d + 1 = it starts d bases after the
//!                            previous read, in the same contig
//!            varint + bytes  per read a varint: its length, tail included
//!            varint + bytes  (versions 3 and 4 only) per read one bit, lowest
//!                            bit of the first byte first: 1 = the read has a
//!                            tail, the next one of the tails
//!            varint + bytes  (versions 2 and 4 only) per read one bit, in the
//!                            same way: 1 = the read (but for its tail) is the
//!                            reverse complement of its piece of the contig
//!   mismatches (only if some read differs from its contig)
//!            byte    format version: 1
//!            varint  number of mismatches
//!            varint + bytes  per mismatch a varint: the number of its read
//!                            minus that of the mismatch before it (for the
//!                            first: the number of its read, from 0). So 0
//!                            means one more mismatch in the same read; those
//!                            of a read follow each other from left to right.
//!            varint + bytes  per mismatch a varint: where it is in the read,
//!                            counted in the read as it is in the file (so
//!                            after a flipped read was turned back)
//!            varint + bytes  per mismatch a byte: the base of the read there
//!
//! Further rounds (`again`, once per round) can follow: the contigs are
//! themselves sorted by a minimizer, in each round under another hash
//! function, and merged in the same way, which joins contigs that overlap.
//! The result is written as if the reads had been laid onto the larger
//! contigs directly, in the same streams, so reading them back needs to know
//! nothing about rounds. Contigs are joined only where they overlap exactly;
//! a contig that is a single read may differ as a read may. Only the order of
//! the reads changes: they follow their new contigs, sorted by where they
//! start in them.

use std::cmp::Reverse;
use std::io;

use rayon::prelude::*;

const VERSION_PLAIN: u8 = 1;
const VERSION_FLIPS: u8 = 2;
const VERSION_TAILS: u8 = 3;
const VERSION_FLIPS_TAILS: u8 = 4;

const MISMATCH_VERSION: u8 = 2;
/// A read may differ from its contig in one base only if they overlap in at
/// least ONE_OVERLAP bases, and in two bases only if they overlap in at least
/// TWO_OVERLAP: with less, reads that have nothing in common would fit. A
/// shorter overlap must agree in every base.
pub const ONE_OVERLAP: usize = 17;
pub const TWO_OVERLAP: usize = 21;
/// It may differ in three bases and more, up to MOST_DIFFER, if they overlap
/// in DIFFER_SPAN bases for each of them; with more differences, or less
/// overlap, the read starts a new contig. (Reads of 150 and of 301 bases of
/// a genome, 8 against 2: the archives 2.3% and 1.8% smaller and made in
/// less time, since fewer contigs go into the further rounds; 12 for 8
/// gives nothing more. Reads below 48 bases cannot have three.)
pub const MOST_DIFFER: usize = 8;
pub const DIFFER_SPAN: usize = 16;

/// A base of a read that lies on a contig although that base differs. A read
/// is laid with at most MOST_DIFFER; it may have more once its contig has
/// the bases of the majority of its reads.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Mismatch {
    /// Number of the read, in the order of the layout.
    pub read: u32,
    /// Where the base is in the read, as the read is in the file.
    pub at: u32,
    /// The base that the read has there.
    pub base: u8,
}

/// Complement of a base; every other byte stays as it is, so that flipping
/// twice gives back any read exactly.
const COMPLEMENT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    let pairs = [(b'A', b'T'), (b'C', b'G'), (b'a', b't'), (b'c', b'g')];
    let mut p = 0;
    while p < pairs.len() {
        t[pairs[p].0 as usize] = pairs[p].1;
        t[pairs[p].1 as usize] = pairs[p].0;
        p += 1;
    }
    t
};

/// Append the reverse complement of `read` to `out`.
fn push_flipped(out: &mut Vec<u8>, read: &[u8]) {
    out.extend(read.iter().rev().map(|&c| COMPLEMENT[c as usize]));
}

/// The lines of `text`, each without its newline; what follows the last
/// newline is not one of them.
fn lines_of(text: &[u8]) -> Vec<&[u8]> {
    let mut start = 0;
    memchr::memchr_iter(b'\n', text)
        .map(|end| {
            let line = &text[start..end];
            start = end + 1;
            line
        })
        .collect()
}

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("sequence layout: {msg}"))
}

fn bad_mismatches(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("mismatches: {msg}"))
}

/// How two pieces of the same length differ.
enum Differ {
    No,
    /// In one place only: this one.
    Once(usize),
    /// In two places: these, the left one first.
    Twice(usize, usize),
    More,
}

fn differ(a: &[u8], b: &[u8]) -> Differ {
    if a == b {
        return Differ::No;
    }
    let p = a.iter().zip(b).position(|(x, y)| x != y).expect("they differ");
    if a[p + 1..] == b[p + 1..] {
        return Differ::Once(p);
    }
    let q = p + 1 + a[p + 1..].iter().zip(&b[p + 1..]).position(|(x, y)| x != y).expect("they differ");
    match a[q + 1..] == b[q + 1..] {
        true => Differ::Twice(p, q),
        false => Differ::More,
    }
}

fn put_varint(out: &mut Vec<u8>, mut v: usize) {
    while v >= 0x80 {
        out.push((v as u8 & 0x7f) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

#[derive(Default)]
struct Part {
    contigs: Vec<u8>,
    starts: Vec<u8>,
    lens: Vec<u8>,
    /// One entry per read: does it have a tail.
    tails: Vec<bool>,
    /// One entry per read: was it flipped.
    flips: Vec<bool>,
    mismatches: Vec<Mismatch>,
    merged: usize,
}

pub struct Encoded {
    pub contigs: Vec<u8>,
    pub layout: Vec<u8>,
    /// Where reads differ from their contig, in order of read, then place.
    pub mismatches: Vec<Mismatch>,
    /// Reads that were laid onto an existing contig.
    pub merged: usize,
}

/// The mismatch stream for `mismatches`, which are in order of their reads.
pub fn mismatch_stream(mismatches: &[Mismatch]) -> Vec<u8> {
    let mut out = vec![MISMATCH_VERSION];
    put_varint(&mut out, mismatches.len());
    let (mut gaps, mut places) = (Vec::new(), Vec::new());
    // The place of a further mismatch of a read is counted from the one
    // before it: those of a read lie close together, towards its end.
    let mut prev: Option<&Mismatch> = None;
    for m in mismatches {
        put_varint(&mut gaps, (m.read - prev.map_or(0, |p| p.read)) as usize);
        match prev {
            Some(p) if p.read == m.read => put_varint(&mut places, (m.at - p.at - 1) as usize),
            _ => put_varint(&mut places, m.at as usize),
        }
        prev = Some(m);
    }
    for section in [gaps, places, mismatches.iter().map(|m| m.base).collect()] {
        put_varint(&mut out, section.len());
        out.extend_from_slice(&section);
    }
    out
}

/// Inverse of `mismatch_stream`, for a layout of `reads` reads.
pub fn read_mismatches(data: &[u8], reads: u64) -> io::Result<Vec<Mismatch>> {
    let mut r = Reader { data };
    match r.data.split_first() {
        Some((&MISMATCH_VERSION, rest)) => r.data = rest,
        _ => return Err(bad_mismatches("unknown format version (made by a newer fqzip?)")),
    }
    let cut = |_| bad_mismatches("the stream is damaged");
    let n = r.varint().map_err(cut)?;
    let (mut gaps, mut places, bases) = (r.section().map_err(cut)?, r.section().map_err(cut)?, r.section().map_err(cut)?.data);
    if !r.data.is_empty() || n != bases.len() as u64 {
        return Err(bad_mismatches("the stream is damaged"));
    }
    let mut mismatches = Vec::with_capacity(bases.len());
    let mut prev: Option<Mismatch> = None;
    for &base in bases {
        let read = gaps.varint().map_err(cut)?.checked_add(prev.map_or(0, |m| m.read as u64)).filter(|&read| read < reads.min(1 << 32));
        let read = read.ok_or_else(|| bad_mismatches("one is for a read that is not there"))? as u32;
        // Those of one read come from left to right: a further one is
        // counted from the one before it.
        let at = places.varint().map_err(cut)?;
        let at = match prev {
            Some(m) if m.read == read => at.checked_add(m.at as u64 + 1),
            _ => Some(at),
        };
        let at = at.and_then(|at| u32::try_from(at).ok()).ok_or_else(|| bad_mismatches("one lies outside its read"))?;
        if base == b'\n' {
            return Err(bad_mismatches("a base cannot be a line end"));
        }
        let m = Mismatch { read, at, base };
        mismatches.push(m);
        prev = Some(m);
    }
    if !gaps.data.is_empty() || !places.data.is_empty() {
        return Err(bad_mismatches("the stream is damaged"));
    }
    Ok(mismatches)
}

/// Merge `reads` (none may contain '\n').
/// `same_group(j)` says whether read j shares its minimizer with read j-1
/// (never asked for j = 0); a contig only grows within such a run.
/// `flip(j)` says whether read j is to be reverse-complemented first.
/// `offset(j)` is where the minimizer starts in read j, after flipping.
/// `tail(j)` is the length of the tail of read j: `reads` holds the reads
/// without their tails.
/// `one_off(j)`: may read j also be laid onto a contig from which it differs
/// in one or two bases.
pub fn encode(
    reads: &[&[u8]],
    same_group: &(dyn Fn(usize) -> bool + Sync),
    offset: &(dyn Fn(usize) -> usize + Sync),
    flip: &(dyn Fn(usize) -> bool + Sync),
    tail: &(dyn Fn(usize) -> usize + Sync),
    one_off: &(dyn Fn(usize) -> bool + Sync),
) -> Encoded {
    encode_as(reads, same_group, offset, flip, tail, one_off, true)
}

/// `encode`, for reads (`majority`: each contig gets the base that most of
/// its reads have at each place) or for contigs that are laid as reads are
/// (not then: a contig stands for many reads, and one of several reads has
/// to agree in every base).
#[allow(clippy::too_many_arguments)]
fn encode_as(
    reads: &[&[u8]],
    same_group: &(dyn Fn(usize) -> bool + Sync),
    offset: &(dyn Fn(usize) -> usize + Sync),
    flip: &(dyn Fn(usize) -> bool + Sync),
    tail: &(dyn Fn(usize) -> usize + Sync),
    one_off: &(dyn Fn(usize) -> bool + Sync),
    majority: bool,
) -> Encoded {
    // Cut the reads into pieces at group borders and merge the pieces in
    // parallel. No contig crosses a group border, so the result does not
    // depend on where the cuts fall.
    let pieces = rayon::current_num_threads() * 4;
    let mut cuts = vec![0];
    for p in 1..pieces {
        let mut j = (reads.len() * p / pieces).max(*cuts.last().unwrap());
        while j > 0 && j < reads.len() && same_group(j) {
            j += 1;
        }
        cuts.push(j);
    }
    cuts.push(reads.len());
    let parts: Vec<Part> = cuts.par_windows(2).map(|w| merge(reads, w[0], w[1], same_group, offset, flip, tail, one_off, majority)).collect();

    let mut contigs = Vec::with_capacity(parts.iter().map(|p| p.contigs.len()).sum());
    parts.iter().for_each(|p| contigs.extend_from_slice(&p.contigs));
    let mismatches = parts.iter().flat_map(|p| p.mismatches.iter().copied()).collect();
    Encoded { contigs, layout: layout_of(reads.len(), &parts), mismatches, merged: parts.iter().map(|p| p.merged).sum() }
}

/// The layout stream for `reads` reads, whose entries are in `parts`, in order.
fn layout_of(reads: usize, parts: &[Part]) -> Vec<u8> {
    let any_flip = parts.iter().any(|p| p.flips.contains(&true));
    let any_tail = parts.iter().any(|p| p.tails.contains(&true));
    let mut layout = vec![match (any_tail, any_flip) {
        (false, false) => VERSION_PLAIN,
        (false, true) => VERSION_FLIPS,
        (true, false) => VERSION_TAILS,
        (true, true) => VERSION_FLIPS_TAILS,
    }];
    put_varint(&mut layout, reads);
    put_varint(&mut layout, parts.iter().map(|p| p.starts.len()).sum());
    parts.iter().for_each(|p| layout.extend_from_slice(&p.starts));
    put_varint(&mut layout, parts.iter().map(|p| p.lens.len()).sum());
    parts.iter().for_each(|p| layout.extend_from_slice(&p.lens));
    // One bit per read, lowest bit of the first byte first.
    let mut put_bits = |bits: Vec<bool>| {
        put_varint(&mut layout, (bits.len() + 7) / 8);
        layout.extend(bits.chunks(8).map(|c| c.iter().enumerate().fold(0u8, |byte, (i, &f)| byte | (f as u8) << i)));
    };
    if any_tail {
        put_bits(parts.iter().flat_map(|p| p.tails.iter().copied()).collect());
    }
    if any_flip {
        put_bits(parts.iter().flat_map(|p| p.flips.iter().copied()).collect());
    }
    layout
}

/// Merge reads[from..to]; `from` is the start of a group.
#[allow(clippy::too_many_arguments)]
fn merge(
    reads: &[&[u8]],
    from: usize,
    to: usize,
    same_group: &dyn Fn(usize) -> bool,
    offset: &dyn Fn(usize) -> usize,
    flip: &dyn Fn(usize) -> bool,
    tail: &dyn Fn(usize) -> usize,
    one_off: &dyn Fn(usize) -> bool,
    majority: bool,
) -> Part {
    let mut part = Part::default();
    let mut flipped = Vec::new();
    // The reads of the open contig, each with where it starts, and where
    // the mismatches of the contig start in `part.mismatches`.
    let mut members: Vec<(u32, u32)> = Vec::new();
    let mut mark = 0usize;
    let mut settling = Settling::default();
    // Where a read differs from the open contig, when in more than two bases.
    let mut differing: Vec<usize> = Vec::new();
    let flip_of = flip;
    // The open contig is the tail of `part.contigs` from `contig` on.
    // `anchor` is where the group's minimizer starts in it.
    let (mut contig, mut anchor, mut prev_start) = (0usize, 0usize, 0usize);
    for j in from..to {
        let mut read = reads[j];
        let flip = flip(j);
        if flip {
            flipped.clear();
            push_flipped(&mut flipped, read);
            read = &flipped;
        }
        part.flips.push(flip);
        let tail = tail(j);
        put_varint(&mut part.lens, read.len() + tail);
        part.tails.push(tail > 0);
        if j > from && same_group(j) {
            let open = &part.contigs[contig..];
            let off = offset(j);
            // The read would start at anchor - off. It must not start before
            // the previous read or beyond the end of the contig.
            if off <= anchor && anchor - off >= prev_start && anchor - off <= open.len() {
                let start = anchor - off;
                let overlap = (open.len() - start).min(read.len());
                let fits = match differ(&open[start..start + overlap], &read[..overlap]) {
                    Differ::No => true,
                    Differ::Once(p) if overlap >= ONE_OVERLAP && one_off(j) => {
                        // Noted as it is in the read before it was flipped.
                        let at = if flip { read.len() - 1 - p } else { p };
                        part.mismatches.push(Mismatch { read: j as u32, at: at as u32, base: reads[j][at] });
                        true
                    }
                    Differ::Twice(p, q) if overlap >= TWO_OVERLAP && one_off(j) => {
                        // From left to right in the read as it was given.
                        for p in if flip { [read.len() - 1 - q, read.len() - 1 - p] } else { [p, q] } {
                            part.mismatches.push(Mismatch { read: j as u32, at: p as u32, base: reads[j][p] });
                        }
                        true
                    }
                    Differ::More if one_off(j) => {
                        differing.clear();
                        differing.extend((0..overlap).filter(|&p| open[start + p] != read[p]).take(MOST_DIFFER + 1));
                        let fits = differing.len() <= MOST_DIFFER && overlap >= differing.len() * DIFFER_SPAN;
                        if fits {
                            // From left to right in the read as it was given.
                            if flip {
                                differing.iter_mut().for_each(|p| *p = read.len() - 1 - *p);
                                differing.reverse();
                            }
                            part.mismatches.extend(differing.iter().map(|&p| Mismatch { read: j as u32, at: p as u32, base: reads[j][p] }));
                        }
                        fits
                    }
                    _ => false,
                };
                if fits {
                    if majority {
                        members.push((j as u32, start as u32));
                    }
                    part.contigs.extend_from_slice(&read[overlap..]);
                    put_varint(&mut part.starts, start - prev_start + 1);
                    prev_start = start;
                    part.merged += 1;
                    continue;
                }
            }
        }
        if majority {
            settling.settle(&mut part, contig, &members, mark, reads, flip_of);
            members.clear();
            members.push((j as u32, 0));
            mark = part.mismatches.len();
        }
        if j > from {
            part.contigs.push(b'\n');
        }
        contig = part.contigs.len();
        part.contigs.extend_from_slice(read);
        anchor = offset(j);
        prev_start = 0;
        put_varint(&mut part.starts, 0);
    }
    if majority {
        settling.settle(&mut part, contig, &members, mark, reads, flip_of);
    }
    if to > from {
        part.contigs.push(b'\n');
    }
    part
}

/// What `settle` keeps from contig to contig.
#[derive(Default)]
struct Settling {
    /// Per place of the contig, how many reads have A, C, G, T there.
    counts: Vec<[u16; 4]>,
    turned: Vec<u8>,
    places: Vec<usize>,
}

impl Settling {
    /// The open contig, which starts at `contig` in `part.contigs` and holds
    /// the reads `members` (number, start), gets at each place the base that
    /// most of its reads have there: it had that of the read that came there
    /// first, with its errors, and every other read over that place then
    /// differed there. The mismatches of its reads, which start at `mark`,
    /// are made again. (12.3 M pairs of 150 bases of a genome read 27 times:
    /// the archive 1.4% smaller, the list of mismatches a fifth shorter, no
    /// more CPU time; 2.85 M pairs of 301 bases: 0.6% smaller.)
    /// Nothing changes for a contig of one or two reads, or one that holds
    /// another letter than A, C, G, T.
    fn settle(&mut self, part: &mut Part, contig: usize, members: &[(u32, u32)], mark: usize, reads: &[&[u8]], flip: &dyn Fn(usize) -> bool) {
        if members.len() < 3 {
            return;
        }
        const CODE: [u8; 256] = {
            let mut t = [4u8; 256];
            t[b'A' as usize] = 0;
            t[b'C' as usize] = 1;
            t[b'G' as usize] = 2;
            t[b'T' as usize] = 3;
            t
        };
        let text = &mut part.contigs[contig..];
        self.counts.clear();
        self.counts.resize(text.len(), [0; 4]);
        for &(j, start) in members {
            let j = j as usize;
            let mut read = reads[j];
            if flip(j) {
                self.turned.clear();
                push_flipped(&mut self.turned, read);
                read = &self.turned;
            }
            for (count, &c) in self.counts[start as usize..].iter_mut().zip(read) {
                match CODE[c as usize] {
                    4 => return,
                    code => count[code as usize] = count[code as usize].saturating_add(1),
                }
            }
        }
        let mut changed = false;
        for (c, count) in text.iter_mut().zip(&self.counts) {
            let now = CODE[*c as usize] as usize;
            if now == 4 {
                return;
            }
            // The base stays unless another has more reads.
            let best = (0..4).fold(now, |best, b| if count[b] > count[best] { b } else { best });
            if best != now {
                *c = b"ACGT"[best];
                changed = true;
            }
        }
        if !changed {
            return;
        }
        part.mismatches.truncate(mark);
        let text = &part.contigs[contig..];
        for &(j, start) in members {
            let j = j as usize;
            let flip = flip(j);
            let mut read = reads[j];
            if flip {
                self.turned.clear();
                push_flipped(&mut self.turned, read);
                read = &self.turned;
            }
            let on = &text[start as usize..start as usize + read.len()];
            if on == read {
                continue;
            }
            // From left to right in the read as it was given.
            self.places.clear();
            self.places.extend((0..read.len()).filter(|&p| on[p] != read[p]).map(|p| if flip { read.len() - 1 - p } else { p }));
            if flip {
                self.places.reverse();
            }
            part.mismatches.extend(self.places.iter().map(|&at| Mismatch { read: j as u32, at: at as u32, base: reads[j][at] }));
        }
    }
}

struct Reader<'a> {
    data: &'a [u8],
}

impl<'a> Reader<'a> {
    fn varint(&mut self) -> io::Result<u64> {
        let mut v = 0u64;
        for shift in (0..64).step_by(7) {
            let (&b, rest) = self.data.split_first().ok_or_else(|| corrupt("ends too early"))?;
            self.data = rest;
            v |= ((b & 0x7f) as u64) << shift;
            if b < 0x80 {
                return Ok(v);
            }
        }
        Err(corrupt("bad number"))
    }
    fn section(&mut self) -> io::Result<Reader<'a>> {
        let n = self.varint()?;
        if n > self.data.len() as u64 {
            return Err(corrupt("ends too early"));
        }
        let (head, rest) = self.data.split_at(n as usize);
        self.data = rest;
        Ok(Reader { data: head })
    }
}

/// A layout stream, read one read at a time.
struct Layout<'a> {
    /// Number of reads.
    n: u64,
    starts: Reader<'a>,
    lens: Reader<'a>,
    /// One bit per read: does it have a tail. Empty if none has.
    tails: &'a [u8],
    flips: &'a [u8],
    /// Number of reads given out by `next`.
    at: usize,
}

/// Bit j of `bits`; false beyond their end.
fn bit(bits: &[u8], j: usize) -> bool {
    bits.get(j / 8).map_or(false, |byte| byte >> (j % 8) & 1 == 1)
}

impl<'a> Layout<'a> {
    fn open(layout: &'a [u8]) -> io::Result<Layout<'a>> {
        let mut r = Reader { data: layout };
        let (has_tails, has_flips) = match r.data.first().copied() {
            Some(VERSION_PLAIN) => (false, false),
            Some(VERSION_FLIPS) => (false, true),
            Some(VERSION_TAILS) => (true, false),
            Some(VERSION_FLIPS_TAILS) => (true, true),
            _ => return Err(corrupt("unknown format version (made by a newer fqzip?)")),
        };
        r.data = &r.data[1..];
        let n = r.varint()?;
        let (starts, lens) = (r.section()?, r.section()?);
        let tails = if has_tails { r.section()?.data } else { &[] };
        let flips = if has_flips { r.section()?.data } else { &[] };
        let bytes = n / 8 + (n % 8 != 0) as u64;
        if has_tails && tails.len() as u64 != bytes {
            return Err(corrupt("bad tail flags"));
        }
        if has_flips && flips.len() as u64 != bytes {
            return Err(corrupt("bad flip flags"));
        }
        if !r.data.is_empty() {
            return Err(corrupt("extra data at the end"));
        }
        // Every read takes at least one byte in each section.
        if n > starts.data.len() as u64 || n > lens.data.len() as u64 {
            return Err(corrupt("bad read count"));
        }
        Ok(Layout { n, starts, lens, tails, flips, at: 0 })
    }

    /// The next read: its start entry (0 = it starts the next contig; d + 1 =
    /// it starts d after the previous read), its length with its tail, and
    /// whether it has a tail.
    fn next(&mut self) -> io::Result<(u64, u64, bool)> {
        self.at += 1;
        Ok((self.starts.varint()?, self.lens.varint()?, bit(self.tails, self.at - 1)))
    }

    /// Is read j flipped.
    fn flipped(&self, j: usize) -> bool {
        bit(self.flips, j)
    }

    /// Have all entries been read.
    fn at_end(&self) -> bool {
        self.starts.data.is_empty() && self.lens.data.is_empty()
    }
}

/// The lengths of the reads that `decode` gives for this layout, tails and
/// all: the layout alone has them, so what needs only the lengths (the
/// qualities) does not have to wait for the contigs.
pub fn read_lengths(layout: &[u8]) -> io::Result<Vec<usize>> {
    let bytes = layout.len();
    let mut layout = Layout::open(layout)?;
    // A read takes a byte of the layout at least.
    let mut lens = Vec::with_capacity((layout.n as usize).min(bytes));
    for _ in 0..layout.n {
        lens.push(usize::try_from(layout.next()?.1).map_err(|_| corrupt("a read is too long"))?);
    }
    Ok(lens)
}

/// Inverse of `encode`: the reads, as slices of `contigs` or, for reads that
/// are flipped, have a tail or differ from their contig, of `arena` (which
/// this function fills).
/// `tails` holds the tails of the reads that have one, in the order of the
/// reads, each followed by '\n'. `mismatches` is the mismatch stream, or
/// empty if there is none.
pub fn decode<'a>(contigs: &'a [u8], layout: &[u8], tails: &[u8], mismatches: &[u8], arena: &'a mut Vec<u8>) -> io::Result<Vec<&'a [u8]>> {
    let mut layout = Layout::open(layout)?;
    let mismatches = match mismatches.is_empty() {
        true => Vec::new(),
        false => read_mismatches(mismatches, layout.n)?,
    };
    let mut reads: Vec<&'a [u8]> = Vec::with_capacity(layout.n as usize);
    // The reads that have a tail, and their tails.
    let mut with_tail: Vec<(usize, &[u8])> = Vec::new();
    let mut tails_left = tails;
    let mut rest = contigs;
    let (mut contig, mut start): (&[u8], u64) = (&[], 0);
    for j in 0..layout.n as usize {
        let (step, len, has_tail) = layout.next()?;
        // What is laid onto the contig is the read without its tail.
        let mut len = len;
        if has_tail {
            let end = tails_left.iter().position(|&c| c == b'\n').ok_or_else(|| corrupt("too few tails"))?;
            with_tail.push((j, &tails_left[..end]));
            tails_left = &tails_left[end + 1..];
            len = len.checked_sub(end as u64).ok_or_else(|| corrupt("a tail is longer than its read"))?;
        }
        match step {
            0 => {
                let end = memchr::memchr(b'\n', rest).ok_or_else(|| corrupt("too few contigs"))?;
                contig = &rest[..end];
                rest = &rest[end + 1..];
                start = 0;
            }
            d => start = start.checked_add(d - 1).ok_or_else(|| corrupt("bad position"))?,
        }
        let end = start.checked_add(len).filter(|&e| e <= contig.len() as u64);
        let end = end.ok_or_else(|| corrupt("a read does not fit in its contig"))?;
        reads.push(&contig[start as usize..end as usize]);
    }
    if !layout.at_end() || !rest.is_empty() {
        return Err(corrupt("data left over"));
    }
    if !tails_left.is_empty() {
        return Err(corrupt("tails left over"));
    }
    if !layout.flips.is_empty() || !with_tail.is_empty() || !mismatches.is_empty() {
        // Write the reads that are flipped, have a tail or differ from their
        // contig into the arena, then point at them.
        arena.clear();
        let mut places = Vec::new();
        let mut with_tail = with_tail.into_iter().peekable();
        let mut mismatches = mismatches.into_iter().peekable();
        for (j, piece) in reads.iter().enumerate() {
            let tail = with_tail.next_if(|&(read, _)| read == j).map(|(_, tail)| tail);
            let mismatch = mismatches.next_if(|m| m.read as usize == j);
            let flipped = layout.flipped(j);
            if !flipped && tail.is_none() && mismatch.is_none() {
                continue;
            }
            let at = arena.len();
            if flipped {
                push_flipped(arena, piece);
            } else {
                arena.extend_from_slice(piece);
            }
            let mut mismatch = mismatch;
            while let Some(m) = mismatch {
                let base = arena[at..].get_mut(m.at as usize).ok_or_else(|| bad_mismatches("one lies outside its read"))?;
                *base = m.base;
                mismatch = mismatches.next_if(|m| m.read as usize == j);
            }
            arena.extend_from_slice(tail.unwrap_or(&[]));
            places.push((j, at, arena.len()));
        }
        let arena: &'a [u8] = arena;
        for (j, at, end) in places {
            reads[j] = &arena[at..end];
        }
    }
    Ok(reads)
}

/// What a second round needs to know about a contig: the hash of its
/// minimizer, where the minimizer starts in it (after flipping), and whether
/// the contig is to be reverse-complemented.
pub struct Key {
    pub hash: u64,
    pub offset: usize,
    pub flip: bool,
}

/// A read in the contigs of the second round.
struct Placed {
    /// Number of its contig.
    contig: u32,
    /// Its place in the order of the first round.
    old: u32,
    start: usize,
    /// Twice its length (without its tail), plus 1 if it is flipped.
    len_flip: usize,
    /// Length of its tail.
    tail: usize,
}

/// What the order of the contigs follows (`lone_last`).
pub enum Follow<'a> {
    /// The mates: the reads of the two files of a pair, stored together.
    /// The function gives the read that is the mate of a read, if any.
    Mates(&'a (dyn Fn(usize) -> Option<usize> + Sync)),
    /// What the contigs have in common: one file with much contig text.
    Alike,
    /// Nothing: they stay in the order of the hash.
    Nothing,
}

/// Put the reads that are alone in their contig last, in the order of
/// `rank` (their number in the file), and their contigs with them. Such a
/// read gains nothing from where the sorting put it, and in file order its
/// number costs next to nothing to store. `rank(j)` is asked for read j of
/// the layout of `first`, and `tail(j)` is the length of its tail. Returns
/// the new layout and contigs, for each read its place in the old order, and
/// how many reads are alone (the last ones).
///
/// Every contig is also turned to the strand of its reads: a read that is
/// alone is stored as it is in the file, and a contig of several reads is
/// reverse-complemented if more than half of them were flipped. Which strand
/// a contig was on came from its minimizer, a toss of a coin. Turned, the
/// contigs of a file of one strand all read the same way, which the contig
/// coder models better, and none of its reads is flipped; in any file fewer
/// reads are. (Measured on four files: archives 0.08% to 1.2% smaller, as
/// much as one strand alone (-R) gains where the reads are of one strand,
/// without what it loses where they are of both.)
pub fn lone_last(
    first: Encoded,
    rank: &(dyn Fn(usize) -> u64 + Sync),
    tail: &dyn Fn(usize) -> usize,
    follow: Follow,
) -> (Encoded, Vec<u32>, usize) {
    const OWN: &str = "a layout made here is valid";
    let lines = lines_of(&first.contigs);
    // Per read: its step, its length, has it a tail, is it flipped, its contig.
    let mut layout = Layout::open(&first.layout).expect(OWN);
    let reads = layout.n as usize;
    let mut entries = Vec::with_capacity(reads);
    let mut size = vec![0u32; lines.len()];
    let mut c = 0usize;
    for j in 0..reads {
        let (step, len, has_tail) = layout.next().expect(OWN);
        c += (step == 0) as usize;
        size[c - 1] += 1;
        entries.push((step, len, has_tail, layout.flipped(j), c as u32 - 1));
    }
    let alone = |j: usize| size[entries[j].4 as usize] == 1;
    let mut order: Vec<u32> = (0..reads as u32).filter(|&j| !alone(j as usize)).collect();
    let together = order.len();
    let mut lone: Vec<u32> = (0..reads as u32).filter(|&j| alone(j as usize)).collect();
    lone.par_sort_unstable_by_key(|&j| (rank(j as usize), j));
    // The contigs of several reads that are turned around. Their reads lie
    // the other way round then: each as far from the start as it was from
    // the end, in the order of their new starts, and flipped if it was not.
    let mut turned = vec![false; lines.len()];
    let mut from = 0;
    while from < together {
        let c = entries[order[from] as usize].4 as usize;
        let to = from + size[c] as usize;
        let flipped = order[from..to].iter().filter(|&&j| entries[j as usize].3).count();
        if 2 * flipped > to - from {
            turned[c] = true;
            // (new start, read): the contig holds a read without its tail.
            let mut start = 0;
            let mut placed: Vec<(usize, u32)> = order[from..to]
                .iter()
                .map(|&j| {
                    let (step, len, has_tail, ..) = entries[j as usize];
                    start += (step as usize).saturating_sub(1);
                    let len = len as usize - if has_tail { tail(j as usize) } else { 0 };
                    (lines[c].len() - start - len, j)
                })
                .collect();
            placed.sort_unstable();
            // Some read reaches the end of a contig, so one starts it now.
            assert_eq!(placed[0].0, 0, "the first read of a contig starts it");
            let mut prev = 0;
            for (n, &(start, j)) in placed.iter().enumerate() {
                let entry = &mut entries[j as usize];
                entry.0 = if n == 0 { 0 } else { (start - prev + 1) as u64 };
                entry.3 = !entry.3;
                prev = start;
                order[from + n] = j;
            }
        }
        from = to;
    }
    let moved = !matches!(follow, Follow::Nothing);
    (order, lone) = match follow {
        Follow::Mates(mate) => follow_mates(order, lone, &size, &|j| entries[j as usize].4, mate),
        Follow::Alike => follow_alike(order, lone, &size, &|j| entries[j as usize].4, &lines),
        Follow::Nothing => (order, lone),
    };
    let last = lone.len();
    order.extend_from_slice(&lone);
    let mut contigs = Vec::with_capacity(first.contigs.len());
    let mut part = Part::default();
    for &j in &order {
        let (step, len, has_tail, mut flipped, c) = entries[j as usize];
        if step == 0 {
            // A read that is alone is its contig: stored as it is in the file.
            let alone = size[c as usize] == 1 && flipped;
            match alone || turned[c as usize] {
                true => push_flipped(&mut contigs, lines[c as usize]),
                false => contigs.extend_from_slice(lines[c as usize]),
            }
            flipped &= !alone;
            contigs.push(b'\n');
        }
        put_varint(&mut part.starts, step as usize);
        put_varint(&mut part.lens, len as usize);
        part.tails.push(has_tail);
        part.flips.push(flipped);
    }
    let layout = layout_of(reads, &[part]);
    // A read that is alone has no mismatch; the others have a new order
    // where contigs were turned or moved. Where a mismatch is in its read
    // is counted in the read as it is in the file, so that stays.
    let mut mismatches = first.mismatches;
    if !mismatches.is_empty() {
        let mut new_place = vec![0u32; reads];
        order.iter().enumerate().for_each(|(new, &old)| new_place[old as usize] = new as u32);
        mismatches.iter_mut().for_each(|m| m.read = new_place[m.read as usize]);
        if moved || turned.contains(&true) {
            mismatches.par_sort_unstable_by_key(|m| (m.read, m.at));
        }
    }
    (Encoded { contigs, layout, mismatches, merged: first.merged }, order, last)
}

/// Two contigs are alike if both hold the same piece of LINK_K bases, on
/// either strand. Of all such pieces one in LINK_EVERY is looked at, picked
/// by a hash, so the same ones in every contig. A piece that more than
/// LINK_MOST contigs hold is a repeat and says nothing. (12.3 M reads of
/// 150 bases of a genome read 13 times, the archive in MB: one piece in 8
/// 215.5, in 16 215.7, in 32 217.2, in 64 220.5; of 21 bases 216.3, of 27
/// 215.7, of 31 215.8; held by at most 4 contigs 216.0, 16 215.7, 64 215.8.)
const LINK_K: usize = 27;
const LINK_EVERY: u64 = 16;
const LINK_MOST: usize = 16;
/// The pieces that a read which is alone must share with the contig that
/// leads to it, to be written after it. One piece says too little: such a
/// read costs its number, and its qualities are coded a little worse away
/// from its neighbours in the file. (The same file: 215.7 MB with one,
/// 216.3 with two, 217.3 with three; 2.85 M reads of 301 bases, which gain
/// nothing here: 316.3, 315.8, 315.7 MB, and 315.5 with these reads last.)
const LINK_LONE: u32 = 2;

/// The two bits of a base, or 4 for another letter.
const TWO_BITS: [u8; 256] = {
    let mut table = [4u8; 256];
    table[b'A' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'T' as usize] = 3;
    table
};

/// The pieces of `line` that are looked at, each as (the piece, `contig`),
/// added to `out`. Of a piece and its reverse complement the smaller one
/// stands for both.
fn picked_pieces(line: &[u8], contig: u32, out: &mut Vec<(u64, u32)>) {
    let mask = (1u64 << (2 * LINK_K)) - 1;
    let (mut forward, mut reverse, mut run) = (0u64, 0u64, 0usize);
    for &base in line {
        let code = TWO_BITS[base as usize] as u64;
        if code > 3 {
            run = 0;
            continue;
        }
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << (2 * (LINK_K - 1)));
        run += 1;
        if run >= LINK_K {
            // One multiplication mixes enough to pick by: this loop is most
            // of the time of the walk.
            let piece = forward.min(reverse);
            if (piece.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) % LINK_EVERY == 0 {
                out.push((piece, contig));
            }
        }
    }
}

/// The contigs in an order that follows what they have in common: for the
/// reads of one file. `several`, `lone`, `size`, `contig_of` and what is
/// returned: as for `follow_mates`. `lines`: the text of each contig.
///
/// The contigs are sorted by a hash, so contigs that follow each other have
/// nothing in common, and the contig coder, which works in blocks, learns
/// little from one for the next. Contigs that overlap, or are alike, and
/// were not merged are many where a genome is read deep. So a walk: write a
/// contig, then go on with a contig that is alike (the one that shares the
/// most pieces first; the others wait on a stack), until all contigs of
/// several reads are written. A read that is alone is written when the walk
/// comes to it over LINK_LONE pieces or more, and not at the end in file
/// order: it then costs its number in the order stream, and gains more than
/// that where the reads are many.
/// (12.3 M reads of 150 bases of a genome read 13 times: the coded contigs
/// 64.3 -> 50.1 MB, the order 32.9 -> 33.9 MB, the archive 5.6% smaller.)
/// Nothing in the format changes: any order of the contigs can be read.
///
/// The caller asks for this only when the contig text is more than one
/// block of the contig coder: within a block the coder finds what is alike
/// wherever it is.
fn follow_alike(
    several: Vec<u32>,
    lone: Vec<u32>,
    size: &[u32],
    contig_of: &(dyn Fn(u32) -> u32 + Sync),
    lines: &[&[u8]],
) -> (Vec<u32>, Vec<u32>) {
    const NONE: u32 = u32::MAX;
    let mut pieces: Vec<(u64, u32)> = lines
        .par_iter()
        .enumerate()
        .fold(Vec::new, |mut out, (c, line)| {
            picked_pieces(line, c as u32, &mut out);
            out
        })
        .reduce(Vec::new, |mut a, mut b| {
            a.append(&mut b);
            a
        });
    pieces.par_sort_unstable();
    // The contigs that hold the same piece, linked each to the next, both ways.
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    let mut from = 0;
    while from < pieces.len() {
        let to = from + pieces[from..].iter().take_while(|p| p.0 == pieces[from].0).count();
        if to - from <= LINK_MOST {
            for w in pieces[from..to].windows(2).filter(|w| w[0].1 != w[1].1) {
                pairs.push((w[0].1, w[1].1));
                pairs.push((w[1].1, w[0].1));
            }
        }
        from = to;
    }
    drop(pieces);
    pairs.par_sort_unstable();
    // (contig, pieces in common, the other contig), sorted: of the links of
    // a contig the one with the most in common is the last.
    let mut links: Vec<(u32, u32, u32)> = Vec::new();
    for &(a, b) in &pairs {
        match links.last_mut() {
            Some(link) if link.0 == a && link.2 == b => link.1 += 1,
            _ => links.push((a, 1, b)),
        }
    }
    drop(pairs);
    links.par_sort_unstable();
    // Where the links of each contig start.
    let mut links_at = vec![0usize; size.len() + 1];
    links.iter().for_each(|link| links_at[link.0 as usize + 1] += 1);
    (0..size.len()).for_each(|c| links_at[c + 1] += links_at[c]);

    let together = several.len();
    // Where the first read of each contig is: in `several`, or in `lone`
    // counted on from the end of `several`.
    let mut first_at = vec![NONE; size.len()];
    let mut at = 0;
    while at < together {
        let c = contig_of(several[at]) as usize;
        first_at[c] = at as u32;
        at += size[c] as usize;
    }
    lone.iter().enumerate().for_each(|(i, &j)| first_at[contig_of(j) as usize] = (together + i) as u32);
    let mut placed = vec![false; size.len()];
    let mut walk: Vec<u32> = Vec::with_capacity(together + lone.len());
    let mut stack: Vec<u32> = Vec::new();
    let mut seed = 0;
    while seed < together {
        let c = contig_of(several[seed]);
        seed += size[c as usize] as usize;
        stack.push(c);
        while let Some(c) = stack.pop() {
            if std::mem::replace(&mut placed[c as usize], true) {
                continue;
            }
            let from = first_at[c as usize] as usize;
            match from >= together {
                true => walk.push(lone[from - together]),
                false => walk.extend_from_slice(&several[from..from + size[c as usize] as usize]),
            }
            let alike = &links[links_at[c as usize]..links_at[c as usize + 1]];
            let wanted = |link: &&(u32, u32, u32)| !placed[link.2 as usize] && (link.1 >= LINK_LONE || (first_at[link.2 as usize] as usize) < together);
            stack.extend(alike.iter().filter(wanted).map(|link| link.2));
        }
    }
    let left: Vec<u32> = lone.into_iter().filter(|&j| !placed[contig_of(j) as usize]).collect();
    (walk, left)
}

/// The contigs in an order that follows the mates of their reads: for the
/// reads of the two files of a pair that are stored together.
/// `several`: the reads of the contigs of several reads, contig by contig.
/// `lone`: the reads that are alone, in the order of the file. `size`: the
/// reads of each contig. `mate(j)`: the read that is the mate of read j, if
/// it has one. Returns the two lists again: the contigs in their new order,
/// with the lone reads that now come among them, and the lone reads left.
///
/// The contigs are sorted by a hash, so contigs that follow each other have
/// nothing in common, and the contig coder learns little from the one for
/// the next. The two reads of a pair come from places a few hundred bases
/// apart. So a walk: write a contig, then go on with the contig that holds
/// the mate of one of its reads (of its last read first; the others wait on
/// a stack), until all contigs of several reads are written. A read that is
/// alone is written when the walk comes to it from its mate, and not at the
/// end in file order: it then costs its number in the order stream, and
/// gains more than that from the contig before it. The contigs that lie
/// near each other in the genome so come near each other in the text,
/// where they overlap or are alike. (12.3 M pairs of 150 bases of a genome
/// read 27 times: the coded contigs 119.6 -> 93.9 MB, the order 48.5 ->
/// 52.7 MB, the archive 4.7% smaller; the walk takes under a second.)
/// Nothing in the format changes: any order of the contigs can be read.
fn follow_mates(
    several: Vec<u32>,
    lone: Vec<u32>,
    size: &[u32],
    contig_of: &(dyn Fn(u32) -> u32 + Sync),
    mate: &(dyn Fn(usize) -> Option<usize> + Sync),
) -> (Vec<u32>, Vec<u32>) {
    const NONE: u32 = u32::MAX;
    let together = several.len();
    // Where the first read of each contig is: in `several`, or in `lone`
    // counted on from the end of `several`.
    let mut first_at = vec![NONE; size.len()];
    let mut at = 0;
    while at < together {
        let c = contig_of(several[at]) as usize;
        first_at[c] = at as u32;
        at += size[c] as usize;
    }
    lone.iter().enumerate().for_each(|(i, &j)| first_at[contig_of(j) as usize] = (together + i) as u32);
    // For each read of a contig of several reads, the contig of its mate.
    let mate_contig: Vec<u32> = several.par_iter().map(|&j| mate(j as usize).map_or(NONE, |m| contig_of(m as u32))).collect();
    let mut placed = vec![false; size.len()];
    let mut walk: Vec<u32> = Vec::with_capacity(together + lone.len());
    let mut stack: Vec<u32> = Vec::new();
    let mut seed = 0;
    while seed < together {
        let c = contig_of(several[seed]);
        seed += size[c as usize] as usize;
        stack.push(c);
        while let Some(c) = stack.pop() {
            if std::mem::replace(&mut placed[c as usize], true) {
                continue;
            }
            let from = first_at[c as usize] as usize;
            if from >= together {
                walk.push(lone[from - together]);
                continue;
            }
            let to = from + size[c as usize] as usize;
            walk.extend_from_slice(&several[from..to]);
            stack.extend(mate_contig[from..to].iter().filter(|&&m| m != NONE && !placed[m as usize]));
        }
    }
    let left: Vec<u32> = lone.into_iter().filter(|&j| !placed[contig_of(j) as usize]).collect();
    (walk, left)
}

/// A second round of merging: the contigs of `first` are sorted by `key` and
/// merged as reads are, and the reads are then laid onto the contigs that
/// come out. Returns the new streams and the new order of the reads: for each
/// read, the place it had in the order that `first` was made from (of at most
/// 2^32 reads).
/// Whatever `key` says, the result decodes to the same reads, in that order.
/// `tail(j)` is the length of the tail of read j, as it was for `first`.
pub fn again(first: Encoded, key: &(dyn Fn(&[u8]) -> Key + Sync), tail: &dyn Fn(usize) -> usize) -> (Encoded, Vec<u32>) {
    const OWN: &str = "a layout made here is valid";
    // The contigs, sorted as the reads were: by minimizer, then so that they
    // follow each other in order of where they start.
    let lines = lines_of(&first.contigs);
    let keys: Vec<Key> = lines.par_iter().map(|c| key(c)).collect();
    let mut sorted: Vec<u32> = (0..lines.len() as u32).collect();
    sorted.par_sort_unstable_by_key(|&c| {
        let k = &keys[c as usize];
        (k.hash, Reverse(k.offset), k.flip, c)
    });
    let key_of = |j: usize| &keys[sorted[j] as usize];
    let as_reads: Vec<&[u8]> = sorted.iter().map(|&c| lines[c as usize]).collect();
    // The contigs that are one read: which read, and was it flipped. NONE
    // for the others.
    const NONE: u32 = u32::MAX;
    let mut alone = vec![(NONE, false); lines.len()];
    {
        let mut layout = Layout::open(&first.layout).expect(OWN);
        let mut c = 0usize;
        for j in 0..layout.n as usize {
            match layout.next().expect(OWN).0 {
                0 => {
                    c += 1;
                    alone[c - 1] = (j as u32, layout.flipped(j));
                }
                _ => alone[c - 1].0 = NONE,
            }
        }
    }
    // Contigs are joined where they agree in every base: a difference would
    // be one of every read that lies there. But a contig that is one read
    // may differ in one or two bases from the contig it is laid onto, as a
    // read may in the first round: those are then the mismatches of that read. (A read
    // that starts a contig has no mismatch yet.)
    let one_off = |j: usize| alone[sorted[j] as usize].0 != NONE;
    let second = encode_as(&as_reads, &|j| key_of(j - 1).hash == key_of(j).hash, &|j| key_of(j).offset, &|j| key_of(j).flip, &|_| 0, &one_off, false);
    // The new mismatches, as mismatches of those reads: counted in the read
    // as it is in the file, which is the contig or its reverse complement.
    let mut mismatches = first.mismatches.clone();
    mismatches.extend(second.mismatches.iter().map(|m| {
        let c = sorted[m.read as usize] as usize;
        let (read, flipped) = alone[c];
        match flipped {
            false => Mismatch { read, at: m.at, base: m.base },
            true => Mismatch { read, at: lines[c].len() as u32 - 1 - m.at, base: COMPLEMENT[m.base as usize] },
        }
    }));
    drop((as_reads, keys, alone));

    // Where each contig of the first round lies: in which new contig, from
    // where, and whether it was flipped.
    let mut lies = vec![(0u32, 0usize, false); lines.len()];
    let mut layout = Layout::open(&second.layout).expect(OWN);
    let (mut contigs, mut start) = (0u32, 0usize);
    for (j, &c) in sorted.iter().enumerate() {
        match layout.next().expect(OWN).0 {
            0 => {
                contigs += 1;
                start = 0;
            }
            d => start += d as usize - 1,
        }
        lies[c as usize] = (contigs - 1, start, layout.flipped(j));
    }

    // Where each read lies in the new contigs. A read in a flipped contig is
    // counted from the other end, and its own flip is turned around.
    let mut layout = Layout::open(&first.layout).expect(OWN);
    let reads = layout.n as usize;
    let mut placed = Vec::with_capacity(reads);
    let (mut c, mut start) = (0usize, 0usize);
    for j in 0..reads {
        let (step, len, has_tail) = layout.next().expect(OWN);
        match step {
            0 => {
                c += 1;
                start = 0;
            }
            d => start += d as usize - 1,
        }
        // The layout has the length with the tail; the contig holds the rest.
        let tail = if has_tail { tail(j) } else { 0 };
        let len = len as usize - tail;
        let (contig, from, flipped) = lies[c - 1];
        let start = if flipped { from + lines[c - 1].len() - start - len } else { from + start };
        placed.push(Placed { contig, old: j as u32, start, len_flip: len << 1 | (layout.flipped(j) ^ flipped) as usize, tail });
    }
    // The layout wants the reads of a contig in order of their start.
    placed.par_sort_unstable_by_key(|p| (p.contig, p.start, p.old));
    let mut part = Part::default();
    let mut prev: Option<&Placed> = None;
    for p in &placed {
        match prev {
            Some(q) if q.contig == p.contig => put_varint(&mut part.starts, p.start - q.start + 1),
            _ => {
                // Some read reaches each end of a contig, so also of a flipped one.
                assert_eq!(p.start, 0, "the first read of a contig starts it");
                put_varint(&mut part.starts, 0);
            }
        }
        put_varint(&mut part.lens, (p.len_flip >> 1) + p.tail);
        part.tails.push(p.tail > 0);
        part.flips.push(p.len_flip & 1 == 1);
        prev = Some(p);
    }
    let layout = layout_of(reads, &[part]);
    // The mismatches go with their reads; where they are in the read is
    // counted in the read as it is in the file, so that stays.
    if !mismatches.is_empty() {
        let mut new_place = vec![0u32; reads];
        placed.iter().enumerate().for_each(|(new, p)| new_place[p.old as usize] = new as u32);
        mismatches.iter_mut().for_each(|m| m.read = new_place[m.read as usize]);
        mismatches.par_sort_unstable_by_key(|m| (m.read, m.at));
    }
    let order = placed.iter().map(|p| p.old).collect();
    (Encoded { contigs: second.contigs, layout, mismatches, merged: reads - contigs as usize }, order)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        }
    }

    fn check(reads: &[Vec<u8>], same_group: &(dyn Fn(usize) -> bool + Sync), offset: &(dyn Fn(usize) -> usize + Sync)) -> Encoded {
        check_flips(reads, same_group, offset, &|_| false)
    }

    fn check_flips(
        reads: &[Vec<u8>],
        same_group: &(dyn Fn(usize) -> bool + Sync),
        offset: &(dyn Fn(usize) -> usize + Sync),
        flip: &(dyn Fn(usize) -> bool + Sync),
    ) -> Encoded {
        let refs: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        let enc = encode(&refs, same_group, offset, flip, &|_| 0, &|_| false);
        let mut arena = Vec::new();
        assert_eq!(decode(&enc.contigs, &enc.layout, &[], &[], &mut arena).unwrap(), refs);
        let any = (0..reads.len()).any(|j| flip(j));
        assert_eq!(enc.layout[0], if any { VERSION_FLIPS } else { VERSION_PLAIN });
        // A second round, with keys that are as wrong as can be, still gives
        // the reads back, in the order it reports.
        let mut r = rng(reads.len() as u64 + 11);
        let noise: Vec<u64> = (0..64).map(|_| r()).collect();
        let key = |c: &[u8]| {
            let x = noise[(c.len() + c.first().map_or(0, |&b| b as usize)) % 64];
            Key { hash: x % 3, offset: (x >> 8) as usize % 9, flip: any && x >> 20 & 1 == 1 }
        };
        check_again(&refs, encode(&refs, same_group, offset, flip, &|_| 0, &|_| false), &key);
        enc
    }

    /// Run a second round on `first`, made from `reads`, and check it.
    /// Returns its result and the reads in their new order.
    fn check_again<'a>(reads: &[&'a [u8]], first: Encoded, key: &(dyn Fn(&[u8]) -> Key + Sync)) -> (Encoded, Vec<&'a [u8]>) {
        let contigs_before = first.contigs.iter().filter(|&&c| c == b'\n').count();
        let (second, order) = again(first, key, &|_| 0);
        let mut seen = vec![false; reads.len()];
        order.iter().for_each(|&j| seen[j as usize] = true);
        assert!(order.len() == reads.len() && seen.iter().all(|&s| s), "the order holds every read once");
        let expected: Vec<&[u8]> = order.iter().map(|&j| reads[j as usize]).collect();
        let mut arena = Vec::new();
        assert_eq!(decode(&second.contigs, &second.layout, &[], &[], &mut arena).unwrap(), expected);
        let contigs = second.contigs.iter().filter(|&&c| c == b'\n').count();
        assert!(contigs <= contigs_before);
        assert_eq!(second.merged, reads.len() - contigs);
        (second, expected)
    }

    /// The key that fqzip would give: the smallest k-mer under some order.
    fn minimizer(k: usize, both_strands: bool) -> impl Fn(&[u8]) -> Key + Sync {
        let hash = |kmer: &[u8]| kmer.iter().fold(7u64, |h, &c| (h ^ c as u64).wrapping_mul(0x100_0000_01b3).rotate_left(23));
        move |c: &[u8]| {
            let mut best = Key { hash: u64::MAX, offset: 0, flip: false };
            for i in 0..(c.len() + 1).saturating_sub(k) {
                let (fwd, rev) = (hash(&c[i..i + k]), hash(&flipped(&c[i..i + k])));
                if fwd < best.hash {
                    best = Key { hash: fwd, offset: i, flip: false };
                }
                if both_strands && rev < best.hash {
                    best = Key { hash: rev, offset: c.len() - k - i, flip: true };
                }
            }
            best
        }
    }

    #[test]
    fn second_round_joins_contigs() {
        // Reads every 10 bases along a genome, each in a group of its own, so
        // that the first round merges nothing; every third read comes from
        // the other strand.
        let mut r = rng(5);
        let genome: Vec<u8> = (0..1000).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        for both_strands in [false, true] {
            let reads: Vec<Vec<u8>> = (0..90)
                .map(|i| {
                    let read = &genome[i * 10..i * 10 + 100];
                    if both_strands && i % 3 == 1 { flipped(read) } else { read.to_vec() }
                })
                .collect();
            let refs: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
            let first = encode(&refs, &|_| false, &|_| 0, &|_| false, &|_| 0, &|_| false);
            assert_eq!(first.merged, 0);
            let (mut second, mut refs) = check_again(&refs, first, &minimizer(12, both_strands));
            assert!(second.merged > 30, "merged {}", second.merged);
            assert_eq!(second.layout[0], if both_strands { VERSION_FLIPS } else { VERSION_PLAIN });
            // More rounds, each with another k, join more.
            for k in [11, 13, 14, 15, 16, 17, 18] {
                (second, refs) = check_again(&refs, second, &minimizer(k, both_strands));
            }
            assert!(second.merged > 80, "merged {}", second.merged);
            assert!(second.contigs.len() < 2000);
        }
    }

    fn flipped(read: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        push_flipped(&mut out, read);
        out
    }

    #[test]
    fn both_strands_merge() {
        // As in overlapping_reads_merge, but every other read was sequenced
        // from the opposite strand.
        let mut r = rng(2);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts = [10usize, 10, 14, 20, 20, 33, 45, 50];
        let reads: Vec<Vec<u8>> = starts
            .iter()
            .enumerate()
            .map(|(j, &s)| if j % 2 == 1 { flipped(&genome[s..s + 60]) } else { genome[s..s + 60].to_vec() })
            .collect();
        let enc = check_flips(&reads, &|_| true, &|j| 50 - starts[j], &|j| j % 2 == 1);
        assert_eq!(enc.merged, 7);
        assert_eq!(enc.contigs, [&genome[10..110], &b"\n"[..]].concat());
        // Without the flips the strands do not fit together.
        assert!(check(&reads, &|_| true, &|j| 50 - starts[j]).merged < 7);
    }

    #[test]
    fn flipping_twice_changes_nothing() {
        let all: Vec<u8> = (0..=255).collect();
        assert_eq!(flipped(&flipped(&all)), all);
        assert_eq!(flipped(b"ACGTNacgtn-"), b"-nacgtNACGT");
    }

    #[test]
    fn overlapping_reads_merge() {
        // Reads of a genome, all holding the "minimizer" at genome position
        // 50, sorted by start as fqzip's order does (larger offset first).
        let mut r = rng(1);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts = [10usize, 10, 14, 20, 20, 33, 45, 50];
        let mut reads: Vec<Vec<u8>> = starts.iter().map(|&s| genome[s..s + 60].to_vec()).collect();
        let enc = check(&reads, &|_| true, &|j| 50 - starts[j]);
        assert_eq!(enc.merged, 7);
        assert_eq!(enc.contigs, [&genome[10..110], &b"\n"[..]].concat());
        // A sequencing error in read 3: it starts its own contig, and the
        // reads after it no longer fit onto that one either... except that
        // they match each other again.
        reads[3][5] = if reads[3][5] == b'A' { b'C' } else { b'A' };
        let enc = check(&reads, &|_| true, &|j| 50 - starts[j]);
        assert!(enc.merged < 7);
        // Group borders split contigs even when the reads would fit.
        let enc = check(&reads[..3], &|j| j != 2, &|j| 50 - starts[j]);
        assert_eq!(enc.merged, 1);
    }

    #[test]
    fn any_input_round_trips() {
        // Whatever the groups and offsets claim, decoding gives the reads back.
        for seed in 0..40 {
            let mut r = rng(100 + seed);
            let n = (r() % 60) as usize;
            let reads: Vec<Vec<u8>> = (0..n)
                .map(|_| {
                    let len = (r() % 12) as usize;
                    (0..len).map(|_| b"ACGTN\r"[(r() % if seed % 2 == 0 { 2 } else { 6 }) as usize]).collect()
                })
                .collect();
            let groups: Vec<bool> = (0..n).map(|_| r() % 4 != 0).collect();
            let offsets: Vec<usize> = (0..n).map(|_| (r() % 15) as usize).collect();
            check(&reads, &|j| groups[j], &|j| offsets[j]);
            let flips: Vec<bool> = (0..n).map(|_| r() % 2 == 0).collect();
            check_flips(&reads, &|j| groups[j], &|j| offsets[j], &|j| flips[j]);
        }
        check(&[], &|_| true, &|_| 0);
        check(&[vec![]], &|_| true, &|_| 0);
        check(&[vec![], vec![], b"A".to_vec(), vec![]], &|_| true, &|_| 0);
        check(&vec![b"ACGT".to_vec(); 5], &|_| true, &|_| 2);
    }

    #[test]
    fn many_reads_in_parallel() {
        let mut r = rng(7);
        let genome: Vec<u8> = (0..5000).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        // Groups of reads around anchors 100 bases apart.
        let mut reads = Vec::new();
        let mut meta = Vec::new();
        for anchor in (100..4900).step_by(100) {
            let mut offs: Vec<usize> = (0..20).map(|_| (r() % 60) as usize).collect();
            offs.sort_unstable_by(|a, b| b.cmp(a));
            for (i, off) in offs.into_iter().enumerate() {
                reads.push(genome[anchor - off..anchor - off + 80].to_vec());
                meta.push((i > 0, off));
            }
        }
        let enc = check(&reads, &|j| meta[j].0, &|j| meta[j].1);
        assert_eq!(enc.merged, reads.len() - 48);
    }

    #[test]
    fn damaged_layout_is_an_error_or_harmless() {
        let reads: Vec<Vec<u8>> = [&b"ACGTACGT"[..], b"GTACGTTT", b"CCCC", b"", b"CCCCA"].iter().map(|r| r.to_vec()).collect();
        let offs = [4usize, 2, 0, 0, 0];
        for with_flips in [false, true] {
            let enc = check_flips(&reads, &|j| j != 2, &|j| offs[j], &|j| with_flips && j == 3);
            let mut arena = Vec::new();
            for cut in 0..enc.layout.len() {
                assert!(decode(&enc.contigs, &enc.layout[..cut], &[], &[], &mut arena).is_err(), "cut at {cut}");
            }
            assert!(decode(&enc.contigs[..enc.contigs.len() - 1], &enc.layout, &[], &[], &mut arena).is_err());
            assert!(decode(&[&enc.contigs[..], b"A\n"].concat(), &enc.layout, &[], &[], &mut arena).is_err());
            // Tails that no read asks for.
            assert!(decode(&enc.contigs, &enc.layout, b"ACGT\n", &[], &mut arena).is_err());
            // A changed byte must never panic (it may describe other reads).
            for i in 0..enc.layout.len() {
                for delta in [1u8, 0x7f, 0x80, 0xff] {
                    let mut bad = enc.layout.clone();
                    bad[i] = bad[i].wrapping_add(delta);
                    let _ = decode(&enc.contigs, &bad, &[], &[], &mut arena);
                }
            }
        }
    }

    #[test]
    fn tails_round_trip() {
        for seed in 0..60 {
            let mut r = rng(300 + seed);
            let n = (r() % 50) as usize;
            let reads: Vec<Vec<u8>> = (0..n)
                .map(|_| {
                    let len = (r() % 20) as usize;
                    (0..len).map(|_| b"ACGTN"[(r() % if seed % 2 == 0 { 2 } else { 5 }) as usize]).collect()
                })
                .collect();
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            // A third of the reads are cut somewhere, also at either end.
            let cut: Vec<usize> = reads.iter().map(|x| if r() % 3 == 0 { r() as usize % (x.len() + 1) } else { x.len() }).collect();
            let heads: Vec<&[u8]> = reads.iter().zip(&cut).map(|(x, &c)| &x[..c]).collect();
            // The tails as lines; a read that is cut at its end has no tail.
            let tails_of = |order: &mut dyn Iterator<Item = usize>| -> Vec<u8> {
                order.filter(|&j| cut[j] < reads[j].len()).flat_map(|j| [&reads[j][cut[j]..], b"\n"].concat()).collect()
            };
            let tails = tails_of(&mut (0..n));
            let groups: Vec<bool> = (0..n).map(|_| r() % 4 != 0).collect();
            let offsets: Vec<usize> = (0..n).map(|_| (r() % 15) as usize).collect();
            let flips: Vec<bool> = (0..n).map(|_| seed % 3 == 0 && r() % 2 == 0).collect();
            let tail = |j: usize| reads[j].len() - cut[j];
            let enc = encode(&heads, &|j| groups[j], &|j| offsets[j], &|j| flips[j], &tail, &|_| false);
            let mut arena = Vec::new();
            assert_eq!(decode(&enc.contigs, &enc.layout, &tails, &[], &mut arena).unwrap(), refs);
            let version = match (!tails.is_empty(), flips.contains(&true)) {
                (false, false) => VERSION_PLAIN,
                (false, true) => VERSION_FLIPS,
                (true, false) => VERSION_TAILS,
                (true, true) => VERSION_FLIPS_TAILS,
            };
            assert_eq!(enc.layout[0], version);
            // A tail too few or too many, or one that does not end.
            if !tails.is_empty() {
                let first_end = tails.iter().position(|&c| c == b'\n').unwrap();
                assert!(decode(&enc.contigs, &enc.layout, &tails[first_end + 1..], &[], &mut arena).is_err());
                assert!(decode(&enc.contigs, &enc.layout, &tails[..tails.len() - 1], &[], &mut arena).is_err());
            }
            assert!(decode(&enc.contigs, &enc.layout, &[&tails[..], b"A\n"].concat(), &[], &mut arena).is_err());
            // A damaged layout is an error or describes other reads; it never panics.
            for at in 0..enc.layout.len() {
                assert!(decode(&enc.contigs, &enc.layout[..at], &tails, &[], &mut arena).is_err(), "cut at {at}");
                for delta in [1u8, 0x7f, 0x80, 0xff] {
                    let mut bad = enc.layout.clone();
                    bad[at] = bad[at].wrapping_add(delta);
                    let _ = decode(&enc.contigs, &bad, &tails, &[], &mut arena);
                }
            }
            // A second round keeps the tails with their reads.
            let noise: Vec<u64> = (0..64).map(|_| r()).collect();
            let any_flip = flips.contains(&true);
            let key = |c: &[u8]| {
                let x = noise[(c.len() + c.first().map_or(0, |&b| b as usize)) % 64];
                Key { hash: x % 3, offset: (x >> 8) as usize % 9, flip: any_flip && x >> 20 & 1 == 1 }
            };
            let (second, order) = again(enc, &key, &tail);
            let expected: Vec<&[u8]> = order.iter().map(|&j| refs[j as usize]).collect();
            let tails = tails_of(&mut order.iter().map(|&j| j as usize));
            assert_eq!(decode(&second.contigs, &second.layout, &tails, &[], &mut arena).unwrap(), expected);
        }
    }
    /// Reads of one group, cut out of `genome` at `starts` (which rise),
    /// each `len` long; the group's minimizer is at `anchor`.
    fn pile(genome: &[u8], starts: &[usize], len: usize) -> Vec<Vec<u8>> {
        starts.iter().map(|&s| genome[s..s + len].to_vec()).collect()
    }

    #[test]
    fn a_contig_gets_the_base_that_most_of_its_reads_have() {
        let mut r = rng(78);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts: Vec<usize> = (30..58).step_by(3).collect();
        let other = |c: u8| if c == b'A' { b'C' } else { b'A' };
        for flipped in [false, true] {
            let mut reads = pile(&genome, &starts, 40);
            // The read that starts the contig has an error where eight
            // other reads lie, and read 4 has one of its own.
            reads[0][25] = other(reads[0][25]);
            reads[4][30] = other(reads[4][30]);
            if flipped {
                reads.iter_mut().for_each(|x| {
                    let mut back = Vec::new();
                    push_flipped(&mut back, x);
                    *x = back;
                });
            }
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            let offset = |j: usize| 60 - starts[j];
            let enc = encode(&refs, &|_| true, &offset, &|_| flipped, &|_| 0, &|_| true);
            assert_eq!(enc.contigs.iter().filter(|&&c| c == b'\n').count(), 1);
            // The contig is the genome: the error of read 0 is not in it.
            assert_eq!(&enc.contigs[..enc.contigs.len() - 1], &genome[30..97]);
            // Reads 0 and 4 differ from it, each in its own base, and no other read does.
            let at: [u32; 2] = if flipped { [14, 9] } else { [25, 30] };
            let m = |read: u32, at: u32| Mismatch { read, at, base: reads[read as usize][at as usize] };
            assert_eq!(enc.mismatches, [m(0, at[0]), m(4, at[1])]);
            let mut arena = Vec::new();
            assert_eq!(decode(&enc.contigs, &enc.layout, &[], &mismatch_stream(&enc.mismatches), &mut arena).unwrap(), refs);
            // Laid as contigs are, the text stays that of the read that came
            // first, and the eight reads over its error differ from it.
            let first = encode_as(&refs, &|_| true, &offset, &|_| flipped, &|_| 0, &|_| true, false);
            assert_eq!(first.mismatches.len(), 9);
            assert_eq!(decode(&first.contigs, &first.layout, &[], &mismatch_stream(&first.mismatches), &mut arena).unwrap(), refs);
            // Two reads: none is the majority, and the contig stays.
            let two = encode(&refs[..2], &|_| true, &offset, &|_| flipped, &|_| 0, &|_| true);
            assert_eq!(two.mismatches.len(), 1);
            assert_eq!(two.mismatches[0].read, 1);
            assert_eq!(decode(&two.contigs, &two.layout, &[], &mismatch_stream(&two.mismatches), &mut arena).unwrap(), &refs[..2]);
        }
    }

    #[test]
    fn the_majority_base_with_tails_and_with_another_letter() {
        let mut r = rng(79);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts: Vec<usize> = (30..58).step_by(3).collect();
        let other = |c: u8| if c == b'A' { b'C' } else { b'A' };
        let offset = |j: usize| 60 - starts[j];
        for flipped in [false, true] {
            // Every third read has a tail of five bases, which is not laid.
            let mut heads = pile(&genome, &starts, 40);
            heads[0][25] = other(heads[0][25]);
            if flipped {
                heads.iter_mut().for_each(|x| {
                    let mut back = Vec::new();
                    push_flipped(&mut back, x);
                    *x = back;
                });
            }
            let tail = |j: usize| if j % 3 == 0 { 5 } else { 0 };
            let tails: Vec<u8> = (0..heads.len()).filter(|&j| tail(j) > 0).flat_map(|_| *b"GATTC\n").collect();
            let whole: Vec<Vec<u8>> = heads.iter().enumerate().map(|(j, x)| [x.as_slice(), &b"GATTC"[..tail(j)]].concat()).collect();
            let refs: Vec<&[u8]> = heads.iter().map(|x| x.as_slice()).collect();
            let enc = encode(&refs, &|_| true, &offset, &|_| flipped, &tail, &|_| true);
            assert_eq!(&enc.contigs[..enc.contigs.len() - 1], &genome[30..97]);
            assert_eq!(enc.mismatches, [Mismatch { read: 0, at: if flipped { 14 } else { 25 }, base: heads[0][if flipped { 14 } else { 25 }] }]);
            let mut arena = Vec::new();
            assert_eq!(decode(&enc.contigs, &enc.layout, &tails, &mismatch_stream(&enc.mismatches), &mut arena).unwrap(), whole);
        }
        // A contig with another letter than A, C, G, T stays as it was laid
        // (fqzip takes such letters out of the reads before; this is for
        // whoever calls `encode` without doing so). Read 5 brings an N at
        // the place 84 of the genome, where reads 6 to 9 lie too; the
        // error of read 0 at 55 stays in the contig, under reads 1 to 8.
        let mut reads = pile(&genome, &starts, 40);
        reads[0][25] = other(reads[0][25]);
        reads[5][39] = b'N';
        let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
        let enc = encode(&refs, &|_| true, &offset, &|_| false, &|_| 0, &|_| true);
        assert_eq!(enc.contigs[25], reads[0][25]);
        assert_eq!(enc.contigs[54], b'N');
        assert_eq!(enc.mismatches.len(), 8 + 4);
        let mut arena = Vec::new();
        assert_eq!(decode(&enc.contigs, &enc.layout, &[], &mismatch_stream(&enc.mismatches), &mut arena).unwrap(), refs);
    }

    #[test]
    fn up_to_eight_differing_bases_stay_with_enough_overlap() {
        let mut r = rng(79);
        let genome: Vec<u8> = (0..400).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts: Vec<usize> = (30..54).step_by(3).collect();
        let other = |c: u8| if c == b'A' { b'C' } else { b'A' };
        // Read 3 differs in three bases, read 5 in eight, and the last read,
        // 7, in nine. Each overlaps the contig in 147 bases.
        let three = [10usize, 70, 140];
        let eight: Vec<usize> = (5..147).step_by(20).collect();
        let nine: Vec<usize> = (0..90).step_by(10).collect();
        assert_eq!((eight.len(), nine.len()), (MOST_DIFFER, MOST_DIFFER + 1));
        for flipped in [false, true] {
            let mut reads = pile(&genome, &starts, 150);
            for (read, places) in [(3, &three[..]), (5, &eight[..]), (7, &nine[..])] {
                places.iter().for_each(|&p| reads[read][p] = other(reads[read][p]));
            }
            if flipped {
                reads.iter_mut().for_each(|x| {
                    let mut back = Vec::new();
                    push_flipped(&mut back, x);
                    *x = back;
                });
            }
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            let offset = |j: usize| 60 - starts[j];
            let enc = encode(&refs, &|_| true, &offset, &|_| flipped, &|_| 0, &|_| true);
            assert_eq!(enc.contigs.iter().filter(|&&c| c == b'\n').count(), 2, "only read 7 starts a new contig");
            assert_eq!(enc.merged, reads.len() - 2);
            // In the read as given, from left to right.
            let expected: Vec<Mismatch> = [(3u32, &three[..]), (5, &eight[..])]
                .iter()
                .flat_map(|&(read, places)| {
                    let mut at: Vec<usize> = places.iter().map(|&p| if flipped { 149 - p } else { p }).collect();
                    at.sort_unstable();
                    at.into_iter().map(move |p| (read, p))
                })
                .map(|(read, p)| Mismatch { read, at: p as u32, base: reads[read as usize][p] })
                .collect();
            assert_eq!(enc.mismatches, expected);
            let stream = mismatch_stream(&enc.mismatches);
            let mut arena = Vec::new();
            assert_eq!(decode(&enc.contigs, &enc.layout, &[], &stream, &mut arena).unwrap(), refs);
        }
        // Three differing bases need 48 bases of overlap: a read that
        // overlaps the contig in 47 starts a new one, with 48 it stays.
        for (step, contigs) in [(103usize, 2usize), (102, 1)] {
            let mut reads = pile(&genome, &[30, 30 + step], 150);
            [0usize, 20, 40].iter().for_each(|&p| reads[1][p] = other(reads[1][p]));
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            let offset = |j: usize| [140usize, 140 - step][j];
            let enc = encode(&refs, &|_| true, &offset, &|_| false, &|_| 0, &|_| true);
            assert_eq!(enc.contigs.iter().filter(|&&c| c == b'\n').count(), contigs, "an overlap of {} bases", 150 - step);
            let mut arena = Vec::new();
            assert_eq!(decode(&enc.contigs, &enc.layout, &[], &mismatch_stream(&enc.mismatches), &mut arena).unwrap(), refs);
        }
    }

    #[test]
    fn two_mismatches_stay_and_three_close_the_contig() {
        let mut r = rng(77);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts: Vec<usize> = (30..58).step_by(3).collect();
        let other = |c: u8| if c == b'A' { b'C' } else { b'A' };
        for flipped in [false, true] {
            let mut reads = pile(&genome, &starts, 40);
            // Read 3 differs in one base, read 8 in two, read 6 in three
            // (where read 7 does not reach, so that read 7 lies on read 6
            // exactly).
            reads[3][20] = other(reads[3][20]);
            (0..3).for_each(|i| reads[6][i] = other(reads[6][i]));
            reads[8][10] = other(reads[8][10]);
            reads[8][30] = other(reads[8][30]);
            if flipped {
                reads.iter_mut().for_each(|x| {
                    let mut back = Vec::new();
                    push_flipped(&mut back, x);
                    *x = back;
                });
            }
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            let offset = |j: usize| 60 - starts[j];
            let enc = encode(&refs, &|_| true, &offset, &|_| flipped, &|_| 0, &|_| true);
            assert_eq!(enc.contigs.iter().filter(|&&c| c == b'\n').count(), 2, "only read 6 starts a new contig");
            assert_eq!(enc.merged, reads.len() - 2);
            // Where they are in the read as given: from the other end if
            // flipped, and from left to right.
            let at: [u32; 3] = if flipped { [19, 9, 29] } else { [20, 10, 30] };
            let m = |read: u32, at: u32| Mismatch { read, at, base: reads[read as usize][at as usize] };
            assert_eq!(enc.mismatches, [m(3, at[0]), m(8, at[1]), m(8, at[2])]);
            // The contig holds what the first reads say, not read 3.
            let mut first: Vec<u8> = genome[30..].to_vec();
            first.truncate(enc.contigs.iter().position(|&c| c == b'\n').unwrap());
            assert_eq!(&enc.contigs[..first.len()], &first[..]);
            let stream = mismatch_stream(&enc.mismatches);
            let mut arena = Vec::new();
            assert_eq!(decode(&enc.contigs, &enc.layout, &[], &stream, &mut arena).unwrap(), refs);
            // Without the stream, reads 3 and 8 come back as their contigs have them.
            let plain = decode(&enc.contigs, &enc.layout, &[], &[], &mut arena).unwrap();
            assert!(plain[3] != refs[3] && plain[8] != refs[8] && plain[2] == refs[2]);
            // The second of read 8 is stored as its distance from the first.
            assert_eq!(stream, [&[MISMATCH_VERSION, 3, 3, 3, 5, 0, 3, at[0] as u8, at[1] as u8, 19, 3][..], &enc.mismatches.iter().map(|m| m.base).collect::<Vec<u8>>()[..]].concat());
            // One that is counted on past the end of its read is refused.
            let mut far = stream.clone();
            far[9] = 40;
            let err = decode(&enc.contigs, &enc.layout, &[], &far, &mut arena).unwrap_err();
            assert!(err.to_string().contains("outside its read"), "{err}");
            // Exact merging closes the contig at reads 3, 6 and 8 as well, and
            // reads 4 and 9 differ from the read before them there.
            let exact = encode(&refs, &|_| true, &offset, &|_| flipped, &|_| 0, &|_| false);
            assert!(exact.mismatches.is_empty());
            assert_eq!(exact.contigs.iter().filter(|&&c| c == b'\n').count(), 6);
            assert_eq!(decode(&exact.contigs, &exact.layout, &[], &[], &mut arena).unwrap(), refs);
        }
    }

    #[test]
    fn a_short_overlap_allows_fewer_mismatches() {
        let mut r = rng(31);
        let other = |c: u8| if c == b'A' { b'C' } else { b'A' };
        let a: Vec<u8> = (0..40).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let more: Vec<u8> = (0..20).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        // (bases of overlap, differences in it, is the read laid on)
        for (overlap, wrong, fits) in [
            (5, 0, true),
            (16, 1, false),
            (17, 1, true),
            (20, 1, true),
            (20, 2, false),
            (21, 2, true),
            (40, 2, true),
            (40, 3, false),
        ] {
            let mut b = [&a[40 - overlap..], &more[..]].concat();
            let places = [1, overlap - 2, overlap / 2];
            places[..wrong].iter().for_each(|&at| b[at] = other(b[at]));
            let refs: Vec<&[u8]> = vec![&a, &b];
            let enc = encode(&refs, &|_| true, &|j| [40 - overlap, 0][j], &|_| false, &|_| 0, &|_| true);
            assert_eq!(enc.merged, fits as usize, "overlap {overlap}, {wrong} wrong");
            let mut expected: Vec<Mismatch> = places[..wrong].iter().map(|&at| Mismatch { read: 1, at: at as u32, base: b[at] }).collect();
            expected.sort_by_key(|m| m.at);
            assert_eq!(enc.mismatches, if fits { expected } else { Vec::new() }, "overlap {overlap}, {wrong} wrong");
            let stream = mismatch_stream(&enc.mismatches);
            let none: &[u8] = &[];
            let mut arena = Vec::new();
            let given = if enc.mismatches.is_empty() { none } else { &stream[..] };
            assert_eq!(decode(&enc.contigs, &enc.layout, &[], given, &mut arena).unwrap(), refs);
        }
    }

    #[test]
    fn mismatches_round_trip() {
        let mut total = 0;
        for seed in 0..80 {
            let mut r = rng(900 + seed);
            let genome: Vec<u8> = (0..400).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
            let with_flips = seed % 3 == 0;
            let with_tails = seed % 2 == 0;
            // Groups of reads around an anchor each; some reads have one
            // wrong base, some two.
            let (mut reads, mut cut, mut groups, mut offsets, mut flips) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for _ in 0..(r() % 6) {
                let anchor = 40 + (r() % 300) as usize;
                let mut starts: Vec<usize> = (0..r() % 30).map(|_| anchor - 5 - (r() % 25) as usize).collect();
                starts.sort_unstable();
                for (i, &start) in starts.iter().enumerate() {
                    let len = 32 + (r() % 14) as usize;
                    let mut piece = genome[start..start + len].to_vec();
                    for _ in 0..[0, 0, 0, 1, 1, 2][(r() % 6) as usize] {
                        let at = (r() % len as u64) as usize;
                        piece[at] = b"ACGTN"[(r() % 5) as usize];
                    }
                    let flip = with_flips && r() % 2 == 0;
                    let mut read = Vec::new();
                    if flip {
                        push_flipped(&mut read, &piece);
                    } else {
                        read = piece;
                    }
                    cut.push(read.len());
                    if with_tails && r() % 3 == 0 {
                        read.extend((0..1 + r() % 9).map(|_| b"ACGT"[(r() % 4) as usize]));
                    }
                    reads.push(read);
                    groups.push(i > 0);
                    offsets.push(anchor - start);
                    flips.push(flip);
                }
            }
            let n = reads.len();
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            let heads: Vec<&[u8]> = reads.iter().zip(&cut).map(|(x, &c)| &x[..c]).collect();
            let tails_of = |order: &mut dyn Iterator<Item = usize>| -> Vec<u8> {
                order.filter(|&j| cut[j] < reads[j].len()).flat_map(|j| [&reads[j][cut[j]..], b"\n"].concat()).collect()
            };
            let tails = tails_of(&mut (0..n));
            let tail = |j: usize| reads[j].len() - cut[j];
            let enc = encode(&heads, &|j| groups[j], &|j| offsets[j], &|j| flips[j], &tail, &|_| true);
            total += enc.mismatches.len();
            assert!(enc.mismatches.windows(2).all(|w| (w[0].read, w[0].at) < (w[1].read, w[1].at)));
            let stream = mismatch_stream(&enc.mismatches);
            let mut arena = Vec::new();
            let none: &[u8] = &[];
            let given = if enc.mismatches.is_empty() { none } else { &stream[..] };
            assert_eq!(decode(&enc.contigs, &enc.layout, &tails, given, &mut arena).unwrap(), refs);
            // The same reads merge exactly into more contigs, or as many.
            let exact = encode(&heads, &|j| groups[j], &|j| offsets[j], &|j| flips[j], &tail, &|_| false);
            assert!(exact.merged <= enc.merged);
            // A damaged stream is an error or gives other reads; it never panics.
            for at in 0..stream.len() {
                assert!(decode(&enc.contigs, &enc.layout, &tails, &stream[..at], &mut arena).is_err() || at == 0, "cut at {at}");
                for delta in [1u8, 0x7f, 0x80, 0xff] {
                    let mut bad = stream.clone();
                    bad[at] = bad[at].wrapping_add(delta);
                    let _ = decode(&enc.contigs, &enc.layout, &tails, &bad, &mut arena);
                }
            }
            assert!(decode(&enc.contigs, &enc.layout, &tails, &[&stream[..], &[0]].concat(), &mut arena).is_err());
            if let Some(last) = enc.mismatches.last() {
                // For a read that is not there, beyond its read, a line end.
                for bad in [Mismatch { read: n as u32, ..*last }, Mismatch { at: 1000, ..*last }, Mismatch { base: b'\n', ..*last }] {
                    let mut all = enc.mismatches.clone();
                    *all.last_mut().unwrap() = bad;
                    assert!(decode(&enc.contigs, &enc.layout, &tails, &mismatch_stream(&all), &mut arena).is_err());
                }
            }
            // A second round keeps the mismatches with their reads.
            let noise: Vec<u64> = (0..64).map(|_| r()).collect();
            let key = |c: &[u8]| {
                let x = noise[(c.len() + c.first().map_or(0, |&b| b as usize)) % 64];
                Key { hash: x % 3, offset: (x >> 8) as usize % 9, flip: with_flips && x >> 20 & 1 == 1 }
            };
            let (second, order) = again(enc, &key, &tail);
            let expected: Vec<&[u8]> = order.iter().map(|&j| refs[j as usize]).collect();
            let tails = tails_of(&mut order.iter().map(|&j| j as usize));
            let stream = mismatch_stream(&second.mismatches);
            let given = if second.mismatches.is_empty() { none } else { &stream[..] };
            assert_eq!(decode(&second.contigs, &second.layout, &tails, given, &mut arena).unwrap(), expected);
        }
        assert!(total > 200, "the test data has mismatches: {total}");
    }

    #[test]
    fn a_lone_read_joins_with_one_mismatch_in_a_later_round() {
        let mut r = rng(123);
        let genome: Vec<u8> = (0..200).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let starts: Vec<usize> = (30..58).step_by(3).collect();
        // The lone read lies at 50..90 and differs at its base 10.
        let mut lone = genome[50..90].to_vec();
        lone[10] = if lone[10] == b'A' { b'C' } else { b'A' };
        // (the lone read as given, flipped in round 1, flipped in round 2, copies of it)
        for (given_flipped, flip1, flip2, copies) in
            [(false, false, false, 1), (true, true, false, 1), (true, false, true, 1), (false, false, false, 2), (true, false, true, 2)]
        {
            let mut reads = pile(&genome, &starts, 40);
            let l = if given_flipped { flipped(&lone) } else { lone.clone() };
            (0..copies).for_each(|_| reads.push(l.clone()));
            let refs: Vec<&[u8]> = reads.iter().map(|x| x.as_slice()).collect();
            let n = starts.len();
            // Round 1: the pile is one group, the lone read (and its copy) another.
            let first = encode(&refs, &|j| j != n, &|j| if j < n { 60 - starts[j] } else { 0 }, &|j| j >= n && flip1, &|_| 0, &|_| true);
            assert!(first.mismatches.is_empty());
            assert_eq!(first.contigs.iter().filter(|&&c| c == b'\n').count(), 2);
            // Round 2: both contigs have the same minimizer, at 60 of the genome.
            let key = |c: &[u8]| match c.len() {
                40 => Key { hash: 1, offset: 10, flip: flip2 },
                _ => Key { hash: 1, offset: 30, flip: false },
            };
            let (second, order) = again(first, &key, &|_| 0);
            let expected: Vec<&[u8]> = order.iter().map(|&j| refs[j as usize]).collect();
            let stream = mismatch_stream(&second.mismatches);
            let mut arena = Vec::new();
            let contigs = second.contigs.iter().filter(|&&c| c == b'\n').count();
            if copies == 1 {
                // It lies at 20, after the reads at 0, 3, ... 18; the place of
                // the mismatch is counted in the read as it was given.
                let at = if given_flipped { 29 } else { 10 };
                assert_eq!(second.mismatches, [Mismatch { read: 7, at, base: l[at as usize] }]);
                assert_eq!(order[7] as usize, n);
                assert_eq!(contigs, 1);
                assert_eq!(decode(&second.contigs, &second.layout, &[], &stream, &mut arena).unwrap(), expected);
            } else {
                // A contig of two reads joins only where every base agrees.
                assert!(second.mismatches.is_empty());
                assert_eq!(contigs, 2);
                assert_eq!(decode(&second.contigs, &second.layout, &[], &[], &mut arena).unwrap(), expected);
            }
        }
    }

    #[test]
    fn rounds_keep_mismatches_with_their_reads() {
        // Reads with wrong bases along a genome; round after round with real
        // minimizers, as fqzip does with -2.
        let (mut found, mut twice) = (0, 0);
        for seed in 0..30 {
            let mut r = rng(4000 + seed);
            let genome: Vec<u8> = (0..1500).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
            let both = seed % 2 == 0;
            let reads: Vec<Vec<u8>> = (0..300)
                .map(|_| {
                    let start = (r() % 1440) as usize;
                    let mut read = genome[start..start + 60].to_vec();
                    // One read in three has a wrong base, some have two.
                    for _ in 0..[0, 0, 0, 0, 1, 1, 1, 2, 2][(r() % 9) as usize] {
                        let at = (r() % 60) as usize;
                        read[at] = b"ACGT"[(r() % 4) as usize];
                    }
                    if both && r() % 2 == 0 { flipped(&read) } else { read }
                })
                .collect();
            let key1 = minimizer(15, both);
            let keys: Vec<Key> = reads.iter().map(|x| key1(x)).collect();
            let mut sorted: Vec<usize> = (0..reads.len()).collect();
            sorted.sort_by_key(|&j| (keys[j].hash, Reverse(keys[j].offset), keys[j].flip, j));
            let mut refs: Vec<&[u8]> = sorted.iter().map(|&j| reads[j].as_slice()).collect();
            let k = |j: usize| &keys[sorted[j]];
            let mut enc = encode(&refs, &|j| k(j - 1).hash == k(j).hash, &|j| k(j).offset, &|j| k(j).flip, &|_| 0, &|_| true);
            let mut arena = Vec::new();
            for round in 0..6 {
                let before = enc.mismatches.len();
                let seed_hash = minimizer(11 + round, both);
                let (next, order) = again(enc, &seed_hash, &|_| 0);
                refs = order.iter().map(|&j| refs[j as usize]).collect();
                assert!(next.mismatches.windows(2).all(|w| (w[0].read, w[0].at) < (w[1].read, w[1].at)));
                assert!(next.mismatches.len() >= before);
                found += next.mismatches.len() - before;
                if round == 5 {
                    twice += next.mismatches.windows(2).filter(|w| w[0].read == w[1].read).count();
                }
                let stream = mismatch_stream(&next.mismatches);
                let none: &[u8] = &[];
                let given = if next.mismatches.is_empty() { none } else { &stream[..] };
                assert_eq!(decode(&next.contigs, &next.layout, &[], given, &mut arena).unwrap(), refs);
                enc = next;
            }
        }
        assert!(found > 50, "later rounds lay lone reads on with a mismatch: {found}");
        assert!(twice > 5, "and some with two: {twice}");
    }

    #[test]
    fn lone_reads_go_last_in_file_order() {
        for seed in 0..40 {
            let mut r = rng(7000 + seed);
            let genome: Vec<u8> = (0..3000).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
            let both = seed % 2 == 0;
            let with_tails = seed % 3 == 0;
            let reads: Vec<Vec<u8>> = (0..200)
                .map(|_| {
                    let start = (r() % 2940) as usize;
                    let mut read = genome[start..start + 60].to_vec();
                    for _ in 0..[0, 0, 0, 1, 2, 5][(r() % 6) as usize] {
                        let at = (r() % 60) as usize;
                        read[at] = b"ACGT"[(r() % 4) as usize];
                    }
                    if both && r() % 2 == 0 { flipped(&read) } else { read }
                })
                .collect();
            let cut: Vec<usize> = reads.iter().map(|x| if with_tails && r() % 4 == 0 { x.len() - 1 - (r() % 9) as usize } else { x.len() }).collect();
            let key1 = minimizer(15, both);
            let keys: Vec<Key> = (0..reads.len()).map(|j| key1(&reads[j][..cut[j]])).collect();
            let mut sorted: Vec<usize> = (0..reads.len()).collect();
            sorted.sort_by_key(|&j| (keys[j].hash, Reverse(keys[j].offset), keys[j].flip, j));
            let heads: Vec<&[u8]> = sorted.iter().map(|&j| &reads[j][..cut[j]]).collect();
            let k = |j: usize| &keys[sorted[j]];
            let tail = |j: usize| reads[sorted[j]].len() - cut[sorted[j]];
            let enc = encode(&heads, &|j| k(j - 1).hash == k(j).hash, &|j| k(j).offset, &|j| k(j).flip, &tail, &|_| true);
            let (before, merged) = (enc.contigs.len(), enc.merged);
            // The number of a read in the "file" is its number in `reads`.
            let (last, order, lone) = lone_last(enc, &|j| sorted[j] as u64, &tail, if seed % 2 == 0 { Follow::Alike } else { Follow::Nothing });
            assert_eq!((last.contigs.len(), last.merged), (before, merged));
            // No read that is alone is flipped, and of the reads of a contig
            // at most half are.
            {
                let mut layout = Layout::open(&last.layout).unwrap();
                let mut groups: Vec<(usize, usize)> = Vec::new();
                for j in 0..layout.n as usize {
                    if layout.next().unwrap().0 == 0 {
                        groups.push((0, 0));
                    }
                    let group = groups.last_mut().unwrap();
                    *group = (group.0 + 1, group.1 + layout.flipped(j) as usize);
                }
                assert!(groups.iter().all(|&(reads, flipped)| 2 * flipped <= reads), "seed {seed}");
                // The layout says so if no read is flipped at all.
                assert_eq!(groups.iter().any(|&(_, flipped)| flipped > 0), last.layout[0] % 2 == 0, "seed {seed}");
            }
            let file: Vec<usize> = order.iter().map(|&j| sorted[j as usize]).collect();
            let mut seen = file.clone();
            seen.sort_unstable();
            assert!(seen.iter().copied().eq(0..reads.len()), "every read once");
            // The lone reads: at the end, by rising number; as many as there
            // are contigs of one read.
            let n = reads.len();
            assert!(file[n - lone..].windows(2).all(|w| w[0] < w[1]));
            assert!(lone > 0 && lone < n, "seed {seed}: {lone} alone");
            let tails: Vec<u8> = file.iter().filter(|&&j| cut[j] < reads[j].len()).flat_map(|&j| [&reads[j][cut[j]..], b"\n"].concat()).collect();
            let stream = mismatch_stream(&last.mismatches);
            let none: &[u8] = &[];
            let given = if last.mismatches.is_empty() { none } else { &stream[..] };
            let mut arena = Vec::new();
            let back = decode(&last.contigs, &last.layout, &tails, given, &mut arena).unwrap();
            let expected: Vec<&[u8]> = file.iter().map(|&j| reads[j].as_slice()).collect();
            assert_eq!(back, expected);
            // Done once more, it gives the same reads again, in the order it says.
            let (again, order2, _) = lone_last(Encoded { contigs: last.contigs.clone(), layout: last.layout.clone(), mismatches: last.mismatches.clone(), merged }, &|j| file[j] as u64, &|j| reads[file[j]].len() - cut[file[j]], Follow::Alike);
            let file2: Vec<usize> = order2.iter().map(|&j| file[j as usize]).collect();
            let tails: Vec<u8> = file2.iter().filter(|&&j| cut[j] < reads[j].len()).flat_map(|&j| [&reads[j][cut[j]..], b"\n"].concat()).collect();
            let stream = mismatch_stream(&again.mismatches);
            let given = if again.mismatches.is_empty() { none } else { &stream[..] };
            let mut arena = Vec::new();
            let back = decode(&again.contigs, &again.layout, &tails, given, &mut arena).unwrap();
            let expected: Vec<&[u8]> = file2.iter().map(|&j| reads[j].as_slice()).collect();
            assert_eq!(back, expected);
        }
    }

    #[test]
    fn contigs_that_are_alike_follow_each_other() {
        let mut state = 7u64;
        let mut r = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            state >> 33
        };
        let mut random = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[(r() % 4) as usize]).collect() };
        let (x, y) = (random(200), random(200));
        // Contig 2 overlaps contig 0; the lone read (contig 3) lies in
        // contig 1, on the other strand. Contig 1 has nothing of 0 and 2.
        let mut pieces = Vec::new();
        picked_pieces(&x, 0, &mut pieces);
        assert!(pieces.len() > 3 && pieces.len() < 40, "about one piece in 16 of 174: {}", pieces.len());
        let c2 = [&x[60..], &random(60)[..]].concat();
        let c3 = flipped(&y[30..180]);
        let lines: Vec<&[u8]> = vec![&x, &y, &c2, &c3];
        let contig = [0u32, 0, 1, 1, 2, 2, 3];
        let (walk, left) = follow_alike(vec![0, 1, 2, 3, 4, 5], vec![6], &[2, 2, 2, 1], &|j| contig[j as usize], &lines);
        assert_eq!((walk, left), (vec![0, 1, 4, 5, 2, 3, 6], vec![]));
        // Contigs with nothing in common stay as they are, and the lone read is left.
        let z = random(150);
        let lines: Vec<&[u8]> = vec![&x, &y, &z, &z[..20]];
        let (walk, left) = follow_alike(vec![0, 1, 2, 3, 4, 5], vec![6], &[2, 2, 2, 1], &|j| contig[j as usize], &lines);
        assert_eq!((walk, left), (vec![0, 1, 2, 3, 4, 5], vec![6]));
    }

}
