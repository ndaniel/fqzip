// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Context-model coding of quality strings.
//!
//! A quality value is easy to guess from what came just before it in the
//! same read. For every quality the coder looks at a context:
//!   - the previous quality,
//!   - the larger of the two qualities before that,
//!   - how far into the read we are (one of 16 places, chosen for the
//!     reads: runs of positions at which the qualities behave alike),
//!   - how much the qualities of this read have jumped around lately,
//! and keeps, per context, running statistics of which quality followed. The
//! quality is then written with an arithmetic (range) coder using those
//! statistics, so likely values cost a fraction of a bit. The decoder builds
//! the same statistics as it goes and so needs nothing but the read lengths.
//!
//! Reads are coded in blocks of about 32 MB of qualities. A block starts with
//! fresh statistics, so blocks are coded independently, on all threads, and
//! the result does not depend on the number of threads. Each block carries a
//! CRC-32 of its qualities.
//!
//! A quality is coded as a few yes/no decisions, and every decision costs
//! time. So they are asked in the order of a Huffman code over how often
//! each quality occurs: a frequent quality takes one or two.
//!
//! Layout (integers little-endian):
//!   u8   format version (5)
//!   u8   K = number of distinct quality bytes (0..=64), then those K bytes
//!   K bytes: for each quality, the number of decisions it takes
//!   15 × u16: the positions where the places 1 to 15 start
//!   u8   the jumps of a read are told apart in steps of 2 to this power
//!   u64  number of blocks
//!   per block: u64 reads, u64 qualities, u64 coded bytes, u32 CRC-32
//!   the coded bytes of all blocks

use std::io;

use rayon::prelude::*;

const VERSION: u8 = 5;
/// A position in the read is one of this many places.
const PLACES: usize = 16;
/// Positions from this one on are in the place of the one before.
/// (It was 256: the last 46 qualities of a read of 301 bases then shared a
/// place, and the places were fitted to the first 256 positions. With 512
/// the archive of 2.85 M reads of 301 bases is 1.4% smaller, that of their
/// mates 0.14%.)
const POSITIONS: usize = 512;
/// More distinct quality bytes than this are not handled (the caller then
/// stores the qualities another way).
pub const MAX_SYMBOLS: usize = 64;
/// Qualities per block.
const BLOCK: usize = 32 << 20;
/// A counter stops slowing down after this many uses.
const COUNT_LIMIT: u16 = 255;

/// Step size of a counter that was used n times: about 1 / (n + 1.5), as a
/// fraction of 65536. Big steps while a context is new, small ones later.
const RATE: [u32; COUNT_LIMIT as usize + 1] = {
    let mut t = [0u32; COUNT_LIMIT as usize + 1];
    let mut n = 0;
    while n < t.len() {
        t[n] = 131072 / (2 * n as u32 + 3);
        n += 1;
    }
    t
};

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("quality stream: {msg}"))
}

/// One yes/no decision: `p` is the chance of a 0 bit out of 65536, `n` how
/// often the counter was used (up to COUNT_LIMIT).
#[derive(Clone, Copy)]
pub(crate) struct Counter {
    p: u16,
    n: u16,
}

impl Counter {
    /// A counter that was never used: both bits equally likely.
    pub(crate) const NEW: Counter = Counter { p: 32768, n: 0 };
    /// Chance of a 0 bit out of 4096, never 0 or 4096.
    #[inline(always)]
    pub(crate) fn p12(self) -> u32 {
        ((self.p as u32) >> 4).clamp(1, 4095)
    }
    /// Towards 65535 after a 0 bit and towards 0 after a 1 bit, by the
    /// fraction RATE of the way. Written without a branch on the bit, which
    /// the processor cannot foresee where a bit costs most.
    #[inline(always)]
    pub(crate) fn update(&mut self, bit: u32) {
        debug_assert!(bit <= 1);
        let rate = RATE[self.n as usize];
        let one = 0u32.wrapping_sub(bit); // all ones after a 1 bit
        // The way left: 65535 - p after a 0 bit, p after a 1 bit.
        let way = (self.p as u32 ^ 0xFFFF) ^ (one & 0xFFFF);
        let step = (way * rate) >> 16;
        // p + step after a 0 bit, p - step after a 1 bit.
        self.p = (self.p as u32).wrapping_add((step ^ one).wrapping_sub(one)) as u16;
        self.n += (self.n < COUNT_LIMIT) as u16;
    }
}

/// Binary range coder with carry propagation (the scheme used by LZMA).
pub(crate) struct Encoder {
    low: u64,
    range: u32,
    cache: u8,
    pending: u64,
    out: Vec<u8>,
}

impl Encoder {
    pub(crate) fn new() -> Self {
        Self::with_capacity(0)
    }
    /// `bytes`: about how many the output will take, so that it need not
    /// grow while it is written.
    pub(crate) fn with_capacity(bytes: usize) -> Self {
        Encoder { low: 0, range: u32::MAX, cache: 0, pending: 1, out: Vec::with_capacity(bytes) }
    }
    /// A 0 bit takes the lower part of the range, `bound` wide, a 1 bit the
    /// rest. Written without a branch on the bit (see Counter::update).
    #[inline(always)]
    pub(crate) fn encode(&mut self, p0: u32, bit: u32) {
        debug_assert!(bit <= 1);
        let bound = (self.range >> 12) * p0;
        let one = 0u32.wrapping_sub(bit); // all ones for a 1 bit
        self.low += (bound & one) as u64;
        // bound for a 0 bit, range - bound for a 1 bit.
        self.range = bound.wrapping_add(self.range.wrapping_sub(bound).wrapping_sub(bound) & one);
        while self.range < (1 << 24) {
            self.range <<= 8;
            self.shift_low();
        }
    }
    #[inline(always)]
    fn shift_low(&mut self) {
        let low = self.low;
        if (low as u32) < 0xFF00_0000 || (low >> 32) != 0 {
            let carry = (low >> 32) as u8;
            self.out.push(self.cache.wrapping_add(carry));
            // Bytes of 0xFF that waited to see whether a carry comes (rare).
            if self.pending > 1 {
                self.flush_pending(carry);
            }
            self.pending = 0;
            self.cache = (low >> 24) as u8;
        }
        self.pending += 1;
        self.low = (low & 0x00FF_FFFF) << 8;
    }
    #[cold]
    #[inline(never)]
    fn flush_pending(&mut self, carry: u8) {
        for _ in 1..self.pending {
            self.out.push(0xFFu8.wrapping_add(carry));
        }
    }
    pub(crate) fn finish(mut self) -> Vec<u8> {
        for _ in 0..5 {
            self.shift_low();
        }
        self.out
    }
}

pub(crate) struct Decoder<'a> {
    code: u32,
    range: u32,
    input: &'a [u8],
    pos: usize,
}

impl<'a> Decoder<'a> {
    pub(crate) fn new(input: &'a [u8]) -> io::Result<Self> {
        // The first byte the encoder writes is always 0.
        if input.first() != Some(&0) {
            return Err(corrupt("damaged data"));
        }
        let mut d = Decoder { code: 0, range: u32::MAX, input, pos: 1 };
        for _ in 0..4 {
            d.code = (d.code << 8) | d.next();
        }
        Ok(d)
    }
    /// Past the end the input reads as zeros; the block's CRC catches that.
    #[inline(always)]
    fn next(&mut self) -> u32 {
        let b = self.input.get(self.pos).copied().unwrap_or(0);
        self.pos += 1;
        b as u32
    }
    #[inline(always)]
    pub(crate) fn decode(&mut self, p0: u32) -> u32 {
        let bound = (self.range >> 12) * p0;
        // With a branch, unlike the encoder: the next counter cannot be
        // looked up before this bit is known, and a guess at the bit lets
        // the processor go on with it (measured: slower without).
        let bit = if self.code < bound {
            self.range = bound;
            0
        } else {
            self.code -= bound;
            self.range -= bound;
            1
        };
        while self.range < (1 << 24) {
            self.range <<= 8;
            self.code = (self.code << 8) | self.next();
        }
        bit
    }
}

/// Where the places 1 to 15 of a read start, for these reads. The qualities
/// change most over the first bases of a read (the sequencer has not settled
/// yet), so the first position has a place of its own and the next ones
/// narrow places; what is left of the read is cut into ten equal parts.
/// (Measured: with 16 places of 16 positions each, as before, a read of 62
/// bases used four places and its first 16 qualities shared one; the
/// archives of five files got 0.6% to 10% smaller with these.) The read
/// length is the one that reads holding 99% of the qualities do not exceed,
/// so that a few long reads do not stretch the parts.
fn places_of(reads: &[&[u8]]) -> [u16; PLACES - 1] {
    let length = read_length(reads);
    const FIRST: [usize; 6] = [1, 2, 3, 5, 8, 12];
    let rest = length.max(22) - FIRST[5];
    std::array::from_fn(|i| match FIRST.get(i) {
        Some(&start) => start as u16,
        None => (FIRST[5] + (i - 5) * rest / 10).min(POSITIONS - 1) as u16,
    })
}

/// The length that the reads holding 99% of the qualities do not exceed
/// (a read longer than 512 counts as one of 512; 0 without qualities).
fn read_length(reads: &[&[u8]]) -> usize {
    // How many qualities are in reads of each length (the longest together).
    let mut held = [0u64; POSITIONS + 1];
    for read in reads {
        held[read.len().min(POSITIONS)] += read.len() as u64;
    }
    let total: u64 = held.iter().sum();
    let (mut length, mut below) = (0, 0u64);
    while length < POSITIONS && (below + held[length]) * 100 < total * 99 {
        below += held[length];
        length += 1;
    }
    length
}

/// The reads that the places and the step of the jumps are chosen from:
/// about this many, evenly spread over all.
const SAMPLE: usize = 16384;
/// The sample is every n-th read, with n this at least.
const SAMPLE_STEP: usize = 16;

/// Places fitted to the reads: the first position alone, the others cut
/// into 15 runs so that the qualities of a run are as alike as they can be.
/// How alike: the entropy of a quality given the one before it, counted
/// over the run in a sample of the reads; the cut with the smallest sum is
/// found by trying every one (dynamic programming). None if the reads are
/// too short to fill the places.
/// (Measured against `places_of`: where the qualities change at positions
/// that the rule cannot know, as at base 101 of one file of 150 bases with
/// 38 distinct qualities, the archive is 0.7% smaller; four other files
/// 0.06% to 0.1%.)
fn learned_places(k: usize, number: &[u8; 256], sample: &[&[u8]]) -> Option<[u16; PLACES - 1]> {
    // How often quality q follows quality q1 at each position (q1 of the
    // first position: 0, as in the model).
    let mut count = vec![0u32; POSITIONS * k * k];
    let mut longest = 0;
    for read in sample {
        let mut q1 = 0;
        for (pos, &b) in read.iter().enumerate() {
            let pos = pos.min(POSITIONS - 1);
            let q = number[b as usize] as usize;
            count[(pos * k + q1) * k + q] += 1;
            q1 = q;
            longest = longest.max(pos + 1);
        }
    }
    let runs = PLACES - 1;
    if longest < runs + 1 {
        return None;
    }
    // The pairs that occur at each position, to add a position to a run
    // without going through all pairs.
    let seen: Vec<Vec<(u32, u32)>> = (0..longest)
        .map(|pos| count[pos * k * k..(pos + 1) * k * k].iter().enumerate().filter(|(_, &c)| c > 0).map(|(pair, &c)| (pair as u32, c)).collect())
        .collect();
    // cost[i][j]: the positions i..j as one run: the sum over q1 of
    // n(q1) log n(q1), less the sum over the pairs of n log n.
    let weigh = |n: u32| if n == 0 { 0.0 } else { n as f64 * (n as f64).log2() };
    let cost: Vec<Vec<f64>> = (0..longest)
        .into_par_iter()
        .map(|i| {
            let mut row = vec![0f64; longest + 1];
            if i == 0 {
                return row;
            }
            let (mut pairs, mut before) = (vec![0u32; k * k], vec![0u32; k]);
            let mut sum = 0f64;
            for j in i + 1..=longest {
                for &(pair, c) in &seen[j - 1] {
                    let (pair, q1) = (pair as usize, pair as usize / k);
                    sum += weigh(before[q1] + c) - weigh(before[q1]) - weigh(pairs[pair] + c) + weigh(pairs[pair]);
                    before[q1] += c;
                    pairs[pair] += c;
                }
                row[j] = sum;
            }
            row
        })
        .collect();
    // best[r][j]: the positions 1..j in r runs; from[r][j]: where the last
    // of them starts.
    let mut best = vec![vec![f64::INFINITY; longest + 1]; runs + 1];
    let mut from = vec![vec![0usize; longest + 1]; runs + 1];
    best[0][1] = 0.0;
    for r in 1..=runs {
        for j in r + 1..=longest {
            for i in r..j {
                let c = best[r - 1][i] + cost[i][j];
                if c < best[r][j] {
                    (best[r][j], from[r][j]) = (c, i);
                }
            }
        }
    }
    let mut starts = [0u16; PLACES - 1];
    let mut j = longest;
    for r in (1..=runs).rev() {
        j = from[r][j];
        starts[r - 1] = j as u16;
    }
    Some(starts)
}

/// The places and the step of the jumps for these reads. The step follows
/// the reads' length and qualities (`step_of`). The places are the fitted
/// ones if they code a sample of the reads in fewer bytes than those of the
/// rule (`places_of`), which are kept otherwise.
fn choose(k: usize, number: &[u8; 256], tree: &Tree, reads: &[&[u8]]) -> ([u16; PLACES - 1], u32) {
    let rule = places_of(reads);
    let shift = step_of(k, read_length(reads));
    // At most a sixteenth of the reads: the sample is coded twice, which
    // should stay small against coding the reads (measured: with every read
    // of a small block in the sample, 24% more time to compress in blocks
    // of 1 MB, and 5% with a sixteenth; the archive is 0.1% larger).
    let sample: Vec<&[u8]> = reads.iter().step_by((reads.len() / SAMPLE).max(SAMPLE_STEP)).copied().collect();
    let Some(fitted) = learned_places(k, number, &sample).filter(|fitted| *fitted != rule) else { return (rule, shift) };
    let size = |places: &[u16; PLACES - 1]| encode_block(k, number, tree, places, shift, &sample).0.len();
    let (with_rule, with_fitted) = rayon::join(|| size(&rule), || size(&fitted));
    (if with_fitted < with_rule { fitted } else { rule }, shift)
}

/// The place of every position: the number of places that start at or
/// before it.
fn place_table(starts: &[u16; PLACES - 1]) -> [u8; POSITIONS] {
    std::array::from_fn(|pos| starts.iter().filter(|&&start| start as usize <= pos).count() as u8)
}

/// The statistics of one block and the context of the read being coded.
/// Qualities are numbered 0..k in the order of their byte values.
///
/// `STEP` says in what steps the jumps of a read are told apart (2 to that
/// power). It is known when the program is built, not looked up for every
/// quality: the decoder cannot work out the context of a quality before it
/// has the one before, so every operation on that way is time for each
/// quality. `STEP` is `ANY_STEP` for a step that is in `shift`.
struct Model<const STEP: u32> {
    counters: Vec<Counter>,
    /// The place of each position in the read.
    places: [u8; POSITIONS],
    k: u32,
    /// A context owns 2^depth counters: decision `d` is counter `d - 1`.
    depth: u32,
    q1: u32,
    q2: u32,
    q3: u32,
    pos: u32,
    jumps: u32,
    /// The jumps are told apart in steps of 2 to this power, if `STEP` does
    /// not say.
    shift: u32,
}

/// For `STEP`: the step is the model's `shift`.
const ANY_STEP: u32 = u32::MAX;

/// The powers a stream may name.
const MAX_SHIFT: u32 = 15;

/// The power the encoder takes, for reads of this length (as `read_length`
/// gives it) with `k` distinct qualities. Measured: 2 was the best of 1 to
/// 4 for two files of 62 bases with 6 distinct qualities and one of 150
/// with 8; 3 for one of 150 bases with 38 (their numbers differ by more);
/// 1 for one of 21 bases, where the jumps have little time to add up.
/// (Trying the powers on a sample of the reads does not find these: with
/// less to learn from, a smaller power than the best one codes the sample
/// smallest.)
fn step_of(k: usize, length: usize) -> u32 {
    if length < 32 {
        1
    } else if k > 10 {
        3
    } else {
        2
    }
}

/// Bits for the decisions of a context, at least one: `k` quality numbers
/// have `k - 1` decisions, which are numbered from 1 and lie at 0 to
/// `k - 2`. So 33 numbers take 32 counters and not 64 (2.85 M reads of 301
/// bases with 33 values: 8% less CPU time to decompress, 57.4 to 53.0 s).
fn depth_of(k: usize) -> u32 {
    (32 - (k.max(2) as u32 - 2).leading_zeros()).max(1)
}

impl<const STEP: u32> Model<STEP> {
    fn new(k: usize, places: &[u16; PLACES - 1], shift: u32) -> Self {
        let depth = depth_of(k);
        let k = k.max(1) as u32;
        let contexts = (k * k * PLACES as u32 * 4) as usize;
        Model { counters: vec![Counter::NEW; contexts << depth], places: place_table(places), k, depth, q1: 0, q2: 0, q3: 0, pos: 0, jumps: 0, shift }
    }
    #[inline(always)]
    fn start_read(&mut self) {
        (self.q1, self.q2, self.q3, self.pos, self.jumps) = (0, 0, 0, 0, 0);
    }
    /// Index of the first counter of the current context.
    #[inline(always)]
    fn base(&self) -> usize {
        let older = self.q2.max(self.q3);
        let place = self.places[(self.pos as usize).min(POSITIONS - 1)] as u32;
        let rough = (self.jumps >> if STEP == ANY_STEP { self.shift } else { STEP }).min(3);
        ((((self.q1 * self.k + older) * PLACES as u32 + place) * 4 + rough) as usize) << self.depth
    }
    /// A jump is the difference of a quality's number to the one before.
    /// The jumps are added up, and at every 16th position what was added
    /// up so far is halved before the jump of that position is added, so
    /// that a read whose qualities have settled is told from one that is
    /// still jumping. (Never halved, nearly every read of 150 bases with
    /// many distinct qualities is in the roughest of the four groups by its
    /// end, and stays there.)
    ///
    /// The halving works on the sum as it was, which is there before the
    /// quality is: the way from a decoded quality to the context of the
    /// next one stays one addition long. A sum that loses a sixteenth with
    /// every quality, `jumps - ((jumps + 8) >> 4) + 16 * jump`, gave
    /// archives up to 0.17% smaller, but took 5% to 10% more CPU time to
    /// decompress.
    #[inline(always)]
    fn push(&mut self, q: u32) {
        if self.pos > 0 {
            self.jumps = (self.jumps >> (self.pos & 15 == 0) as u32) + q.abs_diff(self.q1);
        }
        (self.q3, self.q2, self.q1) = (self.q2, self.q1, q);
        self.pos += 1;
    }
}

/// An answer that has this bit leads to a quality: the other bits are its
/// number.
const LEAF: u8 = 0x80;

/// The order in which the yes/no decisions about a quality are asked: a
/// binary tree with the qualities at its leaves. A quality that is frequent
/// sits near the root and takes few decisions, and every decision costs
/// time: where one quality is three in four of all, a quality takes 1.3
/// decisions on average and not 3.
struct Tree {
    /// For decision n (the first one is 1, there is no 0) and its answer:
    /// the decision that comes next, or LEAF + a quality.
    next: [[u8; 2]; MAX_SYMBOLS],
    /// Where the way to quality q starts in `steps`; one more at the end.
    starts: Vec<u16>,
    /// The decisions on the way to a quality, and their answers.
    steps: Vec<(u8, u8)>,
    /// No decision at all: there is one quality only.
    single: bool,
}

impl Tree {
    /// The ways to the first `k` qualities, read off `next`.
    fn with_ways(next: [[u8; 2]; MAX_SYMBOLS], k: usize, single: bool) -> Tree {
        let mut ways: Vec<Vec<(u8, u8)>> = vec![Vec::new(); k];
        if !single && k > 0 {
            // (decision, the way that leads to it)
            let mut open: Vec<(u8, Vec<(u8, u8)>)> = vec![(1, Vec::new())];
            while let Some((node, way)) = open.pop() {
                for answer in 0..2u8 {
                    let mut way = way.clone();
                    way.push((node, answer));
                    match next[node as usize][answer as usize] {
                        to if to & LEAF == 0 => open.push((to, way)),
                        to if ((to & !LEAF) as usize) < k => ways[(to & !LEAF) as usize] = way,
                        _ => {}
                    }
                }
            }
        }
        let mut starts = vec![0u16];
        let mut steps = Vec::new();
        for way in &ways {
            steps.extend_from_slice(way);
            starts.push(steps.len() as u16);
        }
        Tree { next, starts, steps, single }
    }

    /// The tree in which quality q takes `lens[q]` decisions: the canonical
    /// code of those lengths (shorter ones first, then by number), its
    /// decisions numbered level by level from the root, so that the ones
    /// asked most lie together. None if no tree has those lengths.
    fn of_lengths(lens: &[u8]) -> Option<Tree> {
        let k = lens.len();
        if k <= 1 {
            return lens.iter().all(|&len| len == 0).then(|| Tree::with_ways([[0; 2]; MAX_SYMBOLS], k, true));
        }
        // Every leaf at a depth of 1 to 63, and the leaves fill the tree.
        if k > MAX_SYMBOLS || lens.iter().any(|&len| len == 0 || len > 63) || lens.iter().map(|&len| 1u128 << (63 - len)).sum::<u128>() != 1 << 63 {
            return None;
        }
        let mut order: Vec<usize> = (0..k).collect();
        order.sort_by_key(|&q| (lens[q], q));
        // The tree as it grows: for a decision and its answer, the decision
        // it leads to (0: not there yet) or LEAF + the quality.
        let mut grown: Vec<[u32; 2]> = vec![[0; 2]];
        const QUALITY: u32 = 1 << 31;
        let (mut code, mut len) = (0u64, lens[order[0]]);
        for &q in &order {
            code <<= lens[q] - len;
            len = lens[q];
            let mut node = 0usize;
            for bit in (0..len).rev() {
                let answer = (code >> bit & 1) as usize;
                if bit == 0 {
                    grown[node][answer] = QUALITY | q as u32;
                } else {
                    if grown[node][answer] == 0 {
                        grown.push([0; 2]);
                        grown[node][answer] = grown.len() as u32 - 1;
                    }
                    node = grown[node][answer] as usize;
                }
            }
            code += 1;
        }
        if grown.iter().flatten().any(|&to| to == 0) {
            return None;
        }
        // Numbered level by level; a full tree of k leaves has k - 1
        // decisions.
        let mut number = vec![0u8; grown.len()];
        let mut level = vec![0usize];
        let mut numbered = 0u8;
        while !level.is_empty() {
            let mut below = Vec::new();
            for &node in &level {
                numbered += 1;
                number[node] = numbered;
                below.extend(grown[node].iter().filter(|&&to| to & QUALITY == 0).map(|&to| to as usize));
            }
            level = below;
        }
        let mut next = [[0u8; 2]; MAX_SYMBOLS];
        for (node, answers) in grown.iter().enumerate() {
            for (answer, &to) in answers.iter().enumerate() {
                next[number[node] as usize][answer] = if to & QUALITY != 0 { LEAF | (to & !QUALITY) as u8 } else { number[to as usize] };
            }
        }
        Some(Tree::with_ways(next, k, false))
    }

    /// The decisions on the way to quality q, and their answers.
    #[inline(always)]
    fn way(&self, q: u32) -> &[(u8, u8)] {
        &self.steps[self.starts[q as usize] as usize..self.starts[q as usize + 1] as usize]
    }
}

/// How many decisions each quality gets, from how often each occurs (none
/// of them never): the lengths of a Huffman code, which make the decisions
/// per quality the fewest on average. Two that are equally frequent are
/// told apart by the smallest quality number among them, so the lengths are
/// the same wherever they are worked out.
fn code_lengths(counts: &[u64]) -> Vec<u8> {
    let mut lens = vec![0u8; counts.len()];
    // (how often, smallest number, the qualities) of every group.
    let mut groups: Vec<(u64, usize, Vec<usize>)> = counts.iter().enumerate().map(|(q, &count)| (count, q, vec![q])).collect();
    while groups.len() > 1 {
        // The two rarest groups become one, a decision further from the root.
        groups.sort_by(|a, b| (b.0, b.1).cmp(&(a.0, a.1)));
        let (a, b) = (groups.pop().unwrap(), groups.pop().unwrap());
        let mut qualities = a.2;
        qualities.extend(b.2);
        for &q in &qualities {
            lens[q] += 1;
        }
        groups.push((a.0 + b.0, a.1.min(b.1), qualities));
    }
    lens
}

/// Ask for `table[at]` to be brought into the cache; changes nothing.
#[inline(always)]
fn fetch<T>(table: &[T], at: usize) {
    #[cfg(target_arch = "x86_64")]
    if at < table.len() {
        // SAFETY: a prefetch reads nothing and cannot fault; the address is
        // inside the slice.
        unsafe { std::arch::x86_64::_mm_prefetch(table.as_ptr().add(at) as *const i8, std::arch::x86_64::_MM_HINT_T0) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (table, at);
}

/// The encoder asks for the counters of a quality this many qualities
/// before it codes it.
const AHEAD: usize = 4;

/// Calls `$run::<STEP>($($arg),*, shift)` for this step of the jumps: the
/// steps that the encoder takes (`step_of`: 1, 2, 3) each have a copy of
/// the code.
macro_rules! with_step {
    ($shift:expr, $run:ident($($arg:expr),*)) => {
        match $shift {
            1 => $run::<1>($($arg),*, 1),
            2 => $run::<2>($($arg),*, 2),
            3 => $run::<3>($($arg),*, 3),
            shift => $run::<ANY_STEP>($($arg),*, shift),
        }
    };
}

fn encode_block(k: usize, number: &[u8; 256], tree: &Tree, places: &[u16; PLACES - 1], shift: u32, reads: &[&[u8]]) -> (Vec<u8>, u32) {
    with_step!(shift, encode_block_as(k, number, tree, places, reads))
}

fn encode_block_as<const STEP: u32>(k: usize, number: &[u8; 256], tree: &Tree, places: &[u16; PLACES - 1], reads: &[&[u8]], shift: u32) -> (Vec<u8>, u32) {
    let mut m = Model::<STEP>::new(k, places, shift);
    let symbols: usize = reads.iter().map(|r| r.len()).sum();
    let mut rc = Encoder::with_capacity(symbols / 2);
    let mut crc = crc32fast::Hasher::new();
    let depth = m.depth;
    // With many distinct qualities the counters are far larger than the
    // cache, and which ones a quality needs is known from the qualities
    // before it: all of them at hand here, though not when decoding. So the
    // contexts of a read are worked out first, and the counters of a quality
    // are asked for while the ones before it are coded. A context's first 16
    // counters share a line of the cache (they are the decisions asked
    // most); the others are asked for one by one, on the way to the quality.
    let far = (std::mem::size_of::<Counter>() << depth) * (k * k * PLACES * 4) > (1 << 18);
    // (first counter of the context, number of the quality) per quality.
    let mut plan: Vec<(u32, u32)> = Vec::new();
    for read in reads {
        crc.update(read);
        m.start_read();
        plan.clear();
        for &byte in *read {
            let q = number[byte as usize] as u32;
            plan.push((m.base() as u32, q));
            m.push(q);
        }
        for i in 0..plan.len() {
            if far {
                if let Some(&(base, q)) = plan.get(i + AHEAD) {
                    let base = base as usize;
                    fetch(&m.counters, base);
                    for &(node, _) in tree.way(q).iter().filter(|&&(node, _)| node > 16) {
                        fetch(&m.counters, base + node as usize - 1);
                    }
                }
            }
            let (base, q) = plan[i];
            let base = base as usize;
            for &(node, answer) in tree.way(q) {
                let c = &mut m.counters[base + node as usize - 1];
                rc.encode(c.p12(), answer as u32);
                c.update(answer as u32);
            }
        }
    }
    (rc.finish(), crc.finalize())
}

fn decode_block(alphabet: &[u8], tree: &Tree, places: &[u16; PLACES - 1], shift: u32, lens: &[usize], coded: &[u8], crc: u32, out: &mut [u8]) -> io::Result<()> {
    with_step!(shift, decode_block_as(alphabet, tree, places, lens, coded, crc, out))
}

#[allow(clippy::too_many_arguments)]
fn decode_block_as<const STEP: u32>(alphabet: &[u8], tree: &Tree, places: &[u16; PLACES - 1], lens: &[usize], coded: &[u8], crc: u32, out: &mut [u8], shift: u32) -> io::Result<()> {
    // A block without qualities needs no model (which can be 64 MiB).
    if out.is_empty() {
        Decoder::new(coded)?;
        return if crc32fast::hash(out) == crc { Ok(()) } else { Err(corrupt("checksum does not match")) };
    }
    let mut m = Model::<STEP>::new(alphabet.len(), places, shift);
    let mut rc = Decoder::new(coded)?;
    let mut o = 0;
    for &len in lens {
        m.start_read();
        for _ in 0..len {
            let base = m.base();
            let mut node = 1usize;
            let q = loop {
                if tree.single {
                    break 0;
                }
                let c = &mut m.counters[base + node - 1];
                let b = rc.decode(c.p12());
                c.update(b);
                let to = tree.next[node][b as usize];
                if to & LEAF != 0 {
                    break (to & !LEAF) as u32;
                }
                node = to as usize;
            };
            if q >= m.k {
                return Err(corrupt("damaged data"));
            }
            out[o] = alphabet[q as usize];
            o += 1;
            m.push(q);
        }
    }
    if crc32fast::hash(out) != crc {
        return Err(corrupt("checksum does not match"));
    }
    Ok(())
}

/// Encode the quality strings. Returns None if they hold more than
/// MAX_SYMBOLS distinct bytes.
pub fn encode(reads: &[&[u8]]) -> Option<Vec<u8>> {
    encode_with_block(reads, BLOCK)
}

fn encode_with_block(reads: &[&[u8]], block: usize) -> Option<Vec<u8>> {
    // How often every byte occurs.
    let counts = reads
        .par_chunks(4096)
        .map(|chunk| {
            let mut counts = [0u64; 256];
            for &b in chunk.iter().copied().flatten() {
                counts[b as usize] += 1;
            }
            counts
        })
        .reduce(|| [0u64; 256], |a, b| std::array::from_fn(|i| a[i] + b[i]));
    let alphabet: Vec<u8> = (0..=255u8).filter(|&b| counts[b as usize] > 0).collect();
    if alphabet.len() > MAX_SYMBOLS {
        return None;
    }
    let lengths = code_lengths(&alphabet.iter().map(|&b| counts[b as usize]).collect::<Vec<u64>>());
    let tree = Tree::of_lengths(&lengths).expect("the lengths of a Huffman code");
    let mut number = [0u8; 256];
    for (i, &b) in alphabet.iter().enumerate() {
        number[b as usize] = i as u8;
    }
    let (places, shift) = choose(alphabet.len(), &number, &tree, reads);
    // Blocks of whole reads; where they end depends only on the data.
    let mut bounds = vec![0];
    let mut size = 0;
    for (i, r) in reads.iter().enumerate() {
        size += r.len();
        if size >= block {
            bounds.push(i + 1);
            size = 0;
        }
    }
    if *bounds.last().unwrap() != reads.len() {
        bounds.push(reads.len());
    }
    let blocks: Vec<&[&[u8]]> = bounds.windows(2).map(|w| &reads[w[0]..w[1]]).collect();
    let coded: Vec<(Vec<u8>, u32)> = blocks.par_iter().map(|b| encode_block(alphabet.len(), &number, &tree, &places, shift, b)).collect();

    let mut out = vec![VERSION, alphabet.len() as u8];
    out.extend_from_slice(&alphabet);
    out.extend_from_slice(&lengths);
    places.iter().for_each(|start| out.extend_from_slice(&start.to_le_bytes()));
    out.push(shift as u8);
    out.extend_from_slice(&(blocks.len() as u64).to_le_bytes());
    for (b, (bytes, crc)) in blocks.iter().zip(&coded) {
        let symbols: usize = b.iter().map(|r| r.len()).sum();
        for v in [b.len(), symbols, bytes.len()] {
            out.extend_from_slice(&(v as u64).to_le_bytes());
        }
        out.extend_from_slice(&crc.to_le_bytes());
    }
    for (bytes, _) in &coded {
        out.extend_from_slice(bytes);
    }
    Some(out)
}

fn take<'a>(data: &mut &'a [u8], n: u64) -> io::Result<&'a [u8]> {
    if n > data.len() as u64 {
        return Err(corrupt("ends too early"));
    }
    let (head, rest) = data.split_at(n as usize);
    *data = rest;
    Ok(head)
}

fn take_u64(data: &mut &[u8]) -> io::Result<u64> {
    Ok(u64::from_le_bytes(take(data, 8)?.try_into().unwrap()))
}

/// Inverse of `encode`: the quality strings joined without separators.
/// `lens` are the lengths of the reads, in the order they were encoded.
pub fn decode(mut data: &[u8], lens: &[usize]) -> io::Result<Vec<u8>> {
    let version = take(&mut data, 1)?[0];
    if version != VERSION {
        return Err(corrupt("unknown format version (made by another fqzip?)"));
    }
    let k = take(&mut data, 1)?[0] as u64;
    if k > MAX_SYMBOLS as u64 {
        return Err(corrupt("bad alphabet"));
    }
    let alphabet = take(&mut data, k)?;
    let tree = Tree::of_lengths(take(&mut data, k)?).ok_or_else(|| corrupt("bad order of the decisions"))?;
    // Any 15 numbers say where 15 places start.
    let starts = take(&mut data, 2 * (PLACES as u64 - 1))?;
    let places: [u16; PLACES - 1] = std::array::from_fn(|i| u16::from_le_bytes([starts[2 * i], starts[2 * i + 1]]));
    let shift = take(&mut data, 1)?[0] as u32;
    if shift > MAX_SHIFT {
        return Err(corrupt("bad step of the jumps"));
    }
    let nblocks = take_u64(&mut data)?;
    if nblocks > data.len() as u64 / 28 {
        return Err(corrupt("bad block count"));
    }
    // Lengths from a damaged layout may not add up to a number.
    let total = lens.iter().try_fold(0usize, |sum, &len| sum.checked_add(len)).ok_or_else(|| corrupt("the reads are too long"))?;
    let mut out = vec![0u8; total];
    // (read lengths, coded bytes, CRC, place in the output) of every block.
    let mut jobs = Vec::new();
    let (mut lens_left, mut out_left) = (lens, out.as_mut_slice());
    let mut sizes = Vec::new();
    for _ in 0..nblocks {
        let (reads, symbols, bytes) = (take_u64(&mut data)?, take_u64(&mut data)?, take_u64(&mut data)?);
        let crc = u32::from_le_bytes(take(&mut data, 4)?.try_into().unwrap());
        if reads > lens_left.len() as u64 {
            return Err(corrupt("more reads than there are sequences"));
        }
        let (block_lens, rest) = lens_left.split_at(reads as usize);
        lens_left = rest;
        if block_lens.iter().sum::<usize>() as u64 != symbols {
            return Err(corrupt("the qualities do not match the sequences in length"));
        }
        let (block_out, rest) = out_left.split_at_mut(symbols as usize);
        out_left = rest;
        sizes.push(bytes);
        jobs.push((block_lens, crc, block_out));
    }
    if !lens_left.is_empty() {
        return Err(corrupt("fewer reads than there are sequences"));
    }
    if k == 0 && total > 0 {
        return Err(corrupt("bad alphabet"));
    }
    let mut coded = Vec::new();
    for &bytes in &sizes {
        coded.push(take(&mut data, bytes)?);
    }
    if !data.is_empty() {
        return Err(corrupt("extra data at the end"));
    }
    jobs.into_par_iter()
        .zip(coded)
        .try_for_each(|((block_lens, crc, block_out), coded)| decode_block(alphabet, &tree, &places, shift, block_lens, coded, crc, block_out))?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A small deterministic pseudo-random generator.
    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        }
    }

    fn round_trip(reads: &[Vec<u8>], block: usize) -> usize {
        let refs: Vec<&[u8]> = reads.iter().map(|r| r.as_slice()).collect();
        let coded = encode_with_block(&refs, block).expect("encodable");
        let lens: Vec<usize> = reads.iter().map(|r| r.len()).collect();
        assert_eq!(decode(&coded, &lens).unwrap(), reads.concat());
        coded.len()
    }

    fn reads(seed: u64, n: usize, symbols: u64, max_len: u64) -> Vec<Vec<u8>> {
        let mut r = rng(seed);
        (0..n)
            .map(|_| {
                let len = r() % (max_len + 1);
                let mut q = r() % symbols;
                (0..len)
                    .map(|_| {
                        if r() % 4 == 0 {
                            q = r() % symbols;
                        }
                        b'!' + q as u8
                    })
                    .collect()
            })
            .collect()
    }

    #[test]
    fn round_trips() {
        round_trip(&[], BLOCK);
        round_trip(&[vec![]], BLOCK);
        round_trip(&[vec![], vec![], vec![]], BLOCK);
        round_trip(&[b"I".to_vec()], BLOCK);
        round_trip(&[b"IIIIIIII".to_vec(), vec![], b"III".to_vec()], BLOCK);
        round_trip(&[b"IIII##II\r".to_vec(), b"ABCDEFGHI\r".to_vec()], BLOCK);
        for (seed, symbols) in [(1, 1), (2, 2), (3, 3), (4, 5), (5, 38), (6, 64)] {
            round_trip(&reads(seed, 300, symbols, 200), BLOCK);
        }
        // Bytes from the whole range, as long as there are at most 64 of them.
        let odd: Vec<Vec<u8>> = reads(7, 200, 64, 100).into_iter().map(|r| r.iter().map(|&b| (b - b'!') * 4 + 3).collect()).collect();
        round_trip(&odd, BLOCK);
    }

    #[test]
    fn many_blocks() {
        let data = reads(8, 2000, 40, 150);
        let one = round_trip(&data, BLOCK);
        let many = round_trip(&data, 5000);
        assert!(many > one);
        // Every read a block of its own.
        round_trip(&reads(11, 60, 4, 30), 1);
    }

    #[test]
    fn compresses() {
        // Smooth qualities must come out far below one byte each.
        let data = reads(9, 2000, 40, 150);
        let raw: usize = data.iter().map(|r| r.len()).sum();
        assert!(round_trip(&data, BLOCK) < raw / 2);
    }

    #[test]
    fn too_many_symbols() {
        let read: Vec<u8> = (0..65).collect();
        assert!(encode(&[&read]).is_none());
        assert!(encode(&[&read[..64]]).is_some());
    }

    #[test]
    fn damaged_input_is_an_error() {
        let data = reads(10, 30, 6, 40);
        let refs: Vec<&[u8]> = data.iter().map(|r| r.as_slice()).collect();
        let lens: Vec<usize> = data.iter().map(|r| r.len()).collect();
        let coded = encode_with_block(&refs, 200).unwrap();
        assert!(decode(&coded, &lens).is_ok());
        for cut in 0..coded.len() {
            assert!(decode(&coded[..cut], &lens).is_err(), "cut at {cut}");
        }
        // A changed byte must give an error or, where the byte does not
        // matter (the last bytes of a block are padding), the right data;
        // never wrong data.
        let mut errors = 0;
        for i in 0..coded.len() {
            let mut bad = coded.clone();
            bad[i] ^= 0x10;
            match decode(&bad, &lens) {
                Err(_) => errors += 1,
                Ok(out) => assert_eq!(out, data.concat(), "flip at {i}"),
            }
        }
        assert!(errors > coded.len() * 9 / 10);
        // Wrong read lengths.
        assert!(decode(&coded, &lens[1..]).is_err());
        let mut longer = lens.clone();
        longer[0] += 1;
        assert!(decode(&coded, &longer).is_err());
    }

    #[test]
    fn the_order_of_the_decisions() {
        // One quality: no decision. Two: one decision.
        assert_eq!(code_lengths(&[]), Vec::<u8>::new());
        assert_eq!(code_lengths(&[7]), vec![0]);
        assert_eq!(code_lengths(&[7, 1]), vec![1, 1]);
        // A frequent one near the root, the rare ones far from it.
        assert_eq!(code_lengths(&[1, 79, 5, 14, 1]), vec![4, 1, 3, 2, 4]);
        // Equally frequent: all at the same depth.
        assert_eq!(code_lengths(&[3; 8]), vec![3; 8]);
        // Every quality is at the end of its way, and the way has its length.
        for counts in [vec![1, 79, 5, 14, 1], vec![3; 8], vec![1, 1, 2, 3, 5, 8, 13, 21, 34, 55], (1..=64).collect(), vec![9; 64]] {
            let lens = code_lengths(&counts);
            let tree = Tree::of_lengths(&lens).unwrap();
            for q in 0..counts.len() {
                let way = tree.way(q as u32);
                assert_eq!(way.len(), lens[q] as usize);
                assert_eq!(way[0].0, 1);
                for (step, &(node, answer)) in way.iter().enumerate() {
                    let to = tree.next[node as usize][answer as usize];
                    match way.get(step + 1) {
                        Some(&(then, _)) => assert_eq!(to, then),
                        None => assert_eq!(to, LEAF | q as u8),
                    }
                }
            }
        }
        // Lengths that no tree has.
        for lens in [&[1u8][..], &[0, 0], &[1, 1, 1], &[1, 2], &[2, 2, 2], &[1, 64], &[0, 1, 1]] {
            assert!(Tree::of_lengths(lens).is_none(), "{lens:?}");
        }
    }

    #[test]
    fn the_places_of_a_read() {
        // Reads of 62 qualities: the first position alone, narrow places
        // after it, then ten equal parts of what is left.
        let read = vec![b'I'; 62];
        let same: Vec<&[u8]> = vec![&read; 1000];
        let starts = places_of(&same);
        assert_eq!(starts, [1, 2, 3, 5, 8, 12, 17, 22, 27, 32, 37, 42, 47, 52, 57]);
        let table = place_table(&starts);
        assert_eq!(&table[..13], &[0, 1, 2, 3, 3, 4, 4, 4, 5, 5, 5, 5, 6]);
        assert_eq!((table[61], table[62], table[511]), (15, 15, 15));
        // A long read among them, with under 1% of the qualities, does not
        // stretch the parts; long reads alone do.
        let long = vec![b'I'; 500];
        let mut mixed = same.clone();
        mixed.push(&long);
        assert_eq!(places_of(&mixed), [1, 2, 3, 5, 8, 12, 17, 22, 27, 32, 37, 42, 47, 52, 57]);
        let many: Vec<&[u8]> = vec![&long; 20];
        assert_eq!(places_of(&many), [1, 2, 3, 5, 8, 12, 60, 109, 158, 207, 256, 304, 353, 402, 451]);
        // Short reads, and none at all: the parts are one position at least.
        let short = vec![b'I'; 8];
        assert_eq!(places_of(&[&short[..]]), [1, 2, 3, 5, 8, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21]);
        assert_eq!(places_of(&[]), places_of(&[&short[..]]));
        // The stream: after the qualities and their decisions the 15
        // places, then one byte, the step of the jumps. Any step up to 15
        // is read, with the bytes coded for it only; other versions are
        // refused.
        let data = reads(12, 200, 6, 150);
        let refs: Vec<&[u8]> = data.iter().map(|r| r.as_slice()).collect();
        let lens: Vec<usize> = data.iter().map(|r| r.len()).collect();
        let k = 6;
        let lengths = {
            let mut counts = [0u64; 256];
            refs.iter().copied().flatten().for_each(|&b| counts[b as usize] += 1);
            code_lengths(&(0..k).map(|q| counts[b'!' as usize + q]).collect::<Vec<u64>>())
        };
        let tree = Tree::of_lengths(&lengths).unwrap();
        let mut number = [0u8; 256];
        (0..k).for_each(|q| number[b'!' as usize + q] = q as u8);
        let rule = places_of(&refs);
        let header = |version: u8, more: &[u8], bytes: &[u8], crc: u32| {
            let mut out = vec![version, k as u8];
            out.extend((0..k).map(|q| b'!' + q as u8));
            out.extend_from_slice(&lengths);
            out.extend_from_slice(more);
            out.extend_from_slice(&1u64.to_le_bytes());
            for v in [refs.len(), lens.iter().sum(), bytes.len()] {
                out.extend_from_slice(&(v as u64).to_le_bytes());
            }
            out.extend_from_slice(&crc.to_le_bytes());
            out.extend_from_slice(bytes);
            out
        };
        for shift in [0u32, 2, 6, MAX_SHIFT] {
            let (coded, crc) = encode_block(k, &number, &tree, &rule, shift, &refs);
            let places: Vec<u8> = rule.iter().flat_map(|start| start.to_le_bytes()).collect();
            let with = |shift: u32| [&places[..], &[shift as u8]].concat();
            assert_eq!(decode(&header(VERSION, &with(shift), &coded, crc), &lens).unwrap(), data.concat());
            assert!(decode(&header(VERSION, &with(if shift == 2 { 3 } else { 2 }), &coded, crc), &lens).is_err());
            assert!(decode(&header(VERSION, &with(MAX_SHIFT + 1), &coded, crc), &lens).is_err());
            assert!(decode(&header(VERSION, &places, &coded, crc), &lens).is_err());
            for version in [0, VERSION - 1, VERSION + 1] {
                let other = decode(&header(version, &with(shift), &coded, crc), &lens);
                assert!(other.unwrap_err().to_string().contains("unknown format version"));
            }
        }
    }

    #[test]
    fn places_and_step_are_chosen_for_the_reads() {
        // Qualities that are of one kind up to position 40 and of another
        // from there on, in reads of 100: a place starts at 40, which the
        // rule (12, 20, 29, 38, 47, ...) does not give.
        let mut next = rng(5);
        let data: Vec<Vec<u8>> = (0..4000)
            .map(|_| (0..100).map(|pos| if pos < 40 { b'F' + (next() % 8 == 0) as u8 } else { b'#' + (next() % 3) as u8 }).collect())
            .collect();
        let refs: Vec<&[u8]> = data.iter().map(|r| r.as_slice()).collect();
        let alphabet = [b'#', b'$', b'%', b'F', b'G'];
        let mut number = [0u8; 256];
        alphabet.iter().enumerate().for_each(|(q, &b)| number[b as usize] = q as u8);
        let fitted = learned_places(alphabet.len(), &number, &refs).unwrap();
        assert_eq!(fitted[0], 1);
        assert!(fitted.contains(&40), "{fitted:?}");
        assert!(fitted.windows(2).all(|w| w[0] < w[1]), "{fitted:?}");
        // What the encoder writes: the places and the step that code the
        // sample smallest, and the stream comes back.
        let coded = encode(&refs).unwrap();
        let places: Vec<u16> = coded[2 + 2 * alphabet.len()..][..2 * (PLACES - 1)].chunks(2).map(|b| u16::from_le_bytes([b[0], b[1]])).collect();
        let shift = coded[2 + 2 * alphabet.len() + 2 * (PLACES - 1)] as u32;
        assert_eq!(coded[0], VERSION);
        assert_eq!(shift, step_of(alphabet.len(), 100));
        assert_eq!((step_of(6, 21), step_of(6, 62), step_of(8, 150), step_of(38, 150), step_of(38, 31)), (1, 2, 2, 3, 1));
        // (fitted to its sample, every 16th read)
        let sample: Vec<&[u8]> = refs.iter().step_by(SAMPLE_STEP).copied().collect();
        let fitted = learned_places(alphabet.len(), &number, &sample).unwrap();
        assert!(fitted.contains(&40), "{fitted:?}");
        assert!(places == fitted || places == places_of(&refs));
        assert_eq!(places.len(), PLACES - 1);
        let lens: Vec<usize> = data.iter().map(|r| r.len()).collect();
        assert_eq!(decode(&coded, &lens).unwrap(), data.concat());
        // Reads too short to fill 16 places keep the rule's.
        let short: Vec<&[u8]> = refs.iter().map(|r| &r[..15]).collect();
        assert_eq!(learned_places(alphabet.len(), &number, &short), None);
        let coded = encode(&short).unwrap();
        assert_eq!(coded[2 + 2 * coded[1] as usize..][..2 * (PLACES - 1)], places_of(&short).iter().flat_map(|s| s.to_le_bytes()).collect::<Vec<u8>>());
        // No reads, and reads without qualities.
        assert_eq!(learned_places(0, &number, &[]), None);
        assert_eq!(decode(&encode(&[]).unwrap(), &[]).unwrap(), b"");
        assert_eq!(decode(&encode(&[&b""[..], b""]).unwrap(), &[0, 0]).unwrap(), b"");
    }

    /// FQZ_BENCH=<FASTQ file, four lines a read> cargo test --release bench_qual -- --ignored --nocapture
    /// The CRC-32 of the coded bytes is shown, to see that a change to the
    /// coder leaves them as they were.
    #[test]
    #[ignore]
    fn bench_qual() {
        let Ok(path) = std::env::var("FQZ_BENCH") else { return };
        let text = std::fs::read(path).unwrap();
        let quals: Vec<&[u8]> = text.split(|&c| c == b'\n').skip(3).step_by(4).collect();
        let lens: Vec<usize> = quals.iter().map(|q| q.len()).collect();
        let (mut t_encode, mut t_decode) = (f64::MAX, f64::MAX);
        let mut coded = Vec::new();
        for _ in 0..3 {
            let t = std::time::Instant::now();
            coded = encode(&quals).unwrap();
            t_encode = t_encode.min(t.elapsed().as_secs_f64());
            let t = std::time::Instant::now();
            let back = decode(&coded, &lens).unwrap();
            t_decode = t_decode.min(t.elapsed().as_secs_f64());
            let mut at = 0;
            for q in &quals {
                assert!(back[at..at + q.len()] == **q);
                at += q.len();
            }
        }
        println!(
            "{} qualities -> {} bytes (CRC-32 {:08x}); encode {t_encode:.2} s, decode {t_decode:.2} s, best of 3",
            lens.iter().sum::<usize>(),
            coded.len(),
            crc32fast::hash(&coded)
        );
    }
}
