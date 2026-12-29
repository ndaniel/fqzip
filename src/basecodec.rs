// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Fast, cache-optimized context-model and match coder for DNA contigs.
//!
//! It writes the member contigmx.raw.
//!
//! Public API: `encode(&[u8]) -> Vec<u8>` and
//! `decode(&[u8]) -> io::Result<Vec<u8>>`.
//!
//! Key speed and cache optimizations over that slower model:
//!   1. Independent parallel blocks of whole lines (`BLOCK`, 64 MiB, unless
//!      `set_block` gave another size) so all CPU cores run in parallel on
//!      both encode and decode while remaining strictly deterministic
//!      across thread counts.
//!   2. Line lengths stored per block as varints compressed with zstd instead
//!      of coding a per-byte "is base?" binary decision on every base (-33%
//!      range coder calls on ACGT contigs). Any non-ACGT bytes (e.g. N or
//!      lowercase) are stored in a compact zstd side-stream of (delta, byte)
//!      pairs so the ACGT hot loop stays branch-free and general.
//!   3. Bidirectional (forward + reverse-complement), mismatch-tolerant match
//!      model (`MATCH = 14`, `AHEAD = 4`) with 32-bit hash tags and 4-base-ahead
//!      prefetching into `places`, plus fast 18-base verification. While
//!      following a match, each matching base costs one binary decision and zero
//!      context-table lookups or mixer math.
//!   4. Cache-sized context models when no match is active:
//!        - Order-7 direct table (64 KiB, fits inside each core's L2 cache with
//!          room to spare, zero hashing/collisions).
//!        - Order-12 hash-tagged table (up to 2 MiB, fitting in L3 cache). Each
//!          context occupies 4 bytes `[s0, s1, s2, tag]`: three 1-byte PAQ
//!          `(n0, n1)` states plus an 8-bit hash tag in the fourth byte so
//!          collisions are ignored and all 4 sibling contexts lie in 16 bytes
//!          (one cache line), prefetched one base ahead.
//!        - L1-resident 512-byte state-transition and stretch lookup tables,
//!          mixed with a branchless `i32` logistic mixer.
//!   5. Branchless inline binary range coder with pre-allocated output buffers,
//!      fast-path carryless `shift_low`, and unrolled 2-step renormalization.
//!   6. All arithmetic is integer-only, so every platform produces the exact
//!      same stream, and every block carries a CRC-32 of its original text.
//!
//! Layout (integers little-endian):
//!   u8   format version (3; in 2 a place was found by 12 bases, not 14)
//!   u64  number of blocks
//!   per block header (44 bytes):
//!     u64  lines
//!     u64  text_bytes (original block byte length)
//!     u64  coded_bytes (range-coded base stream length)
//!     u64  lens_bytes (zstd-compressed varint line lengths)
//!     u64  extras_bytes (0 if pure ACGT+'\n', else zstd-compressed non-ACGT stream)
//!     u32  CRC-32 of the original block text
//!   for each block: lens_bytes, extras_bytes, coded_bytes

use std::io;

use rayon::prelude::*;

const VERSION: u8 = 3;
/// The bases that are taken to come before the first base of a line, where
/// the two context models look back: ACGT, again and again. They were all A
/// (version 1 of the format), so every line began in the contexts of a run
/// of A, which reads of RNA are full of at their other end. (Measured: the
/// coded contigs of four files 0.05% to 0.6% smaller.)
const LINE_START: u64 = 0x1B1B_1B1B_1B1B_1B1B;
/// Target bytes of text per independent parallel block (whole lines).
/// A stretch is only found again inside its block, so a larger block finds
/// more: with 64 MiB in place of 16 MiB the archive of 12.3 M reads of 150
/// bases is 1.5% smaller, that of 33.4 M reads of cDNA 0.7%, and that of
/// 2.85 M reads of 301 bases 6.4%. A text of several blocks still keeps the
/// cores busy; one block is coded by one thread. (32 MiB against 64, seven
/// files: the archive 0.13% to 2.39% larger and no faster.)
/// 128 MiB for 64 is smaller still, and takes less CPU time (more bases
/// follow a match), but the clock gains only while there are blocks
/// enough for the cores: the archive of 2.85 M reads of 301 bases (559 MiB
/// of contigs, 5 blocks) 1.17% smaller, 35.2 s for 37.1 s to compress;
/// 33.4 M reads of cDNA (735 MiB) 0.37% smaller, 97.3 s for 99.7 s; but
/// 11.7 M reads of cDNA (171 MiB, 2 blocks) 0.79% smaller, 6% slower to
/// compress and 10% to decompress; 12.3 M reads of 150 bases (392 MiB)
/// 0.82% smaller and 11% slower to decompress. With 256 MiB nearly every
/// file is slower on the clock.
pub const BLOCK: usize = 64 << 20;
/// The block for reads of single-cell cDNA, unless one is asked for.
pub const CDNA_BLOCK: usize = 128 << 20;
/// Hash seed k-mer length for the bidirectional match model. 14 and not 12:
/// a place is followed only after `MATCH + AHEAD` bases agree, and with 18
/// for 16 fewer places are followed that soon go wrong. Smaller and no
/// slower on six large files (archive; seconds to compress and to
/// decompress, 12 then 14): 2.85 M reads of 301 bases -0.13%, 19.4 and
/// 19.1, 12.1 and 11.2; their mates -0.57%, 35.4 and 33.5, 23.0 and 21.3;
/// 12.3 M reads of 150 bases -0.32%, 49.5 and 48.0, 23.2 and 21.4; cDNA
/// reads of 90 and 91 bases -0.17% and -0.14%; 9.2 M reads of 62 bases
/// -0.09%. A small file loses a little: 129,325 reads of 150 bases +0.02%.
/// (8: +23%, 10: +12%, 16: +0.3%, 20: +1.2% on the mates, against 14.)
const MATCH: usize = 14;
/// Prefetch lead distance (power of 2) for the match hash table.
const AHEAD: usize = 4;
/// Wrong guesses in the last 16 bases that terminate a match.
const DROP: u32 = 8;
/// Direct L2-resident context order: 4^7 * 4 bytes = 64 KiB.
const ORD1: u32 = 7;
/// Hash-tagged L3-resident context order.
const ORD2: u32 = 12;
/// Max log2 slots of the tagged Order-12 table (2^19 * 4 B = 2 MiB).
const T2_MAX_BITS: u32 = 19;
/// Max log2 entries of the match `places` table (2^23 * 8 B = 64 MiB), a
/// quarter of the bases of a full block, as it was for blocks of 16 MiB.
const PLACE_MAX_BITS: u32 = 23;
/// Bit flag marking the first base of a line in the compact base array.
const FIRST: u8 = 4;
/// Upper 32 bits of a `places` entry hold the hash verification tag.
const TAG: u64 = !(u32::MAX as u64);
/// Number of match-streak probability classes.
const CLASSES: usize = 13;

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("contig stream: {msg}"))
}

// ---------- Fast branchless binary range coder ----------

struct FastEncoder {
    low: u64,
    range: u32,
    cache: u8,
    pending: u64,
    out: Vec<u8>,
}

impl FastEncoder {
    fn with_capacity(cap: usize) -> Self {
        FastEncoder {
            low: 0,
            range: u32::MAX,
            cache: 0,
            pending: 1,
            out: Vec::with_capacity(cap),
        }
    }

    #[inline(always)]
    fn encode(&mut self, p0: u32, bit: u32) {
        let bound = (self.range >> 12) * p0;
        let is1 = bit != 0;
        self.low += if is1 { bound as u64 } else { 0 };
        self.range = if is1 { self.range - bound } else { bound };
        if self.range < (1 << 24) {
            self.range <<= 8;
            self.shift_low();
            if self.range < (1 << 24) {
                self.range <<= 8;
                self.shift_low();
            }
        }
    }

    #[inline(always)]
    fn shift_low(&mut self) {
        if self.low < 0xFF00_0000 && self.pending == 1 {
            self.out.push(self.cache);
            self.cache = (self.low >> 24) as u8;
            self.low = (self.low & 0x00FF_FFFF) << 8;
            return;
        }
        self.shift_low_slow();
    }

    #[cold]
    fn shift_low_slow(&mut self) {
        if (self.low as u32) < 0xFF00_0000 || (self.low >> 32) != 0 {
            let carry = (self.low >> 32) as u8;
            let mut byte = self.cache;
            loop {
                self.out.push(byte.wrapping_add(carry));
                byte = 0xFF;
                self.pending -= 1;
                if self.pending == 0 {
                    break;
                }
            }
            self.cache = (self.low >> 24) as u8;
        }
        self.pending += 1;
        self.low = (self.low & 0x00FF_FFFF) << 8;
    }

    fn finish(mut self) -> Vec<u8> {
        for _ in 0..5 {
            self.shift_low_slow();
        }
        self.out
    }
}

struct FastDecoder<'a> {
    code: u32,
    range: u32,
    input: &'a [u8],
    pos: usize,
}

impl<'a> FastDecoder<'a> {
    fn new(input: &'a [u8]) -> io::Result<Self> {
        if input.first() != Some(&0) {
            return Err(corrupt("damaged data"));
        }
        let mut d = FastDecoder {
            code: 0,
            range: u32::MAX,
            input,
            pos: 1,
        };
        for _ in 0..4 {
            d.code = (d.code << 8) | d.next();
        }
        Ok(d)
    }

    #[inline(always)]
    fn next(&mut self) -> u32 {
        let b = if self.pos < self.input.len() {
            // SAFETY: `self.pos < self.input.len()` checked above.
            unsafe { *self.input.get_unchecked(self.pos) }
        } else {
            0
        };
        self.pos += 1;
        b as u32
    }

    #[inline(always)]
    fn decode(&mut self, p0: u32) -> u32 {
        let bound = (self.range >> 12) * p0;
        let bit = (self.code >= bound) as u32;
        self.code -= if bit != 0 { bound } else { 0 };
        self.range = if bit != 0 { self.range - bound } else { bound };
        if self.range < (1 << 24) {
            self.range <<= 8;
            self.code = (self.code << 8) | self.next();
            if self.range < (1 << 24) {
                self.range <<= 8;
                self.code = (self.code << 8) | self.next();
            }
        }
        bit
    }
}

trait Coder {
    fn code_bit(&mut self, p0: u32, bit: u32) -> u32;
}

impl Coder for FastEncoder {
    #[inline(always)]
    fn code_bit(&mut self, p0: u32, bit: u32) -> u32 {
        self.encode(p0, bit);
        bit
    }
}

impl Coder for FastDecoder<'_> {
    #[inline(always)]
    fn code_bit(&mut self, p0: u32, _: u32) -> u32 {
        self.decode(p0)
    }
}

// ---------- Compact L1-resident PAQ state tables & logistic squash ----------

/// 4096 / (1 + e^(-d / 256)), for d in -2047..=2047, from a 33-entry table.
#[inline(always)]
fn squash(d: i32) -> i32 {
    const T: [i32; 33] = [
        1, 2, 3, 6, 10, 16, 27, 45, 73, 120, 194, 310, 488, 747, 1101, 1546, 2047, 2549, 2994,
        3348, 3607, 3785, 3901, 3975, 4022, 4050, 4068, 4079, 4085, 4089, 4092, 4093, 4094,
    ];
    if d > 2047 {
        return 4095;
    }
    if d < -2047 {
        return 1;
    }
    let w = d & 127;
    let i = ((d >> 7) + 16) as usize;
    // SAFETY: d in -2047..=2047 implies d >> 7 in -16..=15, so i in 0..=31 and i + 1 <= 32.
    unsafe {
        ((*T.get_unchecked(i) * (128 - w) + *T.get_unchecked(i + 1) * w + 64) >> 7).clamp(1, 4095)
    }
}

struct StateTable {
    next: [[u8; 2]; 256],
    stretch: [i16; 256],
}

fn state_table() -> &'static StateTable {
    static TABLE: std::sync::OnceLock<StateTable> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let mut pairs: Vec<(u16, u16)> = Vec::with_capacity(256);
        let mut map = [[255u8; 45]; 45];
        let mut add = |n0: u16, n1: u16| {
            if map[n0 as usize][n1 as usize] == 255 {
                let id = pairs.len() as u8;
                pairs.push((n0, n1));
                map[n0 as usize][n1 as usize] = id;
            }
        };
        add(0, 0);
        for k in 1..=40 {
            add(0, k);
            add(k, 0);
        }
        for k in 1..=20 {
            add(1, k);
            add(k, 1);
        }
        for a in 2..=12 {
            for b in 2..=12 {
                add(a, b);
            }
        }
        debug_assert!(pairs.len() <= 255);

        let mut next = [[0u8; 2]; 256];
        for (id, &(n0, n1)) in pairs.iter().enumerate() {
            for bit in 0..2u16 {
                let (mut a, mut b) = if bit == 0 { (n0 + 1, n1) } else { (n0, n1 + 1) };
                if b == 0 && a > 40 {
                    a = 40;
                }
                if a == 0 && b > 40 {
                    b = 40;
                }
                while (a as usize) >= 45 || (b as usize) >= 45 || map[a as usize][b as usize] == 255
                {
                    a = if a > 0 { (a >> 1).max(1) } else { 0 };
                    b = if b > 0 { (b >> 1).max(1) } else { 0 };
                }
                next[id][bit as usize] = map[a as usize][b as usize];
            }
        }

        let mut st4096 = [2047i16; 4096];
        let mut nxt = 0usize;
        for d in -2047..=2047 {
            let p = squash(d) as usize;
            while nxt <= p {
                st4096[nxt] = d as i16;
                nxt += 1;
            }
        }
        let mut stretch = [0i16; 256];
        for (id, &(n0, n1)) in pairs.iter().enumerate() {
            if n0 == n1 {
                stretch[id] = 0;
            } else {
                let p = (((n1 as u64 * 20 + 7) * 4096) / ((n0 as u64 + n1 as u64) * 20 + 14))
                    .clamp(1, 4095) as usize;
                stretch[id] = st4096[p];
            }
        }
        StateTable { next, stretch }
    })
}

const RUN_CLASSES: [u8; 129] = {
    let mut t = [0u8; 129];
    let mut r = 0usize;
    while r <= 128 {
        t[r] = match r {
            0..=7 => (r / 2) as u8,
            8..=31 => (2 + r / 4) as u8,
            32..=63 => 10,
            64..=127 => 11,
            _ => 12,
        };
        r += 1;
    }
    t
};

const BASE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
};

#[inline(always)]
fn fetch<T>(table: &[T], at: usize) {
    #[cfg(target_arch = "x86_64")]
    if at < table.len() {
        // SAFETY: prefetch reads no architecturally visible memory and cannot fault.
        unsafe {
            std::arch::x86_64::_mm_prefetch(
                table.as_ptr().add(at) as *const i8,
                std::arch::x86_64::_MM_HINT_T0,
            );
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (table, at);
}

#[inline(always)]
fn adapt(p: &mut u16, shift: u32, bit: u32) {
    if bit == 0 {
        *p += (u16::MAX - *p) >> shift;
    } else {
        *p -= *p >> shift;
    }
}

/// Compare 16 bases (low 2 bits of each byte) with two unaligned 64-bit loads.
#[inline(always)]
unsafe fn eq_bases_16(a: *const u8, b: *const u8) -> bool {
    let a0 = (a as *const u64).read_unaligned();
    let b0 = (b as *const u64).read_unaligned();
    let a1 = (a.add(8) as *const u64).read_unaligned();
    let b1 = (b.add(8) as *const u64).read_unaligned();
    (((a0 ^ b0) | (a1 ^ b1)) & 0x0303_0303_0303_0303) == 0
}

/// Compare `MATCH + AHEAD` = 18 bases.
#[inline(always)]
unsafe fn eq_seed(a: *const u8, b: *const u8) -> bool {
    const _: () = assert!(MATCH + AHEAD == 18);
    eq_bases_16(a, b) && (((a.add(16) as *const u16).read_unaligned() ^ (b.add(16) as *const u16).read_unaligned()) & 0x0303) == 0
}

/// Check that none of 5 consecutive bytes has `FIRST` set.
#[inline(always)]
unsafe fn no_first_5(a: *const u8) -> bool {
    let v = (a as *const u32).read_unaligned();
    ((v & 0x0404_0404) == 0) && ((*a.add(4) & FIRST) == 0)
}

/// Encode or decode all bases of one block in-place.
/// Each byte holds its base code (0..=3) plus `FIRST` on the first base of each line.
/// When decoding, only the `FIRST` bits are present on entry and the base codes are filled in.
fn run_block<C: Coder>(b: &mut [u8], coder: &mut C) {
    let n = b.len();
    if n == 0 {
        return;
    }
    let st = state_table();

    let pbits = (usize::BITS - n.leading_zeros())
        .saturating_sub(2)
        .clamp(12, PLACE_MAX_BITS);
    let mut places = vec![0u64; 1 << pbits];

    // Direct Order-7 table: 4^7 * 4 B = 64 KiB (L2-resident).
    let t1_len = 1usize << (2 * ORD1);
    let mut t1 = vec![0u32; t1_len];
    let t1_mask = t1_len - 1;
    let t1_gmask = (1usize << (2 * (ORD1 - 1))) - 1;

    // Hash-tagged Order-12 table: up to 2^19 * 4 B = 2 MiB (L3-resident).
    let t2_bits = (usize::BITS - n.leading_zeros() + 1).clamp(14, T2_MAX_BITS);
    let mut t2 = vec![0u32; 1usize << t2_bits];
    let t2_shift = 66 - t2_bits;
    let t2_mask = (1u64 << (2 * ORD2 - 2)) - 1;

    // Match-following probabilities.
    let mut right = [1u16 << 15; CLASSES * 4 * 2];
    let mut which = [[1u16 << 15; 2]; 16];
    // 2-input mixer weights per decision node (0 = high, 1 = low|0, 2 = low|1).
    let mut weights = [[32768i32, 32768]; 3];

    let mmask = (1u64 << (2 * MATCH)) - 1;
    let (mut forward, mut reverse) = (0u64, 0u64);
    let mut since = 0usize;
    let mut slots = [(0usize, 0u64); AHEAD];
    let (mut live, mut at, mut back, mut streak, mut past, mut wrongs) =
        (false, 0usize, false, 0usize, 0u32, 0u32);
    let mut hist = LINE_START;
    let bptr = b.as_mut_ptr();

    for i in 0..n {
        // SAFETY: `i < n == b.len()`.
        let cur = unsafe { *bptr.add(i) };
        if cur & FIRST != 0 {
            let flush_n = since.saturating_sub(MATCH).min(AHEAD);
            for j in i - flush_n..i {
                let (slot, tag) = slots[j & 3];
                // SAFETY: `slot < places.len()` by construction (`hash >> (64 - pbits)`).
                unsafe {
                    *places.get_unchecked_mut(slot) = tag | j as u64;
                }
            }
            (live, since, streak, hist) = (false, 0, 0, LINE_START);
        }
        if since >= MATCH {
            if since >= MATCH + AHEAD {
                let p = i - AHEAD;
                let (slot, tag) = slots[i & 3];
                // The entry is looked at only where a match may start; while
                // one is followed it is not loaded (`!tag` is the entry of no
                // place). Too small to measure alone: see `ask_for` in
                // main.rs for what it gives with two other small things.
                // SAFETY: `slot < places.len()`.
                let entry = if !live || streak < MATCH + AHEAD { unsafe { *places.get_unchecked(slot) } } else { !tag };
                if (entry & TAG) == tag {
                    let q = (entry & !TAG) as usize;
                    // `q < p` always holds because only earlier indices were written into `places`.
                    // Ensure `q + AHEAD < n` for `no_first_5(q)` (since `q < p = i - AHEAD`, `q + AHEAD < i < n`).
                    if q >= MATCH && q < p {
                        // SAFETY: `q >= MATCH`, `p >= MATCH`, `q + AHEAD < i < n`, and `p + AHEAD == i < n`.
                        unsafe {
                            if eq_seed(bptr.add(q - MATCH), bptr.add(p - MATCH)) {
                                if no_first_5(bptr.add(q)) && !(live && !back && at == q + AHEAD) {
                                    (live, at, back, streak, past, wrongs) =
                                        (true, q + AHEAD, false, MATCH + AHEAD, 0, 0);
                                }
                            } else if q > MATCH + AHEAD {
                                let ok_bounds = (*bptr.add(q - MATCH) & FIRST) == 0
                                    && ((*bptr.add(q - MATCH - 4)
                                        | *bptr.add(q - MATCH - 3)
                                        | *bptr.add(q - MATCH - 2)
                                        | *bptr.add(q - MATCH - 1))
                                        & FIRST)
                                        == 0
                                    && !(live && back && at == q - MATCH - AHEAD - 1);
                                if ok_bounds {
                                    let mut ok = true;
                                    let mut k = 0;
                                    while k < MATCH + AHEAD {
                                        if ((*bptr.add(q - 1 - k) ^ *bptr.add(p - MATCH + k)) & 3)
                                            != 3
                                        {
                                            ok = false;
                                            break;
                                        }
                                        k += 1;
                                    }
                                    if ok {
                                        (live, at, back, streak, past, wrongs) = (
                                            true,
                                            q - MATCH - AHEAD - 1,
                                            true,
                                            MATCH + AHEAD,
                                            0,
                                            0,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
                // SAFETY: `slot < places.len()`.
                unsafe {
                    *places.get_unchecked_mut(slot) = tag | p as u64;
                }
            }
            let hash = forward.min(reverse).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let slot = (hash >> (64 - pbits)) as usize;
            fetch(&places, slot);
            slots[i & 3] = (slot, (hash << pbits) & TAG);
        }

        let known = cur & 3;
        let x: u8;

        if live {
            // Fast 1-bit match-following path: zero context-table lookups or mixer math.
            // SAFETY: when `live`, `at < i < n` is maintained below.
            let bat = unsafe { *bptr.add(at) };
            let guess = if back { 3 - (bat & 3) } else { bat & 3 };
            let class = RUN_CLASSES[streak.min(128)] as usize;
            let c = (class * 4 + wrongs.min(3) as usize) * 2 + back as usize;
            // SAFETY: `class < 13`, `wrongs.min(3) < 4`, `back < 2` => `c < right.len()`.
            let pr = unsafe { right.get_unchecked_mut(c) };
            let wrong = coder.code_bit(((*pr >> 4) as u32).max(1), (known != guess) as u32);
            adapt(pr, 5, wrong);
            wrongs = wrongs + wrong - ((past >> 15) & 1);
            past = (past << 1) | wrong;
            if wrong == 0 {
                x = guess;
                streak += 1;
            } else {
                let step = known.wrapping_sub(guess) & 3;
                let w = unsafe {
                    which.get_unchecked_mut(((guess as usize) << 2) | (hist as usize & 3))
                };
                let more = coder.code_bit(((w[0] >> 4) as u32).max(1), (step != 1) as u32);
                adapt(&mut w[0], 5, more);
                let step = if more == 0 {
                    1
                } else {
                    let b2 = coder.code_bit(((w[1] >> 4) as u32).max(1), (step == 3) as u32);
                    adapt(&mut w[1], 5, b2);
                    2 + b2 as u8
                };
                x = (guess + step) & 3;
                streak = 0;
                if wrongs >= DROP {
                    live = false;
                }
            }
            if back {
                if bat & FIRST != 0 || at == 0 {
                    (live, streak) = (false, 0);
                } else {
                    at -= 1;
                }
            } else {
                at += 1;
                if at >= i || (unsafe { *bptr.add(at) } & FIRST != 0) {
                    (live, streak) = (false, 0);
                }
            }
        } else {
            // Cache-friendly 2-model context mixer: Order-7 (L2) + tagged Order-12 (L3).
            let last = (hist & 3) as usize;
            let idx1 = (hist as usize) & t1_mask;
            fetch(&t1, ((hist as usize) & t1_gmask) << 2);

            let r2 = (hist >> 2) & t2_mask;
            let h2 = r2
                .wrapping_add(ORD2 as u64)
                .wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let idx2 = (((h2 >> t2_shift) as usize) << 2) | last;
            let tag2 = ((h2 >> 24) as u8) | 1;

            let nr2 = hist & t2_mask;
            let nh2 = nr2
                .wrapping_add(ORD2 as u64)
                .wrapping_mul(0x9E37_79B9_7F4A_7C15);
            fetch(&t2, ((nh2 >> t2_shift) as usize) << 2);

            // SAFETY: `idx1 < t1.len()` and `idx2 < t2.len()` by masks/shifts.
            let mut e1 = unsafe { *t1.get_unchecked(idx1) };
            let raw2 = unsafe { *t2.get_unchecked(idx2) };
            let mut e2 = if (raw2 >> 24) as u8 == tag2 {
                raw2
            } else {
                (tag2 as u32) << 24
            };

            // Decision 0: high bit (A/C vs G/T).
            let s1 = (e1 & 0xFF) as usize;
            let s2 = (e2 & 0xFF) as usize;
            let i1 = st.stretch[s1] as i32;
            let i2 = st.stretch[s2] as i32;
            let w0 = &mut weights[0];
            let p1 = squash((i1 * w0[0] + i2 * w0[1]) >> 16);
            let high = coder.code_bit((4096 - p1) as u32, (known >> 1) as u32);
            let err0 = (((high as i32) << 12) - p1) * 6;
            w0[0] = (w0[0] + ((i1 * err0 + 0x8000) >> 16)).clamp(-65536, 131071);
            w0[1] = (w0[1] + ((i2 * err0 + 0x8000) >> 16)).clamp(-65536, 131071);
            e1 = (e1 & !0xFF) | (st.next[s1][high as usize] as u32);
            e2 = (e2 & !0xFF) | (st.next[s2][high as usize] as u32);

            // Decision 1: low bit (A vs C, or G vs T).
            let sh = 8 + (high as usize) * 8;
            let s1 = ((e1 >> sh) & 0xFF) as usize;
            let s2 = ((e2 >> sh) & 0xFF) as usize;
            let i1 = st.stretch[s1] as i32;
            let i2 = st.stretch[s2] as i32;
            let w1 = &mut weights[1 + high as usize];
            let p1 = squash((i1 * w1[0] + i2 * w1[1]) >> 16);
            let low = coder.code_bit((4096 - p1) as u32, (known & 1) as u32);
            let err1 = (((low as i32) << 12) - p1) * 6;
            w1[0] = (w1[0] + ((i1 * err1 + 0x8000) >> 16)).clamp(-65536, 131071);
            w1[1] = (w1[1] + ((i2 * err1 + 0x8000) >> 16)).clamp(-65536, 131071);
            let msk = !(0xFFu32 << sh);
            e1 = (e1 & msk) | ((st.next[s1][low as usize] as u32) << sh);
            e2 = (e2 & msk) | ((st.next[s2][low as usize] as u32) << sh);

            // SAFETY: `idx1 < t1.len()` and `idx2 < t2.len()`.
            unsafe {
                *t1.get_unchecked_mut(idx1) = e1;
                *t2.get_unchecked_mut(idx2) = e2;
            }
            x = ((high << 1) | low) as u8;
        }

        // SAFETY: `i < n`.
        unsafe {
            *bptr.add(i) = (cur & FIRST) | x;
        }
        hist = (hist << 2) | x as u64;
        forward = ((forward << 2) | x as u64) & mmask;
        reverse = (reverse >> 2) | (((3 - x) as u64) << (2 * (MATCH - 1)));
        since += 1;
    }
}

// ---------- Varints & block framing ----------

#[inline(always)]
fn push_varint(out: &mut Vec<u8>, mut x: u64) {
    while x >= 0x80 {
        out.push(x as u8 | 0x80);
        x >>= 7;
    }
    out.push(x as u8);
}

#[inline(always)]
fn read_varint(rest: &mut &[u8]) -> io::Result<u64> {
    let mut x = 0u64;
    let mut used = 0usize;
    loop {
        let &byte = rest
            .get(used)
            .ok_or_else(|| corrupt("truncated varint stream"))?;
        if used == 9 && byte > 1 {
            return Err(corrupt("overflow in varint stream"));
        }
        x |= ((byte & 0x7f) as u64) << (7 * used);
        used += 1;
        if byte < 0x80 {
            *rest = &rest[used..];
            return Ok(x);
        }
    }
}

struct EncodedBlock {
    lines: u64,
    text_bytes: u64,
    crc: u32,
    zlens: Vec<u8>,
    zextras: Vec<u8>,
    coded: Vec<u8>,
}

fn encode_block(blk: &[u8]) -> EncodedBlock {
    let crc = crc32fast::hash(blk);
    let mut b = Vec::with_capacity(blk.len());
    let mut varints = Vec::with_capacity(blk.len() / 32 + 16);
    let mut extras = Vec::new();
    let mut lines = 0u64;
    let mut cur_len = 0usize;
    let mut prev_extra = 0usize;

    for (pos, &c) in blk.iter().enumerate() {
        if c == b'\n' {
            lines += 1;
            push_varint(&mut varints, cur_len as u64);
            cur_len = 0;
        } else {
            let mut code = BASE[c as usize];
            if code > 3 {
                push_varint(&mut extras, (pos - prev_extra) as u64);
                extras.push(c);
                prev_extra = pos;
                code = 0;
            }
            b.push(if cur_len == 0 { code | FIRST } else { code });
            cur_len += 1;
        }
    }
    // Handle a final line without a trailing '\n' safely if ever passed.
    if cur_len > 0 {
        push_varint(&mut varints, cur_len as u64);
    }

    let zlens = zstd::bulk::compress(&varints, 3).expect("zstd compresses to memory");
    let zextras = if extras.is_empty() {
        Vec::new()
    } else {
        zstd::bulk::compress(&extras, 3).expect("zstd compresses to memory")
    };

    let mut enc = FastEncoder::with_capacity(b.len() / 4 + 64);
    run_block(&mut b, &mut enc);
    let coded = enc.finish();

    EncodedBlock {
        lines,
        text_bytes: blk.len() as u64,
        crc,
        zlens,
        zextras,
        coded,
    }
}

/// A decision costs at least 1/2900 of a bit (p <= 4095/4096), so coded bytes
/// cannot represent more bases than this.
fn most_bases(coded: usize) -> usize {
    coded.saturating_mul(8 * 2900)
}

/// The line lengths of one block, checked against what its header says. It
/// is called for every block before anything of the size a header claims is
/// allocated, so that a damaged header gives an error and not a failed
/// allocation.
fn block_lens(
    lines: u64,
    text_bytes: usize,
    zlens: &[u8],
    coded_len: usize,
) -> io::Result<Vec<usize>> {
    let lines_usize = usize::try_from(lines).map_err(|_| corrupt("damaged data"))?;
    if lines_usize > text_bytes || (text_bytes > 0 && lines_usize == 0 && zlens.is_empty()) {
        return Err(corrupt("damaged data"));
    }
    let bases = text_bytes - lines_usize;
    if bases > most_bases(coded_len) || bases > u32::MAX as usize {
        return Err(corrupt("damaged data"));
    }

    let max_varints = lines_usize
        .saturating_add(1)
        .saturating_mul(10)
        .min(1 << 36)
        .max(1);
    let varints =
        zstd::bulk::decompress(zlens, max_varints).map_err(|_| corrupt("damaged line lengths"))?;
    let mut lens = Vec::with_capacity(lines_usize + 1);
    let mut rest = varints.as_slice();
    let mut sum_bases = 0usize;
    while !rest.is_empty() {
        let len = usize::try_from(read_varint(&mut rest)?).map_err(|_| corrupt("damaged data"))?;
        sum_bases = sum_bases
            .checked_add(len)
            .ok_or_else(|| corrupt("damaged data"))?;
        lens.push(len);
        if lens.len() > lines_usize + 1 {
            return Err(corrupt("damaged line lengths"));
        }
    }
    if sum_bases != bases || (lens.len() != lines_usize && lens.len() != lines_usize + 1) {
        return Err(corrupt("damaged line lengths"));
    }
    Ok(lens)
}

/// `lens`: the block's line lengths, from `block_lens`, which checked that
/// they and `lines` line ends make `text_bytes` = `out.len()`.
fn decode_block(
    lines: u64,
    text_bytes: usize,
    crc: u32,
    lens: &[usize],
    zextras: &[u8],
    coded: &[u8],
    out: &mut [u8],
) -> io::Result<()> {
    let lines_usize = lines as usize;
    let bases = text_bytes - lines_usize;

    let mut b = vec![0u8; bases];
    let mut start = 0usize;
    for &len in lens {
        if len > 0 {
            b[start] = FIRST;
        }
        start += len;
    }
    if bases > 0 {
        let mut dec = FastDecoder::new(coded)?;
        run_block(&mut b, &mut dec);
    }

    let mut pos = 0usize;
    let mut o = 0usize;
    for (idx, &len) in lens.iter().enumerate() {
        for &v in &b[pos..pos + len] {
            // SAFETY: `sum_bases + lines_usize == text_bytes == out.len()`.
            unsafe {
                *out.get_unchecked_mut(o) = *b"ACGT".get_unchecked((v & 3) as usize);
            }
            o += 1;
        }
        if idx < lines_usize {
            unsafe {
                *out.get_unchecked_mut(o) = b'\n';
            }
            o += 1;
        }
        pos += len;
    }
    if o != out.len() {
        return Err(corrupt("damaged data"));
    }

    if !zextras.is_empty() {
        let max_extras = text_bytes
            .saturating_mul(11)
            .min(1 << 36)
            .max(1);
        let extras = zstd::bulk::decompress(zextras, max_extras)
            .map_err(|_| corrupt("damaged literal stream"))?;
        let mut erest = extras.as_slice();
        let mut cur = 0usize;
        let mut first = true;
        while !erest.is_empty() {
            let delta =
                usize::try_from(read_varint(&mut erest)?).map_err(|_| corrupt("damaged data"))?;
            if !first && delta == 0 {
                return Err(corrupt("damaged literal stream"));
            }
            first = false;
            cur = cur
                .checked_add(delta)
                .ok_or_else(|| corrupt("damaged literal stream"))?;
            if erest.is_empty() || cur >= out.len() {
                return Err(corrupt("damaged literal stream"));
            }
            let byte = erest[0];
            erest = &erest[1..];
            out[cur] = byte;
        }
    }

    if crc32fast::hash(out) != crc {
        return Err(corrupt("checksum does not match"));
    }
    Ok(())
}

/// The bytes of text in a block that `encode` works with.
static BLOCK_SET: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(BLOCK);

/// Have `encode` work with blocks of this many bytes of text.
pub fn set_block(block: usize) {
    BLOCK_SET.store(block, std::sync::atomic::Ordering::Relaxed);
}

/// The bytes of text in a block that `encode` works with.
pub fn block() -> usize {
    BLOCK_SET.load(std::sync::atomic::Ordering::Relaxed)
}

/// Encode the contigs: `text` holds them one per line, each with its '\n'.
pub fn encode(text: &[u8]) -> Vec<u8> {
    encode_with_block(text, BLOCK_SET.load(std::sync::atomic::Ordering::Relaxed))
}

fn encode_with_block(text: &[u8], block: usize) -> Vec<u8> {
    debug_assert!(text.last().map_or(true, |&c| c == b'\n'));
    let block = block.max(1);
    let mut blocks: Vec<&[u8]> = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let cut = if rest.len() > block {
            rest[block - 1..]
                .iter()
                .position(|&c| c == b'\n')
                .map_or(rest.len(), |i| block + i)
        } else {
            rest.len()
        };
        blocks.push(&rest[..cut]);
        rest = &rest[cut..];
    }

    let encoded: Vec<EncodedBlock> = blocks.par_iter().map(|&b| encode_block(b)).collect();

    let payload_len: usize = encoded
        .iter()
        .map(|e| e.zlens.len() + e.zextras.len() + e.coded.len())
        .sum();
    let mut out = Vec::with_capacity(1 + 8 + encoded.len() * 44 + payload_len);
    out.push(VERSION);
    out.extend_from_slice(&(encoded.len() as u64).to_le_bytes());
    for e in &encoded {
        for v in [
            e.lines,
            e.text_bytes,
            e.coded.len() as u64,
            e.zlens.len() as u64,
            e.zextras.len() as u64,
        ] {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out.extend_from_slice(&e.crc.to_le_bytes());
    }
    for e in &encoded {
        out.extend_from_slice(&e.zlens);
        out.extend_from_slice(&e.zextras);
        out.extend_from_slice(&e.coded);
    }
    out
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

/// Inverse of `encode`: the contigs, each followed by '\n'.
pub fn decode(mut data: &[u8]) -> io::Result<Vec<u8>> {
    if take(&mut data, 1)?[0] != VERSION {
        return Err(corrupt("unknown format version (made by a newer fqzip?)"));
    }
    let blocks = take_u64(&mut data)?;
    // Each block header is 44 bytes: no more blocks than fit.
    if blocks > data.len() as u64 / 44 {
        return Err(corrupt("ends too early"));
    }
    let mut heads = Vec::with_capacity(blocks as usize);
    let mut total = 0usize;
    for _ in 0..blocks {
        let lines = take_u64(&mut data)?;
        let text_u64 = take_u64(&mut data)?;
        let coded_len = take_u64(&mut data)?;
        let lens_len = take_u64(&mut data)?;
        let extras_len = take_u64(&mut data)?;
        let crc = u32::from_le_bytes(take(&mut data, 4)?.try_into().unwrap());
        let text = usize::try_from(text_u64).map_err(|_| corrupt("damaged data"))?;
        let coded_usize = usize::try_from(coded_len).map_err(|_| corrupt("damaged data"))?;
        let lens_usize = usize::try_from(lens_len).map_err(|_| corrupt("damaged data"))?;
        if lines > text_u64
            || (text > 0 && lines == 0 && lens_usize == 0)
            || (text - lines as usize) > most_bases(coded_usize)
            || lines > (lens_usize as u64).saturating_mul(1 << 20)
        {
            return Err(corrupt("damaged data"));
        }
        total = total
            .checked_add(text)
            .ok_or_else(|| corrupt("damaged data"))?;
        heads.push((lines, text, coded_len, lens_len, extras_len, crc));
    }

    let mut parts = Vec::with_capacity(heads.len());
    for &(_, _, coded_len, lens_len, extras_len, _) in &heads {
        let zlens = take(&mut data, lens_len)?;
        let zextras = take(&mut data, extras_len)?;
        let coded = take(&mut data, coded_len)?;
        parts.push((zlens, zextras, coded));
    }
    if !data.is_empty() {
        return Err(corrupt("data after the last block"));
    }

    // The headers are checked against the line lengths before the text they
    // claim is allocated.
    let lens: Vec<Vec<usize>> = heads
        .par_iter()
        .zip(parts.par_iter())
        .map(|(&(lines, text, _, _, _, _), &(zlens, _, coded))| {
            block_lens(lines, text, zlens, coded.len())
        })
        .collect::<io::Result<_>>()?;

    let mut out = vec![0u8; total];
    let mut pieces: Vec<&mut [u8]> = Vec::with_capacity(heads.len());
    let mut rest = &mut out[..];
    for &(_, text, _, _, _, _) in &heads {
        let (piece, more) = rest.split_at_mut(text);
        pieces.push(piece);
        rest = more;
    }

    pieces
        .into_par_iter()
        .zip(heads.par_iter())
        .zip(parts.par_iter())
        .zip(lens.par_iter())
        .try_for_each(
            |(((piece, &(lines, text, _, _, _, crc)), &(_, zextras, coded)), lens)| {
                decode_block(lines, text, crc, lens, zextras, coded, piece)
            },
        )?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        }
    }

    /// Lines cut out of a made-up genome, so that they repeat each other.
    fn contigs(seed: u64, lines: usize, genome: usize) -> Vec<u8> {
        let mut r = rng(seed);
        let g: Vec<u8> = (0..genome).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
        let mut text = Vec::new();
        for _ in 0..lines {
            let len = 1 + (r() % 300) as usize;
            let start = (r() % (genome - len) as u64) as usize;
            text.extend_from_slice(&g[start..start + len]);
            text.push(b'\n');
        }
        text
    }

    #[test]
    fn squash_and_state_table_fit() {
        assert_eq!((squash(0), squash(-3000), squash(3000)), (2047, 1, 4095));
        assert!((-2047..2047).all(|d| squash(d) <= squash(d + 1)));
        let st = state_table();
        assert_eq!(st.stretch[0], 0);
        // After seeing ones, stretch becomes positive; after seeing zeros, negative.
        let s1 = st.next[0][1] as usize;
        let s0 = st.next[0][0] as usize;
        assert!(st.stretch[s1] > 0);
        assert!(st.stretch[s0] < 0);
    }

    #[test]
    fn round_trip() {
        let empty: &[u8] = b"";
        let mut texts: Vec<Vec<u8>> = vec![
            empty.to_vec(),
            b"\n".to_vec(),
            b"\n\n\n".to_vec(),
            b"A\n".to_vec(),
            b"ACGTNNNNacgt*\n\nTTTT\n".to_vec(),
        ];
        texts.push(contigs(1, 2000, 5000));
        texts.push(contigs(2, 300, 100_000));
        // Bytes of every kind in the lines.
        let mut r = rng(3);
        texts.push(
            (0..20_000)
                .map(|i| {
                    if i % 97 == 96 || i == 19_999 {
                        b'\n'
                    } else {
                        let b = (r() % 256) as u8;
                        if b == b'\n' { b'x' } else { b }
                    }
                })
                .collect(),
        );
        // Very long lines, and lines that are the same.
        texts.push(
            [contigs(4, 1, 70_000).repeat(3), b"ACGT\n".repeat(1000)]
                .concat()
                .iter()
                .copied()
                .collect(),
        );
        for text in &texts {
            let coded = encode(text);
            assert_eq!(&decode(&coded).unwrap(), text);
            for block in [1, 7, 1000, 60_000] {
                let coded = encode_with_block(text, block);
                assert_eq!(&decode(&coded).unwrap(), text, "blocks of {block}");
            }
        }
    }

    #[test]
    fn repeats_cost_little() {
        let text = contigs(1, 2000, 5000);
        let coded = encode(&text);
        assert!(
            coded.len() * 12 < text.len(),
            "{} bytes for {}",
            coded.len(),
            text.len()
        );
        let text = contigs(5, 300, 2_000_000);
        let coded = encode(&text);
        assert!(
            coded.len() * 4 < text.len() * 105 / 100 + 600,
            "{} bytes for {}",
            coded.len(),
            text.len()
        );
    }

    #[test]
    fn the_number_of_threads_does_not_matter() {
        let text = contigs(6, 3000, 20_000);
        let one = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(|| encode_with_block(&text, 50_000));
        let four = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(|| encode_with_block(&text, 50_000));
        assert_eq!(one, four);
    }

    #[test]
    fn damage_is_noticed() {
        let text = contigs(7, 400, 3000);
        let coded = encode_with_block(&text, 20_000);
        assert!(decode(&coded[..0]).is_err());
        for cut in [1, 9, 20, coded.len() / 2, coded.len() - 1] {
            assert!(decode(&coded[..cut]).is_err(), "cut at {cut}");
        }
        let mut r = rng(8);
        for _ in 0..300 {
            let mut bad = coded.clone();
            let at = (r() % bad.len() as u64) as usize;
            bad[at] ^= 1 << (r() % 8);
            match decode(&bad) {
                Ok(out) => assert_eq!(out, text, "byte {at}"),
                Err(_) => {}
            }
        }
        let mut more = coded.clone();
        more.push(0);
        assert!(decode(&more).is_err());
        // The format before is not read: its lines began in other contexts.
        let mut before = coded.clone();
        before[0] = 1;
        assert!(decode(&before).unwrap_err().to_string().contains("unknown format version"));
        let mut newer = coded.clone();
        newer[0] = VERSION + 1;
        assert!(decode(&newer)
            .unwrap_err()
            .to_string()
            .contains("unknown format version"));
    }

    /// FQZ_BENCH=<file of contigs> cargo test --release bench_file -- --ignored --nocapture
    #[test]
    #[ignore]
    fn bench_file() {
        let path = std::env::var("FQZ_BENCH").expect("FQZ_BENCH");
        let text = std::fs::read(path).unwrap();
        let t = std::time::Instant::now();
        let coded = encode(&text);
        let t_encode = t.elapsed();
        let t = std::time::Instant::now();
        let back = decode(&coded).unwrap();
        println!(
            "{} bytes of text -> {} coded; encode {:.2?}, decode {:.2?}",
            text.len(),
            coded.len(),
            t_encode,
            t.elapsed()
        );
        assert!(back == text);
    }
}
