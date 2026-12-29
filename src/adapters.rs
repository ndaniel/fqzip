// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Known adapters, and where they start in a read.
//!
//! When the piece of DNA that was sequenced is shorter than the read, the
//! read runs on into the adapter:
//!
//!   read   ACGGTTCAGGCATTCAGCTGTCTCTTATACACATCTCCGAGCCCACGAGAC...
//!          |--- genome -----|--- adapter, then whatever follows ---|
//!
//! Such a read is a nuisance for the merging into contigs: its end fits no
//! other read of the same place, and its smallest k-mer may well lie in the
//! adapter, which sorts it next to the other adapter reads and not next to
//! its neighbours on the genome. So fqzip cuts a read where the adapter
//! starts, before a key is made for it, and stores what it cut off in a
//! stream of its own; decompression puts the two parts together again. The
//! output is the input, byte for byte: the cut is only made inside the
//! archive.
//!
//! Which adapter, if any? The list in adapters.txt holds the adapters that
//! are known. For each one, and for its reverse complement, the first 12
//! bases are its seed. The first 5000 reads of a block are searched for all
//! seeds, and the seeds found in at least one read in 100 are the ones used
//! for that block; if there is none, nothing is cut. A read is then cut where
//! the leftmost of these seeds starts. So an adapter is cut off if at least
//! its first 12 bases are in the read; a shorter piece of it at the very end
//! of a read is left alone.
//!
//! A seed that the reads begin with (nine times in ten that it is seen) is
//! not used. It is no adapter
//! that a read ran into, but a primer in front of what was sequenced (some
//! library preparations leave one there), and a cut would take the whole
//! read away from the merging.
//!
//! Several seeds usually come up together, since what follows the adapter
//! (index, flow cell primer) is in the list as well; the leftmost one decides.
//! A seed that turns up by chance somewhere in a read costs a little
//! compression and nothing else, because every cut is stored.

/// Length of a seed: this many bases of an adapter must be in a read.
pub const SEED: usize = 12;
/// How many reads at the start of a block are searched for the seeds.
pub const SAMPLE: usize = 5000;
/// A seed is used if it is in at least one of this many sampled reads...
const ONE_IN: usize = 100;
/// ...and in at least this many of them.
const MIN_READS: usize = 5;
/// A seed is not used if, in more than 9 in 10 of the sampled reads that
/// have it, it starts within the first this many bases: then the reads begin
/// with it, and it is not what a read runs into at its end. (Not fewer than
/// that: where many reads are nothing but adapter, a real adapter is often
/// at the start as well.)
const AT_START: usize = SEED;
/// A seed with this many equal bases in a row is not used: such words are
/// common in genomes and transcripts (poly-A tails, simple repeats).
const MAX_RUN: usize = 6;

const LIST: &str = include_str!("adapters.txt");

/// A seed that was found in the reads.
pub struct Found {
    /// The seed, 2 bits per base, first base highest.
    pub code: u32,
    /// The seed as text and the adapter it comes from.
    pub name: String,
    /// In how many of the sampled reads it was found.
    pub reads: usize,
}

/// 2 bits for A, C, G, T; 4 for anything else.
const fn base_codes() -> [u8; 256] {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t
}
const BASE: [u8; 256] = base_codes();
const MASK: u32 = (1 << (2 * SEED)) - 1;

/// Call `hit(position, code)` for every run of `SEED` bases A/C/G/T in
/// `read`, from left to right, until it returns true.
#[inline]
fn scan(read: &[u8], mut hit: impl FnMut(usize, u32) -> bool) {
    let (mut code, mut valid) = (0u32, 0usize);
    for (i, &c) in read.iter().enumerate() {
        let b = BASE[c as usize];
        if b > 3 {
            valid = 0;
            continue;
        }
        code = (code << 2 | b as u32) & MASK;
        valid += 1;
        if valid >= SEED && hit(i + 1 - SEED, code) {
            return;
        }
    }
}

/// The seeds of all known adapters.
pub struct Known {
    /// Seed and the line of the list it comes from (and whether from its
    /// reverse complement), sorted by seed; every seed once.
    seeds: Vec<(u32, &'static str, bool)>,
}

impl Known {
    pub fn load() -> Known {
        let mut seeds = Vec::new();
        for line in LIST.lines().filter(|l| !l.is_empty() && !l.starts_with('#')) {
            let (name, seq) = line.split_once('\t').expect("adapters.txt: a name, a tab, a sequence");
            let seq = seq.trim().as_bytes();
            let flipped: Vec<u8> = seq.iter().rev().map(|&c| b"TGCA"[BASE[c as usize].min(3) as usize]).collect();
            for (strand, flip) in [(seq, false), (&flipped[..], true)] {
                let Some(seed) = strand.get(..SEED) else { continue };
                let longest_run = seed.iter().fold((0, 0, 0u8), |(best, run, prev), &c| {
                    let run = if c == prev { run + 1 } else { 1 };
                    (best.max(run), run, c)
                });
                let longest_run: usize = longest_run.0;
                if longest_run >= MAX_RUN || seed.iter().any(|&c| BASE[c as usize] > 3) {
                    continue;
                }
                let code = seed.iter().fold(0u32, |code, &c| code << 2 | BASE[c as usize] as u32);
                seeds.push((code, name, flip));
            }
        }
        // Of the lines that give the same seed, the first one names it.
        seeds.sort_by_key(|s| s.0);
        seeds.dedup_by_key(|s| s.0);
        Known { seeds }
    }

    /// The seeds to cut at, given the first reads of a block: those found in
    /// enough of the first `SAMPLE` reads, unless the reads mostly begin
    /// with them. In order of seed.
    pub fn detect<'a>(&self, reads: impl Iterator<Item = &'a [u8]>) -> Vec<Found> {
        // Per seed: in how many reads, the last read it was seen in, and in
        // how many reads its first place is at the start of the read.
        let mut counts = vec![(0usize, 0usize, 0usize); self.seeds.len()];
        let mut sampled = 0;
        for read in reads.take(SAMPLE) {
            sampled += 1;
            scan(read, |at, code| {
                if let Ok(s) = self.seeds.binary_search_by_key(&code, |s| s.0) {
                    if counts[s].1 != sampled {
                        counts[s] = (counts[s].0 + 1, sampled, counts[s].2 + (at < AT_START) as usize);
                    }
                }
                false
            });
        }
        let enough = |n: usize| n >= MIN_READS && n * ONE_IN >= sampled;
        (self.seeds.iter().zip(&counts))
            .filter(|(_, count)| enough(count.0) && 10 * count.2 <= 9 * count.0)
            .map(|(&(code, name, flip), count)| {
                let text: String = (0..SEED).rev().map(|i| b"ACGT"[(code >> (2 * i) & 3) as usize] as char).collect();
                let name = format!("{text} ({name}{})", if flip { ", reverse complement" } else { "" });
                Found { code, name, reads: count.0 }
            })
            .collect()
    }
}

/// Where the leftmost of the seeds starts in `read`, if one is there.
#[inline]
pub fn cut(read: &[u8], seeds: &[u32]) -> Option<usize> {
    let mut at = None;
    scan(read, |i, code| {
        if seeds.contains(&code) {
            at = Some(i);
        }
        at.is_some()
    });
    at
}

#[cfg(test)]
mod tests {
    use super::*;

    const NEXTERA: &[u8] = b"CTGTCTCTTATACACATCTCCGAGCCCACGAGAC";
    const TRUSEQ: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";

    fn code(seed: &[u8]) -> u32 {
        seed.iter().fold(0, |code, &c| code << 2 | BASE[c as usize] as u32)
    }

    fn genome(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 20) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn the_list_is_read() {
        let known = Known::load();
        // What the lists that adapters.txt is taken from give; the file
        // holds only the sequences that add a seed.
        assert_eq!(known.seeds.len(), 58);
        assert!(known.seeds.windows(2).all(|w| w[0].0 < w[1].0));
        for adapter in [NEXTERA, TRUSEQ, b"TGGAATTCTCGGGTGCCAAGG", b"AAGTCGGAGGCCAAGCGGTC"] {
            assert!(known.seeds.binary_search_by_key(&code(&adapter[..SEED]), |s| s.0).is_ok());
        }
        // Words of one base, or nearly, are no seeds.
        for seed in [&b"AAAAAAAAAAAA"[..], b"GGGGGGGGGGGG", b"TTTTTTTTTTAA", b"TTTTTTAATGAT"] {
            assert!(known.seeds.binary_search_by_key(&code(seed), |s| s.0).is_err());
        }
    }

    #[test]
    fn adapters_are_found_and_cut() {
        let known = Known::load();
        let g = genome(6000, 3);
        // 300 reads of 100 bases; every tenth runs into the adapter.
        let reads: Vec<Vec<u8>> = (0..300)
            .map(|i| {
                let piece = &g[i * 17..i * 17 + 100];
                if i % 10 == 0 { [&piece[..40 + i % 50], NEXTERA].concat()[..100.min(40 + i % 50 + NEXTERA.len())].to_vec() } else { piece.to_vec() }
            })
            .collect();
        let found = known.detect(reads.iter().map(|r| r.as_slice()));
        assert!(found.iter().any(|f| f.code == code(&NEXTERA[..SEED]) && f.reads == 30), "found {}", found.len());
        assert!(found.iter().all(|f| f.code != code(&TRUSEQ[..SEED])));
        assert!(found.iter().any(|f| f.name.starts_with("CTGTCTCTTATA (")));
        let seeds: Vec<u32> = found.iter().map(|f| f.code).collect();
        for (i, read) in reads.iter().enumerate() {
            assert_eq!(cut(read, &seeds), if i % 10 == 0 { Some(40 + i % 50) } else { None }, "read {i}");
        }
        // Reads without adapters: nothing is found. Too few reads with one:
        // nothing either.
        assert!(known.detect(reads.iter().filter(|r| cut(r, &seeds).is_none()).map(|r| r.as_slice())).is_empty());
        assert!(known.detect(reads.iter().take(35).map(|r| r.as_slice())).is_empty());
    }

    #[test]
    fn a_seed_that_the_reads_begin_with_is_not_used() {
        let known = Known::load();
        let g = genome(6000, 4);
        // Every fourth read begins with one known sequence, at its first or
        // second base; every tenth runs into another one.
        let reads: Vec<Vec<u8>> = (0..300)
            .map(|i| {
                let piece = &g[i * 17..i * 17 + 100];
                let read = if i % 4 == 0 { [&piece[..i % 8 / 4], &TRUSEQ[..SEED + 2], piece].concat() } else { piece.to_vec() };
                if i % 10 == 0 { [&read[..60 + i % 30], NEXTERA].concat() } else { read }
            })
            .collect();
        let found = known.detect(reads.iter().map(|r| r.as_slice()));
        assert!(found.iter().all(|f| f.code != code(&TRUSEQ[..SEED])));
        assert!(found.iter().any(|f| f.code == code(&NEXTERA[..SEED]) && f.reads == 30));
        let seeds: Vec<u32> = found.iter().map(|f| f.code).collect();
        // A read that begins with the one is cut where the other starts.
        assert_eq!(cut(&reads[0], &seeds), Some(60));
        assert_eq!(cut(&reads[4], &seeds), None);
        // Four in five of the reads that have it begin with it (reads that
        // are nothing but adapter): it is still used.
        let half: Vec<Vec<u8>> = (0..100).map(|i| if i % 5 != 0 { TRUSEQ.to_vec() } else { [&g[i..i + 60], TRUSEQ].concat() }).collect();
        assert!(known.detect(half.iter().map(|r| r.as_slice())).iter().any(|f| f.code == code(&TRUSEQ[..SEED])));
    }

    #[test]
    fn cut_wants_the_whole_seed() {
        let seeds = [code(&TRUSEQ[..SEED]), code(&NEXTERA[..SEED])];
        let g = genome(50, 9);
        // At the very start, at the very end, one base short of it.
        assert_eq!(cut(TRUSEQ, &seeds), Some(0));
        assert_eq!(cut(&[&g[..], &TRUSEQ[..SEED]].concat(), &seeds), Some(50));
        assert_eq!(cut(&[&g[..], &TRUSEQ[..SEED - 1]].concat(), &seeds), None);
        // The leftmost seed wins, whichever it is.
        assert_eq!(cut(&[&g[..20], NEXTERA, &g[20..], TRUSEQ].concat(), &seeds), Some(20));
        assert_eq!(cut(&[&g[..7], TRUSEQ, NEXTERA].concat(), &seeds), Some(7));
        // An N in the seed, lower case, no seeds, a short read.
        let mut spoilt = [&g[..], TRUSEQ].concat();
        spoilt[55] = b'N';
        assert_eq!(cut(&spoilt, &seeds), None);
        assert_eq!(cut(&TRUSEQ.to_ascii_lowercase(), &seeds), None);
        assert_eq!(cut(TRUSEQ, &[]), None);
        assert_eq!(cut(b"AGATCGG", &seeds), None);
        assert_eq!(cut(b"", &seeds), None);
    }
}
