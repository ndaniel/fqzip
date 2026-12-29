// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Context-model coding of short reads (barcodes and UMIs, small RNA).
//!
//! Sorting and merging reads of a few tens of bases saves little, hardly
//! more than the repeated reads, and costs more than that, because the order
//! has to be stored. They are kept in their order and coded base by base
//! instead. Such reads have a fixed
//! arrangement, e.g. a sample or cell barcode followed by a UMI: what a base
//! is likely to be depends on where it stands in the read and on the bases
//! just before it. So the context of a base is
//!   - its position in the read,
//!   - the bases before it in the read (up to 6),
//! and the coder keeps, per context, running statistics of which base
//! followed, as the quality coder does (qualcodec.rs; the counters and the
//! range coder are the same). A barcode that is one of a few dozen then costs
//! a few bits, and a random UMI its 2 bits per base. Nothing says where the
//! barcode ends or how long the reads are: that is learnt from the reads.
//!
//! The end of a read is coded as one more symbol, so no lengths are stored,
//! and reads of any lengths can be mixed.
//!
//! A symbol is coded as `depth` yes/no decisions, highest bit first, walking
//! a binary tree as the quality coder does. With the bytes listed by falling
//! count, the first decision of a read of A, C, G, T (and a rare N) asks
//! "a base, or the end of the read (or the rare byte)?". Its answer depends
//! on the position alone, so the first decision has one counter per position
//! and not one per context; the other decisions use the full context.
//!
//! Reads are coded in blocks of about 64 MB of bases. A block starts with
//! fresh statistics, so blocks are coded independently, on all threads, and
//! the result does not depend on the number of threads. Each block carries a
//! CRC-32 of its reads.
//!
//! Layout (integers little-endian):
//!   u8   format version (1)
//!   u8   K = number of distinct bytes in the reads (0..=16), then those K
//!        bytes, the most frequent first. Byte number i of this list is
//!        symbol i; symbol K is "end of read".
//!   u64  number of blocks
//!   per block: u64 reads, u64 bases, u64 coded bytes,
//!              u32 CRC-32 of its reads, each followed by '\n'
//!   the coded bytes of all blocks

use std::io;

use rayon::prelude::*;

use crate::qualcodec::{Counter, Decoder, Encoder};

const VERSION: u8 = 1;
/// More distinct bytes than this are not handled (the caller then stores the
/// reads another way).
pub const MAX_SYMBOLS: usize = 16;
/// Bases per block.
const BLOCK: usize = 64 << 20;
/// Positions from this one on share their statistics.
const POSITIONS: usize = 64;
/// At most this many earlier bases are in the context ...
const MAX_ORDER: u32 = 6;
/// ... and so many that they have no more than this many combinations.
const MAX_HISTORIES: usize = 1 << 14;

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("short-read stream: {msg}"))
}

/// The statistics of one block and the context of the read being coded.
struct Model {
    /// The counters of the first decision of every position.
    first: Vec<Counter>,
    counters: Vec<Counter>,
    k: usize,
    /// Bits per symbol number (0..=k); a context owns 2^depth counters.
    depth: u32,
    /// Number of combinations of the earlier bases in the context.
    histories: usize,
    /// 2^64 / histories, rounded up: for a remainder without a division.
    histories_inverse: u64,
    pos: usize,
    hist: usize,
}

impl Model {
    fn new(k: usize) -> Self {
        let depth = (usize::BITS - k.leading_zeros()).max(1);
        let mut histories = 1;
        for _ in 0..MAX_ORDER {
            if histories * k.max(1) > MAX_HISTORIES {
                break;
            }
            histories *= k.max(1);
        }
        Model { first: vec![Counter::NEW; POSITIONS], counters: vec![Counter::NEW; (POSITIONS * histories) << depth], k, depth, histories, histories_inverse: (u64::MAX / histories as u64).wrapping_add(1), pos: 0, hist: 0 }
    }
    #[inline(always)]
    fn start_read(&mut self) {
        (self.pos, self.hist) = (0, 0);
    }
    /// Index of the first counter of the current context.
    #[inline(always)]
    fn base(&self) -> usize {
        (self.pos.min(POSITIONS - 1) * self.histories + self.hist) << self.depth
    }
    /// The oldest base leaves the context and `symbol` enters it:
    /// (hist * k + symbol) % histories. The remainder is taken with two
    /// multiplications (D. Lemire, O. Kaser and N. Kurz, "Faster remainder
    /// by direct computation", 2019; exact for numbers below 2^32, which
    /// these are): a division by a number that is known only when the
    /// program runs is the slowest thing a processor does, and this is done
    /// once for every base.
    #[inline(always)]
    fn push(&mut self, symbol: usize) {
        let next = (self.hist * self.k + symbol) as u64;
        debug_assert!(next < 1 << 32 && self.histories < 1 << 32);
        let low = self.histories_inverse.wrapping_mul(next);
        self.hist = ((low as u128 * self.histories as u128) >> 64) as usize;
        debug_assert_eq!(self.hist, next as usize % self.histories);
        self.pos += 1;
    }
}

fn encode_block(k: usize, number: &[u8; 256], reads: &[&[u8]]) -> (Vec<u8>, u32) {
    let mut m = Model::new(k);
    let mut rc = Encoder::new();
    let mut crc = crc32fast::Hasher::new();
    let mut put = |m: &mut Model, symbol: usize| {
        let base = m.base();
        let mut node = 1usize;
        for bit in (0..m.depth).rev() {
            let b = (symbol >> bit) as u32 & 1;
            let c = if node == 1 { &mut m.first[m.pos.min(POSITIONS - 1)] } else { &mut m.counters[base + node] };
            rc.encode(c.p12(), b);
            c.update(b);
            node = node * 2 + b as usize;
        }
    };
    for read in reads {
        crc.update(read);
        crc.update(b"\n");
        m.start_read();
        for &byte in *read {
            let symbol = number[byte as usize] as usize;
            put(&mut m, symbol);
            m.push(symbol);
        }
        put(&mut m, k);
    }
    (rc.finish(), crc.finalize())
}

/// Decode one block into `out`: its reads, each followed by '\n'.
fn decode_block(alphabet: &[u8], reads: u64, coded: &[u8], crc: u32, out: &mut [u8]) -> io::Result<()> {
    let k = alphabet.len();
    let mut m = Model::new(k);
    let mut rc = Decoder::new(coded).map_err(|_| corrupt("damaged data"))?;
    let mut o = 0;
    for _ in 0..reads {
        m.start_read();
        loop {
            let base = m.base();
            let mut node = 1usize;
            for _ in 0..m.depth {
                let c = if node == 1 { &mut m.first[m.pos.min(POSITIONS - 1)] } else { &mut m.counters[base + node] };
                let b = rc.decode(c.p12());
                c.update(b);
                node = node * 2 + b as usize;
            }
            let symbol = node - (1 << m.depth);
            // A damaged stream can hold a read that never ends.
            if symbol > k || o == out.len() {
                return Err(corrupt("damaged data"));
            }
            if symbol == k {
                out[o] = b'\n';
                o += 1;
                break;
            }
            out[o] = alphabet[symbol];
            o += 1;
            m.push(symbol);
        }
    }
    if o != out.len() || crc32fast::hash(out) != crc {
        return Err(corrupt("checksum does not match"));
    }
    Ok(())
}

/// Encode the reads (none may contain '\n'). Returns None if they hold more
/// than MAX_SYMBOLS distinct bytes.
pub fn encode(reads: &[&[u8]]) -> Option<Vec<u8>> {
    encode_with_block(reads, BLOCK)
}

fn encode_with_block(reads: &[&[u8]], block: usize) -> Option<Vec<u8>> {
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
    // The most frequent first, so that the bases come before N and the like.
    let mut alphabet: Vec<u8> = (0..=255u8).filter(|&b| counts[b as usize] > 0).collect();
    alphabet.sort_by_key(|&b| (std::cmp::Reverse(counts[b as usize]), b));
    if alphabet.len() > MAX_SYMBOLS {
        return None;
    }
    let mut number = [0u8; 256];
    for (i, &b) in alphabet.iter().enumerate() {
        number[b as usize] = i as u8;
    }
    // Blocks of whole reads; where they end depends only on the data.
    let mut bounds = vec![0];
    let mut size = 0;
    for (i, r) in reads.iter().enumerate() {
        // A read counts one more than its bases, so that empty reads end blocks too.
        size += r.len() + 1;
        if size >= block {
            bounds.push(i + 1);
            size = 0;
        }
    }
    if *bounds.last().unwrap() != reads.len() {
        bounds.push(reads.len());
    }
    let blocks: Vec<&[&[u8]]> = bounds.windows(2).map(|w| &reads[w[0]..w[1]]).collect();
    let coded: Vec<(Vec<u8>, u32)> = blocks.par_iter().map(|b| encode_block(alphabet.len(), &number, b)).collect();

    let mut out = vec![VERSION, alphabet.len() as u8];
    out.extend_from_slice(&alphabet);
    out.extend_from_slice(&(blocks.len() as u64).to_le_bytes());
    for (b, (bytes, crc)) in blocks.iter().zip(&coded) {
        let bases: usize = b.iter().map(|r| r.len()).sum();
        for v in [b.len(), bases, bytes.len()] {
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

/// Inverse of `encode`: the reads, each followed by '\n'.
pub fn decode(mut data: &[u8]) -> io::Result<Vec<u8>> {
    if take(&mut data, 1)?[0] != VERSION {
        return Err(corrupt("unknown format version (made by a newer fqzip?)"));
    }
    let k = take(&mut data, 1)?[0] as u64;
    if k > MAX_SYMBOLS as u64 {
        return Err(corrupt("bad alphabet"));
    }
    let alphabet = take(&mut data, k)?;
    if alphabet.contains(&b'\n') {
        return Err(corrupt("bad alphabet"));
    }
    let nblocks = take_u64(&mut data)?;
    if nblocks > data.len() as u64 / 28 {
        return Err(corrupt("bad block count"));
    }
    // (reads, coded bytes, CRC, bytes of output) of every block.
    let mut heads = Vec::new();
    let mut total = 0u64;
    for _ in 0..nblocks {
        let (reads, bases, bytes) = (take_u64(&mut data)?, take_u64(&mut data)?, take_u64(&mut data)?);
        let crc = u32::from_le_bytes(take(&mut data, 4)?.try_into().unwrap());
        // A coded byte cannot hold more than 22 714 symbols (each costs at
        // least log2(4096/4095) bits), so larger counts are damage, and are
        // caught here before memory is asked for them.
        let size = reads.checked_add(bases).filter(|&s| s / 32768 <= bytes).ok_or_else(|| corrupt("bad block size"))?;
        total = total.checked_add(size).ok_or_else(|| corrupt("bad block size"))?;
        heads.push((reads, bytes, crc, size));
    }
    let mut coded = Vec::new();
    for &(_, bytes, _, _) in &heads {
        coded.push(take(&mut data, bytes)?);
    }
    if !data.is_empty() {
        return Err(corrupt("extra data at the end"));
    }
    let total = usize::try_from(total).map_err(|_| corrupt("bad block size"))?;
    let mut out = vec![0u8; total];
    let mut jobs = Vec::new();
    let mut out_left = out.as_mut_slice();
    for (&(reads, _, crc, size), coded) in heads.iter().zip(coded) {
        let (block_out, rest) = out_left.split_at_mut(size as usize);
        out_left = rest;
        jobs.push((reads, coded, crc, block_out));
    }
    jobs.into_par_iter().try_for_each(|(reads, coded, crc, block_out)| decode_block(alphabet, reads, coded, crc, block_out))?;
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
        let mut want = Vec::new();
        for r in reads {
            want.extend_from_slice(r);
            want.push(b'\n');
        }
        assert_eq!(decode(&coded).unwrap(), want);
        coded.len()
    }

    /// Reads made of a barcode (one of `barcodes`, with a rare error) and a
    /// random UMI of 8 bases; one read in 50 is cut short, one in 200 has an N.
    fn tagged(seed: u64, n: usize, barcodes: usize) -> Vec<Vec<u8>> {
        let mut r = rng(seed);
        let list: Vec<Vec<u8>> = (0..barcodes).map(|_| (0..12).map(|_| b"ACGT"[(r() % 4) as usize]).collect()).collect();
        (0..n)
            .map(|_| {
                let mut read = list[(r() % barcodes as u64) as usize].clone();
                read.extend((0..8).map(|_| b"ACGT"[(r() % 4) as usize]));
                read.push(b'T');
                if r() % 100 == 0 {
                    read[(r() % 12) as usize] = b"ACGT"[(r() % 4) as usize];
                }
                if r() % 200 == 0 {
                    read[(r() % 21) as usize] = b'N';
                }
                if r() % 50 == 0 {
                    read.truncate((r() % 21) as usize);
                }
                read
            })
            .collect()
    }

    #[test]
    fn round_trips() {
        round_trip(&[], BLOCK);
        round_trip(&[vec![]], BLOCK);
        round_trip(&[vec![], vec![], vec![]], BLOCK);
        round_trip(&[b"A".to_vec()], BLOCK);
        round_trip(&[b"ACGT".to_vec(), vec![], b"NNNN".to_vec(), b"acgtn".to_vec()], BLOCK);
        round_trip(&[b"AC\rGT".to_vec(), b"*".to_vec(), vec![0, 255, 7]], BLOCK);
        round_trip(&tagged(1, 5000, 48), BLOCK);
        // Reads much longer than the positions that have statistics of their own.
        let mut r = rng(2);
        let long: Vec<Vec<u8>> = (0..50).map(|_| (0..r() % 400).map(|_| b"ACGTN"[(r() % 5) as usize]).collect()).collect();
        round_trip(&long, BLOCK);
        // Every number of distinct bytes that is handled.
        for k in 1..=MAX_SYMBOLS as u64 {
            let reads: Vec<Vec<u8>> = (0..200).map(|_| (0..r() % 30).map(|_| b'a' + (r() % k) as u8).collect()).collect();
            round_trip(&reads, BLOCK);
        }
    }

    #[test]
    fn many_blocks() {
        let data = tagged(3, 20000, 48);
        let one = round_trip(&data, BLOCK);
        let many = round_trip(&data, 20000);
        assert!(many > one);
        // Every read a block of its own, also the empty ones.
        let mut small = tagged(4, 40, 3);
        small.extend([vec![], vec![], b"A".to_vec(), vec![]]);
        round_trip(&small, 1);
    }

    #[test]
    fn compresses() {
        // 48 barcodes of 12 bases and a UMI of 8: about 6 + 16 bits a read
        // are needed, against 21 bytes.
        let data = tagged(5, 200000, 48);
        let size = round_trip(&data, BLOCK);
        assert!(size < data.len() * 7 / 2, "{} bytes for {} reads", size, data.len());
    }

    #[test]
    fn too_many_symbols() {
        let read: Vec<u8> = (b'A'..b'A' + 17).collect();
        assert!(encode(&[&read]).is_none());
        assert!(encode(&[&read[..16]]).is_some());
    }

    #[test]
    fn damaged_input_is_an_error() {
        // Two letters only: the statistics are then small, and the many
        // decodings below quick.
        let mut r = rng(6);
        let data: Vec<Vec<u8>> = (0..300).map(|i| (0..20 - (i % 7 == 0) as u64 * (r() % 20)).map(|j| b"AC"[(j % 3 == 0 || r() % 4 == 0) as usize]).collect()).collect();
        let refs: Vec<&[u8]> = data.iter().map(|r| r.as_slice()).collect();
        let mut want = Vec::new();
        for r in &data {
            want.extend_from_slice(r);
            want.push(b'\n');
        }
        let coded = encode_with_block(&refs, 1500).unwrap();
        assert_eq!(decode(&coded).unwrap(), want);
        for cut in 0..coded.len() {
            assert!(decode(&coded[..cut]).is_err(), "cut at {cut}");
        }
        // A changed byte must give an error or, where the byte does not
        // matter (the last bytes of a block are padding), the right data;
        // never wrong data, and never a read without end.
        let mut errors = 0;
        for i in 0..coded.len() {
            for flip in [0x10u8, 0x01, 0x80] {
                let mut bad = coded.clone();
                bad[i] ^= flip;
                match decode(&bad) {
                    Err(_) => errors += 1,
                    Ok(out) => assert_eq!(out, want, "flip at {i}"),
                }
            }
        }
        assert!(errors > coded.len() * 3 * 9 / 10);
    }
}
