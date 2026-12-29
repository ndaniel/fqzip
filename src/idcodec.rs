// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Token coding of read IDs.
//!
//! Neighbouring IDs in a FASTQ file differ in only a few places, e.g.
//!   SRR2584863.1 HWI-ST957:244:H73TDADXX:1:1101:4712:2181/1
//!   SRR2584863.2 HWI-ST957:244:H73TDADXX:1:1101:8571:2191/1
//! Each ID is cut into tokens (numbers and the text between them) and every
//! token is described relative to the token at the same place in the previous
//! ID: "same text", "new text", "this number" or "previous number plus d".
//! All descriptions of one token place are stored together as a column, so a
//! place that never changes costs next to nothing, and numbers are stored as
//! byte planes. The result is meant to be passed through a general-purpose
//! compressor.
//!
//! Any sequence of lines survives a round trip byte for byte: whatever does
//! not fit the number rules is simply kept as text.
//!
//! Some IDs carry a tag that is new in nearly every read, e.g. the UMI or
//! barcode of the read, as in
//!   NS500683:9:HG3HHBGYW:1:11101:2986:1060 2:N:0:ATCTCAGG TAAACAGG
//! A general-purpose compressor does badly on such a column of short random
//! texts. They are what the short-read coder (seqcodec.rs) is made for: it
//! spends nothing on the part that stays the same and 2 bits on a random
//! base. So a text column that changes in most lines is given to that coder,
//! if the result is smaller than what zstd makes of it.
//!
//! The coordinates of a patterned flow cell take few of the values of their
//! range: on a NovaSeq x has about 3,540 values up to 33,000 and y 2,304 up
//! to 37,000. Such a column is stored as the rank of every number among the
//! numbers that occur in it (or as differences of ranks), followed by the
//! list of those numbers. On whole files with such names the IDs become
//! 22% to 24% smaller; columns of other names are left as they are.
//!
//! Layout of the encoded buffer (varint = unsigned LEB128):
//!   byte    format version: 3 if some column holds ranks; or else 2 if some
//!           column uses the short-read coder; or else 1
//!   varint  number of lines
//!   nums    tokens per line, in planes of width 1 or more: so every line
//!           takes a byte of the buffer at least, and a damaged number of
//!           lines cannot ask for more lines than the buffer has bytes
//!   varint  number of columns
//!   per column:
//!     byte      flags. 1: numbers are stored as differences where possible;
//!               2 (not in version 1): the texts went through the short-read
//!               coder; 4 (version 3 only): the numbers are ranks
//!     varint+bytes  one op per line that has a token in this column
//!     nums      the numbers of the OP_NUM / OP_DELTA tokens, in line order;
//!               with flag 4 their ranks, or the differences of the ranks
//!     nums      with flag 4 only: the distinct numbers of the column in
//!               rising order, each as the difference to the one before
//!     varint+bytes  the texts of the OP_TEXT tokens, each ended by '\n'; or,
//!               with flag 2, what seqcodec makes of those texts
//!   nums = varint count, byte width, then `width` planes of `count` bytes:
//!          the lowest byte of every value, then the next byte, and so on

use std::io;
use std::io::Write;

use rayon::prelude::*;

use crate::seqcodec;

const VERSION: u8 = 1;
/// Written when some column's texts are coded by the short-read coder.
const VERSION_CODED_TEXT: u8 = 2;
/// Column flags.
const FLAG_DELTA: u8 = 1;
const FLAG_CODED_TEXT: u8 = 2;
/// Written when the numbers of some column are stored as ranks.
const VERSION_RANKED: u8 = 3;
/// The numbers of the column are stored as their ranks among the distinct
/// numbers of the column, and the sorted distinct numbers follow them.
const FLAG_RANK: u8 = 4;
/// A column is looked at for ranks only if its largest number is below this:
/// the distinct numbers are found with a table that has an entry per value.
const RANK_LIMIT: u64 = 1 << 20;
/// Ranks are taken only if they should save this many bits per number at
/// least. Without it two columns of HiSeq names that hardly ever change took
/// ranks, for 125 bytes of 4.2 MB.
const RANK_GAIN: f64 = 1.0 / 16.0;
/// A line is cut into at most this many tokens; the last one takes the rest.
const MAX_TOKENS: usize = 64;
/// Longest digit run stored as a number (always fits in 63 bits).
const MAX_DIGITS: usize = 18;

/// Same text as the previous token of this column.
const OP_MATCH: u8 = 0;
/// New text, taken from the column's text stream.
const OP_TEXT: u8 = 1;
/// A number, stored as is.
const OP_NUM: u8 = 2;
/// A number, stored as the (zigzag) difference to the column's previous number.
const OP_DELTA: u8 = 3;

fn corrupt(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("ID stream: {msg}"))
}

fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8 & 0x7f) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn put_bytes(out: &mut Vec<u8>, bytes: &[u8]) {
    put_varint(out, bytes.len() as u64);
    out.extend_from_slice(bytes);
}

#[inline]
fn zigzag(d: u64) -> u64 {
    (d << 1) ^ (((d as i64) >> 63) as u64)
}

#[inline]
fn unzigzag(z: u64) -> u64 {
    (z >> 1) ^ (z & 1).wrapping_neg()
}

/// Number of bytes needed for the largest value (0 if all are zero).
fn width_of(vals: &[u64]) -> usize {
    let max = vals.iter().copied().max().unwrap_or(0);
    (64 - max.leading_zeros() as usize + 7) / 8
}

fn put_nums(out: &mut Vec<u8>, vals: &[u64]) {
    put_nums_wide(out, vals, 0)
}

/// The same with at least `least` planes.
fn put_nums_wide(out: &mut Vec<u8>, vals: &[u64], least: usize) {
    let width = width_of(vals).max(least);
    put_varint(out, vals.len() as u64);
    out.push(width as u8);
    for plane in 0..width {
        out.extend(vals.iter().map(|&v| (v >> (8 * plane)) as u8));
    }
}

/// Size in bits of `n` bytes that occur as often as `hist` says, entropy coded.
fn hist_bits(hist: &[u64; 256], n: usize) -> f64 {
    let n = n as f64;
    hist.iter().filter(|&&c| c > 0).map(|&c| c as f64 * (n / c as f64).log2()).sum()
}

/// Rough size in bits of `vals` stored as byte planes and entropy coded.
fn plane_bits(vals: &[u64]) -> f64 {
    let mut bits = 0.0;
    for plane in 0..width_of(vals) {
        let mut hist = [0u64; 256];
        for &v in vals {
            hist[(v >> (8 * plane)) as u8 as usize] += 1;
        }
        bits += hist_bits(&hist, vals.len());
    }
    bits
}

/// The numbers of a column as ranks.
struct Ranked {
    /// What is stored for every number: its rank, or with `delta` the
    /// difference to the rank before where a number follows a number.
    stored: Vec<u64>,
    delta: bool,
    /// The distinct numbers in rising order, each as the difference to the
    /// one before.
    steps: Vec<u64>,
}

/// The numbers of `col` as ranks among the distinct numbers of the column,
/// if that should code clearly smaller than `bits`, the rough size of the
/// better of number and difference: by 1/32 and by RANK_GAIN bits per number
/// at least, with the list of the distinct numbers counted in at a byte per
/// plane and value. The sizes are those of byte planes, entropy coded, as
/// for the choice between number and difference.
///
/// Measured on 33.4 M names of a NovaSeq (10x, reads of 28 bases): x goes
/// from 14.96 bits as a number to 10.79 as a difference of ranks, y from
/// 0.90 as a difference to 0.72; the IDs from 69.9 MB to 54.0 MB.
fn ranked(col: &Column, bits: f64) -> Option<Ranked> {
    let n = col.nums.len();
    let least = (bits / 32.0).max(n as f64 * RANK_GAIN);
    // A column that costs next to nothing has nothing to gain: this leaves
    // out the columns that never or hardly ever change before any work.
    if bits <= least {
        return None;
    }
    let max = col.nums.iter().copied().max()?;
    if max >= RANK_LIMIT {
        return None;
    }
    let mut rank_of = vec![0u32; max as usize + 1];
    for &v in &col.nums {
        rank_of[v as usize] = 1;
    }
    let mut table = Vec::new();
    for (v, rank) in rank_of.iter_mut().enumerate() {
        if *rank != 0 {
            *rank = table.len() as u32;
            table.push(v as u64);
        }
    }
    // With more than half of the values in use a rank is one bit shorter
    // than the number at the very most.
    if table.len() > rank_of.len() / 2 {
        return None;
    }
    let ranks: Vec<u32> = col.nums.iter().map(|&v| rank_of[v as usize]).collect();
    let difference = |i: usize| match col.after_num[i] {
        true => zigzag((ranks[i] as u64).wrapping_sub(ranks[i - 1] as u64)),
        false => ranks[i] as u64,
    };
    // Both forms are counted in one pass: [0] the ranks, [1] the differences.
    let width = width_of(&[2 * (table.len() as u64 - 1)]);
    let mut hist = vec![[[0u64; 256]; 2]; width];
    for i in 0..n {
        let (rank, diff) = (ranks[i] as u64, difference(i));
        for (plane, h) in hist.iter_mut().enumerate() {
            h[0][(rank >> (8 * plane)) as u8 as usize] += 1;
            h[1][(diff >> (8 * plane)) as u8 as usize] += 1;
        }
    }
    let bits_of = |form: usize| hist.iter().map(|h| hist_bits(&h[form], n)).sum::<f64>();
    let (bits_rank, bits_diff) = (bits_of(0), bits_of(1));
    let delta = bits_diff < bits_rank;
    let steps: Vec<u64> = (0..table.len()).map(|i| if i > 0 { table[i] - table[i - 1] } else { table[0] }).collect();
    let bits_list = (8 * width_of(&steps) * steps.len()) as f64;
    if bits_rank.min(bits_diff) + bits_list >= bits - least {
        return None;
    }
    let stored = match delta {
        true => (0..n).map(difference).collect(),
        false => ranks.iter().map(|&rank| rank as u64).collect(),
    };
    Some(Ranked { stored, delta, steps })
}

#[derive(Default)]
struct Column {
    ops: Vec<u8>,
    nums: Vec<u64>,
    /// For each entry of `nums`: the column's previous token was a number too.
    after_num: Vec<bool>,
    text: Vec<u8>,
    /// The previous token of this column: its text, or empty after a number.
    prev_text: Vec<u8>,
    prev_was_num: bool,
}

enum Token<'a> {
    Num(u64),
    Text(&'a [u8]),
}

/// Cut a line into tokens. Putting the tokens' bytes back together gives the
/// line again; a number token is always the plain decimal form of its value.
fn tokens(line: &[u8]) -> impl Iterator<Item = Token<'_>> {
    let mut p = 0;
    let mut count = 0;
    std::iter::from_fn(move || {
        if p >= line.len() {
            return None;
        }
        count += 1;
        let start = p;
        if count == MAX_TOKENS {
            p = line.len();
            return Some(Token::Text(&line[start..]));
        }
        if !line[p].is_ascii_digit() {
            while p < line.len() && !line[p].is_ascii_digit() {
                p += 1;
            }
            return Some(Token::Text(&line[start..p]));
        }
        let mut end = p;
        while end < line.len() && line[end].is_ascii_digit() {
            end += 1;
        }
        // Leading zeros are a token of their own, so 0099 -> 0100 changes a
        // short text and a number, not the whole run.
        if line[p] == b'0' && end - p > 1 {
            while p < end && line[p] == b'0' {
                p += 1;
            }
            return Some(Token::Text(&line[start..p]));
        }
        p = end;
        if end - start > MAX_DIGITS {
            return Some(Token::Text(&line[start..end]));
        }
        Some(Token::Num(line[start..end].iter().fold(0u64, |v, &c| v * 10 + (c - b'0') as u64)))
    })
}

/// Below this many lines the short-read coder is not tried: it could save a
/// few hundred bytes at most, and setting it up costs more time than that is
/// worth when an input is cut into many small blocks.
const MIN_CODED_LINES: usize = 256;

/// Which of the two is smaller is tried on this many texts of a column, the
/// first ones, and holds for all of them.
const TRIED_TEXTS: usize = 1 << 18;

/// What the short-read coder makes of the texts of a column, if that is
/// worth having: there must be enough lines, the column must change in most
/// of them (at least one byte of new text per line on average), the coder
/// must be able to take it, and the result must be smaller than zstd's at
/// `level`. The two are compared on the first TRIED_TEXTS texts: to put all
/// of a large column through both, only to throw one result away, took
/// longer than anything else that is done to the IDs.
fn coded_text(text: &[u8], lines: usize, level: i32) -> Option<Vec<u8>> {
    if lines < MIN_CODED_LINES || text.len() < lines {
        return None;
    }
    let texts: Vec<&[u8]> = text.split(|&c| c == b'\n').collect();
    // What follows the last newline is not a text.
    let texts = &texts[..texts.len() - 1];
    let tried = &texts[..texts.len().min(TRIED_TEXTS)];
    let tried_bytes: usize = tried.iter().map(|t| t.len() + 1).sum();
    let coded = seqcodec::encode(tried)?;
    // At least one worker, as for the archive members, so that the size does
    // not depend on the number of threads.
    let zstd_size = (|| -> io::Result<usize> {
        let mut z = zstd::stream::write::Encoder::new(Vec::new(), level)?;
        z.multithread(rayon::current_num_threads().max(1) as u32)?;
        z.write_all(&text[..tried_bytes])?;
        Ok(z.finish()?.len())
    })()
    .ok()?;
    if coded.len() >= zstd_size {
        return None;
    }
    match tried.len() == texts.len() {
        true => Some(coded),
        false => seqcodec::encode(texts),
    }
}

/// The columns of some lines that follow one another, and the tokens of
/// each line, cut as if no line came before them.
fn cut<'a>(lines: impl Iterator<Item = &'a [u8]>) -> (Vec<Column>, Vec<u64>) {
    let mut cols: Vec<Column> = Vec::new();
    let mut per_line: Vec<u64> = Vec::new();
    for line in lines {
        let mut n = 0;
        for tok in tokens(line) {
            if n == cols.len() {
                cols.push(Column::default());
            }
            let col = &mut cols[n];
            n += 1;
            match tok {
                Token::Num(v) => {
                    col.ops.push(OP_NUM);
                    col.after_num.push(col.prev_was_num);
                    col.nums.push(v);
                    col.prev_was_num = true;
                    col.prev_text.clear();
                }
                Token::Text(t) => {
                    if !col.prev_was_num && col.prev_text == t {
                        col.ops.push(OP_MATCH);
                    } else {
                        col.ops.push(OP_TEXT);
                        col.text.extend_from_slice(t);
                        col.text.push(b'\n');
                        col.prev_text.clear();
                        col.prev_text.extend_from_slice(t);
                    }
                    col.prev_was_num = false;
                }
            }
        }
        per_line.push(n as u64);
    }
    (cols, per_line)
}

/// Put the columns of the lines that come next after those of `cols`, so
/// that the whole is what `cut` gives for all the lines together. Only the
/// first token of a column of `next` was cut without what came before it: a
/// number may come after a number, and a text may be the one before it
/// again (a token is never empty, so it was taken for a new text).
fn join(cols: &mut Vec<Column>, next: Vec<Column>) {
    for (n, mut more) in next.into_iter().enumerate() {
        if n == cols.len() {
            cols.push(Column::default());
        }
        let col = &mut cols[n];
        let mut text = more.text.as_slice();
        match more.ops.first() {
            None => continue,
            Some(&OP_NUM) => more.after_num[0] = col.prev_was_num,
            Some(_) => {
                let end = text.iter().position(|&c| c == b'\n').expect("a text ends with a newline");
                if !col.prev_was_num && col.prev_text == text[..end] {
                    more.ops[0] = OP_MATCH;
                    text = &text[end + 1..];
                }
            }
        }
        col.ops.extend_from_slice(&more.ops);
        col.nums.extend_from_slice(&more.nums);
        col.after_num.extend_from_slice(&more.after_num);
        col.text.extend_from_slice(text);
        col.prev_text = more.prev_text;
        col.prev_was_num = more.prev_was_num;
    }
}

/// Encode the lines (none may contain '\n'). `level` is the zstd level that
/// the result will be compressed with.
#[cfg(test)]
pub fn encode<'a>(lines: impl Iterator<Item = &'a [u8]>, level: i32) -> Vec<u8> {
    let lines: Vec<&[u8]> = lines.collect();
    encode_of(&lines, |line| line, level)
}

/// Lines are cut into tokens this many at a time, on one thread.
const CUT_LINES: usize = 1 << 16;

/// Encode the lines (none may contain '\n') of `items`, in their order.
/// `level` is the zstd level that the result will be compressed with. The
/// result does not depend on the number of threads.
pub fn encode_of<'a, T: Sync>(items: &'a [T], line: impl Fn(&'a T) -> &'a [u8] + Sync, level: i32) -> Vec<u8> {
    encode_cut(items, line, level, CUT_LINES)
}

fn encode_cut<'a, T: Sync>(items: &'a [T], line: impl Fn(&'a T) -> &'a [u8] + Sync, level: i32, cut_lines: usize) -> Vec<u8> {
    // Cut on all threads, some lines at a time, and put together in order.
    let (mut cols, mut per_line) = (Vec::new(), Vec::with_capacity(items.len()));
    for some in items.chunks(cut_lines * rayon::current_num_threads().max(1)) {
        let parts: Vec<(Vec<Column>, Vec<u64>)> = some.par_chunks(cut_lines).map(|lines| cut(lines.iter().map(&line))).collect();
        for (next, tokens) in parts {
            join(&mut cols, next);
            per_line.extend_from_slice(&tokens);
        }
    }

    let coded: Vec<Option<Vec<u8>>> = cols.iter().map(|col| coded_text(&col.text, per_line.len(), level)).collect();
    // The columns are made ready side by side.
    let ready: Vec<Vec<u8>> = cols
        .par_iter_mut()
        .zip(&coded)
        .map(|(col, coded)| {
            let mut out = Vec::new();
            // Differences help for counters and sorted coordinates and hurt
            // for random values, so pick per column whichever should code
            // smaller.
            let deltas: Vec<u64> = (0..col.nums.len())
                .map(|i| if col.after_num[i] { zigzag(col.nums[i].wrapping_sub(col.nums[i - 1])) } else { col.nums[i] })
                .collect();
            let (bits_delta, bits_plain) = (plane_bits(&deltas), plane_bits(&col.nums));
            // Numbers that take few of the values of their range go as ranks.
            let ranked = ranked(col, bits_delta.min(bits_plain));
            let use_delta = ranked.as_ref().map_or(bits_delta < bits_plain, |ranked| ranked.delta);
            if use_delta {
                let mut i = 0;
                for op in col.ops.iter_mut().filter(|op| **op == OP_NUM) {
                    if col.after_num[i] {
                        *op = OP_DELTA;
                    }
                    i += 1;
                }
            }
            out.push(if use_delta { FLAG_DELTA } else { 0 } | if coded.is_some() { FLAG_CODED_TEXT } else { 0 } | if ranked.is_some() { FLAG_RANK } else { 0 });
            put_bytes(&mut out, &col.ops);
            match &ranked {
                Some(ranked) => {
                    put_nums(&mut out, &ranked.stored);
                    put_nums(&mut out, &ranked.steps);
                }
                None => put_nums(&mut out, if use_delta { &deltas } else { &col.nums }),
            }
            put_bytes(&mut out, coded.as_deref().unwrap_or(&col.text));
            out
        })
        .collect();
    // The version says what a column may hold.
    let version = if ready.iter().any(|column| column[0] & FLAG_RANK != 0) {
        VERSION_RANKED
    } else if coded.iter().any(|c| c.is_some()) {
        VERSION_CODED_TEXT
    } else {
        VERSION
    };
    let mut out = vec![version];
    put_varint(&mut out, per_line.len() as u64);
    // One plane at least, also when no line has a token: see the layout.
    put_nums_wide(&mut out, &per_line, 1);
    put_varint(&mut out, cols.len() as u64);
    for column in &ready {
        out.extend_from_slice(column);
    }
    out
}

struct Reader<'a> {
    data: &'a [u8],
}

impl<'a> Reader<'a> {
    fn byte(&mut self) -> io::Result<u8> {
        let (&b, rest) = self.data.split_first().ok_or_else(|| corrupt("ends too early"))?;
        self.data = rest;
        Ok(b)
    }
    fn varint(&mut self) -> io::Result<u64> {
        let mut v = 0u64;
        for shift in (0..64).step_by(7) {
            let b = self.byte()?;
            v |= ((b & 0x7f) as u64) << shift;
            if b < 0x80 {
                return Ok(v);
            }
        }
        Err(corrupt("bad number"))
    }
    fn take(&mut self, n: u64) -> io::Result<&'a [u8]> {
        if n > self.data.len() as u64 {
            return Err(corrupt("ends too early"));
        }
        let (head, rest) = self.data.split_at(n as usize);
        self.data = rest;
        Ok(head)
    }
    fn bytes(&mut self) -> io::Result<&'a [u8]> {
        let n = self.varint()?;
        self.take(n)
    }
    fn nums(&mut self) -> io::Result<Nums<'a>> {
        let count = self.varint()?;
        let width = self.byte()? as usize;
        if width > 8 {
            return Err(corrupt("bad number width"));
        }
        let size = count.checked_mul(width as u64).ok_or_else(|| corrupt("bad count"))?;
        Ok(Nums { count, width, planes: self.take(size)?, next: 0 })
    }
}

/// Numbers stored as byte planes, read one after another.
struct Nums<'a> {
    count: u64,
    width: usize,
    planes: &'a [u8],
    next: u64,
}

impl Nums<'_> {
    fn next(&mut self) -> io::Result<u64> {
        if self.next >= self.count {
            return Err(corrupt("a column has too few numbers"));
        }
        let (i, n) = (self.next as usize, self.count as usize);
        self.next += 1;
        Ok((0..self.width).fold(0u64, |v, p| v | (self.planes[p * n + i] as u64) << (8 * p)))
    }
    fn done(&self) -> bool {
        self.next == self.count
    }
}

struct ColumnReader<'a> {
    ops: &'a [u8],
    nums: Nums<'a>,
    /// With FLAG_RANK: the distinct numbers of the column in rising order;
    /// `nums` and `prev_num` are then ranks among them.
    table: Option<Vec<u64>>,
    text: &'a [u8],
    prev_text: &'a [u8],
    prev_num: Option<u64>,
}

/// The two digits of every number below 100.
const TWO_DIGITS: [u8; 200] = {
    let mut table = [0u8; 200];
    let mut i = 0;
    while i < 100 {
        table[2 * i] = b'0' + (i / 10) as u8;
        table[2 * i + 1] = b'0' + (i % 10) as u8;
        i += 1;
    }
    table
};

/// The number in decimal, two digits for each division (too small to
/// measure alone: see `ask_for` in main.rs).
fn push_decimal(out: &mut Vec<u8>, mut v: u64) {
    let mut digits = [0u8; 20];
    let mut i = digits.len();
    while v >= 100 {
        let pair = 2 * (v % 100) as usize;
        v /= 100;
        i -= 2;
        digits[i..i + 2].copy_from_slice(&TWO_DIGITS[pair..pair + 2]);
    }
    if v >= 10 {
        i -= 2;
        digits[i..i + 2].copy_from_slice(&TWO_DIGITS[2 * v as usize..2 * v as usize + 2]);
    } else {
        i -= 1;
        digits[i] = b'0' + v as u8;
    }
    out.extend_from_slice(&digits[i..]);
}

/// Inverse of `encode`: the lines, each followed by '\n'.
pub fn decode(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut r = Reader { data };
    let version = r.byte()?;
    if version != VERSION && version != VERSION_CODED_TEXT && version != VERSION_RANKED {
        return Err(corrupt("unknown format version (made by a newer fqzip?)"));
    }
    let lines = r.varint()?;
    let mut per_line = r.nums()?;
    if per_line.count != lines {
        return Err(corrupt("line count does not match"));
    }
    // Lines that take no byte could be any number: ten bytes would ask for
    // 2^64 empty lines.
    if per_line.width == 0 && lines > 0 {
        return Err(corrupt("the lines have no token counts"));
    }
    let ncols = r.varint()?;
    if ncols > MAX_TOKENS as u64 {
        return Err(corrupt("too many columns"));
    }
    let mut heads = Vec::new();
    // The texts of the columns that went through the short-read coder.
    let mut decoded: Vec<Option<Vec<u8>>> = Vec::new();
    for _ in 0..ncols {
        let flags = r.byte()?;
        let known = match version {
            VERSION => FLAG_DELTA,
            VERSION_CODED_TEXT => FLAG_DELTA | FLAG_CODED_TEXT,
            _ => FLAG_DELTA | FLAG_CODED_TEXT | FLAG_RANK,
        };
        if flags > known {
            return Err(corrupt("bad column header"));
        }
        let ops = r.bytes()?;
        let nums = r.nums()?;
        let table = if flags & FLAG_RANK != 0 {
            let mut steps = r.nums()?;
            // Every number of the list is the number of one token at least;
            // a list without planes could claim any length.
            if steps.count > ops.len() as u64 {
                return Err(corrupt("a list of numbers is longer than its column"));
            }
            let mut table = Vec::with_capacity(steps.count as usize);
            let mut value = 0u64;
            for _ in 0..steps.count {
                value = value.wrapping_add(steps.next()?);
                table.push(value);
            }
            Some(table)
        } else {
            None
        };
        let text = r.bytes()?;
        decoded.push(if flags & FLAG_CODED_TEXT != 0 {
            Some(seqcodec::decode(text).map_err(|e| corrupt(&format!("texts of a column: {e}")))?)
        } else {
            None
        });
        heads.push((ops, nums, table, text));
    }
    if !r.data.is_empty() {
        return Err(corrupt("extra data at the end"));
    }
    let mut cols: Vec<ColumnReader> = heads
        .into_iter()
        .zip(&decoded)
        .map(|((ops, nums, table, text), decoded)| ColumnReader { ops, nums, table, text: decoded.as_deref().unwrap_or(text), prev_text: &[], prev_num: None })
        .collect();

    let mut out = Vec::new();
    for _ in 0..lines {
        let n = per_line.next()?;
        if n > ncols {
            return Err(corrupt("a line has more tokens than there are columns"));
        }
        for col in &mut cols[..n as usize] {
            let (&op, rest) = col.ops.split_first().ok_or_else(|| corrupt("a column has too few tokens"))?;
            col.ops = rest;
            match op {
                OP_MATCH | OP_TEXT => {
                    if op == OP_TEXT {
                        let end = col.text.iter().position(|&c| c == b'\n').ok_or_else(|| corrupt("a column has too few texts"))?;
                        col.prev_text = &col.text[..end];
                        col.text = &col.text[end + 1..];
                    } else if col.prev_num.is_some() || col.prev_text.is_empty() {
                        return Err(corrupt("repeat of a text that is not there"));
                    }
                    col.prev_num = None;
                    out.extend_from_slice(col.prev_text);
                }
                OP_NUM | OP_DELTA => {
                    let mut v = col.nums.next()?;
                    if op == OP_DELTA {
                        let prev = col.prev_num.ok_or_else(|| corrupt("difference to a number that is not there"))?;
                        v = prev.wrapping_add(unzigzag(v));
                    }
                    col.prev_num = Some(v);
                    if let Some(table) = &col.table {
                        v = *usize::try_from(v).ok().and_then(|rank| table.get(rank)).ok_or_else(|| corrupt("a rank beyond the list of numbers"))?;
                    }
                    push_decimal(&mut out, v);
                }
                _ => return Err(corrupt("unknown token type")),
            }
        }
        out.push(b'\n');
    }
    if cols.iter().any(|c| !c.ops.is_empty() || !c.nums.done() || !c.text.is_empty()) {
        return Err(corrupt("a column has data left over"));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_trip(lines: &[&[u8]]) {
        let coded = encode(lines.iter().copied(), 3);
        // The same, wherever the lines are cut into pieces for the threads.
        for cut_lines in [1, 2, 3, 5] {
            assert!(encode_cut(lines, |line| line, 3, cut_lines) == coded, "pieces of {cut_lines} lines: {lines:?}");
        }
        let mut want = Vec::new();
        for l in lines {
            want.extend_from_slice(l);
            want.push(b'\n');
        }
        assert_eq!(decode(&coded).unwrap(), want, "lines: {lines:?}");
    }

    #[test]
    fn typical_ids() {
        round_trip(&[
            b"SRR2584863.1 HWI-ST957:244:H73TDADXX:1:1101:4712:2181/1",
            b"SRR2584863.2 HWI-ST957:244:H73TDADXX:1:1101:8571:2191/1",
            b"SRR2584863.3 HWI-ST957:244:H73R4ADXX:1:1101:9337:2248/1",
            b"SRR2584863.4 HWI-ST957:244:H73TDADXX:2:1101:9615:2159/1",
        ]);
    }

    #[test]
    fn awkward_lines() {
        round_trip(&[]);
        round_trip(&[b""]);
        round_trip(&[b"", b"", b"x", b""]);
        round_trip(&[b"read1\r", b"read2\r"]);
        round_trip(&[b"0", b"00", b"000", b"0", b"007", b"7", b"0070", b"70"]);
        round_trip(&[b"r_0098", b"r_0099", b"r_0100", b"r_9999", b"r_10000"]);
        round_trip(&[b"5", b"3", b"3", b"18446744073709551615", b"999999999999999999", b"0", b"1000000000000000000"]);
        round_trip(&[b"123456789012345678901234567890", b"123456789012345678901234567891"]);
        round_trip(&[b"a1", b"a", b"a1b2c3", b"1", b"a1", b"9a"]);
        round_trip(&[b"12", b"ab", b"12", b"ab", b"ab"]);
        round_trip(&["näme 1 \u{1F600}".as_bytes(), b"\xff\xfe 2", b"\x00\x01 3"]);
        round_trip(&[b" ", b"  ", b"\t1\t"]);
    }

    #[test]
    fn tags_go_through_the_short_read_coder() {
        // IDs that end in a random tag of 8 bases, a few with an N or cut short.
        let mut x = 88172645463325252u64;
        let mut r = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let ids: Vec<Vec<u8>> = (0..4000)
            .map(|i| {
                let mut tag: Vec<u8> = (0..8).map(|_| b"ACGT"[(r() % 4) as usize]).collect();
                if i % 300 == 7 {
                    tag[3] = b'N';
                }
                tag.truncate(if i % 500 == 9 { 5 } else { 8 });
                [format!("NS5:9:HG3:1:11101:{}:{} 2:N:0:ATCTCAGG ", r() % 20000, 1000 + i).as_bytes(), &tag[..]].concat()
            })
            .collect();
        let lines: Vec<&[u8]> = ids.iter().map(|l| l.as_slice()).collect();
        round_trip(&lines);
        let coded = encode(lines.iter().copied(), 3);
        assert_eq!(coded[0], VERSION_CODED_TEXT);
        // Tags that rarely change stay as text, in the old format.
        let calm: Vec<Vec<u8>> = (0..4000).map(|i| format!("r{} tag:{}", i, if i % 900 == 0 { "ACGTTGCA" } else { "TTGACGTA" }).into_bytes()).collect();
        let lines: Vec<&[u8]> = calm.iter().map(|l| l.as_slice()).collect();
        round_trip(&lines);
        assert_eq!(encode(lines.iter().copied(), 3)[0], VERSION);
        // Damage in the coded texts is an error, never a panic.
        let lines: Vec<&[u8]> = ids.iter().map(|l| l.as_slice()).take(300).collect();
        let coded = encode(lines.iter().copied(), 3);
        assert_eq!(coded[0], VERSION_CODED_TEXT);
        for cut in 0..coded.len() {
            assert!(decode(&coded[..cut]).is_err(), "cut at {cut}");
        }
        for i in (0..coded.len()).step_by(3) {
            let mut bad = coded.clone();
            bad[i] ^= 0x21;
            let _ = decode(&bad);
        }
        // Version 1 knows no coded texts.
        let mut old = coded.clone();
        old[0] = VERSION;
        assert!(decode(&old).is_err());
    }

    #[test]
    fn sparse_numbers_are_stored_as_ranks() {
        // Names of a patterned flow cell: x takes one value in 18 or 19, y
        // goes up in steps of 15 or 16 and stays for a few reads.
        let mut seed = 88172645463325252u64;
        let mut r = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let xs: Vec<u64> = (0..1700).map(|i| 1000 + i * 18 + i * 3 / 4).collect();
        let mut y = 1000;
        let ids: Vec<Vec<u8>> = (0..30000)
            .map(|i| {
                if r() % 5 == 0 {
                    y += 15 + r() % 2 + 31 * (r() % 3);
                }
                if i % 9000 == 8999 {
                    y = 1000;
                }
                format!("A00519:593:HNW3FDSXY:1:{}:{}:{} 1:N:0:GGTCAATA", 1101 + i / 9000, xs[(r() % 1700) as usize], y).into_bytes()
            })
            .collect();
        let lines: Vec<&[u8]> = ids.iter().map(|l| l.as_slice()).collect();
        round_trip(&lines);
        let coded = encode(lines.iter().copied(), 3);
        assert_eq!(coded[0], VERSION_RANKED);
        // The same names with x anywhere: no ranks.
        let free: Vec<Vec<u8>> = (0..30000).map(|i| format!("A00519:593:HNW3FDSXY:1:1101:{}:{} 1:N:0:GGTCAATA", 1000 + r() % 31000, 1000 + i).into_bytes()).collect();
        let free_lines: Vec<&[u8]> = free.iter().map(|l| l.as_slice()).collect();
        round_trip(&free_lines);
        assert_eq!(encode(free_lines.iter().copied(), 3)[0], VERSION);
        // Numbers that take few values but hardly ever change: no ranks.
        let calm: Vec<Vec<u8>> = (0..30000).map(|i| format!("HWI:{}:H73:{}:x{}", 244 + i / 20000, 1 + i / 10000 * 3, r() % 2).into_bytes()).collect();
        let calm_lines: Vec<&[u8]> = calm.iter().map(|l| l.as_slice()).collect();
        round_trip(&calm_lines);
        assert_eq!(encode(calm_lines.iter().copied(), 3)[0], VERSION);
        // A few names do not pay for a list of their numbers.
        round_trip(&lines[..40]);
        assert_eq!(encode(lines[..40].iter().copied(), 3)[0], VERSION);
        // Damage is an error, never a panic.
        let some = &lines[..12000];
        let coded = encode(some.iter().copied(), 3);
        assert_eq!(coded[0], VERSION_RANKED);
        for cut in (0..coded.len()).step_by(97) {
            assert!(decode(&coded[..cut]).is_err(), "cut at {cut}");
        }
        for i in (0..coded.len()).step_by(31) {
            let mut bad = coded.clone();
            bad[i] ^= if i % 2 == 0 { 0x21 } else { 0xff };
            let _ = decode(&bad);
        }
        // Versions 1 and 2 know no ranks.
        for version in [VERSION, VERSION_CODED_TEXT] {
            let mut old = coded.clone();
            old[0] = version;
            assert!(decode(&old).is_err());
        }
    }

    #[test]
    fn many_tokens() {
        let long: Vec<u8> = (0..500).flat_map(|i| format!("{i}:").into_bytes()).collect();
        let longer: Vec<u8> = (0..700).flat_map(|i| format!("{}:", i * 3).into_bytes()).collect();
        round_trip(&[&long, &longer, b"1:2", &long]);
    }

    #[test]
    fn damaged_input_is_an_error() {
        let coded = encode([&b"a1 b22 c333"[..], b"a2 b22 c1", b"x"].into_iter(), 3);
        assert!(decode(&coded).is_ok());
        for cut in 0..coded.len() {
            assert!(decode(&coded[..cut]).is_err(), "cut at {cut}");
        }
        // Changing one byte must never panic; it may decode to other lines.
        for i in 0..coded.len() {
            for delta in [1u8, 0x80, 0xff] {
                let mut bad = coded.clone();
                bad[i] = bad[i].wrapping_add(delta);
                let _ = decode(&bad);
            }
        }
    }

    #[test]
    fn lines_without_bytes_are_refused() {
        // Version, 10^10 lines, their token counts in planes of width 0, no
        // columns: 13 bytes that asked for ten billion empty lines.
        let mut bad = vec![VERSION];
        put_varint(&mut bad, 10_000_000_000);
        put_varint(&mut bad, 10_000_000_000);
        bad.extend_from_slice(&[0, 0]);
        assert_eq!(bad.len(), 13);
        assert_eq!(decode(&bad).unwrap_err().to_string(), corrupt("the lines have no token counts").to_string());
        // Empty lines are written with a byte each, and come back.
        let coded = encode([&b""[..]; 1000].into_iter(), 3);
        assert_eq!(coded.len(), 1 + 2 + 2 + 1 + 1000 + 1);
        assert_eq!(decode(&coded).unwrap(), vec![b'\n'; 1000]);
        // No line at all is still a stream.
        assert_eq!(decode(&encode(std::iter::empty(), 3)).unwrap(), b"");
    }
}
