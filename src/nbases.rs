// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.

//! The letters of a block's reads that are not A, C, G or T.
//!
//! Where reads are merged into contigs, every such letter of a sequence
//! line (an N most of all, but also R, Y, a lower-case letter, anything) is
//! turned into an A before anything else looks at the reads: before
//! adapters are looked for, before the k-mers are hashed. The reads are
//! then text of four letters, a read with an N sorts and merges like any
//! other, and the contigs can be coded with two bits a base. Where those
//! letters were, and which, is stored apart, per block and in the order of
//! the file, and the decoder puts them back after everything else is done.
//!
//! The stream, before zstd:
//!
//!   u8      version (1)
//!   u8      1: the N follow from the qualities; 0: they are listed
//!   u8      only after a 1: the quality character Q. Every read has as many
//!           qualities as bases, and a base was N exactly where the quality
//!           is Q.
//!   the runs of one letter, in order of read and of place in the read
//!   (without the runs of N if those follow from the qualities), each
//!     varint  the number of the read minus that of the run before (the
//!             first: the number of the read, counted from 0 in the block).
//!             0 after the first run: the same read again.
//!     varint  where the run starts in the read, from 0; in the same read
//!             again: the bases between the run before and this one.
//!     varint  the length of the run, less 1.
//!     u8      the letter.
//!
//! Sequencers give an N one quality value and give that value to nothing
//! else, and write no other letters, so the stream is usually three bytes.

use rayon::prelude::*;
use std::io;
use std::ops::Range;

const VERSION: u8 = 1;

/// A run of one letter: the read, counted from 0 in the block, where the
/// run starts in the read, its length, and the letter.
pub type Run = (u64, u32, u32, u8);

/// What `take` found.
pub struct Taken {
    /// The stream to store.
    pub stream: Vec<u8>,
    /// Reads with such a letter.
    pub reads: u64,
    /// N bases, and other letters.
    pub n: u64,
    pub other: u64,
    /// Where the N were follows from the qualities.
    pub by_quality: bool,
}

/// Where the letters are.
#[derive(Debug, PartialEq)]
pub struct Places {
    /// An N where the quality is this character.
    pub by_quality: Option<u8>,
    pub listed: Vec<Run>,
}

fn is_base(c: u8) -> bool {
    matches!(c, b'A' | b'C' | b'G' | b'T')
}

fn push_varint(out: &mut Vec<u8>, mut x: u64) {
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
            // The tenth byte has room for one bit.
            if i == 9 && b > 1 {
                return None;
            }
            *data = &data[i + 1..];
            return Some(x);
        }
    }
    None
}

/// The runs in a read.
fn runs_of(read: u64, seq: &[u8]) -> Vec<Run> {
    let mut runs = Vec::new();
    let mut at = 0;
    while let Some(step) = seq[at..].iter().position(|&c| !is_base(c)) {
        let start = at + step;
        let letter = seq[start];
        let len = seq[start..].iter().position(|&c| c != letter).unwrap_or(seq.len() - start);
        runs.push((read, start as u32, len as u32, letter));
        at = start + len;
    }
    runs
}

/// Turn every letter of the sequence lines that is not A, C, G or T into an
/// A. `at(i)`: where the bases and the qualities of read i are in `buf`; no
/// sequence is longer than u32::MAX. None if there is no such letter, and
/// then nothing was changed.
pub fn take(buf: &mut [u8], reads: usize, at: &(dyn Fn(usize) -> (Range<usize>, Range<usize>) + Sync)) -> Option<Taken> {
    let text: &[u8] = buf;
    let runs: Vec<Run> = (0..reads)
        .into_par_iter()
        .flat_map_iter(|i| {
            let seq = &text[at(i).0];
            if seq.iter().all(|&c| is_base(c)) { Vec::new() } else { runs_of(i as u64, seq) }
        })
        .collect();
    if runs.is_empty() {
        return None;
    }
    // One quality character where the N are, and nowhere else?
    let mark = runs.iter().find(|r| r.3 == b'N').and_then(|first| text[at(first.0 as usize).1].get(first.1 as usize).copied());
    let by_quality = mark.filter(|&mark| {
        (0..reads).into_par_iter().all(|i| {
            let (seq, qual) = at(i);
            let (seq, qual) = (&text[seq], &text[qual]);
            seq.len() == qual.len() && seq.iter().zip(qual).all(|(&s, &q)| (s == b'N') == (q == mark))
        })
    });
    let mut stream = vec![VERSION];
    match by_quality {
        Some(mark) => stream.extend_from_slice(&[1, mark]),
        None => stream.push(0),
    }
    write_runs(&mut stream, runs.iter().filter(|r| by_quality.is_none() || r.3 != b'N'));
    let (mut with, mut n, mut other) = (0, 0, 0);
    for (j, &(read, start, len, letter)) in runs.iter().enumerate() {
        with += (j == 0 || runs[j - 1].0 != read) as u64;
        match letter {
            b'N' => n += len as u64,
            _ => other += len as u64,
        }
        let from = at(read as usize).0.start + start as usize;
        buf[from..from + len as usize].fill(b'A');
    }
    Some(Taken { stream, reads: with, n, other, by_quality: by_quality.is_some() })
}

fn write_runs<'a>(out: &mut Vec<u8>, runs: impl Iterator<Item = &'a Run>) {
    let mut prev: Option<(u64, u32)> = None; // the read and where its last run ends
    for &(read, start, len, letter) in runs {
        match prev {
            Some((before, end)) if before == read => {
                push_varint(out, 0);
                push_varint(out, (start - end) as u64);
            }
            _ => {
                push_varint(out, read - prev.map_or(0, |p| p.0));
                push_varint(out, start as u64);
            }
        }
        push_varint(out, len as u64 - 1);
        out.push(letter);
        prev = Some((read, start + len));
    }
}

/// Read the stream that `take` made. The runs come out in order, none
/// overlapping the one before it; whether they fit the reads is for the
/// caller to check.
pub fn places(stream: &[u8]) -> io::Result<Places> {
    let bad = |what: &str| io::Error::new(io::ErrorKind::InvalidData, format!("the letters that are not A, C, G or T: {what}"));
    let damaged = || bad("the stream is damaged");
    let (by_quality, mut rest) = match stream {
        [VERSION, 0, rest @ ..] => (None, rest),
        [VERSION, 1, mark, rest @ ..] => (Some(*mark), rest),
        [VERSION, 1] | [VERSION] | [] => return Err(damaged()),
        [VERSION, ..] => return Err(bad("stored in an unknown way (made by a newer fqzip?)")),
        _ => return Err(bad("unknown format version (made by a newer fqzip?)")),
    };
    let mut listed: Vec<Run> = Vec::new();
    while !rest.is_empty() {
        let step = take_varint(&mut rest).ok_or_else(damaged)?;
        let gap = take_varint(&mut rest).ok_or_else(damaged)?;
        let len = take_varint(&mut rest).ok_or_else(damaged)?.checked_add(1).ok_or_else(damaged)?;
        let (&letter, after) = rest.split_first().ok_or_else(damaged)?;
        rest = after;
        // A letter that is stored as it is, an N that is given twice, or
        // the end of a line, which is no letter of a sequence.
        if is_base(letter) || letter == b'\n' || (letter == b'N' && by_quality.is_some()) {
            return Err(damaged());
        }
        let (read, start) = match listed.last() {
            Some(&(read, start, len, _)) if step == 0 => (read, (start as u64 + len as u64).checked_add(gap).ok_or_else(damaged)?),
            Some(&(read, ..)) => (read.checked_add(step).ok_or_else(damaged)?, gap),
            None => (step, gap),
        };
        if start.checked_add(len).map_or(true, |end| end > u32::MAX as u64) {
            return Err(damaged());
        }
        listed.push((read, start as u32, len as u32, letter));
    }
    if by_quality.is_none() && listed.is_empty() {
        return Err(bad("none are stored"));
    }
    Ok(Places { by_quality, listed })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reads and qualities as one buffer, and where each is.
    fn block(reads: &[(&[u8], &[u8])]) -> (Vec<u8>, Vec<(Range<usize>, Range<usize>)>) {
        let mut buf = Vec::new();
        let mut at = Vec::new();
        for (seq, qual) in reads {
            let s = buf.len();
            buf.extend_from_slice(seq);
            let q = buf.len();
            buf.extend_from_slice(qual);
            at.push((s..q, q..buf.len()));
        }
        (buf, at)
    }

    #[test]
    fn four_letters_change_nothing() {
        // An N among the qualities is none of the sequence.
        let (mut buf, at) = block(&[(b"ACGT", b"IIII"), (b"TTGA", b"NNNN"), (b"", b"")]);
        let before = buf.clone();
        assert!(take(&mut buf, at.len(), &|i| at[i].clone()).is_none());
        assert_eq!(buf, before);
    }

    #[test]
    fn the_quality_gives_the_places_of_n() {
        let (mut buf, at) = block(&[(b"ACNT", b"II#I"), (b"NNNN", b"####"), (b"ACGT", b"IIII"), (b"N", b"#")]);
        let taken = take(&mut buf, at.len(), &|i| at[i].clone()).unwrap();
        assert_eq!((taken.reads, taken.n, taken.other, taken.by_quality), (3, 6, 0, true));
        assert_eq!(taken.stream, [VERSION, 1, b'#']);
        assert_eq!(&buf[at[0].0.clone()], b"ACAT");
        assert_eq!(&buf[at[1].0.clone()], b"AAAA");
        // The qualities stay.
        assert_eq!(&buf[at[1].1.clone()], b"####");
        assert_eq!(places(&taken.stream).unwrap(), Places { by_quality: Some(b'#'), listed: vec![] });
    }

    #[test]
    fn other_letters_are_listed_beside_it() {
        let (mut buf, at) = block(&[(b"ACNT", b"II#I"), (b"RRYn", b"IIII"), (b"ACGT", b"IIII"), (b"NacG", b"#III")]);
        let taken = take(&mut buf, at.len(), &|i| at[i].clone()).unwrap();
        assert_eq!((taken.reads, taken.n, taken.other, taken.by_quality), (3, 2, 6, true));
        assert_eq!(&buf[at[1].0.clone()], b"AAAA");
        assert_eq!(&buf[at[3].0.clone()], b"AAAG");
        let listed = vec![(1, 0, 2, b'R'), (1, 2, 1, b'Y'), (1, 3, 1, b'n'), (3, 1, 1, b'a'), (3, 2, 1, b'c')];
        assert_eq!(places(&taken.stream).unwrap(), Places { by_quality: Some(b'#'), listed });
    }

    #[test]
    fn otherwise_the_n_are_listed() {
        // The quality of an N also at another base; a quality line of another
        // length; an N with another quality.
        let cases: [&[(&[u8], &[u8])]; 3] = [
            &[(b"ACNT", b"II#I"), (b"ACGT", b"#III")],
            &[(b"ACNT", b"II#I"), (b"ACGT", b"III")],
            &[(b"ACNT", b"II#I"), (b"NNGT", b"#!II")],
        ];
        for reads in cases {
            let (mut buf, at) = block(reads);
            let taken = take(&mut buf, at.len(), &|i| at[i].clone()).unwrap();
            assert!(!taken.by_quality);
            assert_eq!(taken.stream[..2], [VERSION, 0]);
            let found = places(&taken.stream).unwrap();
            assert_eq!((found.by_quality, found.listed[0]), (None, (0, 2, 1, b'N')));
            assert!(!buf[at[0].0.clone()].contains(&b'N') && !buf[at[1].0.clone()].contains(&b'N'));
        }
    }

    #[test]
    fn runs_round_trip() {
        let mut state = 99u64;
        let mut r = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for round in 0..300 {
            // In every third round the qualities give the N away.
            let marked = round % 3 == 0;
            let reads: Vec<(Vec<u8>, Vec<u8>)> = (0..r() % 40 + 1)
                .map(|_| {
                    let len = (r() % 30) as usize;
                    let dense = r() % 3 == 0;
                    let seq: Vec<u8> = (0..len).map(|_| if r() % if dense { 2 } else { 20 } == 0 { b"NNNRYn-"[(r() % 7) as usize] } else { b"ACGT"[(r() % 4) as usize] }).collect();
                    let qual = match marked {
                        true => seq.iter().map(|&c| if c == b'N' { b'#' } else { b'I' }).collect(),
                        // Not the same length: the N are listed.
                        false => vec![b'I'; len + 1],
                    };
                    (seq, qual)
                })
                .collect();
            let pairs: Vec<(&[u8], &[u8])> = reads.iter().map(|(s, q)| (s.as_slice(), q.as_slice())).collect();
            let (mut buf, at) = block(&pairs);
            let Some(taken) = take(&mut buf, at.len(), &|i| at[i].clone()) else {
                assert!(reads.iter().all(|(s, _)| s.iter().all(|&c| is_base(c))));
                continue;
            };
            let count = |want: &dyn Fn(u8) -> bool| reads.iter().map(|(s, _)| s.iter().filter(|&&c| want(c)).count() as u64).sum::<u64>();
            assert_eq!((taken.n, taken.other), (count(&|c| c == b'N'), count(&|c| !is_base(c) && c != b'N')));
            assert_eq!(taken.reads, reads.iter().filter(|(s, _)| !s.iter().all(|&c| is_base(c))).count() as u64);
            assert!(at.iter().all(|a| buf[a.0.clone()].iter().all(|&c| is_base(c))));
            let found = places(&taken.stream).unwrap();
            assert_eq!(found.by_quality.is_some(), taken.by_quality);
            assert!(!marked || taken.by_quality || taken.n == 0);
            // Put back, the reads are as they were.
            for (read, start, len, letter) in found.listed {
                let from = at[read as usize].0.start + start as usize;
                assert!(buf[from..from + len as usize].iter().all(|&c| c == b'A'));
                buf[from..from + len as usize].fill(letter);
            }
            if let Some(mark) = found.by_quality {
                for (seq, qual) in &at {
                    for t in 0..seq.len() {
                        if buf[qual.start + t] == mark {
                            assert_eq!(buf[seq.start + t], b'A');
                            buf[seq.start + t] = b'N';
                        }
                    }
                }
            }
            for (i, (seq, _)) in reads.iter().enumerate() {
                assert_eq!(&buf[at[i].0.clone()], seq.as_slice());
            }
        }
    }

    #[test]
    fn damage_is_noticed() {
        let bad: [&[u8]; 14] = [
            &[],
            &[VERSION],
            &[VERSION, 0],
            &[VERSION, 1],
            &[2, 0, 0, 0, 0, b'N'],
            &[VERSION, 7, 0],
            &[VERSION, 0, 0, 0],
            &[VERSION, 0, 0, 0, 0],
            &[VERSION, 0, 0, 0x80],
            &[VERSION, 0, 0, 0xff, 0xff, 0xff, 0xff, 0x1f, 0, b'N'],
            // A letter that needs no place, and an N that the qualities give.
            &[VERSION, 0, 0, 0, 0, b'A'],
            &[VERSION, 0, 0, 0, 0, b'T'],
            &[VERSION, 1, b'#', 0, 0, 0, b'N'],
            &[VERSION, 1, b'#', 0, 0],
        ];
        for stream in bad {
            assert!(places(stream).is_err(), "{stream:?}");
        }
        let listed = vec![(3, 2, 1, b'N'), (3, 3, 5, b'R'), (4, 0, 1, b'N')];
        assert_eq!(places(&[VERSION, 0, 3, 2, 0, b'N', 0, 0, 4, b'R', 1, 0, 0, b'N']).unwrap(), Places { by_quality: None, listed });
        assert_eq!(places(&[VERSION, 1, b'!']).unwrap(), Places { by_quality: Some(b'!'), listed: vec![] });
    }
}
