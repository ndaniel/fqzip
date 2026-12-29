// The compression method was designed by Daniel Nicorici.
// The code was written primarily by Claude (Anthropic) and Gemini (Google).
// The project was directed by Daniel Nicorici.
// Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

//! Sorting more reads than fit in memory, with temporary files.
//!
//! An input larger than one block (-b) is read block by block, but its reads
//! are to be sorted by key over the whole file, so that reads that share
//! sequence meet wherever they are in the file. This is done as a merge sort
//! on disk:
//!
//!   1. The reads of each block are sorted in memory, as always, and written
//!      in that order to a temporary file: a run.
//!   2. When the input has ended, the runs are merged: again and again the
//!      smallest read at the head of all runs is taken. That gives the reads
//!      of the whole file in sorted order, one after another, and never needs
//!      more than one read of each run in memory.
//!
//! Decompression has the opposite problem: the sequences come out of the
//! archive in sorted order and are wanted in file order. It is solved in the
//! same way, with the number of a read in the file as its key.
//!
//! At most `FAN` runs are kept. When there are that many, they are merged
//! into one, so the number of open files stays small however many blocks the
//! input has. Since the order is total (no two reads compare equal: the last
//! thing compared is the read's number in the file), the result does not
//! depend on how the runs were merged.
//!
//! The temporary files are removed from their directory as soon as they are
//! made; they live on, without a name, until the program ends, however it
//! ends. They are compressed lightly (zstd level 1).

use std::fs::{self, File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

/// zstd level of the temporary files.
const LEVEL: i32 = 1;
/// The largest number of runs kept, and so of files merged at once.
const FAN: usize = 64;

/// Bytes written to temporary files so far.
static WRITTEN: AtomicU64 = AtomicU64::new(0);

/// How many bytes were written to temporary files. As long as no runs had to
/// be merged early, this is also the most space they took at any time.
pub fn written() -> u64 {
    WRITTEN.load(Ordering::Relaxed)
}

/// A temporary file that counts what is written to it.
pub struct Counted(File);

impl Write for Counted {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.0.write(buf)?;
        WRITTEN.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

impl Counted {
    pub fn new(dir: &Path) -> io::Result<Counted> {
        Ok(Counted(temp_file(dir)?))
    }

    /// The file, at its start, to be read.
    pub fn written(mut self) -> io::Result<File> {
        self.0.seek(SeekFrom::Start(0))?;
        Ok(self.0)
    }
}

/// A new, empty temporary file in `dir`, open for writing and reading.
pub fn temp_file(dir: &Path) -> io::Result<File> {
    static COUNT: AtomicU64 = AtomicU64::new(0);
    loop {
        let path = dir.join(format!(".fqzip-{}-{}.tmp", std::process::id(), COUNT.fetch_add(1, Ordering::Relaxed)));
        match OpenOptions::new().read(true).write(true).create_new(true).open(&path) {
            Ok(file) => {
                // Gone from the directory, but there until it is closed.
                // (Where an open file cannot be removed, it stays behind.)
                let _ = fs::remove_file(&path);
                return Ok(file);
            }
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                let hint = "choose another directory for temporary files with -T";
                return Err(io::Error::new(e.kind(), format!("temporary file {}: {e} ({hint})", path.display())));
            }
        }
    }
}

/// A run being written.
pub struct Spill {
    out: zstd::stream::write::Encoder<'static, BufWriter<Counted>>,
}

/// A run that was written, ready to be read.
pub struct Spilled {
    file: File,
}

impl Spill {
    fn new(dir: &Path, threads: usize) -> io::Result<Spill> {
        let mut out = zstd::stream::write::Encoder::new(BufWriter::with_capacity(1 << 20, Counted::new(dir)?), LEVEL)?;
        out.multithread(threads.max(1) as u32)?;
        Ok(Spill { out })
    }

    /// Add a read: its key (as many words as the runs were made for), its
    /// number in the file, how many of its bases come before an adapter, and
    /// its bases (or, when whole records are sorted, the record as text).
    /// Reads must be added in sorted order: by key, then number.
    pub fn put(&mut self, key: &[u64], index: u64, head: u32, seq: &[u8]) -> io::Result<()> {
        for word in key {
            self.out.write_all(&word.to_le_bytes())?;
        }
        self.out.write_all(&index.to_le_bytes())?;
        self.out.write_all(&head.to_le_bytes())?;
        self.out.write_all(&(seq.len() as u64).to_le_bytes())?;
        self.out.write_all(seq)
    }

    fn finish(self) -> io::Result<Spilled> {
        let file = self.out.finish()?.into_inner().map_err(|e| e.into_error())?.written()?;
        Ok(Spilled { file })
    }
}

/// The read at the head of a run.
pub struct Head {
    input: BufReader<zstd::stream::read::Decoder<'static, BufReader<File>>>,
    pub key: Vec<u64>,
    pub index: u64,
    pub head: u32,
    pub seq: Vec<u8>,
    /// The run has no more reads; the fields above mean nothing.
    ended: bool,
}

fn damaged() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "a temporary file is damaged")
}

impl Head {
    fn new(run: Spilled, words: usize) -> io::Result<Head> {
        let input = BufReader::with_capacity(1 << 16, zstd::stream::read::Decoder::new(run.file)?);
        let mut head = Head { input, key: vec![0; words], index: 0, head: 0, seq: Vec::new(), ended: false };
        head.advance()?;
        Ok(head)
    }

    /// Read the next read of the run.
    fn advance(&mut self) -> io::Result<()> {
        let mut word = [0u8; 8];
        // The run ends where a read would start.
        if self.input.fill_buf_is_empty()? {
            self.ended = true;
            return Ok(());
        }
        for k in 0..self.key.len() {
            self.input.read_exact(&mut word).map_err(|_| damaged())?;
            self.key[k] = u64::from_le_bytes(word);
        }
        self.input.read_exact(&mut word).map_err(|_| damaged())?;
        self.index = u64::from_le_bytes(word);
        let mut head = [0u8; 4];
        self.input.read_exact(&mut head).map_err(|_| damaged())?;
        self.head = u32::from_le_bytes(head);
        self.input.read_exact(&mut word).map_err(|_| damaged())?;
        let len = usize::try_from(u64::from_le_bytes(word)).map_err(|_| damaged())?;
        self.seq.clear();
        let got = (&mut self.input).take(len as u64).read_to_end(&mut self.seq)?;
        if got != len {
            return Err(damaged());
        }
        Ok(())
    }
}

/// `BufRead::fill_buf` as a yes or no: is the input at its end.
trait AtEnd {
    fn fill_buf_is_empty(&mut self) -> io::Result<bool>;
}

impl<R: Read> AtEnd for BufReader<R> {
    fn fill_buf_is_empty(&mut self) -> io::Result<bool> {
        Ok(io::BufRead::fill_buf(self)?.is_empty())
    }
}

/// The runs made so far.
pub struct Runs {
    dir: PathBuf,
    /// Number of key words per read.
    words: usize,
    threads: usize,
    runs: Vec<Spilled>,
}

impl Runs {
    /// For reads with keys of `words` words, with temporary files in `dir`.
    pub fn new(dir: &Path, words: usize, threads: usize) -> Runs {
        Runs { dir: dir.to_path_buf(), words, threads, runs: Vec::new() }
    }

    pub fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }

    /// A new run, to be filled and then given to `add`.
    pub fn start(&self) -> io::Result<Spill> {
        Spill::new(&self.dir, self.threads)
    }

    pub fn add(&mut self, run: Spill) -> io::Result<()> {
        self.runs.push(run.finish()?);
        if self.runs.len() >= FAN {
            // Too many to keep: make one run of them.
            let mut all = self.start()?;
            let mut merged = Merged::new(std::mem::take(&mut self.runs), self.words)?;
            while let Some(read) = merged.peek() {
                all.put(&read.key, read.index, read.head, &read.seq)?;
                merged.advance()?;
            }
            self.runs.push(all.finish()?);
        }
        Ok(())
    }

    /// All reads of all runs, in sorted order.
    pub fn merge(self) -> io::Result<Merged> {
        Merged::new(self.runs, self.words)
    }
}

/// The reads of several runs, smallest first.
pub struct Merged {
    heads: Vec<Head>,
    /// Which run has the smallest read; none when all have ended.
    smallest: Option<usize>,
}

impl Merged {
    fn new(runs: Vec<Spilled>, words: usize) -> io::Result<Merged> {
        let heads = runs.into_iter().map(|run| Head::new(run, words)).collect::<io::Result<Vec<Head>>>()?;
        let mut merged = Merged { heads, smallest: None };
        merged.find();
        Ok(merged)
    }

    fn find(&mut self) {
        let live = self.heads.iter().enumerate().filter(|(_, head)| !head.ended);
        self.smallest = live.min_by(|(_, a), (_, b)| a.key.cmp(&b.key).then(a.index.cmp(&b.index))).map(|(run, _)| run);
    }

    /// The smallest read not yet passed, if there is one left.
    pub fn peek(&self) -> Option<&Head> {
        self.smallest.map(|run| &self.heads[run])
    }

    /// Pass the read that `peek` gives.
    pub fn advance(&mut self) -> io::Result<()> {
        if let Some(run) = self.smallest {
            self.heads[run].advance()?;
            self.find();
        }
        Ok(())
    }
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

    /// Reads with keys of `words` words from a small range, so that keys
    /// repeat; sorted runs of them; and the merged result against a plain sort.
    fn check(reads: usize, per_run: usize, words: usize) {
        let mut r = rng(reads as u64 * 31 + per_run as u64);
        let all: Vec<(Vec<u64>, u64, u32, Vec<u8>)> = (0..reads as u64)
            .map(|i| {
                let key = (0..words).map(|_| r() % 5).collect();
                let seq = (0..r() % 40).map(|_| b"ACGTN\n"[(r() % 6) as usize]).collect();
                (key, i, (r() % 9) as u32, seq)
            })
            .collect();
        let dir = std::env::temp_dir();
        let mut runs = Runs::new(&dir, words, 2);
        for chunk in all.chunks(per_run.max(1)) {
            let mut sorted: Vec<_> = chunk.iter().collect();
            sorted.sort();
            let mut run = runs.start().unwrap();
            for (key, index, head, seq) in sorted {
                run.put(key, *index, *head, seq).unwrap();
            }
            runs.add(run).unwrap();
        }
        assert!(runs.runs.len() < FAN);
        assert_eq!(runs.is_empty(), reads == 0);
        let mut merged = runs.merge().unwrap();
        let mut expected: Vec<_> = all.iter().collect();
        expected.sort();
        for (key, index, head, seq) in expected {
            let got = merged.peek().expect("a read is missing");
            assert_eq!((&got.key, got.index, got.head, &got.seq), (key, *index, *head, seq));
            merged.advance().unwrap();
        }
        assert!(merged.peek().is_none());
        merged.advance().unwrap();
        assert!(merged.peek().is_none());
    }

    #[test]
    fn runs_merge_into_sorted_order() {
        check(0, 10, 2);
        check(1, 10, 2);
        check(500, 500, 2);
        check(500, 37, 3);
        // No key at all: sorted by number alone, as decompression needs it.
        check(300, 7, 0);
    }

    #[test]
    fn many_runs_are_merged_early() {
        // More runs than are kept at once, several times over.
        check(3 * FAN + 5, 1, 1);
        check(2000, 3, 2);
    }

    #[test]
    fn temporary_files_have_no_name() {
        // A directory of its own: other tests make temporary files too.
        let dir = std::env::temp_dir().join(format!("fqzip-test-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let mut file = temp_file(&dir).unwrap();
        file.write_all(b"abc").unwrap();
        file.seek(SeekFrom::Start(0)).unwrap();
        let mut back = String::new();
        file.read_to_string(&mut back).unwrap();
        assert_eq!(back, "abc");
        if cfg!(unix) {
            assert_eq!(fs::read_dir(&dir).unwrap().count(), 0);
        }
        drop(file);
        fs::remove_dir_all(&dir).unwrap();
        assert!(temp_file(Path::new("/nonexistent/directory")).is_err());
    }
}
