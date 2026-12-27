# fqzip

`fqzip` is a lossless compressor for FASTQ files (single-end, short reads),
written in Rust. It stores a FASTQ file as a `.fqz` archive and gives back the
original file byte for byte, in the original read order (a file with Windows
line ends, CR LF, comes back with Unix line ends, LF). The aim is an archive
about as small as those of state-of-the-art compressors, made several times
faster.

## Building

Rust with cargo (1.75 or newer), a C compiler and cmake are needed.

```bash
./make.sh
```

The program is then `target/release/fqzip`. `./make.sh test` also runs the
unit tests and `scripts/tests.sh`; `./make.sh clean` removes what was built.

## Usage

```bash
# compress (plain or gzip FASTQ)
fqzip -o reads.fqz reads.fastq.gz

# decompress
fqzip -d reads.fqz -o reads.fastq

# in a pipeline
zcat reads.fastq.gz | fqzip -f fqz > reads.fqz
fqzip -d < reads.fqz | next_tool
```

`fqzip -h` (or `--help`) lists the options, and `fqzip -v` (or `--version`)
shows the version. The defaults are meant to be right for reads of 36 to 300
bases, and all cores are used.

## Comparison

fqzip was compared with [SPRING](https://github.com/shubhamchandak94/Spring)
(its source of 14 October 2019, commit 294276d). Both programs ran with their
default parameters (8 threads), from plain FASTQ, on a laptop with 4 cores
(i5-8350U). Each ran three times, taking turns, and every output was compared
with the input.

**Size of the archive**, in MB (1 MB = 1,000,000 bytes):

| File | FASTQ | SPRING | fqzip | fqzip is smaller by |
|---|---:|---:|---:|---:|
| RNA-seq, 129,325 reads of 150 bases | 42.8 | 4.36 | 4.10 | 5.9% |
| E. coli (SRR2584863_1), 1.55 M reads of 150 bases | 571.3 | 74.07 | 67.39 | 9.0% |
| 3' RNA-seq, 9.2 M reads of 62 bases | 1,786.0 | 130.23 | 124.24 | 4.6% |
| 1 M reads of 62 bases | 184.2 | 13.99 | 13.30 | 4.9% |
| 1 M reads of 21 bases (barcode and UMI) | 102.2 | 7.31 | 5.77 | 21.1% |

**Time**, in seconds (wall clock, the median of the three runs):

| File | Compress: SPRING | Compress: fqzip | Decompress: SPRING | Decompress: fqzip |
|---|---:|---:|---:|---:|
| RNA-seq, 129,325 reads of 150 bases | 4.6 | 0.9 | 2.7 | 0.6 |
| E. coli (SRR2584863_1), 1.55 M reads of 150 bases | 53.5 | 6.2 | 9.0 | 3.7 |
| 3' RNA-seq, 9.2 M reads of 62 bases | 47.0 | 18.4 | 23.8 | 9.7 |
| 1 M reads of 62 bases | 6.7 | 3.0 | 3.3 | 1.6 |
| 1 M reads of 21 bases (barcode and UMI) | 4.5 | 1.4 | 2.1 | 1.4 |

## Authorship

The compression method was designed by Daniel Nicorici. The code was written
primarily by Claude (Anthropic). The project was directed by Daniel Nicorici.

## Contact

Questions and bug reports: open an issue on GitHub, or write to
Daniel Nicorici <Daniel.Nicorici@gmail.com>.

## Acknowledgements

The list of adapters in `src/adapters.txt` is collected from the lists that
come with fastp, BBMap, Trimmomatic and FastQC.

## License

Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

This project is licensed under the GNU General Public License v3.0.
