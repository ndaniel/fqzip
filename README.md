# fqzip

`fqzip` is a lossless compressor for FASTQ files (short reads: one file, or
the two files of a pair), written in Rust. It stores a FASTQ file, or a pair
of them, as a `.fqz` archive and gives back the original files byte for byte,
in the original read order. The aim is an archive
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

# the two files of a pair (paired-end reads, or barcodes in one file and
# cDNA in the other) into one archive, and back
fqzip -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o reads.fqz
fqzip -d reads.fqz -1 reads_1.fastq -2 reads_2.fastq

# in a pipeline
zcat reads.fastq.gz | fqzip - > reads.fqz
fqzip -d < reads.fqz | next_tool

# test an archive: decompress all of it and write nothing
fqzip -t reads.fqz
```

`fqzip -h` (or `--help`) lists the options, and `fqzip -v` (or `--version`)
shows the version. The defaults are meant to be right for reads of 36 to 300
bases, and all cores are used.

## Comparison

fqzip was compared with [SPRING](https://github.com/shubhamchandak94/Spring)
(its source of 14 October 2019, commit 294276d). Both programs ran with their
default parameters (8 threads), from plain FASTQ, on a laptop with 4 cores
(i5-8350U). Each ran three times, and every output was compared with the
input. The last two rows are two files given to each program together (fqzip:
`-1` and `-2`), in one archive: the two files of 1 M reads, which are the
barcode reads and the cDNA reads of the same pairs, and the two files of a
paired-end run.

**Size of the archive**, in MB (1 MB = 1,000,000 bytes; the size of SPRING's
archive changes a little from run to run, so the median of its three runs is
given):

| File | FASTQ | SPRING | fqzip | fqzip is smaller by |
|---|---:|---:|---:|---:|
| RNA-seq, 129,325 reads of 150 bases | 42.8 | 4.36 | 4.10 | 6.0% |
| E. coli (SRR2584863), 1.55 M reads of 150 bases | 571.3 | 74.07 | 67.04 | 9.5% |
| 3' RNA-seq, 9.2 M reads of 62 bases | 1,786.0 | 130.24 | 123.61 | 5.1% |
| 1 M reads of 62 bases | 184.2 | 13.99 | 13.24 | 5.3% |
| 1 M reads of 21 bases (barcode and UMI) | 102.2 | 7.32 | 5.77 | 21.2% |
| Paired-end: 1 M pairs of 62 bases and 21 bases (barcode and UMI) | 286.4 | 18.76 | 17.09 | 8.9% |
| Paired-end: Arabidopsis (SRR30653405_1 and _2), 12.3 M pairs of 150 bases | 9,016.9 | 442.10 | 418.30 | 5.4% |

**Time**, in seconds (wall clock, the median of the three runs):

| File | Compress: SPRING | Compress: fqzip | Decompress: SPRING | Decompress: fqzip |
|---|---:|---:|---:|---:|
| RNA-seq, 129,325 reads of 150 bases | 4.6 | 1.0 | 2.7 | 0.6 |
| E. coli (SRR2584863), 1.55 M reads of 150 bases | 54.4 | 5.9 | 9.2 | 4.0 |
| 3' RNA-seq, 9.2 M reads of 62 bases | 48.1 | 19.0 | 24.8 | 9.8 |
| 1 M reads of 62 bases | 6.9 | 2.8 | 3.4 | 1.5 |
| 1 M reads of 21 bases (barcode and UMI) | 4.8 | 1.4 | 2.2 | 1.4 |
| Paired-end: 1 M pairs of 62 bases and 21 bases (barcode and UMI) | 10.5 | 4.0 | 4.8 | 2.9 |
| Paired-end: Arabidopsis (SRR30653405), 12.3 M pairs of 150 bases | 1,342.1 | 95.1 | 116.7 | 43.1 |

## Authorship

The compression method was designed by Daniel Nicorici. The code was written
primarily by Claude (Anthropic) and Gemini (Google). The project was directed
by Daniel Nicorici.

## Contact

Questions and bug reports: open an issue on GitHub, or write to
Daniel Nicorici <Daniel.Nicorici@gmail.com>.

## Acknowledgements

The list of adapters in `src/adapters.txt` is collected from the lists that
come with fastp, BBMap, Trimmomatic and FastQC.

## License

Copyright (c) 2026 Daniel Nicorici <Daniel.Nicorici@gmail.com>

This project is licensed under the GNU General Public License v3.0.
