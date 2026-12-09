# vardictcpp 5

vardictcpp 5 reproduces VarDictJava 1.8.3 on all 92 upstream VarDictJava integration test cases
(version 4: 34 of 92). Every option VarDictJava acts on is now implemented, with the same meaning and
default. On the five public whole-exome samples and the GIAB HG002 chromosome-20 exome used for
earlier releases, the VCF stays identical to the VarDictJava pipeline (`vardict-java`,
`teststrandbias.R`, `var2vcf_valid.pl`).

## Correctness

The upstream test suite (`testdata/integrationtestcases` of VarDictJava) covers simple, amplicon,
paired somatic, CRISPR and splice modes on small hand-built cases. The differences it exposed were
corrected toward VarDictJava:

- **Variant order and allele counting:** per-position variant order (`sortVariants`) and Java
  `HashMap` position order; insertion anchoring next to introns and at read starts; negative strand
  counts clamped at variant creation; MNV adjustment when the left allele has no reads.
- **Realignment:** `realignins` rewrites a long insertion with its 3' soft-clip consensus;
  `realignlgdel` keeps its structural-variant coverage between regions; a complex deletion
  (`-N&bases`) is merged into the plain deletion only when VarDictJava would merge it (not when an
  insertion sits in between, e.g. `-2^GTCCC&AAA`).
- **Structural variants:** inversions from discordant pairs only (`findINVdisc`), split-read
  candidate deletions (`findsv` with `checkPairs`), discordant-only deletions shorter than 250 kb
  skipped when splice junctions are present, soft-clip cluster ties resolved in Java's insertion
  order, somatic `<DEL>` end coordinates.
- **Fisher test:** `--fisher` uses VarDictJava's own hypergeometric arithmetic; `--vcf` reproduces
  R's `fisher.test` exactly, so p-values and odds ratios match to the last printed digit.
- **Number formatting at high depth:** HiAF, ExtraAF and NM are printed from the rounded value, as
  VarDictJava stores them. Above roughly 200,000 reads a small non-zero value had been printed as
  `0.0000`, `0.` or `0.0` where VarDictJava prints `0`. Genotype labels of deletion-match-insertion
  alleles use VarDictJava's `m` marker (e.g. `-1mGiTCCC`).
- **Contigs and samples:** contig names are resolved through the first BAM header as in VarDictJava;
  `-N` is optional and derived from the BAM name (`-n` regex supported); in somatic mode with `-R`
  only the tumor name is printed.
- **Build:** floating-point contraction is disabled on every target (`-ffp-contract=off`). Clang on
  ARM had fused multiply-adds into one statistic and flipped a single high-frequency flag.

## Options now implemented

Previously accepted but ignored, now acting as in VarDictJava:

| Option | Effect |
|---|---|
| `-p` | Pileup mode: reference rows printed, filters bypassed |
| `-i` / `--splice` | Splice-junction counts |
| `-3` | Move indels to the 3' end of a repeat |
| `-u`, `-UN` | Unique mode for overlapping mates |
| `-J`, `-j` | CRISPR mode (read filter, indel shift toward the cut site, CRISPR column) |
| `-U` / `--nosv`, `--deldupvar` | Structural-variant switches |
| `-Q` | Read filter on mapping quality (`-O` is no read filter, as in VarDictJava) |
| `-Y`, `-T`, `-M`, `-K`, `-d` | Remaining read and region settings |
| `-k 0` | Local realignment off |
| `-D`, `-DP` | Debug column; variant rows to stderr |
| `--adaptor` | Adaptor sequences |
| `-C` | Numeric chromosome names (`chr` stripped for contig lengths) |
| `-Z` / `--downsample` | Random downsampling with `java.util.Random` semantics |
| `-y` / `--verbose` | VarDictJava's progress and diagnostic messages |

New: `--seed INT` sets the seed for `-Z`, making a downsampled run reproducible (at `-th 1`).
STAR alignments use the `nM` tag in place of `NM`.

## Performance

Internal data structures were replaced (sorted per-position allele lists, open-addressing position
and k-mer tables, a dense per-position index for the region, a fast path for reference-matching
bases, an 8 MB decompressed-block cache per BAM reader). Output is unchanged by all of these.

Same host (AMD Ryzen 9 7950X), warm cache, `-f 0.01`, VCF output, wall time / peak memory, median of
two runs. VarDictRust 1.1.0 is an independent Rust port of the same pipeline and produces the same
VCFs on these samples.

| Sample | Threads | vardictcpp 5 | VarDictRust 1.1.0 |
|---|--:|--|--|
| HG002 chr20 exome | 1 | 20.5 s / 154 MB | 26.8 s / 79 MB |
| HG002 chr20 exome | 8 | 3.3 s / 340 MB | 4.4 s / 200 MB |
| SRR15006375 | 1 | 33.5 s / 72 MB | 47.6 s / 167 MB |
| SRR15006375 | 8 | 5.1 s / 397 MB | 7.7 s / 431 MB |
| SRR15006376 | 1 | 21.2 s / 84 MB | 29.3 s / 189 MB |
| SRR15006376 | 8 | 3.7 s / 414 MB | 5.1 s / 471 MB |
| SRR15006386 | 1 | 30.0 s / 64 MB | 43.9 s / 149 MB |
| SRR15006386 | 8 | 5.0 s / 353 MB | 7.5 s / 418 MB |
| SRR15006540 | 1 | 32.0 s / 85 MB | 46.7 s / 186 MB |
| SRR15006540 | 8 | 5.2 s / 388 MB | 7.6 s / 398 MB |
| SRR8657348 | 1 | 40.7 s / 235 MB | 54.7 s / 565 MB |
| SRR8657348 | 8 | 7.7 s / 449 MB | 8.8 s / 596 MB |

In a separate run on the same host, the VarDictJava pipeline took 50 to 156 s with 2.2 to 4.2 GB
at 8 threads on the same samples.

## Validation

Before this release:

- `bash test/run_tests.sh` (CI suite) passes on Linux x86-64 (gcc, clang), Linux arm64 (gcc, clang)
  and macOS arm64 (clang).
- All five mode goldens match VarDictJava (simple 1,904, `--fisher` 1,904, somatic 1,910 rows,
  amplicon, structural variants).
- 92 of 92 upstream VarDictJava integration cases match a live VarDictJava 1.8.3 run.
- HG002 chromosome 20: 48,932 of 48,932 VCF records identical to the VarDictJava pipeline.
- Five whole-exome samples: 89,682 of 89,682 VCF records identical.

## Notes

VarDictRust (MIT licence) served as a second reference for how VarDictJava behaves in edge cases; all
vardictcpp code is its own. The changes in this release were written with Claude (Anthropic) under
the author's direction and checked against VarDictJava as described above.

Please cite: Wolff J. vardictcpp: a C++ reimplementation of VarDict variant caller. GigaByte
2026. doi:10.46471/gigabyte.194. The original method: Lai Z, et al. Nucleic Acids Res.
2016;44(11):e108.
