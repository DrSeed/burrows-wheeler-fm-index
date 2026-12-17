# Burrows-Wheeler Transform and FM-Index

> Counting a 25-mer in a 200 kb genome and in a 3 Gb genome costs the same. That single fact is why read alignment is possible at all.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated genomes by `demo.py`: characters examined per query as the genome grows, the same comparison on the wall clock, and the memory-versus-speed dial set by suffix-array sampling.

## Why This Exists

"bwa uses a BWT index" is a sentence people repeat without ever having seen one. The transform is five lines. The index on top of it is two lookup tables. Written out, backward search is obviously independent of genome length — and that, not any micro-optimisation, is the whole trick. This repo builds the transform, the index, and the sampled suffix array, then measures them against a naive scan.

## How It Works

| Piece | What it does |
|-------|--------------|
| `suffix_array` | Prefix doubling: rank suffixes by 1, then 2, 4, 8 ... characters, reusing the previous ranks. O(n log n) sorts |
| `bwt_from_sa` | The L column — the character preceding each sorted suffix |
| `C` table | How many characters sort strictly before each base |
| `Occ` / `occ()` | Rank query, stored as checkpoints every 64 positions plus a short scan |
| `backward_search` | One narrowing step per pattern character, right to left |
| `locate` | Walks back through the BWT until it hits a sampled suffix-array entry |

Backward search runs the LF-mapping identity: the i-th occurrence of character c in the BWT corresponds to the i-th row starting with c. Repeating it narrows a row range that always holds exactly the rows prefixed by the suffix of the pattern read so far.

Every query in the demo is checked against a naive scan — counts for all 60 patterns at each genome size, and full positions for one of them — so a wrong index would fail the run rather than quietly produce a nice chart.

## Results

60 patterns of 25 bp per genome size:

| Genome | Characters examined per query (naive) | (FM) | ms per query (naive) | (FM) |
|--------|---------------------------------------|------|----------------------|------|
| 10 kb  | 10,000  | 1,515 | 0.020 | 0.064 |
| 25 kb  | 25,000  | 1,622 | 0.052 | 0.064 |
| 50 kb  | 50,000  | 1,561 | 0.112 | 0.063 |
| 100 kb | 100,000 | 1,561 | 0.216 | 0.063 |
| 200 kb | 200,000 | 1,511 | 0.438 | 0.065 |

The FM-index touches about 1,500 characters per query whatever the genome size — roughly 50 rank queries (two per pattern character), each scanning half a 64-character checkpoint block. The naive scan touches all of it, so by 200 kb it does 132x more work.

The wall clock is more interesting. The naive scan here is `str.find`, which is C; the FM-index is interpreted Python with a NumPy call inside every rank query. The constant factor is roughly 60x against us, so the asymptotics only win past about 25 kb. They do win, and from there the gap grows without limit.

Sampling the suffix array every 4 positions instead of every 128 makes the index 3.2x larger (1.13 MB vs 0.35 MB) and locating 3.7x faster (0.070 ms vs 0.260 ms per pattern). Counting is unaffected — only `locate` pays.

## When NOT to Use This

- **One query against one sequence.** Building the index costs more than the scan it replaces. Index when you will query thousands of times.
- **Approximate matching.** Backward search is exact. Real aligners seed exactly, then extend with dynamic programming; the mismatch tolerance is not in the index.
- **Frequently changing text.** Any edit means rebuilding. For a mutable collection, use a hash index.
- **Production.** Use bwa, bowtie2 or minimap2. This implementation keeps the full checkpoint table in memory and has no bit-packing.

## The Uncomfortable Truth

Big-O is a statement about the shape of the curve, not about which program finishes first. A linear scan written in C beats a constant-time index written in Python up to 25 kb, and that crossover moves with every implementation detail — alphabet packing, checkpoint spacing, cache behaviour. The FM-index is the right data structure for a 3 Gb genome. It is the wrong one for a plasmid, and no amount of asymptotic superiority changes that.

## Further Reading

- Burrows M. & Wheeler D. J. "A block-sorting lossless data compression algorithm." Digital SRC Research Report 124 (1994).
- Ferragina P. & Manzini G. "Opportunistic data structures with applications." Proceedings of FOCS (2000).
- Li H. & Durbin R. "Fast and accurate short read alignment with Burrows-Wheeler transform." Bioinformatics (2009).
- Langmead B. & Salzberg S. L. "Fast gapped-read alignment with Bowtie 2." Nature Methods (2012).
