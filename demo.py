"""Build an FM-index over simulated genomes of increasing size and compare it
with a naive scan, both in characters examined and in wall-clock seconds.
Writes figures/demo.png and results/summary.csv."""
import os
import time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from fm_index import FMIndex, naive_count, naive_locate, simulate_genome

SEED = 11
LENGTHS = [10_000, 25_000, 50_000, 100_000, 200_000]
N_QUERIES = 60
PATTERN_LEN = 25
SA_STEPS = [4, 8, 16, 32, 64, 128]


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    biggest = None
    for n in LENGTHS:
        text = simulate_genome(rng, n)
        fm = FMIndex(text)
        starts = rng.choice(n - PATTERN_LEN, size=N_QUERIES, replace=False)
        patterns = sorted(text[int(s):int(s) + PATTERN_LEN] for s in starts)

        t0 = time.perf_counter()
        naive = [naive_count(text, p) for p in patterns]
        naive_s = time.perf_counter() - t0

        fm.touched = 0
        t0 = time.perf_counter()
        counts = [fm.count(p) for p in patterns]
        fm_s = time.perf_counter() - t0
        fm_touched = fm.touched

        assert counts == naive, "FM-index and naive scan disagree"
        # Spot-check the positions too, not just the counts.
        assert fm.locate(patterns[0]) == naive_locate(text, patterns[0])

        rows.append(dict(
            genome_length=n,
            queries=N_QUERIES,
            occurrences=int(sum(counts)),
            naive_chars_per_query=len(text),
            fm_chars_per_query=fm_touched / N_QUERIES,
            naive_ms_per_query=naive_s / N_QUERIES * 1e3,
            fm_ms_per_query=fm_s / N_QUERIES * 1e3,
            counts_agree=True,
        ))
        biggest = (text, fm)

    df = pd.DataFrame(rows)
    df["work_ratio"] = df.naive_chars_per_query / df.fm_chars_per_query

    # Memory/speed dial: how often to sample the suffix array.
    text = biggest[0]
    sample_rows = []
    starts = rng.choice(len(text) - PATTERN_LEN, size=20, replace=False)
    pats = sorted(text[int(s):int(s) + PATTERN_LEN] for s in starts)
    for step in SA_STEPS:
        fm = FMIndex(text, sa_step=step)
        t0 = time.perf_counter()
        for p in pats:
            fm.locate(p)
        locate_ms = (time.perf_counter() - t0) / len(pats) * 1e3
        sample_rows.append(dict(sa_step=step, index_mb=fm.nbytes() / 1e6,
                                locate_ms=locate_ms))
    sdf = pd.DataFrame(sample_rows)

    out = pd.concat([df.assign(table="scaling"),
                     sdf.assign(table="sa_sampling")], ignore_index=True)
    out.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    ax = axes[0]
    ax.loglog(df.genome_length, df.naive_chars_per_query, "o-", label="naive scan")
    ax.loglog(df.genome_length, df.fm_chars_per_query, "s-", label="FM backward search")
    ax.set_xlabel("Genome length (bp)")
    ax.set_ylabel("Characters examined per query")
    ax.set_title("The algorithmic claim: FM is flat")
    ax.legend()
    ax.grid(alpha=0.3, which="both")

    ax = axes[1]
    ax.plot(df.genome_length / 1e3, df.naive_ms_per_query, "o-", label="naive scan (C str.find)")
    ax.plot(df.genome_length / 1e3, df.fm_ms_per_query, "s-", label="FM index (pure Python)")
    ax.set_xlabel("Genome length (kb)")
    ax.set_ylabel("Milliseconds per query")
    ax.set_title("The wall clock: crossover near 25 kb")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    ax.plot(sdf.sa_step, sdf.index_mb, "o-", color="#4C72B0")
    ax.set_xscale("log", base=2)
    ax.set_xlabel("Suffix-array sampling interval")
    ax.set_ylabel("Index size (MB)", color="#4C72B0")
    ax.tick_params(axis="y", labelcolor="#4C72B0")
    ax2 = ax.twinx()
    ax2.plot(sdf.sa_step, sdf.locate_ms, "s--", color="#C44E52")
    ax2.set_ylabel("ms to locate one pattern", color="#C44E52")
    ax2.tick_params(axis="y", labelcolor="#C44E52")
    ax.set_title("Memory vs locate speed (200 kb genome)")
    ax.grid(alpha=0.3)

    fig.suptitle("FM-index: constant-time counting, bought with a preprocessing step",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    print(sdf.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()
