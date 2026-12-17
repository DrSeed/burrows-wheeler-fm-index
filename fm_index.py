"""The Burrows-Wheeler transform and an FM-index, from scratch.

Why anyone cares: a naive scan for a pattern costs time proportional to the
genome. An FM-index answers "how many times does this occur" in time
proportional to the *pattern*, with no dependence on the genome at all. That is
the whole reason bwa and bowtie exist.
"""
import numpy as np

SENTINEL = "$"   # sorts before every base


def suffix_array(text):
    """Suffix array by prefix doubling: rank suffixes by their first character,
    then by their first 2, 4, 8 ... characters, each round reusing the last.
    O(n log n) sorts rather than O(n^2 log n) string comparisons."""
    n = len(text)
    sa = np.arange(n)
    rank = np.frombuffer(text.encode(), dtype=np.uint8).astype(np.int64)
    k = 1
    while True:
        second = np.where(sa + k < n, rank[np.minimum(sa + k, n - 1)], -1)
        second = np.where(sa + k < n, second, -1)
        order = np.lexsort((second, rank[sa]))
        sa = sa[order]
        key_a, key_b = rank[sa], second[order]
        new = np.zeros(n, dtype=np.int64)
        new[1:] = np.cumsum((key_a[1:] != key_a[:-1]) | (key_b[1:] != key_b[:-1]))
        rank[sa] = new
        if new[-1] == n - 1:       # every suffix has its own rank: done
            return sa
        k *= 2


def bwt_from_sa(text, sa):
    """L column of the sorted-rotations matrix: the character before each suffix."""
    arr = np.frombuffer(text.encode(), dtype=np.uint8)
    return arr[(sa - 1) % len(text)]


class FMIndex:
    """Backward search over the BWT.

    Two tables do all the work:
      C[c]       how many characters in the text sort strictly before c
      Occ(c, i)  how many c's appear in the first i characters of the BWT

    Occ is stored as checkpoints every `occ_step` positions plus a short scan,
    which is the usual memory/speed dial. The suffix array is sampled every
    `sa_step` positions; locating an occurrence walks back to a sampled one.
    """

    def __init__(self, text, occ_step=64, sa_step=32):
        if not text.endswith(SENTINEL):
            text += SENTINEL
        self.n = len(text)
        self.occ_step, self.sa_step = occ_step, sa_step
        sa = suffix_array(text)
        self.bwt = bwt_from_sa(text, sa)
        self.alphabet = sorted(set(self.bwt.tolist()))
        self.code = {c: i for i, c in enumerate(self.alphabet)}
        counts = np.array([(self.bwt == c).sum() for c in self.alphabet])
        self.C = dict(zip(self.alphabet, np.concatenate([[0], np.cumsum(counts)[:-1]])))
        # Checkpointed rank table: shape (n/occ_step + 1, |alphabet|)
        coded = np.array([self.code[c] for c in self.bwt.tolist()])
        onehot = np.zeros((self.n, len(self.alphabet)), dtype=np.int32)
        onehot[np.arange(self.n), coded] = 1
        cum = np.vstack([np.zeros(len(self.alphabet), dtype=np.int32),
                         np.cumsum(onehot, axis=0)])
        self.checkpoints = cum[::occ_step].copy()
        self.coded = coded.astype(np.int8)
        # Sampled suffix array: positions whose text offset is a multiple of sa_step
        keep = (sa % sa_step) == 0
        self.sa_sample = dict(zip(np.flatnonzero(keep).tolist(), sa[keep].tolist()))
        self.touched = 0   # characters of the BWT read; reset it before timing

    def occ(self, c, i):
        """Number of occurrences of c in bwt[:i]."""
        ci = self.code[c]
        block = i // self.occ_step
        base = int(self.checkpoints[block, ci])
        start = block * self.occ_step
        self.touched += i - start + 1     # the scan, plus the checkpoint read
        if i > start:
            base += int((self.coded[start:i] == ci).sum())
        return base

    def backward_search(self, pattern):
        """Return the half-open SA interval [lo, hi) of rows prefixed by pattern.

        One step per pattern character, right to left. The genome's length
        never enters this loop; that is the point.
        """
        lo, hi = 0, self.n
        for ch in reversed(pattern):
            c = ord(ch)
            if c not in self.C:
                return 0, 0
            lo = self.C[c] + self.occ(c, lo)
            hi = self.C[c] + self.occ(c, hi)
            if lo >= hi:
                return 0, 0
        return lo, hi

    def count(self, pattern):
        lo, hi = self.backward_search(pattern)
        return hi - lo

    def locate(self, pattern):
        """Text positions of every occurrence, sorted. Each one costs a short
        walk back through the BWT until a sampled suffix-array entry is hit."""
        lo, hi = self.backward_search(pattern)
        out = []
        for row in range(lo, hi):
            steps, r = 0, row
            while r not in self.sa_sample:
                c = int(self.coded[r])
                r = self.C[self.alphabet[c]] + self.occ(self.alphabet[c], r)
                steps += 1
            out.append((self.sa_sample[r] + steps) % self.n)
        return sorted(out)

    def nbytes(self):
        """Rough index size: BWT + checkpoints + sampled SA."""
        return (self.coded.nbytes + self.checkpoints.nbytes
                + len(self.sa_sample) * 16)


def naive_count(text, pattern):
    """The honest baseline: scan the whole text for every query."""
    n, start = 0, text.find(pattern)
    while start != -1:
        n += 1
        start = text.find(pattern, start + 1)
    return n


def naive_locate(text, pattern):
    out, start = [], text.find(pattern)
    while start != -1:
        out.append(start)
        start = text.find(pattern, start + 1)
    return out


def simulate_genome(rng, length, repeat_unit=400, n_repeats=25):
    """Random sequence with a repeated element sprinkled through it, so some
    patterns have many occurrences and most have one."""
    seq = rng.choice(list("ACGT"), size=length)
    unit = rng.choice(list("ACGT"), size=repeat_unit)
    for pos in rng.choice(length - repeat_unit, size=n_repeats, replace=False):
        seq[pos:pos + repeat_unit] = unit
    return "".join(seq)
