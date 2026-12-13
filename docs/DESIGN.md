# Design note

## Exercise 1: PBWT, Algorithms 1–4

**Data representation.** The panel is stored **column-major** as
`col[k][m] = x_m[k]`, one byte per allele. Every algorithm sweeps k in the
outer loop and reads all M alleles of column k in the inner loop, so a column
is what gets read together. `a_k` is a `vector<int>` of size M and `d_k` a
`vector<int>` of size M+1. The driver `sweep()` keeps only the current and next
pair of arrays and calls Algorithms 3 and 4 at each k before moving on. Memory
for matching is therefore O(M), as the paper notes; only the input panel is
O(NM). I did not bit-pack the panel. A byte per site keeps the indexing obvious,
and packing would only change memory by a constant factor without changing
the algorithms.

**The `y(i,k)` indirection.** The paper's `y_i^k = x_{a_k[i]}` is the panel
reordered by reversed prefix. Building that reordered copy at every k would cost
O(M) extra writes per column and O(NM) space if kept. Instead it is read
through the permutation: `y_i[k] = col[k][a_k[i]]`, which is the lambda `y(i)`
in Algorithm 4 and `colk[a_k[i]]` in Algorithms 1–3. The only values ever needed
are the alleles of the current column in current sorted order, and one
indexed load gives each of them. The PBWT proper (Section 2.5) is exactly
this sequence of `y_i[k]` values, so storing it would be the next step
towards compression, but Algorithms 1–4 do not need it stored.

**Why `p` and `q` start at k+1.** In Algorithm 2, `p` (`q`) is the start of
the match between the haplotype about to go into the 0-list (1-list) and the
haplotype placed in that list before it. That start is the maximum of `d_k`
over the sorted positions passed since that placement. Until something has
been placed there is no predecessor, so the right value is "an empty match",
and an empty match ending at k+1 starts at k+1. Any real divergence value is
≤ k, so starting the maximum at k+1 gives the first haplotype of each list
`d_{k+1} = k+1`. It also gives the first haplotype of the 1-list `k+1`, which is
correct because its predecessor in `a_{k+1}` (the last of the 0-list) differs
from it at k. The convention also explains `d_k[0] = k` for every k: no
predecessor, empty match.

**Why `d` is sized M+1.** `d_k[i]` relates position i to i−1, so `d[1..M−1]`
holds the real values and `d[0]` and `d[M]` are boundary slots that are
never compared with a real neighbour. They are used as sentinels in two places:

- *Algorithm 4* sets `d_k[0] = d_k[M] = k+1`, a value larger than any real
  divergence. The scans `while d[m+1] <= d[i]` and `while d[n] <= d[i+1]`
  then stop at the array ends without bounds checks, and the test
  `d[i] <= d[i+1]` makes sense for `i = M−1`.
- *Algorithm 3* as printed flushes a block only when the next block starts, so
  the **last block is never reported**. Running the loop to `i = M` and
  reading `d_k[M]` (> k−L) closes it. A literal transcription misses matches
  in the bottom block, which the brute-force comparison would catch.

**Other details found while implementing.**

- *Algorithm 4 with M = 1* reads out of bounds: both sentinels equal k+1, so
  `d[0] <= d[1]` holds and the scan reads `y_{-1}`. There are no pairs, so the
  function returns early when M < 2.
- *Zero-length matches.* When `d_k[i] = k`, Algorithm 4 would report empty
  matches `[k, k)`. These are not matches in any useful sense, so they are
  filtered out, and the brute force uses the same definition (end > start).
- *"Longer than L".* The block test `d_k[i] > k − L` keeps pairs whose match
  starts at or before k−L, so Algorithm 3 reports length **≥ L**. I kept the
  paper's test and document it as ≥ L.
- *Matches that run to the end.* Algorithm 3 reports matches that end at k < N
  (the haplotypes differ at k). For "every match longer than L" the companion
  `report_long_matches_at_end` handles k = N with the same blocks and no split
  on `y[k]`. Algorithm 4 already runs to k = N with the `k ≠ N` guard.
- Algorithm 3 does not compute match starts. Within one block the start for a
  pair is a range maximum over `d`, and computing it for every pair would cost
  more than the output-sensitive bound allows. A match is identified uniquely
  by (pair, end), so output is `i j end`.

**How correctness was established.** `pbwt/brute.hpp` re-derives everything
from the definitions, with no sorted order and no incremental update:
`a_k` by sorting reversed prefixes, `d_k[i]` by walking back from k, long
matches by scanning every pair, and set-maximal matches by enumerating each
pair's maximal matches and rejecting any that another haplotype extends on
either side. `test_pbwt` checks Algorithm 1 (run as its own chain) and
Algorithm 2 at every k, Algorithm 3 for L ∈ {1, 2, 3, 5, N/2, N, N+1} including
a no-duplicates check, and Algorithm 4. It runs these on 300 random panels with
independent sites (allele frequency 0.15, 0.5 and 0.85), 300 founder-mosaic panels
with long shared segments and many ties, a hand-computed two-haplotype example,
and the listed edge cases (M=1, N=1, M=N=1, all-identical, all zeros/ones,
two repeated groups, complementary rows) plus malformed input.
Result: 54,186 checks over 611 panels, 0 failures.
To check that the tests can actually fail, I planted five bugs one at a time,
and every one was caught: the literal Algorithm 3 loop without the final
flush (2,154 failures), `p`/`q` starting at 0 (13,931), `>=` for `>` in the
block test (2,203), no M < 2 guard in Algorithm 4 (crash on the M = 1 case),
and zero-length matches not filtered (219).

## Exercise 2: static syncmer graph (Section 3.2)

**Hash.** Each s-mer is 2-bit packed on both strands with rolling updates.
Its hash is `splitmix64(min(fwd, rc) ⊕ seed)`. Using the canonical code makes
the hash strand-independent, and this is what makes closed syncmers
orientation-free. The s-mers of `revcomp(K)` are the reverse complements of
those of K in reverse order, so the multiset of hashes is the same and the two
terminal s-mers swap places. A k-mer is therefore a syncmer exactly when its
reverse complement is. The finaliser is a bijection on 64-bit values, so two
different canonical s-mers never tie. Ties come only from repeated s-mers, and
the paper's "≤" rule counts them as minima.

**Syncmer test.** For a sequence of length n, all s-mer hashes are computed
once and a monotone deque gives the minimum of each window of k−s+1 s-mers.
The k-mer at i is a syncmer if `h[i]` or `h[i+k−s]` equals that minimum. This
is O(n) overall. `is_syncmer_naive` re-enumerates the s-mers of one k-mer and
is the reference.

**Canonical orientation and ids.** Vertices are numbered 1, 2, … in order of
first occurrence and store the lexicographically smaller of K and
`revcomp(K)`. Because k is odd these can never be equal (the middle base
would have to be its own complement), so every occurrence has a well-defined
sign: +v if it reads in the stored direction, −v otherwise. The index is a
hash map from the canonical string to v. At k = 63 a string key is simple and
correct. Two 64-bit words would be faster (see below).

**Edges.** Consecutive syncmers `u → v` at offset o in a sequence are the same
adjacency as `−v → −u` at offset o on the other strand. Each edge is stored
once under a canonical form: the smaller vertex first, with the forward
orientation preferred. Its count is incremented for every occurrence in either
direction. The offset is part of the key, because in repeats the same ordered
pair can occur at different spacings. In GFA the offset becomes the overlap
`(k−o)M` and is also kept as the `OF` tag.

**Paths and losslessness.** Each maximal ACGT run is stored as a walk: signed
ids, offsets, and the bases before the first syncmer and after the last one.
The paper says syncmers plus offsets plus short ends suffice to reconstruct
the sequence. That needs every offset ≤ k, and the window argument gives more:
in the s-mer positions `[p+1, p+2(k−s)]` after a syncmer at p, the minimum
either has k−s positions to its right (so a syncmer starts there) or to its
left (so one starts k−s before it). The next syncmer is therefore at most k−s away,
and consecutive syncmers overlap by at least s bases. The tests check this
bound and rebuild every input from its walk.

**How correctness was established.** `test_syncmer` builds a second graph that
shares no indexing code with the first. It tests every k-mer naively, keys
vertices by canonical string, keys edges by `min((A,B,o), (rc B, rc A, o))`
on strings, and compares both vertex and edge sets including counts. It also
checks the sliding-window positions against the naive test, strand symmetry
of the syncmer test, the sign convention and `lookup()` for every walk step,
offsets in [1, k−s], head/tail < k−s for long runs, exact reconstruction of
every input (including N runs and lower case), and that adding each sequence's
reverse complement leaves V and E unchanged with every count doubled. It also has
hand-checked cases (a homopolymer gives one vertex with a self-loop, and its
reverse strand gives walk −1,−1,−1) and runs (k, s) from (5, 2) to (63, 8) on
random, low-complexity and toy-pangenome inputs.
Result: 99,259 checks, 0 failures. I planted five bugs here too, and all were caught: hashing
the forward strand only (263 failures), a window one s-mer short (crash),
edges not canonicalised (128), the orientation sign flipped (73,726), and an
off-by-one when the deque drops old entries (crash).

## What is missing, and what I would do differently

- **PBWT storage (Section 2.5) and Algorithm 5** were not asked for. The
  natural next step is to emit the run-length-encoded `y` columns during the
  same sweep and to match a new haplotype against them.
- The panel is one byte per allele. For real data I would read VCF/BCF
  columns as a stream and never hold the whole panel, since the sweep only needs
  column k.
- Algorithm 3 reports `(i, j, end)` without the start. Adding starts would
  need a range-maximum query over `d` within each block, for example a sparse
  table built per block, so that each reported pair costs O(1).
- Syncmer vertices are keyed by `std::string`. For large inputs I would pack
  k ≤ 64 into two 64-bit words with a custom hash, store only the canonical
  form once, and avoid the per-syncmer `revcomp` allocation by keeping a
  rolling reverse-complement k-mer code.
- The graph does not separate the paper's *in* and *out* sides per vertex.
  The edge set fully determines them, so it would be a re-indexing of the
  same data. That layout is what the GBWT routing tables are built on.
- GFA `L` lines encode the offset as a CIGAR overlap. That is exact here because
  offset ≤ k − s < k always holds within a run.
