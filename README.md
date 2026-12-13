# PBWT and static syncmer graph: two C++ exercises

Two independent exercises:

1. **`pbwt/`**: Algorithms 1–4 of Durbin (2014), *Efficient haplotype matching
   and storage using the positional Burrows–Wheeler transform (PBWT)*,
   Bioinformatics 30(9):1266–1272.
2. **`syncmer/`**: a static closed-syncmer graph as described in Section 3.2 of
   Durbin (2026), *A run-length-compressed skiplist data structure for dynamic
   GBWTs…*, bioRxiv 10.64898/2026.03.26.714584. As asked, there is no GBWT, no
   Rskip and no dynamic update.

Both are C++17 with no dependencies beyond the standard library. The
[design note](docs/DESIGN.md) explains the design choices and how the code was tested.

## Build

With GCC or Clang and `make`:

```sh
make            # builds bin/pbwt, bin/syncmer_graph, bin/test_pbwt, bin/test_syncmer
make test       # builds and runs both test suites
```

On Windows with MinGW/WinLibs, use `mingw32-make` and `mingw32-make test`.
The executables are linked statically there. MinGW's linker fails if the
compiler itself is installed under a path that contains a space.

Or with CMake (any compiler, including MSVC):

```sh
cmake -S . -B build && cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

## Exercise 1: PBWT

### Input

Plain text with one haplotype per line, written with the characters `0` and `1`. Every
line must have the same length. Blank lines and lines starting with `#` are
ignored. See [data/example_panel.txt](data/example_panel.txt).

### Run

```sh
bin/pbwt -L 5 data/example_panel.txt            # everything
bin/pbwt --arrays data/example_panel.txt        # a_k and d_k for k = 0..N
bin/pbwt -L 8 --long data/example_panel.txt     # Algorithm 3
bin/pbwt --setmax data/example_panel.txt        # Algorithm 4
```

### Output (tab-separated)

| line | meaning |
|---|---|
| `a_k  i0 i1 …` | positional prefix array at k (Algorithms 1 and 2) |
| `d_k  d0 d1 …` | divergence array at k (Algorithm 2); `d_k[0] = k` by convention |
| `LONG  i  j  end` | haplotypes i < j share a maximal match `[start, end)` of length ≥ L |
| `SETMAX  i  j  start  end` | `[start, end)` is a set-maximal match of x_i, partner x_j |

Haplotype indices are 0-based input row numbers. Intervals are half-open, as
in the paper. `SETMAX` is directed: a match can be set-maximal for x_i
without being set-maximal for x_j.

## Exercise 2: static syncmer graph

### Input

FASTA (multi-line records are fine) or plain text with one sequence per line.
Lower case is accepted. Any character other than A, C, G or T splits the
sequence into separate runs, and no edge crosses a split.

### Run

```sh
bin/syncmer_graph -k 15 -s 5 -o out.gfa --tsv out data/example.fa
bin/syncmer_graph data/example.fa > out.gfa     # paper defaults k = 63, s = 8
```

`k` must be odd. `s` must satisfy `1 ≤ s < k` and `s ≤ 31`. `--seed` changes the s-mer
hash, and `--no-paths` leaves out the GFA `P` lines.

### Output

GFA 1.0 (`-o`, or stdout when `-o` is not given):

- `S  v  SEQ  LN:i:k  KC:i:count`: vertex v, stored in its canonical
  (lexicographically smaller) orientation, with its number of occurrences.
- `L  u  ±  v  ±  (k−offset)M  OF:i:offset  EC:i:count`: consecutive
  syncmers. `OF` is the distance between their start positions and `EC` is how many
  times the pair was seen, in either orientation.
- `P  name  1+,7-,…  overlaps`: each input sequence as a walk. A sequence
  split by non-ACGT characters gets one `P` line per run, named `name:start-end`.

`--tsv prefix` also writes `prefix.vertices.tsv` (`id sequence count`) and
`prefix.edges.tsv` (`from to offset count`, with signed ids: `+v` is the
canonical orientation and `−v` its reverse complement).

A progress line goes to stderr, for example
`k=15 s=5: 6 sequences, 2401 bp, 375 syncmer occurrences, 150 vertices, 172 edges`.

## Tests

`make test` (or `ctest`) runs both suites. Each one prints a summary and exits
non-zero on any failure.

Expected output: `pbwt tests: 54186 checks over 611 panels, 0 failures` and
`syncmer tests: 99259 checks over 160 randomised cases, 0 failures`.

- **`test_pbwt`** compares Algorithms 1–4 with a brute-force reference written
  directly from the paper's definitions ([pbwt/brute.hpp](pbwt/brute.hpp)).
  It covers 600 random panels (independent sites, and mosaics of a few founder
  haplotypes that share long segments), several values of L, a hand-checked
  example, and the edge cases M = 1, N = 1, M = N = 1, all-identical rows, all
  zeros, all ones, and malformed input.
- **`test_syncmer`** compares the syncmer scan with an O(k)-per-k-mer naive
  test, and compares the graph's vertex and edge sets (with counts) with a
  reference graph built independently from strings. It also checks strand
  symmetry, the sign convention, the window guarantee (offset ≤ k − s), exact
  reconstruction of every input sequence from its walk, and that adding every
  reverse complement doubles every count without adding vertices or edges.
  It runs k from 5 to 63.

## Layout

```
pbwt/      pbwt.hpp/.cpp (Algorithms 1-4), main.cpp (CLI), brute.hpp, test_pbwt.cpp
syncmer/   syncmer.hpp/.cpp (hash, syncmer test, graph, GFA), main.cpp, test_syncmer.cpp
data/      example inputs
docs/      DESIGN.md
```
