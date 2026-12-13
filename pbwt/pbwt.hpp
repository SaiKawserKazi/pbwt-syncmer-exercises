// Positional Burrows-Wheeler Transform: Algorithms 1-4 of
// R. Durbin (2014), Bioinformatics 30(9):1266-1272, doi:10.1093/bioinformatics/btu014
//
// Notation follows the paper:
//   M haplotypes x_0..x_{M-1}, N bi-allelic sites k = 0..N-1.
//   a_k : positional prefix array -- a_k[i] is the index of the haplotype whose
//         reversed prefix x[0,k) is i-th in sorted order (ties broken by index).
//   d_k : divergence array -- d_k[i] is the start of the longest match ending
//         at k between y_i and y_{i-1}, where y_i = x_{a_k[i]}.
//   y_i^k[k] = x_{a_k[i]}[k] is never materialised; it is read through a_k.
#pragma once

#include <cstdint>
#include <functional>
#include <istream>
#include <string>
#include <vector>

namespace pbwt {

// Haplotype panel stored column-major: col[k][m] = x_m[k].
// Every algorithm sweeps k in the outer loop and visits all M haplotypes of
// column k in the inner loop, so a column is the unit that is read together.
struct Panel {
    int M = 0;  // number of haplotypes
    int N = 0;  // number of sites
    std::vector<std::vector<uint8_t>> col;

    uint8_t x(int m, int k) const { return col[k][m]; }
};

// Reads one haplotype per line, characters '0'/'1'. Blank lines and lines
// starting with '#' are ignored. All rows must have the same length.
// Throws std::runtime_error on malformed input.
Panel read_panel(std::istream& in);
Panel read_panel_file(const std::string& path);
Panel panel_from_rows(const std::vector<std::string>& rows);

// a_0 = identity, d_0 = 0 (all prefixes are empty and equal). Both sized as
// below: a has M entries, d has M+1 entries (d[M] is a sentinel slot).
void initial_arrays(int M, std::vector<int>& a0, std::vector<int>& d0);

// Algorithm 1 -- BuildPrefixArray: derive a_{k+1} from a_k using column k.
void build_prefix_array(const Panel& X, int k,
                        const std::vector<int>& a_k,
                        std::vector<int>& a_next);

// Algorithm 2 -- BuildPrefixAndDivergenceArrays: derive a_{k+1} and d_{k+1}.
// On return d_next[0] = d_next[M] = k+1 (boundary values; see design note).
void build_prefix_and_divergence(const Panel& X, int k,
                                 const std::vector<int>& a_k,
                                 const std::vector<int>& d_k,
                                 std::vector<int>& a_next,
                                 std::vector<int>& d_next);

// A match between haplotypes i and j over [start, end).
struct Match {
    int i, j;
    int start, end;
    bool operator<(const Match& o) const;
    bool operator==(const Match& o) const;
};

using MatchSink = std::function<void(const Match&)>;

// Algorithm 3 -- ReportLongMatches at site k < N: every pair whose maximal
// match ends at k (they differ at k) and has length >= L. Reported with
// i < j and start = -1 (the paper's algorithm does not compute the start;
// it is not needed to identify the match, which is unique per pair and end).
// Requires L >= 1.
void report_long_matches(const Panel& X, int k, int L,
                         const std::vector<int>& a_k,
                         const std::vector<int>& d_k,
                         const MatchSink& out);

// Companion to Algorithm 3 for k = N: matches of length >= L that run to the
// end of the sequences. Same blocks as Algorithm 3 but no split on y[k],
// because there is no column N.
void report_long_matches_at_end(const Panel& X, int L,
                                const std::vector<int>& a_N,
                                const std::vector<int>& d_N,
                                const MatchSink& out);

// Algorithm 4 -- ReportSetMaximalMatches at one k in 0..N. Reports, for each
// sorted position i, the set-maximal matches of y_i ending at k, as
// Match{i = a_k[i], j = a_k[j], start, end = k}. Directed: a match can be
// set-maximal for x_i without being set-maximal for x_j.
// d_k is taken by reference because the paper writes the k+1 sentinels into
// d_k[0] and d_k[M]; the call leaves them set to k+1.
// Zero-length matches (start == k) are not reported.
void report_set_maximal_matches(const Panel& X, int k,
                                const std::vector<int>& a_k,
                                std::vector<int>& d_k,
                                const MatchSink& out);

// One forward sweep k = 0..N calling visit(k, a_k, d_k) before advancing.
// Keeps only the current and next arrays: O(M) memory.
void sweep(const Panel& X,
           const std::function<void(int k, const std::vector<int>& a,
                                    std::vector<int>& d)>& visit);

// Convenience drivers over the whole panel (results sorted).
std::vector<Match> all_long_matches(const Panel& X, int L);
std::vector<Match> all_set_maximal_matches(const Panel& X);

}  // namespace pbwt
