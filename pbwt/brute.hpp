// Independent brute-force reference for the PBWT algorithms.
// Shares no code with pbwt.cpp beyond the Panel and Match types: everything
// here is computed directly from the definitions in Section 2 of the paper,
// with no sorted order, no divergence arrays and no incremental updates.
#pragma once

#include <algorithm>
#include <set>
#include <vector>

#include "pbwt.hpp"

namespace brute {

using pbwt::Match;
using pbwt::Panel;

// a_k by definition: sort haplotypes by reversed prefix x[0,k), i.e. compare
// x[k-1], then x[k-2], ...; equal prefixes ordered by haplotype index.
inline std::vector<int> prefix_array(const Panel& X, int k) {
    std::vector<int> a(X.M);
    for (int i = 0; i < X.M; ++i) a[i] = i;
    std::sort(a.begin(), a.end(), [&](int s, int t) {
        for (int j = k - 1; j >= 0; --j)
            if (X.x(s, j) != X.x(t, j)) return X.x(s, j) < X.x(t, j);
        return s < t;
    });
    return a;
}

// d_k[i] by definition: smallest j with y_i[j,k) == y_{i-1}[j,k).
// d_k[0] has no predecessor; the convention is an empty match, d_k[0] = k.
inline std::vector<int> divergence_array(const Panel& X, int k,
                                         const std::vector<int>& a) {
    std::vector<int> d(X.M);
    if (X.M > 0) d[0] = k;
    for (int i = 1; i < X.M; ++i) {
        int j = k;
        while (j > 0 && X.x(a[i], j - 1) == X.x(a[i - 1], j - 1)) --j;
        d[i] = j;
    }
    return d;
}

// Every maximal match of length >= L between every pair (i < j), with its
// end. A match [s, e) is maximal when it cannot be extended either way.
inline std::vector<Match> long_matches(const Panel& X, int L) {
    std::vector<Match> out;
    for (int i = 0; i < X.M; ++i)
        for (int j = i + 1; j < X.M; ++j) {
            int run = 0;
            for (int k = 0; k <= X.N; ++k) {
                if (k < X.N && X.x(i, k) == X.x(j, k)) { ++run; continue; }
                if (run >= L) out.push_back(Match{i, j, -1, k});
                run = 0;
            }
        }
    std::sort(out.begin(), out.end());
    return out;
}

// All maximal (locally maximal) matches [s, e) between x_i and x_j, e > s.
inline std::vector<std::pair<int, int>> maximal_matches(const Panel& X, int i,
                                                        int j) {
    std::vector<std::pair<int, int>> out;
    int s = 0;
    for (int k = 0; k <= X.N; ++k) {
        if (k < X.N && X.x(i, k) == X.x(j, k)) continue;
        if (k > s) out.emplace_back(s, k);
        s = k + 1;
    }
    return out;
}

// Set-maximal matches, straight from the definition: the match [s, e) of x_i
// to x_j is set-maximal if it is locally maximal and no other x_h (h != i)
// has a longer match to x_i that contains [s, e). A longer containing match
// exists iff x_h agrees with x_i on [s, e) and also on s-1 or on e.
// Directed: reported from x_i's point of view as Match{i, j, s, e}.
inline std::vector<Match> set_maximal_matches(const Panel& X) {
    std::vector<Match> out;
    for (int i = 0; i < X.M; ++i)
        for (int j = 0; j < X.M; ++j) {
            if (j == i) continue;
            for (auto [s, e] : maximal_matches(X, i, j)) {
                bool dominated = false;
                for (int h = 0; h < X.M && !dominated; ++h) {
                    if (h == i) continue;
                    bool agrees = true;
                    for (int k = s; k < e && agrees; ++k)
                        agrees = X.x(h, k) == X.x(i, k);
                    if (!agrees) continue;
                    bool left = s > 0 && X.x(h, s - 1) == X.x(i, s - 1);
                    bool right = e < X.N && X.x(h, e) == X.x(i, e);
                    dominated = left || right;
                }
                if (!dominated) out.push_back(Match{i, j, s, e});
            }
        }
    std::sort(out.begin(), out.end());
    return out;
}

}  // namespace brute
