#include "pbwt.hpp"

#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace pbwt {

// ---------------------------------------------------------------- input --

Panel panel_from_rows(const std::vector<std::string>& rows) {
    Panel X;
    X.M = static_cast<int>(rows.size());
    if (X.M == 0) throw std::runtime_error("panel has no haplotypes");
    X.N = static_cast<int>(rows[0].size());
    if (X.N == 0) throw std::runtime_error("haplotypes have length 0");
    X.col.assign(X.N, std::vector<uint8_t>(X.M));
    for (int m = 0; m < X.M; ++m) {
        if (static_cast<int>(rows[m].size()) != X.N) {
            std::ostringstream msg;
            msg << "haplotype " << m << " has length " << rows[m].size()
                << ", expected " << X.N;
            throw std::runtime_error(msg.str());
        }
        for (int k = 0; k < X.N; ++k) {
            char c = rows[m][k];
            if (c != '0' && c != '1') {
                std::ostringstream msg;
                msg << "haplotype " << m << " site " << k
                    << ": expected '0' or '1', got '" << c << "'";
                throw std::runtime_error(msg.str());
            }
            X.col[k][m] = static_cast<uint8_t>(c - '0');
        }
    }
    return X;
}

Panel read_panel(std::istream& in) {
    std::vector<std::string> rows;
    std::string line;
    while (std::getline(in, line)) {
        // tolerate CRLF files and trailing whitespace
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ' ||
                                 line.back() == '\t'))
            line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        rows.push_back(line);
    }
    return panel_from_rows(rows);
}

Panel read_panel_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    return read_panel(in);
}

// ------------------------------------------------------------- matches --

bool Match::operator<(const Match& o) const {
    return std::tie(end, i, j, start) < std::tie(o.end, o.i, o.j, o.start);
}
bool Match::operator==(const Match& o) const {
    return i == o.i && j == o.j && start == o.start && end == o.end;
}

// ---------------------------------------------------------- algorithms --

void initial_arrays(int M, std::vector<int>& a0, std::vector<int>& d0) {
    a0.resize(M);
    for (int i = 0; i < M; ++i) a0[i] = i;
    d0.assign(M + 1, 0);
}

// Algorithm 1. A stable partition of a_k by the allele at k: haplotypes with
// y_i[k] = 0 keep their relative order and come first, then those with 1.
void build_prefix_array(const Panel& X, int k, const std::vector<int>& a_k,
                        std::vector<int>& a_next) {
    const int M = X.M;
    const std::vector<uint8_t>& colk = X.col[k];
    std::vector<int> a, b;
    a.reserve(M);
    b.reserve(M);
    for (int i = 0; i < M; ++i) {
        int m = a_k[i];
        if (colk[m] == 0)  // y_i^k[k] = x_{a_k[i]}[k]
            a.push_back(m);
        else
            b.push_back(m);
    }
    a_next = std::move(a);
    a_next.insert(a_next.end(), b.begin(), b.end());
}

// Algorithm 2. p (q) is the start of the match between the haplotype about to
// be placed and the last one placed in the 0 (1) list: the maximum of d_k
// since that last placement. Starting at k+1 means "no previous haplotype in
// this list", i.e. an empty match beginning just past column k.
void build_prefix_and_divergence(const Panel& X, int k,
                                 const std::vector<int>& a_k,
                                 const std::vector<int>& d_k,
                                 std::vector<int>& a_next,
                                 std::vector<int>& d_next) {
    const int M = X.M;
    const std::vector<uint8_t>& colk = X.col[k];
    std::vector<int> a, b, d, e;
    a.reserve(M); b.reserve(M); d.reserve(M + 1); e.reserve(M);
    int p = k + 1, q = k + 1;
    for (int i = 0; i < M; ++i) {
        if (d_k[i] > p) p = d_k[i];
        if (d_k[i] > q) q = d_k[i];
        int m = a_k[i];
        if (colk[m] == 0) {
            a.push_back(m); d.push_back(p); p = 0;
        } else {
            b.push_back(m); e.push_back(q); q = 0;
        }
    }
    a_next = std::move(a);
    a_next.insert(a_next.end(), b.begin(), b.end());
    d_next = std::move(d);
    d_next.insert(d_next.end(), e.begin(), e.end());
    d_next.push_back(k + 1);  // d_{k+1}[M]: sentinel slot
}

// Algorithm 3. Haplotypes sharing a match of length >= L ending at k form
// contiguous blocks of the sorted order, cut wherever d_k[i] > k - L. Within
// a block every 0-haplotype matches every 1-haplotype up to k and no further.
//
// The paper's loop runs i = 0..M-1 and flushes a block only when the next
// block starts, so the final block is never reported. Running to i = M and
// reading the sentinel d_k[M] (= k > k - L) flushes it.
void report_long_matches(const Panel& X, int k, int L,
                         const std::vector<int>& a_k,
                         const std::vector<int>& d_k,
                         const MatchSink& out) {
    const int M = X.M;
    const std::vector<uint8_t>& colk = X.col[k];
    std::vector<int> a, b;
    for (int i = 0; i <= M; ++i) {
        bool boundary = (i == M) || d_k[i] > k - L;
        if (boundary) {
            if (!a.empty() && !b.empty())
                for (int ia : a)
                    for (int ib : b)
                        out(Match{std::min(ia, ib), std::max(ia, ib), -1, k});
            a.clear();
            b.clear();
        }
        if (i == M) break;
        int m = a_k[i];
        if (colk[m] == 0) a.push_back(m); else b.push_back(m);
    }
}

void report_long_matches_at_end(const Panel& X, int L,
                                const std::vector<int>& a_N,
                                const std::vector<int>& d_N,
                                const MatchSink& out) {
    const int M = X.M, N = X.N;
    std::vector<int> block;
    for (int i = 0; i <= M; ++i) {
        bool boundary = (i == M) || d_N[i] > N - L;
        if (boundary) {
            for (size_t u = 0; u < block.size(); ++u)
                for (size_t v = u + 1; v < block.size(); ++v)
                    out(Match{std::min(block[u], block[v]),
                              std::max(block[u], block[v]), -1, N});
            block.clear();
        }
        if (i == M) break;
        block.push_back(a_N[i]);
    }
}

// Algorithm 4. For y_i the set-maximal partners ending at k are the
// neighbours with the longest match. If d[i] <= d[i+1] the predecessor side
// is at least as good: scan up (decreasing index) through all j with the same
// match start d[i]. Symmetrically for the successor side. If any candidate
// carries the same allele as y_i at k the match extends past k, so y_i has no
// set-maximal match ending here ("next i").
void report_set_maximal_matches(const Panel& X, int k,
                                const std::vector<int>& a_k,
                                std::vector<int>& d_k,
                                const MatchSink& out) {
    const int M = X.M, N = X.N;
    d_k[0] = k + 1;  // sentinels at boundaries
    d_k[M] = k + 1;
    // With M = 1 both sentinels are compared with each other and the scans
    // below would read y_{-1} and y_1. There are no pairs, so stop here.
    if (M < 2) return;

    auto y = [&](int i) { return X.col[k][a_k[i]]; };  // y_i^k[k], k < N only
    const bool atEnd = (k == N);

    for (int i = 0; i < M; ++i) {
        int m = i - 1, n = i + 1;
        bool extends = false;
        if (d_k[i] <= d_k[i + 1]) {
            while (d_k[m + 1] <= d_k[i]) {
                if (!atEnd && y(m) == y(i)) { extends = true; break; }
                --m;
            }
        }
        if (extends) continue;
        if (d_k[i] >= d_k[i + 1]) {
            while (d_k[n] <= d_k[i + 1]) {
                if (!atEnd && y(n) == y(i)) { extends = true; break; }
                ++n;
            }
        }
        if (extends) continue;
        if (d_k[i] < k)
            for (int j = m + 1; j < i; ++j)
                out(Match{a_k[i], a_k[j], d_k[i], k});
        if (d_k[i + 1] < k)
            for (int j = i + 1; j < n; ++j)
                out(Match{a_k[i], a_k[j], d_k[i + 1], k});
    }
}

// ---------------------------------------------------------------- driver --

void sweep(const Panel& X,
           const std::function<void(int, const std::vector<int>&,
                                    std::vector<int>&)>& visit) {
    std::vector<int> a, d, a2, d2;
    initial_arrays(X.M, a, d);
    for (int k = 0; k <= X.N; ++k) {
        visit(k, a, d);
        if (k == X.N) break;
        build_prefix_and_divergence(X, k, a, d, a2, d2);
        a.swap(a2);
        d.swap(d2);
    }
}

std::vector<Match> all_long_matches(const Panel& X, int L) {
    if (L < 1) throw std::invalid_argument("L must be >= 1");
    std::vector<Match> out;
    auto sink = [&](const Match& mt) { out.push_back(mt); };
    sweep(X, [&](int k, const std::vector<int>& a, std::vector<int>& d) {
        if (k < X.N) report_long_matches(X, k, L, a, d, sink);
        else report_long_matches_at_end(X, L, a, d, sink);
    });
    std::sort(out.begin(), out.end());
    return out;
}

std::vector<Match> all_set_maximal_matches(const Panel& X) {
    std::vector<Match> out;
    auto sink = [&](const Match& mt) { out.push_back(mt); };
    sweep(X, [&](int k, const std::vector<int>& a, std::vector<int>& d) {
        report_set_maximal_matches(X, k, a, d, sink);
    });
    std::sort(out.begin(), out.end());
    return out;
}

}  // namespace pbwt
