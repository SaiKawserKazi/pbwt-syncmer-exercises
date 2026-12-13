// Tests: PBWT Algorithms 1-4 against the brute-force reference in brute.hpp.
// Exit status 0 iff every check passes.
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "brute.hpp"
#include "pbwt.hpp"

using pbwt::Match;
using pbwt::Panel;

static int g_checks = 0, g_failures = 0;

#define CHECK(cond, what)                                                   \
    do {                                                                    \
        ++g_checks;                                                         \
        if (!(cond)) {                                                      \
            ++g_failures;                                                   \
            std::cerr << "FAIL [" << label << "] " << what << "\n";         \
        }                                                                   \
    } while (0)

static std::string str(const std::vector<int>& v) {
    std::ostringstream s;
    for (size_t i = 0; i < v.size(); ++i) s << (i ? " " : "") << v[i];
    return s.str();
}

static std::string str(const std::vector<Match>& v) {
    std::ostringstream s;
    for (auto& m : v)
        s << "(" << m.i << "," << m.j << "," << m.start << "," << m.end << ")";
    return s.str();
}

// Full comparison of one panel against the brute-force reference.
static void check_panel(const Panel& X, const std::string& label) {
    // Algorithm 1 run as its own chain, independent of Algorithm 2.
    std::vector<int> a1, unused;
    pbwt::initial_arrays(X.M, a1, unused);
    for (int k = 0; k <= X.N; ++k) {
        CHECK(a1 == brute::prefix_array(X, k),
              "Alg1 a_" << k << " = " << str(a1));
        if (k < X.N) {
            std::vector<int> next;
            pbwt::build_prefix_array(X, k, a1, next);
            a1.swap(next);
        }
    }

    // Algorithm 2: a and d at every k, including the d sizing and boundaries.
    pbwt::sweep(X, [&](int k, const std::vector<int>& a, std::vector<int>& d) {
        auto ba = brute::prefix_array(X, k);
        CHECK(a == ba, "Alg2 a_" << k << " = " << str(a) << " expected "
                                 << str(ba));
        CHECK(static_cast<int>(d.size()) == X.M + 1, "d_" << k << " size");
        auto bd = brute::divergence_array(X, k, ba);
        std::vector<int> dd(d.begin(), d.begin() + X.M);
        CHECK(dd == bd, "Alg2 d_" << k << " = " << str(dd) << " expected "
                                  << str(bd));
    });

    // Algorithm 3 over several thresholds.
    std::vector<int> Ls = {1, 2, 3, 5, X.N / 2, X.N, X.N + 1};
    for (int L : Ls) {
        if (L < 1) continue;
        auto got = pbwt::all_long_matches(X, L);
        auto want = brute::long_matches(X, L);
        CHECK(got == want, "Alg3 L=" << L << " got " << got.size()
                                     << " want " << want.size()
                                     << (got.size() < 40 ? " " + str(got) : "")
                                     << (want.size() < 40 ? " vs " + str(want)
                                                          : ""));
        // "once each": sorted output with no adjacent duplicates
        bool dup = false;
        for (size_t t = 1; t < got.size(); ++t) dup |= got[t] == got[t - 1];
        CHECK(!dup, "Alg3 L=" << L << " reported a match twice");
    }

    // Algorithm 4.
    auto got = pbwt::all_set_maximal_matches(X);
    auto want = brute::set_maximal_matches(X);
    CHECK(got == want, "Alg4 got " << got.size() << " want " << want.size()
                                   << (got.size() < 40 ? " " + str(got) : "")
                                   << (want.size() < 40 ? " vs " + str(want)
                                                        : ""));
}

static Panel rows(std::vector<std::string> r) { return pbwt::panel_from_rows(r); }

static Panel random_iid(std::mt19937& rng, int M, int N, double p1) {
    std::bernoulli_distribution bit(p1);
    std::vector<std::string> r(M, std::string(N, '0'));
    for (auto& s : r)
        for (auto& c : s) c = bit(rng) ? '1' : '0';
    return rows(r);
}

// Haplotypes as mosaics of a few founders with recombination and mutation:
// long shared segments, many ties, realistic for matching.
static Panel random_mosaic(std::mt19937& rng, int M, int N, int founders,
                           double recomb, double mut) {
    Panel F = random_iid(rng, founders, N, 0.5);
    std::uniform_int_distribution<int> pick(0, founders - 1);
    std::bernoulli_distribution sw(recomb), mu(mut);
    std::vector<std::string> r(M, std::string(N, '0'));
    for (auto& s : r) {
        int f = pick(rng);
        for (int k = 0; k < N; ++k) {
            if (sw(rng)) f = pick(rng);
            int b = F.x(f, k) ^ (mu(rng) ? 1 : 0);
            s[k] = static_cast<char>('0' + b);
        }
    }
    return rows(r);
}

int main() {
    std::string label;

    // --- hand-checked example ----------------------------------------------
    {
        label = "hand";
        Panel X = rows({"0011", "0111"});
        // differ only at site 1: maximal matches [0,1) and [2,4)
        auto lm1 = pbwt::all_long_matches(X, 1);
        CHECK((lm1 == std::vector<Match>{{0, 1, -1, 1}, {0, 1, -1, 4}}),
              "L=1 " << str(lm1));
        auto lm2 = pbwt::all_long_matches(X, 2);
        CHECK((lm2 == std::vector<Match>{{0, 1, -1, 4}}), "L=2 " << str(lm2));
        auto sm = pbwt::all_set_maximal_matches(X);
        CHECK((sm == std::vector<Match>{
                         {0, 1, 0, 1}, {1, 0, 0, 1}, {0, 1, 2, 4}, {1, 0, 2, 4}}),
              "setmax " << str(sm));
        check_panel(X, label);
    }

    // --- edge cases -------------------------------------------------------------
    struct Edge { std::string name; std::vector<std::string> r; };
    std::vector<Edge> edges = {
        {"M=1", {"0110100"}},
        {"N=1", {"0", "1", "1", "0", "1"}},
        {"M=1,N=1", {"1"}},
        {"M=2 identical", {"010", "010"}},
        {"all identical", std::vector<std::string>(6, "01101001")},
        {"all zeros", std::vector<std::string>(5, "000000")},
        {"all ones", std::vector<std::string>(4, "1111")},
        {"N=1 all zeros", std::vector<std::string>(3, "0")},
        {"two groups", {"0000", "1111", "0000", "1111"}},
        {"complements", {"0101", "1010", "0101"}},
    };
    for (auto& e : edges) {
        label = e.name;
        check_panel(rows(e.r), label);
    }

    // --- input parsing -----------------------------------------------------------
    {
        label = "parse";
        std::istringstream ok("# comment\r\n0101\r\n\r\n1100  \n");
        Panel X = pbwt::read_panel(ok);
        CHECK(X.M == 2 && X.N == 4 && X.x(1, 0) == 1 && X.x(0, 0) == 0,
              "comments, CRLF, blank lines, trailing spaces");
        for (std::string bad : {"0101\n011\n", "01a1\n", "", "#only\n"}) {
            std::istringstream in(bad);
            bool threw = false;
            try { pbwt::read_panel(in); } catch (const std::exception&) { threw = true; }
            CHECK(threw, "rejects malformed input '" << bad << "'");
        }
        bool threw = false;
        try { pbwt::all_long_matches(X, 0); } catch (const std::exception&) { threw = true; }
        CHECK(threw, "rejects L = 0");
    }

    // --- randomised comparison ---------------------------------------------------
    std::mt19937 rng(20261212);
    int panels = 0;
    for (int rep = 0; rep < 300; ++rep) {
        std::uniform_int_distribution<int> Md(1, 14), Nd(1, 24);
        int M = Md(rng), N = Nd(rng);
        label = "iid#" + std::to_string(rep);
        double p = (rep % 3 == 0) ? 0.5 : (rep % 3 == 1 ? 0.15 : 0.85);
        check_panel(random_iid(rng, M, N, p), label);
        ++panels;
    }
    for (int rep = 0; rep < 300; ++rep) {
        std::uniform_int_distribution<int> Md(2, 20), Nd(5, 40), Fd(1, 4);
        int M = Md(rng), N = Nd(rng), F = Fd(rng);
        label = "mosaic#" + std::to_string(rep);
        check_panel(random_mosaic(rng, M, N, F, 0.08, 0.03), label);
        ++panels;
    }

    std::cout << "pbwt tests: " << g_checks << " checks over "
              << panels + 1 + static_cast<int>(edges.size())
              << " panels, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
