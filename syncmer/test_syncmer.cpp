// Tests for the static syncmer graph. Exit status 0 iff every check passes.
//
// The reference ("brute") graph below is built independently of Graph: it
// tests every k-mer with the naive enumerate-all-s-mers definition, keys
// vertices and edges by their sequences rather than by integer ids, and
// canonicalises by plain string comparison.
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "syncmer.hpp"

using namespace syng;

static int g_checks = 0, g_failures = 0;
static std::string label;

#define CHECK(cond, what)                                                   \
    do {                                                                    \
        ++g_checks;                                                         \
        if (!(cond)) {                                                      \
            ++g_failures;                                                   \
            std::cerr << "FAIL [" << label << "] " << what << "\n";         \
        }                                                                   \
    } while (0)

// ---------------------------------------------------------- reference --

using SeqEdge = std::tuple<std::string, std::string, int>;

static SeqEdge canon_seq_edge(const std::string& a, const std::string& b, int off) {
    SeqEdge e1{a, b, off}, e2{revcomp(b), revcomp(a), off};
    return std::min(e1, e2);
}

struct BruteGraph {
    std::map<std::string, uint64_t> vertices;  // canonical seq -> count
    std::map<SeqEdge, uint64_t> edges;
};

static BruteGraph brute_graph(const std::vector<std::string>& seqs, const Params& P) {
    BruteGraph G;
    for (const std::string& raw : seqs) {
        std::string seq = to_upper_acgt(raw);
        std::string prev;
        int prevPos = -1;
        for (int i = 0; i + P.k <= static_cast<int>(seq.size()); ++i) {
            std::string kmer = seq.substr(i, P.k);
            if (kmer.find_first_not_of("ACGT") != std::string::npos) {
                prevPos = -1;  // a non-ACGT base breaks the chain
                continue;
            }
            if (!is_syncmer_naive(kmer, P)) continue;
            std::string rc = revcomp(kmer);
            ++G.vertices[std::min(kmer, rc)];
            if (prevPos >= 0) ++G.edges[canon_seq_edge(prev, kmer, i - prevPos)];
            prev = kmer;
            prevPos = i;
        }
    }
    return G;
}

static BruteGraph as_seq_graph(const Graph& G) {
    BruteGraph B;
    for (size_t v = 1; v <= G.num_vertices(); ++v)
        B.vertices[G.vertex_seq(v)] = G.vertex_count(v);
    for (const auto& [e, c] : G.edges())
        B.edges[canon_seq_edge(G.oriented_seq(e.from), G.oriented_seq(e.to),
                               e.offset)] += c;
    return B;
}

// Reverse complement that keeps non-ACGT characters (as 'N') in place.
static std::string rc_keep_n(const std::string& raw) {
    std::string up = to_upper_acgt(raw), rc(up.size(), 'N');
    for (size_t i = 0; i < up.size(); ++i) {
        int b = base_code(up[up.size() - 1 - i]);
        rc[i] = b < 0 ? 'N' : "TGCA"[b];
    }
    return rc;
}

// ---------------------------------------------------------- generators --

static std::string random_dna(std::mt19937& rng, int n) {
    static const char* B = "ACGT";
    std::uniform_int_distribution<int> d(0, 3);
    std::string s(n, 'A');
    for (auto& c : s) c = B[d(rng)];
    return s;
}

// Low-complexity sequence: short repeat units with occasional mutation, to
// exercise hash ties and repeated syncmers.
static std::string repetitive_dna(std::mt19937& rng, int n) {
    std::uniform_int_distribution<int> ul(1, 6);
    std::string unit = random_dna(rng, ul(rng)), s;
    while (static_cast<int>(s.size()) < n) s += unit;
    s.resize(n);
    std::bernoulli_distribution mut(0.05);
    std::string alt = random_dna(rng, n);
    for (int i = 0; i < n; ++i)
        if (mut(rng)) s[i] = alt[i];
    return s;
}

// Sequences sharing segments (a toy pangenome): copies of a base sequence
// with SNPs, small indels, reverse-complemented copies, N runs, lowercase.
static std::vector<std::string> toy_pangenome(std::mt19937& rng, int n, int copies) {
    std::string base = random_dna(rng, n);
    std::vector<std::string> out;
    std::uniform_real_distribution<double> u(0, 1);
    for (int c = 0; c < copies; ++c) {
        std::string s;
        for (char ch : base) {
            double r = u(rng);
            if (r < 0.01) s += random_dna(rng, 1);          // SNP
            else if (r < 0.013) continue;                    // deletion
            else if (r < 0.016) { s += ch; s += random_dna(rng, 2); }  // insertion
            else if (r < 0.018) s += 'N';                    // ambiguous base
            else s += ch;
        }
        if (c % 3 == 1) s = rc_keep_n(s);                   // other strand
        if (c % 4 == 2)
            for (size_t i = 0; i < s.size(); i += 7) s[i] = static_cast<char>(std::tolower(s[i]));
        out.push_back(s);
    }
    return out;
}

// --------------------------------------------------------------- checks --

static void check_positions(const std::string& seq, const Params& P) {
    auto fast = syncmer_positions(seq, P);
    std::vector<int> naive;
    for (int i = 0; i + P.k <= static_cast<int>(seq.size()); ++i)
        if (is_syncmer_naive(seq.substr(i, P.k), P)) naive.push_back(i);
    CHECK(fast == naive, "sliding-window positions != naive (" << fast.size()
                                                                << " vs " << naive.size() << ")");
    // strand symmetry: syncmer status is a property of the k-mer pair
    bool sym = true;
    for (int i = 0; i + P.k <= static_cast<int>(seq.size()); ++i) {
        std::string km = seq.substr(i, P.k);
        sym &= is_syncmer_naive(km, P) == is_syncmer_naive(revcomp(km), P);
    }
    CHECK(sym, "syncmer test is not strand-symmetric");
}

static void check_graph(const std::vector<std::string>& seqs, const Params& P) {
    Graph G(P);
    for (size_t t = 0; t < seqs.size(); ++t) G.add_sequence("s" + std::to_string(t), seqs[t]);

    // 1. vertex and edge sets, with counts, equal the independent reference
    BruteGraph want = brute_graph(seqs, P), got = as_seq_graph(G);
    CHECK(got.vertices == want.vertices,
          "vertex sets differ: " << got.vertices.size() << " vs " << want.vertices.size());
    CHECK(got.edges == want.edges,
          "edge sets differ: " << got.edges.size() << " vs " << want.edges.size());

    // 2. orientation, window guarantee, lossless walks
    for (size_t t = 0; t < seqs.size(); ++t) {
        const Path& p = G.paths()[t];
        std::string up = to_upper_acgt(seqs[t]);
        for (auto& c : up) if (base_code(c) < 0) c = 'N';
        CHECK(G.reconstruct(p) == up, "path " << t << " does not reconstruct");
        for (const Walk& w : p.walks) {
            std::vector<int> pos;
            size_t at = w.head.size();
            for (size_t i = 0; i < w.ids.size(); ++i) {
                std::string km = up.substr(w.start + at, P.k);
                SignedId id = w.ids[i];
                CHECK(G.oriented_seq(id) == km, "oriented vertex != k-mer in sequence");
                CHECK((id > 0) == (km < revcomp(km)), "sign does not match lexicographic orientation");
                CHECK(G.lookup(km) == id, "lookup disagrees with walk id");
                if (i < w.offsets.size()) {
                    CHECK(w.offsets[i] >= 1 && w.offsets[i] <= P.k - P.s,
                          "offset " << w.offsets[i] << " outside [1, k-s]");
                    at += w.offsets[i];
                }
            }
            if (static_cast<int>(w.length) >= 2 * P.k - P.s - 1) {
                CHECK(!w.ids.empty(), "long run has no syncmer");
                CHECK(static_cast<int>(w.head.size()) < P.k - P.s &&
                          static_cast<int>(w.tail.size()) < P.k - P.s,
                      "head/tail longer than k-s-1");
            }
        }
    }

    // 3. adding every reverse complement leaves V and E unchanged and doubles
    //    every count (vertices and edges are orientation-free)
    Graph G2(P);
    for (const std::string& q : seqs) G2.add_sequence("f", q);
    for (const std::string& q : seqs) G2.add_sequence("r", rc_keep_n(q));
    bool same = G2.num_vertices() == G.num_vertices() && G2.edges().size() == G.edges().size();
    for (size_t v = 1; same && v <= G.num_vertices(); ++v)
        same = G2.vertex_seq(v) == G.vertex_seq(v) && G2.vertex_count(v) == 2 * G.vertex_count(v);
    for (const auto& [e, c] : G.edges()) {
        auto it = G2.edges().find(e);
        same = same && it != G2.edges().end() && it->second == 2 * c;
    }
    CHECK(same, "graph of seqs + revcomps is not the graph of seqs with doubled counts");
}

int main() {
    // --- hand-checked cases ---------------------------------------------------
    {
        label = "homopolymer";
        Params P{5, 2, 0};
        Graph G(P);
        G.add_sequence("a", "AAAAAAA");  // 3 k-mers, all s-mers tie -> all syncmers
        CHECK(G.num_vertices() == 1 && G.vertex_seq(1) == "AAAAA" && G.vertex_count(1) == 3,
              "one vertex AAAAA seen 3 times");
        CHECK(G.edges().size() == 1 && G.edges().begin()->first == (EdgeKey{1, 1, 1}) &&
                  G.edges().begin()->second == 2,
              "one self-loop +1 -> +1, offset 1, count 2");
        CHECK(G.paths()[0].walks[0].ids == (std::vector<SignedId>{1, 1, 1}), "walk 1,1,1");
        Graph H(P);
        H.add_sequence("t", "TTTTTTT");  // reverse strand of the same thing
        CHECK(H.num_vertices() == 1 && H.vertex_seq(1) == "AAAAA" &&
                  H.paths()[0].walks[0].ids == (std::vector<SignedId>{-1, -1, -1}) &&
                  H.edges().begin()->first == (EdgeKey{1, 1, 1}),
              "TTTTTTT walks -1,-1,-1 and stores the same canonical edge");
    }
    {
        label = "canonical_edge";
        CHECK((canonical_edge(3, -2, 4) == EdgeKey{2, -3, 4}), "3->-2 == 2->-3");
        CHECK((canonical_edge(-2, 3, 4) == EdgeKey{-2, 3, 4}), "-2->3 kept (no smaller form)");
        CHECK((canonical_edge(-1, -1, 2) == EdgeKey{1, 1, 2}), "-1->-1 == 1->1");
        CHECK((canonical_edge(5, -5, 1) == EdgeKey{5, -5, 1}), "hairpin is its own reverse");
    }
    {
        label = "hash";
        uint64_t seed = 7;
        bool ok = true;
        for (std::string w : {"ACGTA", "GGGCC", "ATTTT", "ACGT"})
            ok &= smer_hash(w, seed) == smer_hash(revcomp(w), seed);
        CHECK(ok, "s-mer hash is strand-independent");
    }
    {
        label = "edge cases";
        Params P{7, 3, 0};
        Graph G(P);
        G.add_sequence("empty", "");
        G.add_sequence("short", "ACGTAC");
        G.add_sequence("allN", "NNNNNNNNNNNN");
        G.add_sequence("k-exact", "ACGTACG");
        CHECK(G.num_vertices() <= 1 && G.edges().empty(), "no edges from short input");
        CHECK(G.reconstruct(G.paths()[0]) == "" && G.reconstruct(G.paths()[1]) == "ACGTAC" &&
                  G.reconstruct(G.paths()[2]) == "NNNNNNNNNNNN" &&
                  G.reconstruct(G.paths()[3]) == "ACGTACG",
              "short/empty/N-only sequences reconstruct");
        for (auto bad : {Params{6, 3, 0}, Params{7, 7, 0}, Params{7, 0, 0}, Params{65, 32, 0}}) {
            bool threw = false;
            try { Graph X(bad); } catch (const std::exception&) { threw = true; }
            CHECK(threw, "rejects k=" << bad.k << " s=" << bad.s);
        }
    }
    {
        label = "fasta";
        std::istringstream fa(">one desc\nACGT\nACGT\r\n\n>two\nGGGG\n");
        auto r = read_sequences(fa);
        CHECK(r.size() == 2 && r[0].first == "one" && r[0].second == "ACGTACGT" &&
                  r[1].second == "GGGG",
              "multi-line FASTA");
        std::istringstream plain("ACGT\nTTTT\n");
        auto q = read_sequences(plain);
        CHECK(q.size() == 2 && q[1].first == "seq2" && q[1].second == "TTTT",
              "one sequence per line");
    }

    // --- randomised ------------------------------------------------------------
    std::mt19937 rng(20261212);
    std::vector<Params> params = {{5, 2, 0}, {7, 3, 1}, {9, 4, 0}, {11, 2, 3},
                                  {15, 5, 0}, {21, 8, 9}, {31, 8, 0}, {63, 8, 0}};
    int cases = 0;
    for (const Params& P : params) {
        label = "k=" + std::to_string(P.k) + ",s=" + std::to_string(P.s);
        for (int rep = 0; rep < 12; ++rep) {
            std::uniform_int_distribution<int> nd(0, 6 * P.k);
            check_positions(random_dna(rng, nd(rng)), P);
            check_positions(repetitive_dna(rng, nd(rng)), P);
            ++cases;
        }
        for (int rep = 0; rep < 8; ++rep) {
            std::uniform_int_distribution<int> nd(P.k, 400);
            check_graph(toy_pangenome(rng, nd(rng), 5), P);
            check_graph({random_dna(rng, nd(rng)), repetitive_dna(rng, nd(rng))}, P);
            ++cases;
        }
    }

    std::cout << "syncmer tests: " << g_checks << " checks over " << cases
              << " randomised cases, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
