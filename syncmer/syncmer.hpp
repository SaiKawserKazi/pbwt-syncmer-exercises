// Static syncmer graph, after Section 3.2 of
// R. Durbin (2026), "A run-length-compressed skiplist data structure for
// dynamic GBWTs ...", bioRxiv 10.64898/2026.03.26.714584.
//
// Vertices are closed syncmers (Edgar 2021): k-mers one of whose two terminal
// s-mers has hash <= every s-mer in the k-mer. A vertex stands for a syncmer
// and its reverse complement; the positive index means the orientation that
// is lexicographically smaller, the negative index the other one. Edges join
// consecutive syncmers along each input sequence and carry the offset between
// their start positions and the number of times they were seen.
#pragma once

#include <cstdint>
#include <istream>
#include <map>
#include <ostream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace syng {

struct Params {
    int k = 63;          // syncmer length, must be odd
    int s = 8;           // s-mer length, 1 <= s < k, s <= 31
    uint64_t seed = 0;   // perturbs the s-mer hash
    void validate() const;  // throws std::invalid_argument
};

// --- sequence utilities ---------------------------------------------------
int base_code(char c);                      // A,C,G,T -> 0..3 (any case), else -1
std::string revcomp(const std::string& s);  // input must be ACGT
std::string to_upper_acgt(const std::string& s);

// --- hashing and the syncmer test -------------------------------------------
// 64-bit mix (splitmix64 finaliser), a bijection on 64-bit integers.
uint64_t mix64(uint64_t x);
// Hash of an s-mer given its 2-bit forward and reverse-complement codes:
// mix of the smaller code. Strand-independent: h(w) == h(revcomp(w)).
uint64_t smer_hash(uint64_t fwd, uint64_t rc, uint64_t seed);
// Hash of an s-mer string (ACGT only). Reference path, used by the naive test.
uint64_t smer_hash(const std::string& smer, uint64_t seed);

// Closed-syncmer test on one k-mer by direct enumeration of its s-mers.
bool is_syncmer_naive(const std::string& kmer, const Params& P);

// Start positions of all syncmers in an ACGT-only string, in increasing
// order. O(n): rolling 2-bit codes plus a sliding-window minimum.
std::vector<int> syncmer_positions(const std::string& acgt, const Params& P);

// --- graph ------------------------------------------------------------------
using SignedId = int64_t;  // +v or -v, v >= 1

// An edge (from -> to, offset) read along a sequence is the same edge as
// (-to -> -from, offset) read along the reverse complement. EdgeKey holds the
// canonical one of the two (see canonical_edge).
struct EdgeKey {
    SignedId from, to;
    int offset;
    bool operator<(const EdgeKey& o) const;
    bool operator==(const EdgeKey& o) const;
};
EdgeKey canonical_edge(SignedId from, SignedId to, int offset);

// One maximal ACGT run of an input sequence as a walk in the graph, plus
// what is needed to rebuild the run exactly: the bases before the first
// syncmer and after the last one. By the window guarantee of closed syncmers
// consecutive offsets are <= k - s, and head/tail are < k - s once the run is
// at least 2k - s - 1 long (checked in the tests).
struct Walk {
    size_t start = 0;            // run start within the original sequence
    size_t length = 0;           // run length
    std::vector<SignedId> ids;   // oriented syncmers along the run
    std::vector<int> offsets;    // offsets[t]: start(ids[t+1]) - start(ids[t])
    std::string head, tail;      // bases before first / after last syncmer
                                 // (whole run if it has no syncmer)
};

struct Path {
    std::string name;
    size_t length = 0;        // original sequence length
    std::vector<Walk> walks;  // runs separated by non-ACGT characters
};

class Graph {
public:
    explicit Graph(const Params& P);

    // Adds one sequence: splits it at non-ACGT characters, finds syncmers in
    // each run, adds new vertices, increments vertex and edge counts.
    void add_sequence(const std::string& name, const std::string& seq);

    const Params& params() const { return P_; }
    size_t num_vertices() const { return vseq_.size(); }
    // v >= 1. Canonical (lexicographically smaller) orientation.
    const std::string& vertex_seq(int64_t v) const { return vseq_[v - 1]; }
    uint64_t vertex_count(int64_t v) const { return vcount_[v - 1]; }
    // Sequence of an oriented vertex: as stored for +v, reverse complement for -v.
    std::string oriented_seq(SignedId id) const;
    // 0 if the k-mer is not a vertex, else the signed id of this orientation.
    SignedId lookup(const std::string& kmer) const;

    const std::map<EdgeKey, uint64_t>& edges() const { return edges_; }
    const std::vector<Path>& paths() const { return paths_; }

    // Rebuild a run / whole path from the graph alone (non-ACGT characters
    // become 'N'). Used to check that the walk representation is lossless.
    std::string reconstruct(const Walk& w) const;
    std::string reconstruct(const Path& p) const;

    // Output.
    void write_gfa(std::ostream& out, bool with_paths = true) const;
    void write_vertices_tsv(std::ostream& out) const;
    void write_edges_tsv(std::ostream& out) const;

private:
    Params P_;
    std::vector<std::string> vseq_;
    std::vector<uint64_t> vcount_;
    std::unordered_map<std::string, int64_t> index_;  // canonical seq -> v
    std::map<EdgeKey, uint64_t> edges_;
    std::vector<Path> paths_;

    SignedId intern(const std::string& kmer);  // add or find; counts
};

// FASTA reader (multi-line records). If the input has no '>' header, every
// non-empty line is a separate sequence named seq1, seq2, ...
std::vector<std::pair<std::string, std::string>> read_sequences(std::istream& in);

}  // namespace syng
