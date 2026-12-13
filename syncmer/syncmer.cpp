#include "syncmer.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <deque>
#include <stdexcept>

namespace syng {

void Params::validate() const {
    if (k < 3 || k % 2 == 0)
        throw std::invalid_argument("k must be odd and >= 3");
    if (s < 1 || s >= k) throw std::invalid_argument("s must satisfy 1 <= s < k");
    if (s > 31) throw std::invalid_argument("s must be <= 31 (2-bit packing)");
}

// ------------------------------------------------------------ sequences --

int base_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

std::string revcomp(const std::string& s) {
    static const char comp[4] = {'T', 'G', 'C', 'A'};
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        int c = base_code(s[s.size() - 1 - i]);
        if (c < 0) throw std::invalid_argument("revcomp: non-ACGT character");
        r[i] = comp[c];
    }
    return r;
}

std::string to_upper_acgt(const std::string& s) {
    std::string r(s);
    for (auto& c : r) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return r;
}

// -------------------------------------------------------------- hashing --

uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

uint64_t smer_hash(uint64_t fwd, uint64_t rc, uint64_t seed) {
    return mix64(std::min(fwd, rc) ^ seed);
}

uint64_t smer_hash(const std::string& smer, uint64_t seed) {
    uint64_t fwd = 0, rc = 0;
    for (char c : smer) fwd = (fwd << 2) | static_cast<uint64_t>(base_code(c));
    for (size_t i = smer.size(); i-- > 0;)
        rc = (rc << 2) | static_cast<uint64_t>(3 - base_code(smer[i]));
    return smer_hash(fwd, rc, seed);
}

bool is_syncmer_naive(const std::string& kmer, const Params& P) {
    const int w = P.k - P.s + 1;  // number of s-mers in a k-mer
    std::vector<uint64_t> h(w);
    for (int j = 0; j < w; ++j) h[j] = smer_hash(kmer.substr(j, P.s), P.seed);
    uint64_t mn = *std::min_element(h.begin(), h.end());
    return h.front() == mn || h.back() == mn;
}

std::vector<int> syncmer_positions(const std::string& seq, const Params& P) {
    std::vector<int> pos;
    const int n = static_cast<int>(seq.size());
    if (n < P.k) return pos;
    const int s = P.s, w = P.k - P.s + 1, ns = n - s + 1;
    const uint64_t mask = (uint64_t(1) << (2 * s)) - 1;
    const int rcShift = 2 * (s - 1);

    // hash of every s-mer, by rolling 2-bit codes on both strands
    std::vector<uint64_t> h(ns);
    uint64_t fwd = 0, rc = 0;
    for (int j = 0; j < n; ++j) {
        uint64_t c = static_cast<uint64_t>(base_code(seq[j]));
        fwd = ((fwd << 2) | c) & mask;
        rc = (rc >> 2) | ((3 - c) << rcShift);
        if (j >= s - 1) h[j - s + 1] = smer_hash(fwd, rc, P.seed);
    }

    // sliding minimum over windows of w s-mers; window i = s-mers [i, i+w)
    std::deque<int> dq;  // indices with strictly increasing hash
    for (int j = 0; j < ns; ++j) {
        while (!dq.empty() && h[dq.back()] >= h[j]) dq.pop_back();
        dq.push_back(j);
        if (dq.front() <= j - w) dq.pop_front();
        if (j >= w - 1) {
            int i = j - w + 1;
            uint64_t mn = h[dq.front()];
            if (h[i] == mn || h[j] == mn) pos.push_back(i);
        }
    }
    return pos;
}

// ---------------------------------------------------------------- edges --

bool EdgeKey::operator<(const EdgeKey& o) const {
    return std::tie(from, to, offset) < std::tie(o.from, o.to, o.offset);
}
bool EdgeKey::operator==(const EdgeKey& o) const {
    return from == o.from && to == o.to && offset == o.offset;
}

// Of the two equivalent readings, keep the one ordered first by
// (|from|, from < 0, |to|, to < 0): smaller vertex first, forward preferred.
EdgeKey canonical_edge(SignedId from, SignedId to, int offset) {
    auto key = [](SignedId f, SignedId t) {
        return std::make_tuple(std::llabs(f), f < 0, std::llabs(t), t < 0);
    };
    if (key(-to, -from) < key(from, to)) return EdgeKey{-to, -from, offset};
    return EdgeKey{from, to, offset};
}

// ---------------------------------------------------------------- graph --

Graph::Graph(const Params& P) : P_(P) { P_.validate(); }

SignedId Graph::intern(const std::string& kmer) {
    std::string rc = revcomp(kmer);
    // k is odd, so a k-mer can never equal its reverse complement (the middle
    // base would have to be its own complement): the comparison is strict.
    bool fwd = kmer < rc;
    const std::string& canon = fwd ? kmer : rc;
    auto it = index_.find(canon);
    int64_t v;
    if (it == index_.end()) {
        vseq_.push_back(canon);
        vcount_.push_back(0);
        v = static_cast<int64_t>(vseq_.size());
        index_.emplace(canon, v);
    } else {
        v = it->second;
    }
    ++vcount_[v - 1];
    return fwd ? v : -v;
}

SignedId Graph::lookup(const std::string& kmer) const {
    std::string rc = revcomp(kmer);
    bool fwd = kmer < rc;
    auto it = index_.find(fwd ? kmer : rc);
    if (it == index_.end()) return 0;
    return fwd ? it->second : -it->second;
}

std::string Graph::oriented_seq(SignedId id) const {
    const std::string& s = vseq_[std::llabs(id) - 1];
    return id > 0 ? s : revcomp(s);
}

void Graph::add_sequence(const std::string& name, const std::string& raw) {
    const std::string seq = to_upper_acgt(raw);
    Path path;
    path.name = name;
    path.length = seq.size();
    size_t i = 0;
    while (i < seq.size()) {
        if (base_code(seq[i]) < 0) { ++i; continue; }
        size_t j = i;
        while (j < seq.size() && base_code(seq[j]) >= 0) ++j;
        const std::string run = seq.substr(i, j - i);

        Walk w;
        w.start = i;
        w.length = run.size();
        std::vector<int> pos = syncmer_positions(run, P_);
        if (pos.empty()) {
            w.head = run;
        } else {
            w.head = run.substr(0, pos.front());
            for (size_t t = 0; t < pos.size(); ++t) {
                SignedId id = intern(run.substr(pos[t], P_.k));
                if (t > 0) {
                    int off = pos[t] - pos[t - 1];
                    w.offsets.push_back(off);
                    ++edges_[canonical_edge(w.ids.back(), id, off)];
                }
                w.ids.push_back(id);
            }
            w.tail = run.substr(pos.back() + P_.k);
        }
        path.walks.push_back(std::move(w));
        i = j;
    }
    paths_.push_back(std::move(path));
}

std::string Graph::reconstruct(const Walk& w) const {
    if (w.ids.empty()) return w.head;
    std::string out = w.head + oriented_seq(w.ids[0]);
    for (size_t t = 0; t < w.offsets.size(); ++t) {
        int off = w.offsets[t];
        if (off > P_.k)
            throw std::logic_error("offset > k: gap not covered by syncmers");
        out += oriented_seq(w.ids[t + 1]).substr(P_.k - off);
    }
    return out + w.tail;
}

std::string Graph::reconstruct(const Path& p) const {
    std::string out(p.length, 'N');
    for (const Walk& w : p.walks) {
        std::string r = reconstruct(w);
        out.replace(w.start, r.size(), r);
    }
    return out;
}

// --------------------------------------------------------------- output --

static char orient(SignedId id) { return id > 0 ? '+' : '-'; }

void Graph::write_gfa(std::ostream& out, bool with_paths) const {
    out << "H\tVN:Z:1.0\n";
    out << "# closed-syncmer graph k=" << P_.k << " s=" << P_.s
        << " seed=" << P_.seed << "; KC = syncmer count, OF = offset between "
        << "syncmer starts, EC = edge count\n";
    for (size_t v = 1; v <= vseq_.size(); ++v)
        out << "S\t" << v << '\t' << vseq_[v - 1] << "\tLN:i:" << P_.k
            << "\tKC:i:" << vcount_[v - 1] << '\n';
    for (const auto& [e, count] : edges_)
        out << "L\t" << std::llabs(e.from) << '\t' << orient(e.from) << '\t'
            << std::llabs(e.to) << '\t' << orient(e.to) << '\t'
            << (P_.k - e.offset) << "M\tOF:i:" << e.offset << "\tEC:i:" << count
            << '\n';
    if (!with_paths) return;
    for (const Path& p : paths_) {
        int nonEmpty = 0;
        for (const Walk& w : p.walks) nonEmpty += !w.ids.empty();
        for (const Walk& w : p.walks) {
            if (w.ids.empty()) continue;
            out << "P\t" << p.name;
            if (nonEmpty > 1) out << ":" << w.start << "-" << (w.start + w.length);
            out << '\t';
            for (size_t t = 0; t < w.ids.size(); ++t)
                out << (t ? "," : "") << std::llabs(w.ids[t]) << orient(w.ids[t]);
            out << '\t';
            if (w.offsets.empty()) out << '*';
            for (size_t t = 0; t < w.offsets.size(); ++t)
                out << (t ? "," : "") << (P_.k - w.offsets[t]) << 'M';
            out << '\n';
        }
    }
}

void Graph::write_vertices_tsv(std::ostream& out) const {
    out << "id\tsequence\tcount\n";
    for (size_t v = 1; v <= vseq_.size(); ++v)
        out << v << '\t' << vseq_[v - 1] << '\t' << vcount_[v - 1] << '\n';
}

void Graph::write_edges_tsv(std::ostream& out) const {
    out << "from\tto\toffset\tcount\n";
    for (const auto& [e, count] : edges_)
        out << e.from << '\t' << e.to << '\t' << e.offset << '\t' << count << '\n';
}

// ---------------------------------------------------------------- input --

std::vector<std::pair<std::string, std::string>> read_sequences(std::istream& in) {
    std::vector<std::pair<std::string, std::string>> recs;
    std::string line;
    bool fasta = false, sawAny = false;
    while (std::getline(in, line)) {
        while (!line.empty() && (line.back() == '\r' || std::isspace(
                                     static_cast<unsigned char>(line.back()))))
            line.pop_back();
        if (line.empty()) continue;
        if (!sawAny) { fasta = line[0] == '>'; sawAny = true; }
        if (fasta) {
            if (line[0] == '>') {
                std::string name = line.substr(1);
                size_t sp = name.find_first_of(" \t");
                if (sp != std::string::npos) name.resize(sp);
                recs.emplace_back(name, "");
            } else {
                recs.back().second += line;
            }
        } else {
            recs.emplace_back("seq" + std::to_string(recs.size() + 1), line);
        }
    }
    return recs;
}

}  // namespace syng
