// syncmer_graph -- build a static closed-syncmer graph from DNA sequences.
//
//   syncmer_graph [options] input.fa [more.fa ...]
//     -k <int>        syncmer length, odd (default 63)
//     -s <int>        s-mer length (default 8)
//     --seed <int>    hash seed (default 0)
//     -o <file.gfa>   write GFA here (default: stdout)
//     --tsv <prefix>  also write <prefix>.vertices.tsv and <prefix>.edges.tsv
//     --no-paths      omit GFA P lines
//   Input: FASTA (multi-line ok) or plain text with one sequence per line.
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "syncmer.hpp"

static void usage() {
    std::cerr << "usage: syncmer_graph [-k 63] [-s 8] [--seed 0] [-o out.gfa] "
                 "[--tsv prefix] [--no-paths] input.fa [...]\n";
}

int main(int argc, char** argv) {
    syng::Params P;
    std::string gfaPath, tsvPrefix;
    bool paths = true;
    std::vector<std::string> inputs;
    for (int t = 1; t < argc; ++t) {
        std::string a = argv[t];
        auto need = [&]() -> const char* {
            if (t + 1 >= argc) { usage(); std::exit(2); }
            return argv[++t];
        };
        if (a == "-k") P.k = std::atoi(need());
        else if (a == "-s") P.s = std::atoi(need());
        else if (a == "--seed") P.seed = std::strtoull(need(), nullptr, 10);
        else if (a == "-o") gfaPath = need();
        else if (a == "--tsv") tsvPrefix = need();
        else if (a == "--no-paths") paths = false;
        else if (a == "-h" || a == "--help") { usage(); return 0; }
        else if (!a.empty() && a[0] == '-') { usage(); return 2; }
        else inputs.push_back(a);
    }
    if (inputs.empty()) { usage(); return 2; }

    try {
        syng::Graph G(P);
        size_t nSeq = 0, nBases = 0;
        for (const std::string& path : inputs) {
            std::ifstream in(path);
            if (!in) throw std::runtime_error("cannot open " + path);
            for (auto& [name, seq] : syng::read_sequences(in)) {
                G.add_sequence(name, seq);
                ++nSeq;
                nBases += seq.size();
            }
        }
        if (gfaPath.empty()) {
            G.write_gfa(std::cout, paths);
        } else {
            std::ofstream out(gfaPath);
            if (!out) throw std::runtime_error("cannot write " + gfaPath);
            G.write_gfa(out, paths);
        }
        if (!tsvPrefix.empty()) {
            std::ofstream v(tsvPrefix + ".vertices.tsv"), e(tsvPrefix + ".edges.tsv");
            if (!v || !e) throw std::runtime_error("cannot write " + tsvPrefix + ".*.tsv");
            G.write_vertices_tsv(v);
            G.write_edges_tsv(e);
        }
        uint64_t occ = 0;
        for (size_t v = 1; v <= G.num_vertices(); ++v) occ += G.vertex_count(v);
        std::cerr << "k=" << P.k << " s=" << P.s << ": " << nSeq << " sequences, "
                  << nBases << " bp, " << occ << " syncmer occurrences, "
                  << G.num_vertices() << " vertices, " << G.edges().size()
                  << " edges\n";
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
