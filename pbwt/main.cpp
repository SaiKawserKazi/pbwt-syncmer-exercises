// pbwt -- command-line driver for Algorithms 1-4.
//
//   pbwt [options] panel.txt
//     -L <int>     minimum match length for Algorithm 3 (default 10)
//     --arrays     print a_k and d_k for every k (Algorithms 1 and 2)
//     --long       report matches of length >= L (Algorithm 3)
//     --setmax     report set-maximal matches (Algorithm 4)
//   With none of --arrays/--long/--setmax, all three are printed.
//
// Everything is produced in a single sweep k = 0..N holding O(M) state.
#include <cstdlib>
#include <iostream>
#include <string>

#include "pbwt.hpp"

static void usage() {
    std::cerr << "usage: pbwt [-L len] [--arrays] [--long] [--setmax] panel.txt\n";
}

int main(int argc, char** argv) {
    int L = 10;
    bool arrays = false, longm = false, setmax = false;
    std::string path;
    for (int t = 1; t < argc; ++t) {
        std::string arg = argv[t];
        if (arg == "-L" && t + 1 < argc) L = std::atoi(argv[++t]);
        else if (arg == "--arrays") arrays = true;
        else if (arg == "--long") longm = true;
        else if (arg == "--setmax") setmax = true;
        else if (arg == "-h" || arg == "--help") { usage(); return 0; }
        else if (!arg.empty() && arg[0] == '-') { usage(); return 2; }
        else path = arg;
    }
    if (path.empty()) { usage(); return 2; }
    if (!arrays && !longm && !setmax) arrays = longm = setmax = true;
    if (L < 1) { std::cerr << "error: -L must be >= 1\n"; return 2; }

    pbwt::Panel X;
    try {
        X = pbwt::read_panel_file(path);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    std::cout << "# M=" << X.M << " N=" << X.N << "\n";
    if (longm) std::cout << "# long matches: L=" << L << ", columns i j end\n";
    if (setmax) std::cout << "# set-maximal: columns i j start end (directed, i's view)\n";

    long nLong = 0, nSet = 0;
    auto printLong = [&](const pbwt::Match& m) {
        ++nLong;
        std::cout << "LONG\t" << m.i << "\t" << m.j << "\t" << m.end << "\n";
    };
    auto printSet = [&](const pbwt::Match& m) {
        ++nSet;
        std::cout << "SETMAX\t" << m.i << "\t" << m.j << "\t" << m.start << "\t"
                  << m.end << "\n";
    };

    pbwt::sweep(X, [&](int k, const std::vector<int>& a, std::vector<int>& d) {
        if (arrays) {
            std::cout << "a_" << k << "\t";
            for (int i = 0; i < X.M; ++i) std::cout << (i ? " " : "") << a[i];
            std::cout << "\nd_" << k << "\t";
            for (int i = 0; i < X.M; ++i) std::cout << (i ? " " : "") << d[i];
            std::cout << "\n";
        }
        if (longm) {
            if (k < X.N) pbwt::report_long_matches(X, k, L, a, d, printLong);
            else pbwt::report_long_matches_at_end(X, L, a, d, printLong);
        }
        if (setmax) pbwt::report_set_maximal_matches(X, k, a, d, printSet);
    });

    if (longm) std::cout << "# " << nLong << " long matches\n";
    if (setmax) std::cout << "# " << nSet << " set-maximal matches\n";
    return 0;
}
