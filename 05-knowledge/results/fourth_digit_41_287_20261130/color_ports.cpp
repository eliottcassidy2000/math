// Read outgoing tournament row masks, one board per line on standard input.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

using namespace std;
using Rows = vector<int>;
struct Profile {
    int height;
    Rows weights;
    vector<Rows> correction;
};

Profile measure(const Rows& out) {
    int n = out.size(), full = (1 << n) - 1;
    vector<Rows> paths(full + 1, Rows(n));
    Rows heights(full + 1);
    heights[0] = 1;
    for (int mask = 1; mask <= full; ++mask) {
        for (int i = 0; i < n; ++i) {
            int bit = 1 << i, rest = mask ^ bit;
            if (!(mask & bit)) continue;
            int count = rest == 0;
            for (int m = rest & out[i]; m; m &= m-1)
                count += paths[rest][__builtin_ctz(m)];
            paths[mask][i] = count;
            heights[mask] += count;
        }
    }
    Profile p{heights[full], Rows(n), vector<Rows>(n, Rows(n))};
    for (int root = 0; root < n; ++root) {
        for (auto& row : paths) fill(row.begin(), row.end(), 0);
        paths[1 << root][root] = 1;
        for (int m = (1 << root); m <= full; ++m) {
            if (!(m & (1 << root))) continue;
            for (int v = 0; v < n; ++v) {
                int count = paths[m][v];
                if (!count) continue;
                int weighted = count * heights[full ^ m];
                p.weights[root] += weighted;
                if (!__builtin_parity((unsigned)m)) {
                    p.correction[root][v] += weighted;
                    p.correction[v][root] += weighted;
                }
                for (int rem = out[v] & (full ^ m); rem; rem &= rem-1) {
                    int next = __builtin_ctz(rem);
                    paths[m | (1 << next)][next] += count;
                }
            }
        }
    }
    return p;
}

bool dyadic(int x, int base) {
    return x % base == 0 && !((x/base) & (x/base-1));
}

bool colorable(const Rows& adj, int v, vector<int>& classes) {
    if (v == int(adj.size())) return true;
    for (int& mask : classes) {
        if (mask & adj[v]) continue;
        mask |= 1 << v;
        bool ok = colorable(adj,v+1,classes);
        mask ^= 1 << v;
        if (ok) return true;
        if (!mask) break;
    }
    return false;
}

int chromatic(const Rows& adj) {
    for (int k = 1; k <= int(adj.size()); ++k) {
        Rows classes(k);
        if (colorable(adj,0,classes)) return k;
    }
    throw logic_error("coloring failed");
}

struct Edge {
    int i,j,b,s;
};

void print(const Rows& row) {
    for (int x : row) cout << ' ' << x;
}

int main(int argc, char** argv) {
    bool show = argc > 1;
    string line;
    long long boards = 0;
    map<int,int> mixed;
    map<pair<int,int>,int> hist, witness_seen;
    map<tuple<int,int,int>,int> swaps, pairs;
    map<pair<int,int>,int> digits;
    while (getline(cin,line)) {
        istringstream input(line);
        Rows out;
        for (int x; input >> x;) out.push_back(x);
        if (argc == 3) {
            int order = stoi(argv[2]), k = 0;
            if (int(line.size()) != order*(order-1)/2) throw runtime_error("bad upper triangle");
            out.assign(order,0);
            for (int i=0;i<order;++i) for (int j=i+1;j<order;++j)
                if (line[k++] == '1') out[i] |= 1<<j; else out[j] |= 1<<i;
        }
        int n = out.size();
        if (!n) continue;
        ++boards;
        Profile p = measure(out);
        vector<Rows> graphs(5,Rows(n));
        vector<Edge> ports;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            int slope = p.weights[i]+p.weights[j];
            int b = p.height-2*p.correction[i][j];
            bool lower = dyadic(slope,34), upper = dyadic(slope,238);
            bool hit = (lower && b>=41 && b<=55) ||
                       (upper && b%7==0 && b>=287 && b<=385);
            bool chosen[] = {lower, upper, lower || upper,
                             (lower || upper) && p.weights[i]!=p.weights[j], hit};
            for (int t = 0; t < 5; ++t) if (chosen[t]) {
                graphs[t][i] |= 1 << j; graphs[t][j] |= 1 << i;
            }
            if (hit) ports.push_back({i,j,b,slope});
        }
        int seen[2]{};
        for (const auto& e : ports) {
            int family = e.b > 55;
            int normalized = family ? e.b/7 : e.b;
            seen[family] |= 1 << ((normalized-41)/2);
        }
        for (int f=0; f<2; ++f) {
            int k = __builtin_popcount((unsigned)seen[f]);
            ++digits[{f,k}];
            if (show && k >= 2) {
                cout << "two or more offsets, family " << f << " bitmask " << seen[f]
                     << " core"; print(out); cout << endl;
            }
            int with_single = seen[f];
            int scale = f ? 7 : 1;
            if (p.height % scale == 0 && 41 <= p.height/scale && p.height/scale <= 55) {
                for (int w : p.weights) if (dyadic(w,34*scale))
                    with_single |= 1 << ((p.height/scale-41)/2);
            }
            for (int d=0; d<8; d+=2)
                if (((with_single >> d) & 3)==3) ++mixed[scale*(41+2*d)];
        }
        for (int t = 0; t < 5; ++t) {
            int k = chromatic(graphs[t]);
            ++hist[{t,k}];
            if (show && witness_seen[{t,k}]++ == 0 && k>=3) {
                cout << "chi " << t << ' ' << k << " rows"; print(out);
                cout << " weights"; print(p.weights); cout << ' ' << endl;
            }
        }
        // A swap keeps one mark in place and replaces the other. Disjoint pairs
        // are tracked too, to distinguish availability somewhere from reuse.
        for (auto a : ports) for (auto b : ports) {
            int factor = a.b > 55 ? 7 : 1;
            if (a.b % factor || a.b/factor%4 != 1 || b.b != a.b+2*factor) continue;
            int shared = a.i==b.i || a.i==b.j || a.j==b.i || a.j==b.j;
            ++pairs[{a.b, shared, a.s==b.s}];
            if (a.s != b.s || !shared) continue;
            if (++swaps[{a.b,a.s,n}]==1 && show) {
                cout << "swap from " << a.b << " slope " << a.s
                     << " ports " << a.i << ',' << a.j << " to "
                     << b.i << ',' << b.j << " rows"; print(out); cout << endl;
            }
        }
    }
    cout << "boards " << boards << endl;
    for (auto [key,count] : hist)
        cout << "color " << key.first << ' ' << key.second << ' ' << count << endl;
    for (auto [key,count] : digits) cout << "distinct " << key.first << ' ' << key.second << ' ' << count << endl;
    for (auto [b,count] : mixed) cout << "one or two marks siblings " << b << ' ' << count << endl;
    for (auto [key,count] : pairs) {
        auto [b,shared,equal] = key;
        cout << "pairs " << b << ' ' << shared << ' ' << equal << ' ' << count << endl;
    }
}
