#pragma once

#include <algorithm>
#include <numeric>
#include <vector>

using Table = std::vector<int>;
inline int first(int bits) { return __builtin_ctz(static_cast<unsigned>(bits)); }

inline Table contact_heights_from_rows(const Table& out) {
    int n=out.size(), full=(1<<n)-1;
    Table in(n);
    for (int i=0; i<n; ++i) in[i]=full ^ out[i] ^ (1<<i);
    std::vector<Table> end(1<<n,Table(n)), start=end;
    for (int i = 0; i < n; ++i) end[1<<i][i]=start[1<<i][i]=1;
    for (int s = 1; s <= full; ++s) if (s&(s-1)) {
        for (int v=s; v; v&=v-1) {
            int i=first(v), rest=s^(1<<i);
            for (int w=in[i]&rest; w; w&=w-1) end[s][i]+=end[rest][first(w)];
            for (int w=out[i]&rest; w; w&=w-1) start[s][i]+=start[rest][first(w)];
        }
    }
    // Deleting the added vertex from a directed path leaves an ordered pair
    // of disjoint paths. Its contact factor is x_i(1-x_j) for two nonempty
    // pieces, with i the last left vertex and j the first right vertex.
    Table h(1<<n), linear(n);
    std::vector<Table> mixed(n,Table(n));
    h[0] = std::accumulate(start[full].begin(),start[full].end(),0);
    for (int i = 0; i < n; ++i) linear[i]=end[full][i]-start[full][i];
    for (int s=1; s<full; ++s) {
        int rest=full^s;
        for (int v=s; v; v&=v-1) for (int w=rest; w; w&=w-1) {
            int i=first(v), j=first(w), z=end[s][i]*start[rest][j];
            linear[i]+=z;
            mixed[i][j]-=z;
            mixed[j][i]-=z;
        }
    }
    for (int x=1; x<=full; ++x) {
        int i=first(x), rest=x&(x-1);
        h[x]=h[rest]+linear[i];
        for (int w=rest; w; w&=w-1) h[x]+=mixed[i][first(w)];
    }
    return h;
}

