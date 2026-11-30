// Filter all nine-site gain-two edges for a common dyadic slope under one transitive substitution.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using Rows = std::array<int, 10>;

int path_count(const Rows& rows) {
    std::array<std::array<int,10>,1024> paths{};
    for (int i=0; i<10; ++i) paths[1<<i][i]=1;
    for (int mask=1; mask<1024; ++mask) {
        for (int i=0; i<10; ++i) if (paths[mask][i]) {
            for (int more=rows[i]&~mask; more; more &= more-1) {
                const int bit=more&-more;
                paths[mask|bit][__builtin_ctz(static_cast<unsigned>(bit))] += paths[mask][i];
            }
        }
    }
    int count=0;
    for (int h : paths[1023]) count += h;
    return count;
}

int slope(const Rows& rows, int port, int h) {
    int first_out=-1, first_in=-1;
    bool common_out=true, common_in=true;
    for (int a=0; a<9; ++a) if ((rows[port]>>a)&1) {
        for (int b=0; b<9; ++b) if (((rows[a]>>b)&1) && ((rows[b]>>port)&1)) {
            if (first_out<0) {
                first_out=a;
                first_in=b;
            }
            common_out &= a==first_out;
            common_in &= b==first_in;
        }
    }
    if (first_out<0 || (!common_out && !common_in)) return 0;
    Rows doubled=rows;
    doubled[9]=rows[port];
    for (int i=0; i<9; ++i) if (i==port || (rows[i] & (1<<port))) doubled[i] |= 1<<9;
    const int difference=path_count(doubled)-h;
    assert(difference>0 && difference%2==0);
    return difference/2;
}

int main() {
    std::string line;
    int edges=0, matches=0, best=std::numeric_limits<int>::max();
    std::string best_line;
    int best_port=-1, best_slope=-1;
    while (std::getline(std::cin,line)) {
        if (line.compare(0,2,"U ")!=0) continue;
        std::istringstream input(line);
        char type; int n,h,index; std::string word;
        input >> type >> n >> h >> word >> index;
        if (!input || n!=9 || word.size()!=36 || index<0 || index>=36) return 2;
        Rows rows{};
        int slot=0, a=-1, b=-1;
        for (int i=0; i<9; ++i) for (int j=i+1; j<9; ++j,++slot) {
            if (word[slot]=='1') rows[i] |= 1<<j;
            else rows[j] |= 1<<i;
            if (slot==index) { a=i; b=j; }
        }
        Rows flipped=rows;
        flipped[a] ^= 1<<b;
        flipped[b] ^= 1<<a;
        ++edges;
        for (int v=0; v<9; ++v) if (v!=a && v!=b) {
            const int c=slope(rows,v,h);
            if (!c || (c&(c-1)) || slope(flipped,v,h+2)!=c) continue;
            ++matches;
            const int offset=h-2*c;
            if (offset<best) {
                best=offset; best_line=line; best_port=v; best_slope=c;
            }
        }
    }
    std::cout << "edges " << edges << " rooted dyadic unit pairs " << matches << "\n";
    if (matches) std::cout << "minimum lower offset " << best << ", slope " << best_slope
                          << ", port " << best_port << ", lower seed " << best_line << "\n";
    return edges==23661 ? 0 : 1;
}
