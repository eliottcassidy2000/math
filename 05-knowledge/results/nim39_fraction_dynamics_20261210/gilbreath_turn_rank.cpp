// c++ -O3 -std=c++17 gilbreath_turn_rank.cpp -o /tmp/turn_rank && /tmp/turn_rank 16384
// Interior panel on ranks B+1,...,B+(B+9)B of the odd primes, p[0]=3.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U = std::uint64_t;
using Row = std::vector<U>;

int rank_binary(std::vector<Row>& rows) {
    int rank = 0;
    for (std::size_t c=0; c<rows[0].size()*64; ++c) {
        const U bit = U(1) << (c%64);
        const std::size_t first = c/64;
        std::size_t pivot = rank;
        while (pivot < rows.size() && !(rows[pivot][first] & bit)) ++pivot;
        if (pivot==rows.size()) continue;
        std::swap(rows[rank],rows[pivot]);
        const auto& scan = rows[rank++];
        for (std::size_t i=rank; i<rows.size(); ++i)
            if (rows[i][first] & bit)
                for (std::size_t j=first; j<scan.size(); ++j) rows[i][j]^=scan[j];
    }
    return rank;
}

struct Panel {
    int B;
    std::size_t end;
    std::vector<Row> mat;
    explicit Panel(int width): B(width), end(B+(B+9)*B), mat(B+9,Row((B+63)/64)) {}
    void feed(std::size_t i, U p) {
        if (i<=std::size_t(B)) return;
        std::size_t j=i-B-1, y=j%B;
        if ((p&3)==3) mat[j/B][y/64]|=U(1)<<(y%64);
        if (i!=end) return;
        for (int x=0; x<B+8; ++x)
            for (std::size_t w=0; w<mat[x].size(); ++w) mat[x][w]^=mat[x+1][w];
        mat.pop_back();
        int rank=rank_binary(mat);
        std::cout<<B<<" "<<end<<" "<<p<<" "<<rank<<" "<<(rank+1)/2<<std::endl;
    }
};

int main(int argc,char** argv) {
    int limit = argc==2 ? std::stoi(argv[1]) : 1024;
    if (limit<8 || limit>16384 || (limit&(limit-1))) throw std::invalid_argument("dyadic width 8..16384");
    std::vector<Panel> panels;
    for (int b=8; b<=limit; b*=2) panels.emplace_back(b);
    std::cout<<"width last_rank last_prime rank lower_bound\n";
    const U base=100000, block=1<<17;
    std::vector<unsigned char> prime(base+1,1), keep(block);
    std::vector<U> divisors;
    for (U d=3; d<=base; d+=2) if (prime[d]) {
        divisors.push_back(d);
        for (U v=d*d; v<=base; v+=2*d) prime[v]=0;
    }
    std::size_t i=0, active=0;
    for (U lo=3; lo+2*block<=base*base; lo+=2*block) {
        std::fill(keep.begin(),keep.end(),1);
        for (U d:divisors) {
            if (d*d>=lo+2*block) break;
            U v=std::max(d*d, ((lo+d-1)/d)*d);
            if (!(v&1)) v+=d;
            for (U h=(v-lo)/2; h<block; h+=d) keep[h]=0;
        }
        for (U h=0; h<block; ++h) if (keep[h]) {
            for (std::size_t z=active; z<panels.size(); ++z) panels[z].feed(i,lo+2*h);
            if (i==panels[active].end && ++active==panels.size()) return 0;
            ++i;
        }
    }
    throw std::runtime_error("sieve exhausted");
}
