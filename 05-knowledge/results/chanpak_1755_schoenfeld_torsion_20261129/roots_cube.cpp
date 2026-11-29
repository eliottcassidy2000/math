// Exact multiquadratic interpolation of rooted statistics on the 1701 triangle.
// Compile with -std=c++17 -O3. The Python driver checks the inverse candidates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

using Word = std::int64_t;
using Wide = __int128_t;
using Rows = std::array<int, 12>;
using Data = std::array<int, 48>; // (h,e,u,g) for each possible root.
using Keys = std::array<int, 56>;
constexpr int base_n = 10;
constexpr int size = 1 << base_n;
constexpr Wide perfect = (Wide(1) << 60) * ((Wide(1) << 61) - 1);
constexpr std::array<std::array<int, 2>, 3> edges = {{{3, 7}, {2, 3}, {2, 7}}};
constexpr Rows seed = {894, 508, 504, 944, 224, 448, 392, 769, 16, 374};

int position(int mask) { return __builtin_ctz(unsigned(mask)); }

Rows corner(int orientation, bool converse) {
    Rows rows = seed;
    for (int i = 0; i < 3; ++i) {
        if (orientation & (1 << i)) {
            const auto [a, b] = edges[i];
            rows[a] ^= 1 << b;
            rows[b] ^= 1 << a;
        }
    }
    if (converse) {
        for (int i = 0; i < base_n; ++i) rows[i] ^= (size - 1) ^ (1 << i);
    }
    return rows;
}

Rows append(Rows rows, int n, int outgoing) {
    for (int i = 0; i < n; ++i) {
        if (!(outgoing & (1 << i))) rows[i] |= 1 << n;
    }
    rows[n] = outgoing;
    return rows;
}

Data registers(const Rows& rows, int n) {
    static std::array<Rows, 4096> ending{}, starting{};
    static std::array<int, 4096> h{};
    h[0] = 1;
    const int full = (1 << n) - 1;
    for (int mask = 1; mask <= full; ++mask) {
        int total = 0;
        for (int v = mask; v; v &= v - 1) {
            const int i = position(v), rest = mask ^ (1 << i);
            int e = rest == 0, start = rest == 0;
            for (int pred = rest & ~rows[i]; pred; pred &= pred - 1)
                e += ending[rest][position(pred)];
            for (int succ = rest & rows[i]; succ; succ &= succ - 1)
                start += starting[rest][position(succ)];
            ending[mask][i] = e;
            starting[mask][i] = start;
            total += e;
        }
        h[mask] = total;
    }
    Data result{};
    std::array<Word, 12> split{};
    for (int mask = 1; mask <= full; ++mask) {
        for (int v = mask; v; v &= v - 1) {
            const int i = position(v);
            split[i] += Word(starting[mask][i]) * h[full ^ mask];
        }
    }
    for (int i = 0; i < n; ++i) {
        assert(split[i] < std::numeric_limits<int>::max());
        result[4*i] = h[full];
        result[4*i+1] = ending[full][i];
        result[4*i+2] = static_cast<int>(split[i]);
        result[4*i+3] = h[full ^ (1 << i)];
    }
    return result;
}

Keys keys() {
    Keys result{};
    int k = 0;
    for (int x = 0; x < size; ++x) {
        if (__builtin_popcount(unsigned(x)) <= 2) result[k++] = x;
    }
    assert(k == 56);
    return result;
}

// Given values at support sizes 0,1,2 fill every Boolean address. The array
// jump holds the increment from inserting the highest bit on the lower mask.
void fill(const Data* samples, std::array<Data,size>& values) {
    static const Keys addresses = keys();
    static std::array<Data,size> jump;
    for (int k = 0; k < 56; ++k) values[addresses[k]] = samples[k];
    for (int i = 1; i < size; i <<= 1) {
        for (int d = 0; d < 48; ++d) jump[i][d] = values[i][d] - values[0][d];
        std::array<Data, base_n> mixed{};
        for (int j = 1; j < i; j <<= 1) {
            for (int d = 0; d < 48; ++d)
                mixed[position(j)][d] = values[i+j][d] - values[j][d] - jump[i][d];
        }
        for (int r = 1; r < i; ++r) {
            const int j = position(r), lower = r & (r-1);
            for (int d = 0; d < 48; ++d) {
                jump[i+r][d] = jump[i+lower][d] + mixed[j][d];
                values[i+r][d] = values[r][d] + jump[i+r][d];
            }
        }
    }
}

using Grid = std::array<Data,size>;
using Grids = std::array<Grid,8>;

struct Search {
    int direction, cross, additions;
    bool report_contacts;
    Word cone=0, invalid=0, inconsistent=0, candidate=0, singular=0;

    void scan(int m, int q, int root, int c, int d, const int* a, const int* b) {
        const Word h=a[0], e=a[1], u=a[2], g=a[3];
        const Word k=b[0], f=b[1], t=b[2], z=b[3];
        const Word du=t-u, dg=z-g;
        if (report_contacts && c==0 && (d==2 || d==4) && std::abs(k-h)==2) {
            if (root==0 || (f==e && dg==0)) {
                std::cout << "unit " << m << ' ' << q << ' ' << d << ' ' << root
                          << ' ' << h << ' ' << k << ' ' << f-e << ' ' << du << ' ' << dg << '\n';
            }
        }
        if (std::min(du,du-dg)>0 || std::max(du,du-dg)<0) {
            cone += 4;
            return;
        }
        const Word det=z*u-g*t;
        const Word modulus=2*std::abs(det);
        // Magnitudes of all actual small constants are below 2^63. Multiplying
        // the target by z-g could exceed 128 bits, so reduce it first.
        const Word residual = det ? Word(perfect % modulus) : 0;
        for (int parity : {0,1}) {
            for (int sign : {-1,1}) {
                const Word small=z*(-sign-h+e*parity)-g*(sign-k+f*parity);
                if (det) {
                    if ((dg ? ((dg>0)!=(det>0)) : (small && ((small>0)!=(det>0))))
                        || (Wide(residual)*dg+small-parity*det) % modulus) {
                        ++invalid;
                        continue;
                    }
                    ++candidate;
                } else if (dg || small) {
                    ++inconsistent;
                    continue;
                } else {
                    ++singular;
                }
                std::cout << (det ? "address " : "singular ") << direction << ' ' << cross
                          << ' ' << m << ' ' << q << ' ' << root << ' ' << c << ' ' << d
                          << ' ' << parity << ' ' << sign;
                for (int i=0;i<4;++i) std::cout << ' ' << a[i];
                for (int i=0;i<4;++i) std::cout << ' ' << b[i];
                std::cout << '\n';
            }
        }
    }

    void process(const Grids& grid, int m, int count) {
        for(int q=0;q<count;++q) {
            for(int c=0;c<8;++c) for(int bit=1;bit<=4;bit*=2) {
                if(c&bit) continue;
                const int d=c|bit;
                for(int r=0;r<base_n+additions;++r)
                    scan(m,q,r,c,d,&grid[c][q][4*r],&grid[d][q][4*r]);
            }
        }
    }

    void run() {
        static Grids grid;
        const auto addresses=keys();
        if (additions==0) {
            for(int c=0;c<8;++c) grid[c][0]=registers(corner(c,direction),10);
            process(grid,-1,1);
        } else if (additions==1) {
            for(int c=0;c<8;++c) {
                std::array<Data,56> sampled;
                for(int i=0;i<56;++i)
                    sampled[i]=registers(append(corner(c,direction),10,addresses[i]),11);
                fill(sampled.data(),grid[c]);
            }
            process(grid,-1,size);
        } else {
            // For each sparse second mask, expand the first mask once.
            std::array<std::vector<Data>,8> sparse;
            for(int c=0;c<8;++c) {
                sparse[c].resize(size*56);
                const Rows core=corner(c,direction);
                for(int qi=0;qi<56;++qi) {
                    std::array<Data,56> sampled;
                    const int outgoing=addresses[qi]|(cross<<10);
                    for(int mi=0;mi<56;++mi) {
                        Rows a=append(append(core,10,addresses[mi]),11,outgoing);
                        sampled[mi]=registers(a,12);
                    }
                    fill(sampled.data(),grid[c]);
                    for(int m=0;m<size;++m) sparse[c][56*m+qi]=grid[c][m];
                }
            }
            for(int m=0;m<size;++m) {
                for(int c=0;c<8;++c) {
                    fill(&sparse[c][56*m],grid[c]);
                    if((m%127)==0) {
                        const int q=(m+537)%size;
                        Rows a=append(append(corner(c,direction),10,m),11,q|(cross<<10));
                        assert(grid[c][q]==registers(a,12));
                    }
                }
                process(grid,m,size);
            }
        }
        std::cout << "totals " << additions << ' ' << direction << ' ' << cross
                  << ' ' << cone << ' ' << invalid << ' ' << inconsistent
                  << ' ' << candidate << ' ' << singular << '\n';
    }
};

int main(int argc,char**argv) {
    if(argc!=4 && argc!=5) return 2;
    std::ios::sync_with_stdio(false);
    const int additions=std::atoi(argv[1]),direction=std::atoi(argv[2]),cross=std::atoi(argv[3]);
    if(additions<0 || additions>2 || direction<0 || direction>1 || cross<0 || cross>1) return 2;
    Search{direction,cross,additions,argc==5}.run();
}
