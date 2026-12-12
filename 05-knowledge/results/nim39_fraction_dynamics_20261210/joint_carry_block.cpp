// Exact common four-heap counts for (Q_h(a*x+b), 3*x+k).
// With a row file, also emit integer endpoint-weight counts for the high transfer.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Block {
    int h, n;
    std::vector<int> parity, table, affine, frequency, bucket_at, degree;
    explicit Block(int width) : h(width), n(1<<width), parity(n), table(n),
        affine(n), frequency(n*n), bucket_at(n/4), degree(n/2) {
        for (int i=0; i<n; ++i) {
            int x=i;
            for (int j=0; j<h; ++j) {
                const int e=x&1;
                parity[i] |= e<<j;
                x = (e ? 3*x+1 : x)/2;
            }
        }
    }

    std::uint64_t count(int a, int b, bool endpoints) {
        for (int x=0; x<n; ++x) table[x]=parity[(a*x+b)&(n-1)];
        // d=0 and d=n/2 have constant joint derivative at every basepoint.
        std::uint64_t raw=2ULL*n*n;
        std::fill(degree.begin(),degree.end(),2*n);
        for (int d=1; d<n/2; ++d) {
            const int top=1 << (31-__builtin_clz(static_cast<unsigned>(d)));
            int num=0;
            std::uint64_t square=0;
            for (int start=0; start<n/2; start+=2*top) {
                for (int x=start; x<start+top; ++x) {
                    const int y=x^d;
                    const int key=((table[x]^table[y])<<h) | (affine[x]^affine[y]);
                    bucket_at[num++]=key;
                    square += 2*frequency[key]+1;
                    ++frequency[key];
                }
            }
            raw += 32*square; // four equivalent basepoints and two directions
            if (endpoints) {
                int i=0;
                for (int start=0; start<n/2; start+=2*top) {
                    for (int x=start; x<start+top; ++x) {
                        const int add=8*frequency[bucket_at[i++]];
                        degree[x]+=add;
                        degree[x^d]+=add;
                    }
                }
            }
            for (int i=0; i<num; ++i) frequency[bucket_at[i]]=0;
        }
        return raw;
    }

    void write_rows(std::ofstream& out, int k, std::uint64_t raw) {
        // The two lifts of each of a,b modulo n/2 can flip the top parity bit.
        // The degree at a basepoint is unchanged because a raw quartet has XOR zero.
        std::vector<std::uint32_t> row(4*(h+1));
        for (int slope_flip=0; slope_flip<2; ++slope_flip) {
            for (int offset_flip=0; offset_flip<2; ++offset_flip) {
                std::fill(row.begin(),row.end(),0);
                for (int x=0; x<n; ++x) {
                    const int flip=offset_flip^(slope_flip&(x&1));
                    const int g=__builtin_popcount(static_cast<unsigned>(table[x]^(flip*n/2)));
                    const int carry=(3*x+k)/n;
                    row[carry*(h+1)+g] += degree[x%(n/2)];
                }
                std::uint64_t sum=0;
                for (auto v:row) sum+=v;
                if (sum!=raw) throw std::logic_error("raw count and endpoint counts differ");
                out.write(reinterpret_cast<const char*>(row.data()),row.size()*sizeof(row[0]));
            }
        }
    }

    void search(std::ofstream& out, bool endpoints, int first, int last) {
        for (int k=first; k<=last; ++k) {
            for (int x=0; x<n; ++x) affine[x]=(3*x+k)&(n-1);
            std::uint64_t best=0;
            int best_a=0,best_b=0;
            for (int a=1; a<n/2; a+=2) {
                for (int b=0; b<n/2; ++b) {
                    const auto raw=count(a,b,endpoints);
                    if (raw>best) { best=raw; best_a=a; best_b=b; }
                    if (endpoints) write_rows(out,k,raw);
                }
            }
            std::cout<<"h="<<h<<" carry="<<k<<" a="<<best_a<<" b="<<best_b
                     <<" raw="<<best<<std::endl;
        }
    }
};

int main(int argc, char** argv) {
    if (argc<2 || argc>4) {
        std::cerr<<"usage: joint-carry-block WIDTH [BINARY_ENDPOINT_ROWS [SINGLE_CARRY]]\n";
        return 1;
    }
    int h=std::stoi(argv[1]);
    if (h<3 || h>11) return 1;
    std::ofstream rows;
    if (argc>=3) {
        rows.open(argv[2],std::ios::binary);
        if (!rows) return 1;
    }
    int first=0,last=3;
    if (argc==4) {
        first=last=std::stoi(argv[3]);
        if (first<0 || first>3) return 1;
    }
    Block(h).search(rows,argc>=3,first,last);
    if (argc>=3 && !rows) return 1;
}
