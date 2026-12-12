// Count surviving unoriented XOR planes by the highest-valuation direction
// and by existence of a separating cut on each side.
#include <algorithm>
#include <array>
#include <cstdint>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::int64_t;
using Cells = std::array<Count,4>; // neither, input only, output only, both

std::vector<int> parity(int h) {
    std::vector<int> q{0};
    for (int j=0; j<h; ++j) {
        int m = q.size();
        std::vector<int> next(2*m);
        for (int x=0; x<m; ++x) {
            next[2*x] = 2*q[x];
            next[2*x+1] = 1+2*q[(3*x+2)&(m-1)];
        }
        q.swap(next);
    }
    return q;
}

class PairCounter {
    std::vector<std::uint64_t> keys;
    std::vector<int> values, stamps;
    int epoch = 0;
public:
    explicit PairCounter(int rows): keys(2*rows), values(2*rows), stamps(2*rows) {}
    void clear() { ++epoch; }
    int insert(int a, int b) {
        const auto key = (std::uint64_t(a)<<32) | std::uint32_t(b);
        // Avalanche both coordinates before reducing to this small power of two.
        auto hash = key + 0x9e3779b97f4a7c15ULL;
        hash = (hash^(hash>>30))*0xbf58476d1ce4e5b9ULL;
        hash = (hash^(hash>>27))*0x94d049bb133111ebULL;
        hash ^= hash>>31;
        auto slot = hash & (keys.size()-1);
        while (stamps[slot] == epoch && keys[slot] != key) slot=(slot+1)&(keys.size()-1);
        if (stamps[slot] != epoch) {
            stamps[slot]=epoch;
            keys[slot]=key;
            values[slot]=0;
        }
        return values[slot]++;
    }
};

std::vector<Cells> census(const std::vector<int>& f, const std::vector<int>& inv, int h,
                          int raw_cap, int output_cap, int part, int parts) {
    const int n = f.size();
    std::vector<Cells> result(h);
    for (int t=1; t<h; ++t) {
        const int low = 1<<t, k = n/(2*low);
        const int raw_block = 1<<std::min(t,raw_cap);
        const int out_block = 1<<std::min(t,output_cap);
        PairCounter pairs(raw_block);
        std::vector<int> all(k), same_low(n/2), single(k), touched(low);
        for (int d=low*(2*part+1); d<n; d+=2*low*parts) {
            std::fill(all.begin(),all.end(),0);
            std::fill(same_low.begin(),same_low.end(),0);
            Count total=0, input=0, output=0, both=0;
            for (int r=0; r<k; ++r) {
                for (int i=0; i<low; ++i) {
                    if ((i & (raw_block-1))==0) pairs.clear();
                    const int x=2*low*r+i, y=f[x], z=f[x^d];
                    const int s=(y^z)>>(t+1);
                    const int p=((y & low) ? z : y)>>(t+1);
                    total += all[s]++ - same_low[i*k+s]++;
                    input += single[s]++;
                    both += pairs.insert(s,p*(low/out_block)+(y & (low-1))/out_block);
                    touched[i]=s;
                    if ((i & (raw_block-1))==raw_block-1)
                        for (int j=i-raw_block+1; j<=i; ++j) single[touched[j]]=0;
                }
            }
            for (int p=0; p<k; ++p) {
                for (int j=0; j<low; ++j) {
                    const int y=2*low*p+j;
                    const int s=(y^f[inv[y]^d])>>(t+1);
                    output+=single[s]++;
                    touched[j]=s;
                    if ((j & (out_block-1))==out_block-1)
                        for (int i=j-out_block+1; i<=j; ++i) single[touched[i]]=0;
                }
            }
            Cells cells{total-input-output+both,input-both,output-both,both};
            for (int i=0; i<4; ++i) {
                if (cells[i]<0) throw std::logic_error("negative block");
                result[t][i]+=cells[i];
            }
            if ((t<h-1 && cells[0]<both) || (t==h-2 && raw_cap>=t && output_cap>=t && cells[0]!=both))
                throw std::logic_error("top-edge injection failed");
        }
    }
    return result;
}

bool has_cut(int a, int b, int cap) {
    const int c=a^b;
    for (int low:{a,b,c}) for (int high:{a,b,c})
        if (low < (high & -high) && low < (1<<cap)) return true;
    return false;
}

std::vector<Cells> brute(const std::vector<int>& f, int h, int raw_cap, int output_cap) {
    const int n=f.size();
    std::vector<Cells> result(h);
    for (int a=0; a<n; ++a) for (int b=a+1; b<n; ++b) for (int c=b+1; c<n; ++c) {
        const int d=a^b^c;
        if (d<=c || (f[a]^f[b]^f[c]^f[d])) continue;
        const int t=std::max({__builtin_ctz(a^b),__builtin_ctz(a^c),__builtin_ctz(a^d)});
        const int flags=has_cut(a^b,a^c,raw_cap)+2*has_cut(f[a]^f[b],f[a]^f[c],output_cap);
        ++result[t][flags];
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc<3) {
        std::cerr<<"usage: interlaced-census FIRST_WIDTH LAST_WIDTH [--shells] [--caps RAW OUTPUT] [--section 1|9|27] [--threads N]\n";
        return 1;
    }
    const int first=std::stoi(argv[1]), last=std::stoi(argv[2]);
    bool shells=false;
    int raw_cap=last, output_cap=last, section=0, threads=1;
    for (int arg=3; arg<argc; ++arg) {
        const std::string option=argv[arg];
        if (option=="--shells") shells=true;
        else if (option=="--threads" && arg+1<argc) threads=std::stoi(argv[++arg]);
        else if (option=="--section" && arg+1<argc) section=std::stoi(argv[++arg]);
        else if (option=="--caps" && arg+2<argc) {
            raw_cap=std::stoi(argv[++arg]);
            output_cap=std::stoi(argv[++arg]);
        } else return 1;
    }
    if (first<2 || last<first || last>19 || raw_cap<0 || raw_cap>19 ||
        output_cap<0 || output_cap>19 || threads<1 || threads>32 ||
        (section!=0 && section!=1 && section!=9 && section!=27)) return 1;
    for (int h=first; h<=last; ++h) {
        const auto q=parity(h);
        const int n=q.size();
        for (auto [den,z]:std::array<std::pair<int,int>,3>{{{1,0},{9,2},{27,14}}}) {
            if (section && section!=den) continue;
            std::vector<int> f(n),inv(n);
            for (int x=0; x<n; ++x) {
                const int raw=(den*x+z)&(n-1);
                f[raw]=q[x];
                inv[q[x]]=raw;
            }
            std::vector<std::future<std::vector<Cells>>> jobs;
            for (int part=0; part<threads; ++part)
                jobs.push_back(std::async(std::launch::async,[&,part] {
                    return census(f,inv,h,raw_cap,output_cap,part,threads);
                }));
            std::vector<Cells> by(h);
            for (auto& job:jobs) {
                auto piece=job.get();
                for (int t=0; t<h; ++t)
                    for (int j=0; j<4; ++j) by[t][j]+=piece[t][j];
            }
            if (h<=8 && by!=brute(f,h,raw_cap,output_cap)) throw std::logic_error("brute mismatch");
            Cells totals{};
            for (int t=1; t<h; ++t) {
                if (shells) {
                    std::cout<<"shell "<<h<<" "<<den<<" "<<t;
                    for (Count c:by[t]) std::cout<<" "<<c;
                    std::cout<<"\n";
                }
                for (int j=0;j<4;++j) totals[j]+=by[t][j];
            }
            Count raw=3*Count(n)*n-2*n;
            std::cout<<"width "<<h<<" "<<den;
            for (Count c:totals) {
                std::cout<<" "<<c;
                raw+=24*c;
            }
            std::cout<<" "<<raw<<std::endl;
        }
    }
}
