// c++ -O3 -std=c++17 gate_search.cpp -o /tmp/gate-search
// From repository root: /tmp/gate-search session212/cycle-levels PATH/cases.txt PATH/blocks.txt
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Real = long double;
template<class T> using Six = std::array<T, 6>;
template<class T> using Values = std::array<T, 8>;
using Rows = std::array<int,8>;
constexpr Word midpoint = (Word(1)<<60)*((Word(1)<<61)-1);
constexpr Real actual_midpoint = (Real(1ULL<<60))*(Real(1ULL<<61)-1);
int index_of(int s) { return __builtin_ctz(unsigned(s)); }
int choose(int n,int k) {
    int result=1;
    for(int j=1;j<=k;++j) result=result*(n-j+1)/j;
    return result;
}

struct Probe {
    int m,q,edge,site,n,sign,res,mod;
    std::array<Six<int>,2> form{};
};

std::vector<Probe> read_probes(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    std::getline(in,line);
    std::vector<Probe> result;
    while(std::getline(in,line)) {
        Probe p;
        std::istringstream s(line);
        if(!(s>>p.m>>p.q>>p.edge>>p.site>>p.n>>p.sign>>p.res>>p.mod)) break;
        for(auto& coeff:p.form) for(int r=1;r<=6;++r) {
            int w; s>>w;
            for(int j=1;j<=r;++j) coeff[j-1]+=((r-j)%2?-1:1)*choose(r,j)*w;
        }
        result.push_back(p);
    }
    if(result.size()!=51) throw std::runtime_error("51 cases required");
    return result;
}

struct Gate {
    int z; // Number of Hamilton paths of B starting in M.
    std::array<Values<int>,3> op; // Signs are retained for the three shifts.
};

std::vector<Gate> gates(const Rows& rows,int b) {
    const int top=(1<<b)-1;
    using Grid=std::array<Rows,8>;
    std::vector<Grid> paths(top+1);
    std::vector<Rows> first(top+1);
    std::vector<int> h(top+1);
    h[0]=1;
    for(int i=0;i<b;i++) paths[1<<i][i][i]=1;
    for(int m=1;m<=top;++m) {
        for(int i=0;i<b;++i) for(int t=m;t;t&=t-1) {
            int j=index_of(t), v=paths[m][i][j];
            if(!v) continue;
            first[m][i]+=v; h[m]+=v;
            for(int s=rows[j]&~m;s;s&=s-1) {
                int k=index_of(s); paths[m|(1<<k)][i][k]+=v;
            }
        }
    }
    // W(q) counts q ordered paths with empty paths permitted.
    std::array<std::vector<int>,7> w;
    for(auto& layer:w) layer.resize(top+1);
    w[0][0]=1;
    for(int q=1;q<=6;++q) for(int mask=0;mask<=top;++mask) {
        int v=w[q-1][mask];
        for(int s=mask;s;s=(s-1)&mask) v+=h[s]*w[q-1][mask^s];
        w[q][mask]=v;
    }
    std::vector<Gate> output(top+1);
    for(int mask=0;mask<=top;++mask) for(int t=mask;t;t&=t-1)
        output[mask].z+=first[top][index_of(t)];
    for(int q=1;q<=6;++q) {
        Rows up{},down{};
        Grid cut{};
        for(int s=1;s<=top;++s) for(int i=0;i<b;++i) {
            int rest=top^s;
            int term=q*w[q][rest]*first[s][i];
            up[i]+=term;
            down[i]+=(__builtin_popcount(unsigned(s))%2 ? -term : term);
            if(__builtin_popcount(unsigned(s))%2==0) for(int j=0;j<b;++j)
                cut[i][j]+=2*q*w[q][rest]*paths[s][i][j];
        }
        for(int m=0;m<=top;++m) {
            int a=0,c=0,d=q*w[q][top];
            for(int t=m;t;t&=t-1) {
                int i=index_of(t);
                a+=up[i]; c+=down[i];
                for(int u=top^m;u;u&=u-1) d+=cut[i][index_of(u)];
            }
            output[m].op[0][q]=c;
            output[m].op[1][q]=d-a-c;
            output[m].op[2][q]=a;
        }
    }
    return output;
}

struct Filling {
    Values<Word> w{};
    Values<Real> exact_approx{};
    int h_mod_48=1;
    std::vector<int> factors;
};

void enumerate(int left, const std::vector<std::pair<int,Values<int>>>& blocks,
               int start, const Filling& prior, std::vector<Filling>& fills) {
    Filling f=prior;
    for(int q=0;q<=7;++q) for(int j=0;j<left;++j) {
        f.w[q]*=q; f.exact_approx[q]*=q;
    }
    fills.push_back(f);
    for(int i=start;i<int(blocks.size());++i) {
        const auto& [sz,values]=blocks[i];
        if(sz>left) continue;
        Filling next=prior;
        for(int q=0;q<=7;++q) {next.w[q]*=values[q]; next.exact_approx[q]*=values[q];}
        next.h_mod_48=next.h_mod_48*values[1]%48;
        next.factors.push_back(i);
        enumerate(left-sz,blocks,i,next,fills);
    }
}

template<class T> using Shifts=std::array<std::array<T,8>,2>;
Shifts<int64_t> combine(const Gate& g,const Probe& p) {
    Shifts<int64_t> out{};
    for(int side=0;side<2;++side) for(int q=1;q<=6;++q) for(int s=0;s<3;++s)
        out[side][q+s-1]+=int64_t(p.form[side][q-1])*g.op[s][q];
    return out;
}
struct Record {
    int bits=-1;
    Real error=2;
    std::string closest,best_bits;
    Word valid=0,total=0;
};
std::string describe(int b,int id,int mask,const Filling& f) {
    std::ostringstream s; s<<b<<' '<<id<<' '<<mask<<" factors";
    for(int i:f.factors) s<<' '<<i;
    return s.str();
}

int main(int argc,char**argv) {
    if(argc!=4) return 2;
    auto cases=read_probes(argv[2]);
    std::ifstream input(argv[3]);
    std::vector<std::pair<int,Values<int>>> blocks;
    int sz;
    while(input>>sz) {
        Values<int> v{}; for(int q=1;q<=7;++q) input>>v[q];
        blocks.emplace_back(sz,v);
    }
    if(blocks.size()!=3) throw std::runtime_error("three nontrivial primitive blocks required");
    std::vector<Record> records(cases.size());
    Word hits=0;
    for(int b=2;b<=8;++b) {
        auto available=blocks;
        if(b==8) available.resize(1);
        std::vector<std::vector<Filling>> fills(cases.size());
        Filling first; first.w.fill(1); first.exact_approx.fill(1);
        for(int i=0;i<int(cases.size());++i) {
            int n=cases[i].n-b-1;
            enumerate(n,available,0,first,fills[i]);
        }
        std::ifstream classes(std::string(argv[1])+"/classes"+std::to_string(b)+".rows");
        if(!classes) throw std::runtime_error("missing backbone classes");
        std::string line; int id=-1;
        while(std::getline(classes,line)) {
            ++id; Rows rows{}; std::istringstream r(line);
            for(int i=0;i<b;++i) r>>rows[i];
            auto family=gates(rows,b);
            for(int mask=1;mask<int(family.size());++mask) {
                const Gate& g=family[mask]; if(!g.z) continue;
                for(int i=0;i<int(cases.size());++i) {
                    const Probe& p=cases[i]; auto& rec=records[i];
                    const auto coeff=combine(g,p);
                    rec.total+=fills[i].size();
                    for(const Filling& f:fills[i]) {
                        if(g.z*f.h_mod_48%p.mod!=p.res) continue;
                        ++rec.valid;
                        Word x=0,y=0;
                        for(int q=1;q<=7;++q) {
                            x+=coeff[0][q]*f.w[q]; y+=coeff[1][q]*f.w[q];
                        }
                        Word bad=(x-(midpoint-p.sign)) | (y-(midpoint+p.sign));
                        int bits=bad ? __builtin_ctzll(bad) : 64;
                        if(bits>rec.bits) {rec.bits=bits;rec.best_bits=describe(b,id,mask,f);}
                        if(!bad) {++hits;std::cout<<"verify "<<i<<' '<<describe(b,id,mask,f)<<'\n';}
                        // Samples for an integer witness close in magnitude; no optimality claim.
                        if(bits>=5 || b<=4) {
                            Real a=0,c=0;
                            for(int q=1;q<=7;++q) {
                                a+=coeff[0][q]*f.exact_approx[q]; c+=coeff[1][q]*f.exact_approx[q];
                            }
                            Real err=std::max(std::fabs(a/actual_midpoint-1),std::fabs(c/actual_midpoint-1));
                            if(err<rec.error) {rec.error=err;rec.closest=describe(b,id,mask,f);}
                        }
                    }
                }
            }
        }
        std::cout<<"finished backbone order "<<b<<std::endl;
    }
    for(int i=0;i<int(cases.size());++i) {
        const auto& r=records[i];
        std::cout<<"case "<<i<<" total "<<r.total<<" cycle "<<r.valid<<" bits "<<r.bits<<" "<<r.best_bits
                 <<" error "<<double(r.error)<<" "<<r.closest<<'\n';
    }
    std::cout<<"both 64-bit residues "<<hits<<'\n';
}
