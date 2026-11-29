// A two-sheet lift of a fixed 28-sheet reciprocal chart. Triangle constraints
// are eliminated by degree-one peeling, then exact square gains drive the search.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

constexpr int branches = 57, half = 28, edges = 1596 * half;
using Triple = std::array<int,3>;
int phase[branches][branches], index_of[branches][branches];
std::vector<unsigned char> initial_sign(edges), parity, chosen(edges), best_bits;
std::vector<std::vector<int>> expansion(edges), affected(edges), terms;
std::vector<int> live, gain(edges);
uint32_t rng = 20261129;
uint32_t next_word() {rng ^= rng<<13; rng ^= rng>>17; rng ^= rng<<5; return rng;}
int contact(int i,int j,int x) {
    if (i<j) return index_of[i][j]+x;
    return index_of[j][i]+(x+phase[i][j])%half;
}
int endpoint(int i,int j,int x) {return (x+phase[i][j])%half;}
void read_table(const char* file) {
    std::ifstream input(file);
    int offset=0;
    for(int i=0;i<branches;++i)for(int j=i+1;j<branches;++j){
        int a=-1; input>>a;
        if(!input || a<0 || a>=2*half)throw std::runtime_error("invalid cyclic table");
        phase[i][j]=a; phase[j][i]=(2*half-a)%(2*half); index_of[i][j]=offset;
        for(int x=0;x<half;++x)initial_sign[offset+x]=((x+a)%(2*half))/half;
        offset+=half;
    }
}
std::vector<int> add_bits(const std::vector<int>& a,const std::vector<int>& b) {
    std::vector<int> result;
    std::set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),std::back_inserter(result));
    return result;
}
void triangle_basis(){
    std::vector<Triple> checks;
    std::vector<std::vector<int>> incident(edges);
    for(int i=0;i<branches;++i)for(int j=i+1;j<branches;++j)for(int k=j+1;k<branches;++k){
        if((phase[i][j]+phase[j][k]+phase[k][i])%half)continue;
        for(int x=0;x<half;++x){
            Triple row{contact(i,j,x),contact(j,k,endpoint(i,j,x)),contact(i,k,x)};
            int r=int(checks.size()); checks.push_back(row);
            assert((initial_sign[row[0]]^initial_sign[row[1]]^initial_sign[row[2]])==1);
            for(int v:row)incident[v].push_back(r);
        }
    }
    std::vector<int> degree(edges);
    std::deque<int> leaves;
    for(int v=0;v<edges;++v){
        degree[v]=int(incident[v].size());
        if(degree[v]==1)leaves.push_back(v);
    }
    std::vector<Triple> eliminated;
    std::vector<bool> used(checks.size()),pivot(edges);
    while(!leaves.empty()){
        int v=leaves.front();leaves.pop_front();if(degree[v]!=1)continue;
        auto it=std::find_if(incident[v].begin(),incident[v].end(),[&](int r){return !used[r];});
        assert(it!=incident[v].end()); used[*it]=true;pivot[v]=true;
        Triple rule{v,0,0};int t=1;
        for(int w:checks[*it]){
            if(w!=v)rule[t++]=w;
            if(--degree[w]==1)leaves.push_back(w);
        }
        eliminated.push_back(rule);
    }
    if(eliminated.size()!=checks.size())throw std::runtime_error("triangle core did not peel completely");
    for(int v=0;v<edges;++v)if(!pivot[v]){expansion[v]={v};live.push_back(v);}
    for(auto it=eliminated.rbegin();it!=eliminated.rend();++it){
        auto [v,a,b]=*it; expansion[v]=add_bits(expansion[a],expansion[b]);
    }
    std::vector<int> weights(edges);
    for(const auto& e:expansion)for(int v:e)++weights[v];
    std::cout<<"triangle checks "<<checks.size()<<" free bits "<<live.size()
             <<" maximum trade size "<<*std::max_element(weights.begin(),weights.end())<<std::endl;
}
int build_squares() {
    long long base_floor=0; int count=0;
    for(int i=0;i<branches;++i)for(int j=i+1;j<branches;++j) {
        std::array<int,half> loads{};
        for(int k=0;k<branches;++k)if(k!=i&&k!=j)++loads[(phase[i][k]+phase[k][j])%half];
        for(int z=0;z<half;++z){
            int n=loads[z],a=n/2,b=n-a;
            base_floor+=half*(z==phase[i][j]%half ? n*(n-1)/2 : a*(a-1)/2+b*(b-1)/2);
        }
        for(int k=i+1;k<branches;++k)if(k!=j)
            for(int l=k+1;l<branches;++l)if(l!=j) {
                if ((phase[i][k]+phase[k][j])%half!=(phase[i][l]+phase[l][j])%half)continue;
                for(int x=0;x<half;++x){
                    std::array<int,4> e{contact(i,k,x),contact(k,j,endpoint(i,k,x)),
                                       contact(i,l,x),contact(l,j,endpoint(i,l,x))};
                    int bit=0;std::vector<int> expr;
                    for(int v:e){bit^=initial_sign[v];expr=add_bits(expr,expansion[v]);}
                    int r=int(parity.size());parity.push_back(bit);terms.push_back(expr);
                    for(int v:expr){affected[v].push_back(r);gain[v]+=bit?-1:1;}
                    count+=!bit;
                }
            }
    }
    std::cout<<"quotient squares "<<parity.size()<<" physical floor "<<base_floor
             <<" starting squares "<<2*count<<std::endl;
    return count;
}
int flip(int v) {
    int improvement=gain[v];
    chosen[v]^=1;
    for(int r:affected[v]){
        int change=parity[r]?2:-2;
        for(int w:terms[r])gain[w]+=change;
        parity[r]^=1;
    }
    return improvement;
}
void pair_scan() {
    // Disjoint supports in the list of square equations have additive gains.
    // Accumulate the overlap correction only for coordinates sharing a square.
    std::vector<int> stamp(edges,-1), correction(edges), touched;
    int best_single=-1000000, best_joint=-1000000;
    long long improving=0, neutral=0, interactions=0;
    for(int v:live)best_single=std::max(best_single,gain[v]);
    for(int v:live){
        touched.clear();
        for(int r:affected[v])for(int w:terms[r])if(v<w){
            if(stamp[w]!=v){stamp[w]=v;correction[w]=0;touched.push_back(w);}
            correction[w]+=parity[r]?2:-2;
        }
        interactions+=touched.size();
        for(int w:touched){
            int delta=gain[v]+gain[w]+correction[w];
            best_joint=std::max(best_joint,delta);
            improving+=delta>0;neutral+=delta==0;
        }
    }
    std::cout<<"best one-bit gain "<<best_single<<" interacting pairs "<<interactions
             <<" best intersecting pair gain "<<best_joint<<" improving pairs "<<improving
             <<" neutral pairs "<<neutral<<std::endl;
}
void save(const char* path) {
    std::ofstream out(path);
    for(int i=0;i<branches;++i)for(int j=i+1;j<branches;++j){
        uint32_t mask=0;
        for(int x=0;x<half;++x){
            int b=0;
            for(int v:expansion[index_of[i][j]+x])b^=best_bits[v];
            mask |= uint32_t(b)<<x;
        }
        if(mask)out<<i<<" "<<j<<" "<<mask<<"\n";
    }
    if(!out)throw std::runtime_error("failed to save chart");
}
int main(int argc,char**argv) {
    if(argc!=4){std::cerr<<"usage: contact-lift SHIFTS SWEEPS OUTPUT\n";return 2;}
    read_table(argv[1]);triangle_basis();int score=build_squares(),best=score;
    pair_scan();
    best_bits=chosen;
    for(int pass=1;pass<=std::stoi(argv[2]);++pass){
        for(int k=int(live.size())-1;k>0;--k)std::swap(live[k],live[next_word()%(k+1)]);
        int strict=0,neutral=0;
        for(int v:live)if(gain[v]>0 || (gain[v]==0 && next_word()%3==0)){
            if(gain[v]>0)++strict;else ++neutral;
            score-=flip(v);
        }
        assert(score==std::count(parity.begin(),parity.end(),0));
        if(score<best){best=score;best_bits=chosen;save(argv[3]);}
        if(pass<8 || pass%20==0 || pass==std::stoi(argv[2]))
            std::cout<<"pass "<<pass<<" physical squares "<<2*score<<" strict "<<strict<<" neutral "<<neutral<<std::endl;
    }
    save(argv[3]);
}
