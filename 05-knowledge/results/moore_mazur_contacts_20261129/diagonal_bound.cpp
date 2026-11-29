// Certified lower bound for all binary lifts, allowing arbitrary contact signs.
// Split each square's price between its two diagonals and minimize at each bin.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

constexpr int n=57, q=28, scale=256;
struct Bin {
    std::vector<unsigned> cuts;
    std::vector<int> cost;
    std::vector<int> price;
    bool forced;
    std::array<int,2> conditioned(int bit) const {
        std::array<int,2> best{100000000,100000000};
        for(unsigned k=0;k<cuts.size();++k){
            int value=(cuts[k]>>bit)&1;
            best[value]=std::min(best[value],cost[k]);
        }
        return best;
    }
    void adjust(int bit,int delta) {
        price[bit]+=delta;
        for(unsigned k=0;k<cuts.size();++k)
            if(cuts[k]&(1u<<bit))cost[k]+=delta;
    }
};
struct End {int bin, bit;};
using Square=std::array<int,4>;
int main(int argc,char**argv){
    if(argc!=3)return 2;
    int a[n][n]{};
    std::ifstream input(argv[1]);
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
        int v=-1;input>>v;if(!input||v<0||v>=56)return 2;
        a[i][j]=v%q;a[j][i]=(q-a[i][j])%q;
    }
    std::vector<Bin> bins;
    std::map<Square,std::vector<End>> appearances;
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
        std::array<std::vector<int>,q> mid;
        for(int k=0;k<n;++k)if(k!=i&&k!=j)mid[(a[i][k]+a[k][j])%q].push_back(k);
        for(int t=0;t<q;++t){
            int m=int(mid[t].size());if(m<2)continue;
            if(m>8)throw std::runtime_error("mask width exceeded");
            Bin bin;bin.forced=(t==a[i][j]);
            for(int p=0;p<m;++p)for(int s=p+1;s<m;++s){
                int k=mid[t][p],l=mid[t][s];
                Square key=i<k?Square{i,j,k,l}:Square{k,l,i,j};
                appearances[key].push_back({int(bins.size()),int(bin.price.size())});
                bin.price.push_back(scale);
            }
            int choices=bin.forced?1:1<<(m-1);
            for(int mask=0;mask<choices;++mask){
                unsigned equal=0;int bit=0,cost=0;
                for(int p=0;p<m;++p)for(int s=p+1;s<m;++s){
                    if((((mask>>p)^(mask>>s))&1)==0){equal|=1u<<bit;cost+=scale;}
                    ++bit;
                }
                bin.cuts.push_back(equal);bin.cost.push_back(cost);
            }
            bins.push_back(std::move(bin));
        }
    }
    std::vector<std::pair<End,End>> squares;
    for(const auto& [key,ends]:appearances){assert(ends.size()==2);squares.emplace_back(ends[0],ends[1]);}
    auto report=[&](int pass){
        long long sum=0;
        for(const Bin& b:bins){
            int low=std::numeric_limits<int>::max();
            for(unsigned c=0;c<b.cuts.size();++c){
                int v=0;
                for(unsigned j=0;j<b.price.size();++j)if(b.cuts[c]&(1u<<j))v+=b.price[j];
                assert(v==b.cost[c]);low=std::min(low,v);
            }
            sum+=low;
        }
        for(auto [a,b]:squares)assert(bins[a.bin].price[a.bit]+bins[b.bin].price[b.bit]==2*scale);
        long long lower=2*((q*sum+2*scale-1)/(2*scale));
        std::cout<<"pass "<<pass<<" scaled sum "<<sum<<" physical square floor "<<lower<<std::endl;
    };
    report(0);
    for(int pass=1;pass<=std::stoi(argv[2]);++pass){
        for(auto [u,v]:squares){
            Bin &b=bins[u.bin], &c=bins[v.bin];
            if(b.forced && c.forced)continue;
            int min_delta=-b.price[u.bit], max_delta=c.price[v.bit], delta;
            if(b.forced)delta=max_delta;
            else if(c.forced)delta=min_delta;
            else {
                auto left=b.conditioned(u.bit),right=c.conditioned(v.bit);
                delta=std::clamp((left[0]-left[1]+right[1]-right[0])/2,min_delta,max_delta);
            }
            if(delta){b.adjust(u.bit,delta);c.adjust(v.bit,-delta);}
        }
        if(pass<=4 || pass%20==0 || pass==std::stoi(argv[2]))report(pass);
    }
}
