// Greedy triangle avoidance and exact strip descent in regular groups of order 56.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

namespace {
constexpr int n=57, q=56;
using Table=std::array<std::array<int,q>,q>;
Table mul{};
std::array<int,q> inv;
int edge[n][n];
uint32_t state;
uint32_t next_random() {state^=state<<13;state^=state>>17;state^=state<<5;return state;}
template<class T> void randomize(T& v) {
    for(int i=int(v.size())-1;i>0;--i)std::swap(v[i],v[next_random()%(i+1)]);
}
int product(const std::string& group,int a,int b) {
    if(group=="cyclic")return (a+b)%56;
    if(group=="dihedral") {
        int sign=a/28 ? -1:1;
        return ((a%28+sign*(b%28)+28)%28)+28*((a/28)^(b/28));
    }
    if(group=="affine8") {
        // (i,u) acts by z -> alpha^i*z + u in F_2[alpha]/(alpha^3+alpha+1).
        int y=b%8;
        for(int k=0;k<a/8;++k)y=((y<<1) ^ ((y&4)?11:0));
        return 8*((a/8+b/8)%7)+((a%8)^y);
    }
    assert(group=="binary");
    return 8*((a/8+b/8)%7)+((a%8)^(b%8));
}
}
int main(int argc,char**argv) {
    std::string group=argc>1?argv[1]:"affine8";
    int trials=argc>2?std::atoi(argv[2]):1;
    int rounds=argc>3?std::atoi(argv[3]):100;
    for(int a=0;a<q;++a)for(int b=0;b<q;++b){
        mul[a][b]=product(group,a,b);
        if(mul[a][b]==0)inv[a]=b;
    }
    for(int a=0;a<q;++a){
        assert(mul[a][inv[a]]==0 && mul[inv[a]][a]==0);
        for(int b=0;b<q;++b)for(int c=0;c<q;++c)
            assert(mul[mul[a][b]][c]==mul[a][mul[b][c]]);
    }
    int record=1000000000;
    for(int trial=0;trial<trials;++trial) {
        state=0x57d09u+trial;
        std::vector<std::pair<int,int>> pairs;
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            edge[i][j]=-1; if(i<j)pairs.emplace_back(i,j);
        }
        randomize(pairs);
        std::array<int,q> candidates;
        std::iota(candidates.begin(),candidates.end(),0);
        for(auto [i,j]:pairs){
            std::array<bool,q> forbidden{};
            for(int k=0;k<n;++k)if(edge[i][k]>=0 && edge[k][j]>=0)
                forbidden[mul[edge[i][k]][edge[k][j]]]=true;
            randomize(candidates);
            int v=*std::find_if(candidates.begin(),candidates.end(),[&](int a){return !forbidden[a];});
            edge[i][j]=v;edge[j][i]=inv[v];
        }
        int gain=0, swaps=0;
        for(int t=1;t<=rounds;++t){
            randomize(pairs);
            int removed=0;
            for(auto [i,j]:pairs) {
                std::array<int,q> cost{};
                for(int h=0;h<n;++h)if(h!=i&&h!=j){
                    for(int k=0;k<n;++k)if(k!=h&&k!=i&&k!=j)
                        ++cost[mul[mul[edge[i][h]][edge[h][k]]][edge[k][j]]];
                }
                for(int k=0;k<n;++k)if(k!=i&&k!=j)
                    cost[mul[edge[i][k]][edge[k][j]]]=100000;
                int old=edge[i][j],best=old;
                for(int a:candidates)if(cost[a]<cost[best])best=a;
                assert(cost[old]<100000);
                if(best!=old){
                    removed+=cost[old]-cost[best];++swaps;
                    edge[i][j]=best;edge[j][i]=inv[best];
                }
            }
            gain+=removed;
            if(!removed)break;
        }
        int twosq=0;
        for(auto [i,j]:pairs){
            std::array<int,q> freq{};
            for(int k=0;k<n;++k)if(k!=i&&k!=j){
                int a=mul[edge[i][k]][edge[k][j]];
                assert(a!=edge[i][j]);twosq+=freq[a]++;
            }
        }
        int sq=twosq*q/2;
        std::cout<<group<<" "<<trial<<" "<<sq<<" initial "<<sq+gain*q<<" trades "<<swaps<<std::endl;
        if(sq<record && argc>4){
            record=sq;
            std::ofstream out(argv[4],std::ios::binary);
            for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)for(int x=0;x<q;++x)
                out.put(char(mul[x][edge[i][j]]));
            if(!out)return 1;
        }
    }
}
