#include <array>
#include <vector>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <algorithm>
using namespace std;
using U=uint32_t;
using W=uint64_t;
template<int N> using Rows=array<U,N>;
template<int N> Rows<N> board(U m){
    Rows<N> a{};
    for(int i=0,k=0;i<N;++i)for(int j=i+1;j<N;++j,++k)
        if(m>>k&1) a[i]|=1u<<j; else a[j]|=1u<<i;
    return a;
}
template<int N> auto ends(const Rows<N>&a){
    array<array<U,N>,1u<<N> d{};
    for(int i=0;i<N;++i)d[1u<<i][i]=1;
    for(U m=1;m<(1u<<N);++m)
        for(int i=0;i<N;++i)if(d[m][i])
            for(U c=a[i]&~m;c;c&=c-1){int j=__builtin_ctz(c);d[m|(1u<<j)][j]+=d[m][i];}
    return d;
}
template<int N> U H(const Rows<N>&a){
    auto d=ends<N>(a); U t=0; for(auto x:d.back())t+=x; return t;
}
array<int,6> signature(U m){
    constexpr U all=63;
    auto a=board<6>(m), r=a;
    for(int i=0;i<6;++i) r[i]^=all^(1u<<i);
    auto d=ends<6>(a), rev=ends<6>(r);
    array<int,64> path{};path[0]=1;
    for(U s=1;s<=all;++s)for(auto x:d[s])path[s]+=x;
    array<int,6> out{};
    for(int u=0;u<6;++u)for(U s=1;s<=all;++s)if(s>>u&1)
        out[u]+=(s==all?2:1)*(int(d[s][u])-int(rev[s][u]))*path[all^s];
    return out;
}

Rows<8> double_bank(int sa,int sb,U aa,U bb,U ab){
    Rows<8> a{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        if((sa*(j-i)+3)%3==1)a[i]|=1u<<j;
        if((sb*(j-i)+3)%3==1)a[i+3]|=1u<<(j+3);
        if(i==j)a[i]|=1u<<(j+3); else a[j+3]|=1u<<i;
    }
    a[6]=aa; a[7]=bb; a[ab?6:7]|=1u<<(ab?7:6);
    for(int i=0;i<6;++i){if(!(aa>>i&1))a[i]|=1u<<6;if(!(bb>>i&1))a[i]|=1u<<7;}
    return a;
}
void energy(){
    const int N=1<<13;
    array<int64_t,N> f{}; int support=0;
    for(U m=0;m<N;++m){
        U aa=m&63,bb=m>>6&63,ab=m>>12;
        f[m]=int(H<8>(double_bank(1,-1,aa,bb,ab)))-int(H<8>(double_bank(-1,1,aa,bb,ab)));
        support+=f[m]!=0;
    }
    assert(support==5424);
    for(int s=1;s<N;s*=2)for(int i=0;i<N;i+=2*s)for(int j=i;j<i+s;++j){
        auto x=f[j],y=f[j+s]; f[j]=x+y; f[j+s]=x-y;
    }
    array<int64_t,14> degree{};
    for(int i=0;i<N;++i)degree[__builtin_popcount(U(i))]+=f[i]*f[i];
    assert(degree[3]*2==195LL*N*N && degree[4]*8==69LL*N*N);
    for(int i=0;i<=13;++i)if(i!=3&&i!=4)assert(degree[i]==0);
    cout<<"two-apex distinguishing masks "<<support<<"/"<<N<<", energy 849/8\n";
}

int main(){
    energy();
    U max5=0;for(U x=0;x<1024;++x)max5=max(max5,H<5>(board<5>(x)));
    assert(max5==15);
    vector<array<int,6>> local(1u<<15);
    for(U m=0;m<local.size();++m)local[m]=signature(m);
    int pull[7][15];
    for(int z=0;z<7;++z)for(int i=0,k=0,h=0;i<7;++i)
        for(int j=i+1;j<7;++j,++k)if(i!=z&&j!=z)pull[z][h++]=k;
    auto sig7=[&](U m){
        array<int,42> key{};
        for(int z=0;z<7;++z){
            U l=0;for(int q=0;q<15;++q)l|=((m>>pull[z][q])&1)<<q;
            copy(local[l].begin(),local[l].end(),key.begin()+6*z);
        }
        return key;
    };
    vector<pair<W,U>> h;h.reserve(1u<<21);
    for(U m=0;m<(1u<<21);++m){
        W hash=14695981039346656037ull;
        for(int x:sig7(m))hash=(hash^U(x))*1099511628211ull;
        h.emplace_back(hash,m);
    }
    sort(h.begin(),h.end());
    U hash_matches=0,actual_matches=0;
    for(U i=0,j;i<h.size();i=j){
        j=i+1;while(j<h.size()&&h[j].first==h[i].first)++j;
        for(U k=i;k<j;++k)for(U l=k+1;l<j;++l){
            ++hash_matches; actual_matches+=(sig7(h[k].second)==sig7(h[l].second));
        }
    }
    cout<<"order-five maximum "<<max5<<"; order-seven keys "<<h.size()
        <<", hash matches "<<hash_matches<<", exact matches "<<actual_matches<<"\n";
    assert(actual_matches==0);
}
