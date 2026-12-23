#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
unsigned dupbits(unsigned x){x=(x|(x<<8))&0x00ff00ffu;x=(x|(x<<4))&0x0f0f0f0fu;x=(x|(x<<2))&0x33333333u;x=(x|(x<<1))&0x55555555u;return x|(x<<1);}
struct T{unsigned d=0,g=0,e=0;int l=0;};
T mul(T a,T b){return {a.d^b.d,a.g^b.g,a.e^b.e^dupbits(b.g&a.d),(a.l+b.l)&3};}
T inv(T a){return {a.d,a.g,a.e^dupbits(a.g&a.d),(-a.l)&3};}
T comm(T a,T b){return mul(mul(mul(a,b),inv(a)),inv(b));}
struct SmallGroup{int n;T piv[40]={};U cp[40]={};bool has[40]={};vector<T>list;
 SmallGroup(int n_):n(n_){}
 U proj(T a){return (U)a.d|((U)a.g<<n)|((U)(a.l&1)<<(2*n));}
 void central(T a){assert(!a.d&&!a.g&&!(a.l&1));U v=a.e|((U)(a.l>>1)<<(2*n));while(v){int p=63-__builtin_clzll(v);if(cp[p])v^=cp[p];else{cp[p]=v;return;}}}
 void add(T a){U v=proj(a);while(v){int p=63-__builtin_clzll(v);if(has[p])a=mul(a,inv(piv[p]));else{for(auto b:list)central(comm(a,b));central(mul(a,a));piv[p]=a;has[p]=1;list.push_back(a);return;}v=proj(a);}central(a);}
 vector<T> generators(){vector<T>z=list;for(U x:cp)if(x)z.push_back({0,0,(unsigned)(x&((1ULL<<(2*n))-1)),2*(int)(x>>(2*n))});return z;}
};
struct Bin{U piv[65]={};int rank=0;void add(U a){while(a){int p=63-__builtin_clzll(a);if(piv[p])a^=piv[p];else{piv[p]=a;rank++;return;}}}};
struct Kernel{int n;T piv[16]={};bool has[16]={};vector<T>list,res;Kernel(int m):n(m){}
 void add(T a){while(a.d){int p=31-__builtin_clz(a.d);if(has[p])a=mul(a,inv(piv[p]));else{for(auto b:list)res.push_back(comm(a,b));res.push_back(mul(a,a));piv[p]=a;has[p]=1;list.push_back(a);return;}}res.push_back(a);}
};
int main(){int t=3,K=8;
for(int mask=1;mask<(1<<K);mask++){vector<int>B;for(int p=0;p<K;p++)if(mask>>p&1)B.push_back(p);int m=B.size(),nf=2*m;vector<vector<int>>id(t+1);int n=2;id[0]={1};for(int l=1;l<=t;l++){id[l].assign(1<<l,-1);for(int p:B){int z=p>>(t-l);if(id[l][z]<0)id[l][z]=n++;}}
int N=1<<n;vector<array<int,3>>adj(N);vector<T>edge(N),path(N);vector<int>col(N);
for(int x=0;x<N;x++){int c=x&1;int y=x^(c<<1);for(int l=1;l<=t;l++)for(int p=0;p<(1<<l);p++)if(id[l][p]>=0){int a=l==1?c:((x>>id[l-2][p>>2])&1)^((p>>1)&1);int b=((x>>id[l-1][p>>1])&1)^(p&1);y^=(a|b)<<id[l][p];}
adj[x]={y,y^1,y^1^(c?0:2)};col[y]++;col[y^1]++;col[y^1^(c?0:2)]+=2;
unsigned f=0,g=0,e=0;for(int j=0;j<m;j++){int p=B[j];int a=((x>>id[t-1][p>>1])&1)^(p&1);int b=(x>>id[t][p])&1;for(int k=0;k<2;k++){int actual=b^k;f|=(a|actual)<<(2*j+k);g|=(1^actual)<<(2*j+k);e|=actual<<(4*j+2*k);e|=1u<<(4*j+2*k+1);}}edge[x]={f,g,e,0};}
for(int z:col)assert(z==4);
// Only the base component containing the two canonical starts contributes.
vector<int>dist(N,-1);vector<int>q={0};dist[0]=0;int h=0;for(int i=0;i<(int)q.size();i++){int x=q[i];for(int y:adj[x]){if(dist[y]<0){dist[y]=dist[x]+1;path[y]=mul(path[x],edge[x]);q.push_back(y);}else h=gcd(h,dist[x]+1-dist[y]);}}h=abs(h);assert(dist[1]>=0&&h>0);
SmallGroup G(nf);for(int x:q)for(int y:adj[x]){int d=dist[x]+1-dist[y];assert(d%h==0);T a=mul(mul(path[x],edge[x]),inv(path[y]));a.l=(d/h)&3;G.add(a);}
auto gen=G.generators();
// each old terminal prefix selects at least one child, forming all next topologies
for(unsigned sel=1;sel<(1u<<nf);sel++){bool ok=true;int glob=0;for(int j=0;j<m;j++){int a=(sel>>(2*j))&3;if(!a){ok=false;break;}glob|=a<<(2*B[j]);}if(!ok)continue;
unsigned obs=dupbits(sel);Kernel K(nf);for(T a:gen){a.d&=sel;a.g&=sel;a.e&=obs;K.add(a);}size_t nr=K.res.size();for(T a:K.list)for(size_t i=0;i<nr;i++){T z=comm(a,K.res[i]);if(z.e||z.l)K.res.push_back(z);}int rr=K.list.size();int hp=2;for(T a:K.res){assert(!a.d);if(a.l&1)hp=1;}
Bin sys;for(T a:K.res){assert(a.l%hp==0);sys.add((U)a.e|((U)((a.l/hp)&1)<<32));}
int fbits=2*__builtin_popcount(sel);int pureRank=sys.rank-(sys.piv[32]?1:0); // rank correction actual variable rank computed below
Bin z;for(U a:sys.piv)z.add(a&0xffffffffULL);pureRank=z.rank;
cout<<glob<<" "<<(uint64_t(q.size())<<rr)<<" "<<h*hp<<" "<<fbits<<" "<<pureRank<<" "<<sys.rank<<" "<<gen.size()<<" "<<G.list.size();
for(U a:sys.piv)if(a)cout<<" "<<a;cout<<endl;
}
}
}
