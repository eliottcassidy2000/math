# A reproducible shard of 1,518 shift-15 cap-109 CRT classes

Every row in this shard is a different simultaneous residue assignment for the 28 odd primes through 109. With the start odd, it clears all 161 interior even positions without touching the ten marks. This is a **lower bound** on the number of classes, not a completed census. It is independent of the [global frozen reserve count](https://github.com/eliottcassidy2000/math/blob/b09318bc19c7dd9dbc6304a86576b53c52735263/research/fermat-gilbreath-shift15-global-small-loss-reserves.md), which concerns optimized multiplicities rather than enumerating every class. The [exchange-grown pool](https://github.com/eliottcassidy2000/abstract-structures/blob/fa8b656e1f7bf5fa5a8350a6f1d4cd554addf76b/abstract-concepts/gilbreath-shift-fifteen-560-and-242-seed-exchange-components.md) and this shard need not be nested.

In the graph **induced by these rows**, changing at most two, three, or four prime residues in one move gives respectively **31, 28, 22 components**. There are no one-coordinate edges in this shard. These induced component counts do not assert absence of connecting rows outside it. No primality claim is attached to any row.

### Packed residue rows

The ASCII CSV has SHA-256 `00c0889845d69dc255c95a6a874453ee8edce32501fb7bfa819a63398e4496da`. Each row lists the *half-offset* residues to be covered, in increasing prime order. If the residue at p is r, the odd physical start obeys S≡−2r mod p.

```text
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
```

### Exact replay

```python
import gzip, base64, hashlib, pathlib, itertools
note=pathlib.Path("gilbreath-shift-fifteen-cap109-1518-verified-class-shard.md").read_text()
raw=gzip.decompress(base64.b64decode(note.split("\x60\x60\x60text\n",1)[1].split("\x60\x60\x60",1)[0]))
assert hashlib.sha256(raw).hexdigest()=="00c0889845d69dc255c95a6a874453ee8edce32501fb7bfa819a63398e4496da"
R=[tuple(map(int,l.rstrip(",").split(","))) for l in raw.decode().splitlines()]
P=[p for p in range(3,110,2) if all(p%d for d in range(2,int(p**.5)+1))]
E={0,15,32,54,77,92,125,140,155,170}
X=set(range(1,170))-E
assert len(R)==len(set(R))==1518
for a in R:
 assert len(a)==len(P) and all(0<=r<p and all(e%p!=r for e in E) for p,r in zip(P,a))
 assert all(any(x%p==r for p,r in zip(P,a)) for x in X)
A=[list(range(len(R))) for _ in range(3)]
def root(a,i):
 while a[i]!=i:
  a[i]=a[a[i]]
  i=a[i]
 return i
for i,a in enumerate(R):
 for j,b in enumerate(R[:i]):
  d=0
  for u,v in zip(a,b):
   d+=(u!=v)
   if d>4: break
  assert d!=1
  for k in range(max(2,d)-2,3):
   A[k][root(A[k],i)]=root(A[k],j)
assert [len({root(a,i) for i in range(len(R))}) for a in A]==[31,28,22]
```

### Enumeration program

Adapted from the [sharp integer-cap search](https://github.com/eliottcassidy2000/math/blob/53ca0cd1391ee58ac6487dc68dc09a1871841d2f/research/gilbreath-shift-fifteen-nine-gap-sharp-109-fractional-89.md) to retain all legal residues, even when useless relative to the current uncovered mask, and to emit every successful assignment rather than stop at the first. The shard above is an interrupted prefix, and its validity does not depend on this enumerator finishing. It can be extended by running the same program to completion.

```cpp
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include <unordered_set>
#include <cstdint>
#include <string>
using namespace std;
using Q=uint64_t;
struct Bits {Q a=0,b=0,c=0; bool operator==(Bits x)const{return a==x.a&&b==x.b&&c==x.c;} };
Bits operator&(Bits a,Bits b){return {a.a&b.a,a.b&b.b,a.c&b.c};}
Bits operator|(Bits a,Bits b){return {a.a|b.a,a.b|b.b,a.c|b.c};}
Bits operator~(Bits a){return {~a.a,~a.b,~a.c};}
bool nz(Bits a){return a.a||a.b||a.c;}
int pc(Bits a){return __builtin_popcountll(a.a)+__builtin_popcountll(a.b)+__builtin_popcountll(a.c);}
void setb(Bits& a,int v){if(v<64)a.a|=1ull<<v;else if(v<128)a.b|=1ull<<(v-64);else a.c|=1ull<<(v-128);}
struct Key { Bits u;uint32_t s;bool operator==(const Key& x)const{return s==x.s&&u==x.u;}};
struct Hash {size_t operator()(const Key& x)const{return x.u.a*0x9e3779b97f4a7c15ull+x.u.b*0xbf58476d1ce4e5b9ull+x.u.c*0x94d049bb133111ebull+x.s*0x9bf29ce5ull;}};
struct Opt{int r;Bits m;};
vector<vector<Opt>> O; vector<int>P;
unordered_set<Key,Hash> seen;
int w[5][192],W,K;
vector<pair<int,int>> ans;
unsigned long long nodes;
int tab[5][24][256];
int wt(const Bits &m,int j){int z=0;for(int b=0;b<8;b++){z+=tab[j][b][m.a>>(8*b)&255];z+=tab[j][b+8][m.b>>(8*b)&255];z+=tab[j][b+16][m.c>>(8*b)&255];}return z;}
struct Candidate{Bits y;int r;array<int,5>cost;};
bool run(Bits u,uint32_t S,array<int,5>T){
 if(!S){if(nz(u))return false;auto A=ans;sort(A.begin(),A.end());for(auto [p,r]:A)cout<<r<<",";cout<<std::endl;return true;}
 ++nodes;if(nodes%200000==0)cerr<<nodes<<" "<<seen.size()<<"\n";
 if(seen.count({u,S}))return false;
 array<int,5> maxima{};array<array<int,5>,32> Qm{};array<vector<Candidate>,32> C;
 for(uint32_t L=S;L;L&=L-1){
  int j=__builtin_ctz(L);auto &Lx=C[j];auto &Mm=Qm[j];
  for(const auto &o:O[j]){
   const Bits y=u&o.m;
   Candidate x{y,o.r,{}};x.cost[0]=pc(y); Mm[0]=max(Mm[0],x.cost[0]);
   for(int k=1;k<W;k++){x.cost[k]=wt(y,k);Mm[k]=max(Mm[k],x.cost[k]);}Lx.push_back(x);
  }

  for(int k=0;k<W;k++)maxima[k]+=Mm[k];
 }
 array<int,5>d;for(int k=0;k<W;k++){d[k]=maxima[k]-T[k];if(d[k]<0)goto fail;}
 {
  Bits U{};int best=-1;size_t size=10000;vector<Candidate> chosen;
  for(uint32_t L=S;L;L&=L-1){
   int j=__builtin_ctz(L);auto &A=C[j];
   A.erase(remove_if(A.begin(),A.end(),[&](const Candidate &x){for(int k=0;k<W;k++)if(Qm[j][k]-x.cost[k]>d[k])return true;U=U|x.y;return false;}),A.end());
   if(A.empty())goto fail;
   if(A.size()<size){size=A.size();best=j;}
  }
  if(!(u==U))goto fail;
  auto &A=C[best];sort(A.begin(),A.end(),[](const Candidate &a,const Candidate &b){return a.cost==b.cost?a.r<b.r:a.cost>b.cost;});
  bool any=false;
  for(auto &x:A){auto V=T;for(int k=0;k<W;k++)V[k]-=x.cost[k];ans.push_back({P[best],x.r});any=run(u&~x.y,S^(1u<<best),V)||any;ans.pop_back();}
  if(any)return true;
 }
 fail:
 if(seen.size()<3500000)seen.insert({u,S});
 return false;
}
int main(){
 const vector<int> M={0,15,32,54,77,92,125,140,155,170};
 vector<int> X;for(int i=1;i<M.back();i++)if(find(M.begin(),M.end(),i)==M.end())X.push_back(i);
 const vector<vector<int>> weights={{0,948,0,0,807,854,0,489,1344,0,621,1053,0,986,0,0,0,0,1036,214,0,896,0,0,1065,1584,0,0,1477,0,649,0,994,1426,0,0,1821,0,803,978,0,886,0,0,1123,671,0,305,1443,0,932,0,312,1888,0,0,1800,0,1533,1790,0,1327,0,0,0,1803,0,230,2324,0,1287,2103,0,2114,0,0,1106,0,555,2193,0,1076,0,0,1427,2081,0,2177,0,1513,1424,0,133,2147,0,0,2286,0,1576,2079,0,1177,0,0,982,2212,0,0,2157,0,0,2326,0,1140,1781,0,0,1551,0,1255,0,375,0,0,616,1953,0,801,1617,0,825,756,0,0,0,0,1855,0,0,1272,0,689,0,0,763,1895,0,748,0,282,2136,0,0,1767,0,0,864,0,373,141,0},{0,878,0,0,682,784,0,514,1277,0,670,1032,0,928,0,0,0,0,985,250,0,859,0,0,1041,1566,0,0,1313,0,710,0,973,1393,0,0,1763,0,786,821,0,964,1030,0,1086,891,0,338,1479,0,899,0,554,1903,0,0,1779,0,1478,1733,0,1323,0,0,214,1838,0,347,2316,0,1254,2126,0,2082,0,0,1260,0,674,2195,0,1013,0,0,1338,1810,0,2199,0,1453,1306,0,80,2143,0,0,2268,0,1480,1996,0,1107,0,0,919,2277,0,0,2155,0,102,2220,0,1067,1669,0,0,1576,0,1282,0,493,193,0,530,1918,0,664,1602,0,764,744,0,0,0,0,1804,0,0,1309,0,601,0,0,647,1873,0,1010,0,340,2060,0,0,1698,0,0,807,0,290,203,0},{0,809,0,0,648,703,0,610,1176,0,736,977,0,826,0,0,0,0,918,508,0,937,0,0,967,1537,0,214,1386,0,965,110,1079,1346,0,0,1590,0,928,1089,0,1076,1250,0,1220,1199,0,509,1584,0,1069,0,929,1886,0,0,1864,0,1319,1843,0,1482,0,0,113,1951,0,426,2240,0,1261,2246,0,2026,0,0,1385,0,747,2134,37,896,0,0,1214,1958,0,2211,0,1378,1482,0,214,2162,0,0,2143,0,1248,1996,0,1062,0,0,818,2146,0,0,2002,0,275,2053,0,860,1702,0,0,1753,0,1294,0,521,310,265,483,1740,0,478,1379,0,698,760,0,31,0,0,1598,0,0,1096,0,382,0,0,403,1612,0,906,0,109,1653,0,0,1489,0,0,807,0,220,337,0},{0,384,0,0,701,468,0,599,1001,0,664,944,0,747,0,0,134,0,977,546,0,1001,0,0,977,1323,0,326,1266,0,882,208,1106,1278,0,0,1404,0,1024,1015,0,1126,904,0,1254,1244,0,704,1333,0,1129,0,1112,1657,0,256,1726,0,1342,1726,0,1403,0,0,562,1852,0,750,1979,0,1365,1979,0,1934,0,0,1339,0,902,1979,104,1060,0,0,1368,1673,0,1979,0,1357,1432,0,545,1979,0,0,1955,0,1346,1853,0,1084,0,0,978,1979,0,291,1850,0,464,1830,0,908,1702,0,0,1600,0,1304,0,586,815,284,656,1702,0,656,1368,0,701,838,0,260,0,0,1553,0,0,1250,0,448,0,0,448,1425,0,1193,0,322,1466,0,175,1405,0,0,734,0,230,314,0}};
 int n=X.size();W=1+weights.size();
 for(int j=1;j<W;j++)for(int i=0;i<n;i++)w[j][i]=weights[j-1][i];
 for(int j=1;j<W;j++)for(int k=0;k<24;k++)for(int r=1;r<256;r++)tab[j][k][r]=tab[j][k][r&(r-1)]+w[j][8*k+__builtin_ctz((unsigned)r)];
 for(int p=3;p<=109;p++){
  bool prime=true;for(int a=2;a*a<=p;a++)if(p%a==0)prime=false;
  if(!prime)continue;
  P.push_back(p);vector<Opt>L;
  for(int r=0;r<p;r++){
   bool ok=true;for(int x:M)if(x%p==r)ok=false;if(!ok)continue;
   Bits m;for(int j=0;j<n;j++)if(X[j]%p==r)setb(m,j);L.push_back({r,m});
  }O.push_back(L);
 }
 K=P.size();Bits m;for(int i=0;i<n;i++)setb(m,i);
 array<int,5>T{};T[0]=n;for(int j=1;j<W;j++)T[j]=wt(m,j);
 run(m,(1ull<<K)-1,T); cerr<<"Exhausted "<<nodes<<" nodes\n";
}

```
