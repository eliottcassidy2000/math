# Nine prescribed gaps at shift 15: sharp integer cover 109, fractional cover 89

The [shift-15 bracket](https://github.com/eliottcassidy2000/math/blob/dad8e01b10abe865db350a5140a1d438d9b91613/research/gilbreath-shift-fifteen-nine-gap-crt-cap-bracket.md) gives an integer cover through 109 and a fractional obstruction through 83. Both ends can be closed: the **exact integer cap is 109** and the **exact fractional cap is 89**. This concerns the first shift eligible for nine prescribed gaps of the cap-18 reflected pattern. It is not a ten-prime witness.

The ten marked half-offsets are `0,15,32,54,77,92,125,140,155,170`. An odd start clears all unmarked integers in their span if its half-offset residue class at each odd prime covers the even offsets left after parity. One optimal start class is
```
12724429213776792441006990903968853504497989
mod 279734996817854936178276161872067809674997230.
```

## Integer certificate and fractional votes

For the fractional lower bound, the explicit nonnegative weight vector on the 160 unmarked half-offsets sums to **99,998**. The sum of the maximum reachable weights, one maximum per prime through 83, is **98,054**. No share of votes can beat that bound. At 89 the integer tickets below use at most 100,000 votes per prime and supply at least **100,538** votes to each unmarked site. The largest available prime after 83 is 89, so this is sharp in the fractional model.

The same check verifies a genuine one-residue-per-prime cover through 109 and checks its stated CRT class.

```js
const weights=[0,948,0,0,807,854,0,489,1344,0,621,1053,0,986,0,0,0,0,1036,214,0,896,0,0,1065,1584,0,0,1477,0,649,0,994,1426,0,0,1821,0,803,978,0,886,0,0,1123,671,0,305,1443,0,932,0,312,1888,0,0,1800,0,1533,1790,0,1327,0,0,0,1803,0,230,2324,0,1287,2103,0,2114,0,0,1106,0,555,2193,0,1076,0,0,1427,2081,0,2177,0,1513,1424,0,133,2147,0,0,2286,0,1576,2079,0,1177,0,0,982,2212,0,0,2157,0,0,2326,0,1140,1781,0,0,1551,0,1255,0,375,0,0,616,1953,0,801,1617,0,825,756,0,0,0,0,1855,0,0,1272,0,689,0,0,763,1895,0,748,0,282,2136,0,0,1767,0,0,864,0,373,141,0], tickets=[[3,1,100000],[5,1,54324],[5,3,45675],[7,3,100000],[11,2,28511],[11,3,30019],[11,6,24371],[11,7,17096],[13,3,26356],[13,4,4476],[13,5,23545],[13,7,13158],[13,9,24796],[13,11,7667],[17,1,1257],[17,5,41742],[17,8,18430],[17,10,542],[17,12,18163],[17,13,19862],[19,4,17164],[19,8,2732],[19,10,28578],[19,12,21422],[19,14,30103],[23,1,9082],[23,4,22672],[23,5,29121],[23,6,21846],[23,19,17089],[23,21,186],[29,2,56017],[29,14,2471],[29,17,41510],[31,10,34909],[31,11,21502],[31,12,6729],[31,27,36857],[37,8,542],[37,9,6950],[37,10,11403],[37,11,1492],[37,12,16382],[37,20,10955],[37,21,29308],[37,25,1994],[37,33,11022],[37,36,9945],[41,9,24408],[41,11,15555],[41,12,25474],[41,21,16723],[41,30,16115],[41,35,1721],[43,9,30495],[43,19,40863],[43,30,12763],[43,31,15293],[43,33,583],[47,8,3900],[47,10,37530],[47,18,50036],[47,25,8532],[53,5,6133],[53,8,29260],[53,9,13891],[53,26,857],[53,31,43408],[53,47,6448],[59,1,20886],[59,13,17098],[59,14,762],[59,19,25555],[59,26,11163],[59,34,3343],[59,35,7702],[59,36,6252],[59,41,7235],[61,1,9973],[61,14,37185],[61,23,19375],[61,41,4073],[61,53,29392],[67,26,4540],[67,35,36553],[67,44,9837],[67,47,23725],[67,65,25342],[71,2,16013],[71,7,28769],[71,20,20787],[71,39,34429],[73,20,3913],[73,26,29656],[73,44,66430],[79,20,51728],[79,23,18328],[79,65,5341],[79,74,24601],[83,1,6526],[83,12,12369],[83,27,37736],[83,69,43366],[89,30,47324],[89,60,23639],[89,63,29036]], witness=[[3,1],[5,3],[7,3],[11,6],[13,5],[17,5],[19,4],[23,12],[29,2],[31,7],[37,21],[41,29],[43,36],[47,26],[53,20],[59,27],[61,41],[67,47],[71,4],[73,11],[79,65],[83,51],[89,30],[97,62],[101,9],[103,14],[107,74],[109,71]];
const E=[0,15,32,54,77,92,125,140,155,170];
const X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime);
const sum=L=>L.reduce((a,b)=>a+b,0);
const check=x=>{if(!x)throw Error("certificate failed");};
const legal=(p,r)=>r>=0&&r<p&&E.every(x=>x%p!==r);
check(sum(weights)===99998&&sum(P.filter(p=>p<=83).map(p=>Math.max(...Array.from({length:p},(_,i)=>i).filter(r=>legal(p,r)).map(r=>sum(X.map((x,i)=>x%p===r?weights[i]:0))))))===98054);
check(tickets.every(([p,r,k])=>P.includes(p)&&p<=89&&legal(p,r)&&k>=0&&Number.isInteger(k)));
check(P.every(p=>sum(tickets.filter(x=>x[0]===p).map(x=>x[2]))<=100000));
check(Math.min(...X.map(x=>sum(tickets.filter(([p,r])=>x%p===r).map(x=>x[2]))))===100538);
const s=12724429213776792441006990903968853504497989n,Q=279734996817854936178276161872067809674997230n;
check(s%2n===1n&&Q===P.reduce((a,b)=>a*BigInt(b),2n));
check(new Set(witness.map(x=>x[0])).size===witness.length&&witness.every(([p,r])=>P.includes(p)&&legal(p,r)&&(s+2n*BigInt(r))%BigInt(p)===0n));
check(X.every(x=>witness.some(([p,r])=>x%p===r)));

```

## Independent exhaustive exclusion of the integer cap 107

At an intermediate search node, the exact state is its uncovered mask and the set of unassigned primes. For each weight vector, total residual demand is bounded by the sum of per-prime maximum reachable weights. A prospective residue at one prime can be dropped if the loss against that prime's maximum exceeds the global surplus for any of the weights. If the remaining legal masks do not even have full union, reject the node. Otherwise choose one prime and enumerate its surviving residue classes. If a prime offers any nonempty row, empty choices may be ignored in this **existence** test: adding a legal nonempty row cannot remove any coverage and does not hit a marked endpoint. Repeated state keys can only be reused after their descendants have been ruled out. The integer replay below visits **113,324 nodes** and returns false. Its nonnegative weights are only pruning certificates; no optimizer or tolerance is used. Thus the next integer cap, 109, is exact.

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
 if(!nz(u))return true;
 if(!S)return false;
 ++nodes;if(nodes%200000==0)cerr<<nodes<<" "<<seen.size()<<"\n";
 if(seen.count({u,S}))return false;
 array<int,5> maxima{};array<array<int,5>,32> Qm{};array<vector<Candidate>,32> C;
 for(uint32_t L=S;L;L&=L-1){
  int j=__builtin_ctz(L);auto &Lx=C[j];auto &Mm=Qm[j];
  for(const auto &o:O[j]){
   const Bits y=u&o.m;if(!nz(y))continue;
   Candidate x{y,o.r,{}};x.cost[0]=pc(y); Mm[0]=max(Mm[0],x.cost[0]);
   for(int k=1;k<W;k++){x.cost[k]=wt(y,k);Mm[k]=max(Mm[k],x.cost[k]);}Lx.push_back(x);
  }
  if(Lx.empty())return run(u,S^(1u<<j),T);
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
  auto &A=C[best];sort(A.begin(),A.end(),[](const Candidate &a,const Candidate &b){return a.cost>b.cost;});
  for(auto &x:A){auto V=T;for(int k=0;k<W;k++)V[k]-=x.cost[k];if(run(u&~x.y,S^(1u<<best),V)){ans.push_back({P[best],x.r});return true;}}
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
 for(int p=3;p<=107;p++){
  bool prime=true;for(int a=2;a*a<=p;a++)if(p%a==0)prime=false;
  if(!prime)continue;
  P.push_back(p);vector<Opt>L;
  for(int r=0;r<p;r++){
   bool ok=true;for(int x:M)if(x%p==r)ok=false;if(!ok)continue;
   Bits m;for(int j=0;j<n;j++)if(X[j]%p==r)setb(m,j);if(nz(m))L.push_back({r,m});
  }O.push_back(L);
 }
 K=P.size();Bits m;for(int i=0;i<n;i++)setb(m,i);
 array<int,5>T{};T[0]=n;for(int j=1;j<W;j++)T[j]=wt(m,j);
 if(run(m,(1ull<<K)-1,T))return 1;
 cout<<"Excluded 107 in "<<nodes<<" nodes\n";
}
```

This places the first nine-gap shift one step beyond the [eight-gap shift-12 witnesses](https://github.com/eliottcassidy2000/math/blob/8f704d1b9ea7775343d830e9b7a80762b9d1dcc4/research/gilbreath-shift-twelve-first-certified-eight-gap-packet.md) in the shared-cover model. The open step is simultaneous primality of the ten marked endpoints, not compositeness of the intervening positions.
