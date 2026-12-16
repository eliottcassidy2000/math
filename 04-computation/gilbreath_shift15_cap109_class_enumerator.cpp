// Exhaustive labeled CRT-cover enumerator; no completed global census asserted.
// Uses the exact integer residual-weight certificates in math commit
// 53ca0cd1391ee58ac6487dc68dc09a1871841d2f. Modified to emit all legal
// residue vectors and propagate weight exclusions. Half-offset coordinates.
// Build: c++ -O3 -std=c++17 gilbreath_shift15_cap109_class_enumerator.cpp -o census
// A global count is certified only after the TOTAL line is emitted.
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
unsigned long long nodes, wins;
int tab[5][24][256];
int wt(const Bits &m,int j){int z=0;for(int b=0;b<8;b++){z+=tab[j][b][m.a>>(8*b)&255];z+=tab[j][b+8][m.b>>(8*b)&255];z+=tab[j][b+16][m.c>>(8*b)&255];}return z;}
struct Candidate{Bits y;int r;array<int,5>cost;};
bool run(Bits u,uint32_t S,array<int,5>T,const vector<vector<Opt>>& allowed){
 if(!S){if(nz(u))return false;++wins;cout<<"ROW ";auto z=ans;sort(z.begin(),z.end());for(auto [p,r]:z)cout<<p<<":"<<r<<",";cout<<"\n";return true;}
 if(seen.count({u,S}))return false;
 ++nodes;if(nodes%200000==0)cerr<<nodes<<" "<<seen.size()<<"\n";
 
 array<int,5> maxima{};array<array<int,5>,32> Qm{};array<vector<Candidate>,32> C;
 for(uint32_t L=S;L;L&=L-1){
  int j=__builtin_ctz(L);auto &Lx=C[j];auto &Mm=Qm[j];
  for(const auto &o:allowed[j]){
   const Bits y=u&o.m;
   Candidate x{y,o.r,{}};x.cost[0]=pc(y); Mm[0]=max(Mm[0],x.cost[0]);
   for(int k=1;k<W;k++){x.cost[k]=wt(y,k);Mm[k]=max(Mm[k],x.cost[k]);}Lx.push_back(x);
  }
  for(int k=0;k<W;k++)maxima[k]+=Mm[k];
 }
 array<int,5>d{};
 {
  Bits U{};int best=-1;size_t size=10000;
  bool changed=true;
  while(changed){
   changed=false;
   for(int k=0;k<W;k++){d[k]=maxima[k]-T[k];if(d[k]<0)goto fail;}
   U={};best=-1;size=10000;
   for(uint32_t L=S;L;L&=L-1){
    int j=__builtin_ctz(L);auto &A=C[j];auto before=A.size();
    A.erase(remove_if(A.begin(),A.end(),[&](const Candidate &x){for(int k=0;k<W;k++)if(Qm[j][k]-x.cost[k]>d[k])return true;U=U|x.y;return false;}),A.end());
    if(A.empty())goto fail;
    if(A.size()!=before)changed=true;
    if(A.size()<size){size=A.size();best=j;}
   }
   if(!(u==U))goto fail;
   if(changed){
    maxima={};
    for(uint32_t L=S;L;L&=L-1){int j=__builtin_ctz(L);Qm[j]={};
     for(const auto&x:C[j])for(int k=0;k<W;k++)Qm[j][k]=max(Qm[j][k],x.cost[k]);
     for(int k=0;k<W;k++)maxima[k]+=Qm[j][k];}
   }
  }
  vector<vector<Opt>> next(P.size());for(uint32_t L=S;L;L&=L-1){int j=__builtin_ctz(L);for(const auto &x:C[j])next[j].push_back({x.r,x.y});}
  auto &A=C[best];sort(A.begin(),A.end(),[](const Candidate &a,const Candidate &b){return a.cost>b.cost;});
  bool any=false;for(auto &x:A){auto V=T;for(int k=0;k<W;k++)V[k]-=x.cost[k];ans.push_back({P[best],x.r});if(run(u&~x.y,S^(1u<<best),V,next))any=true;ans.pop_back();}if(any)return true;
 }
 fail:
 if(seen.size()<5000000)seen.insert({u,S});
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
   Bits m;for(int j=0;j<n;j++)if(X[j]%p==r)setb(m,j);if(nz(m))L.push_back({r,m});
  }O.push_back(L);
 }
 K=P.size();Bits m;for(int i=0;i<n;i++)setb(m,i);
 array<int,5>T{};T[0]=n;for(int j=1;j<W;j++)T[j]=wt(m,j);
 run(m,(1ull<<K)-1,T,O);cout<<"TOTAL "<<wins<<" NODES "<<nodes<<"\n";
}
