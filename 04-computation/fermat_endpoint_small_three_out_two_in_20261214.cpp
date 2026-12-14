#include <algorithm>
#include <bitset>
#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
using namespace std;
using u128=bitset<512>;
constexpr int P=2521,N=1260,B=(P+63)/64,T=79;
int powm(int a,int n,int p){long r=1;for(;n;n>>=1,a=(long)a*a%p)if(n&1)r=r*a%p;return r;}
vector<int> bank={3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,182,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513};
vector<int> must={513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961};
array<array<uint64_t,B>,N> row{};
bool get(int i,int k){return row[i][k/64]>>(k%64)&1;}
int main(int argc, char **argv){
 const vector<array<int,3>> J={{90,182,759},{41,920,130},{681,920,572},{398,2103,779},{2103,2269,469},{2103,2269,1796}};
 const int seed=argc>1?atoi(argv[1]):-1;
 if(seed==6)bank={7,24,26,31,35,41,42,63,74,75,79,98,99,112,113,116,119,143,145,149,151,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1944,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2177,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513};
 if(seed>=0&&seed<6){const auto[x,y,z]=J[seed];bank.erase(find(bank.begin(),bank.end(),x));bank.erase(find(bank.begin(),bank.end(),y));bank.push_back(z);}
 
 vector<int> sq(P);for(int x=0;x<P;x++)sq[(long)x*x%P]=1;
 for(int i=0;i<N;i++){int n=i+8,a=powm(2,powm(2,n-1,1260),P),c=powm(2,2*n+3,P),F=((long)a*a+1)%P,x=(a+1)%P;
  for(int k=0;k<P;k++){if(sq[((long)x*x-F+P)%P])row[i][k/64]|=1ULL<<(k%64);x+=c;if(x>=P)x-=P;}}
 while(true){
  array<uint64_t,B> use{},unused{};for(int k:bank)use[k/64]|=1ULL<<(k%64);
  for(int j=0;j<B;j++)unused[j]=~use[j];unused[B-1]&=(1ULL<<(P%64))-1;
  vector<pair<int,int>> H;u128 L=0,M=0,U=0;
  int e=0,alt=999,min=999;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)if((j-i)%4){int d=0;
   for(int x=0;x<B;x++)d+=__builtin_popcountll((row[i][x]^row[j][x])&use[x]);
   if((j-i)%4!=2){alt=std::min(alt,d);continue;}
   min=std::min(min,d);
   if(d<=T+2){if(e>=512){cout<<"too many rows "<<e<<"\n";return 2;}
    H.push_back({i,j});if(d==T)L|=(u128)1<<e;else if(d==T+1)M|=(u128)1<<e;else if(d==T+2)U|=(u128)1<<e;else return 3;e++;
   }
  }
  if(alt<43||min<T)return 4;
  cout<<"size "<<bank.size()<<" near "<<H.size()<<" min "<<min<<" adjacent "<<alt<<"\n"<<flush;
  vector<int> C;for(int i:bank)if(find(must.begin(),must.end(),i)==must.end())C.push_back(i);
  vector<u128> sig(P);vector<array<uint64_t,B>> idx(e);
  for(int j=0;j<e;j++)for(int i=0;i<P;i++)if(get(H[j].first,i)!=get(H[j].second,i)){sig[i]|=(u128)1<<j;idx[j][i/64]|=1ULL<<(i%64);}
  long long tri=0,pairs=0;
  bool found=false;
  for(int i=0;i<(int)C.size()&&!found;i++)for(int j=i+1;j<(int)C.size()&&!found;j++)for(int k=j+1;k<(int)C.size()&&!found;k++){
   const u128 a=sig[C[i]],b=sig[C[j]],c=sig[C[k]],three=a&b&c;
   if((three&L).any())continue;
   const u128 two=(a&b)|(a&c)|(b&c),D2=(two&L)|(three&M),D1=((a|b|c)&L)|(two&M)|(three&U);
   tri++;auto J=unused;
   for(int r=D2._Find_first();r<512;r=D2._Find_next(r)){for(int v=0;v<B;v++)J[v]&=idx[r][v];}
   vector<int> W;
   for(int r=0;r<B;r++)for(uint64_t z=J[r];z;z&=z-1)W.push_back(r*64+__builtin_ctzll(z));
   for(int r=0;r<(int)W.size()&&!found;r++)for(int t=r+1;t<(int)W.size();t++){
    if(((sig[W[r]]|sig[W[t]])&D1)!=D1)continue;
    auto b=bank;for(int d:{i,j,k})b.erase(find(b.begin(),b.end(),C[d]));b.push_back(W[r]);b.push_back(W[t]);
    bank=b;found=true;pairs++;cout<<"move "<<C[i]<<" "<<C[j]<<" "<<C[k]<<" to "<<W[r]<<" "<<W[t]<<" after "<<tri<<" tri\n"<<flush;break;
   }
  }
  if(!found){cout<<"no more after "<<tri<<" tri\n";break;}
 }
 sort(bank.begin(),bank.end());for(int k:bank)cout<<k<<",";cout<<"\n";
}
