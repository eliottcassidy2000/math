// Certificate invocation: /tmp/collatz_scan 14 240 120
// Arrays are for finite runs with 4*steps < 65536.
// c++ -O3 -std=c++17 collatz_15_visible_cycle_scan_20261211.cpp -o /tmp/collatz_scan
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;
int ix(int x){return x-x/3-1;}
int main(int argc,char** argv){
 int d=argc>1?stoi(argv[1]):14, steps=argc>2?stoi(argv[2]):200;
 int M=1;for(int i=0;i<d;++i)M*=3;
 int N=2*M, P=3*M, K=N/3;
 vector<int> to(N),take(N,-1);
 for(int j=0,u=1;j<N;++j){
  if(u%3==1&&((u-1)/3)%3)take[j]=ix((u-1)/3);
  u=(u+(u&1)*P)/2;to[j]=ix(u%M);
 }
 vector<uint16_t> a(K),b(K);
 map<int,vector<uint16_t>> old;
 vector<int> requested;for(int k=3;k<argc;++k)requested.push_back(stoi(argv[k]));
 if(requested.empty())requested={90,100,110,115,120,125,130,140};
 int up=-1000000000,loBudget=1000000000;
 for(int i=0;i<=steps;++i){
   auto [lo,hi]=minmax_element(a.begin(),a.end());
   const int w=*hi-*lo+4;
   up=max(up,120*int(*hi)-254*i); loBudget=min(loBudget,120*int(*hi)-253*i);
   if(i==steps)cout<<"intercepts "<<up<<" "<<loBudget<<endl;
   if(i%10==0||i==steps)cout<<"range "<<i<<" "<<*lo<<" "<<*hi<<endl;
   for(auto& [j,z]:old) {
     int diff=int(a[0])-int(z[0]), l=diff,u=diff;
     for(int x=1;x<K;++x){int t=int(a[x])-int(z[x]);l=min(l,t);u=max(u,t);}
     if(l==u){cout<<"identity "<<d<<" "<<j<<" "<<i<<" "<<l<<" "<<*lo<<" "<<*hi<<endl;return 0;}
     if(i==steps)cout<<"spread "<<j<<" "<<i<<" "<<l<<" "<<u<<endl;
   }
   if(find(requested.begin(),requested.end(),i)!=requested.end())old.emplace(i,a);
   if(i==steps)break;
   int v=1000000000;
   for(int j=N-w;j<N;++j){int k=take[j];if(k>=0)v=min(v,int(a[k]));++v;}
   fill(b.begin(),b.end(),0);
   for(int j=0;j<N;++j){int k=take[j];if(k>=0)v=min(v,int(a[k]));++v;auto& t=b[to[j]];if(v>t)t=v;}
   swap(a,b);
 }
}
