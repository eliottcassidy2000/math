#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using V=array<int,8>;
uint32_t canon(const V& a){
 V p;for(int i=0;i<8;i++)p[i]=i;
 auto d=[&](int i){return popcount((unsigned)a[i]);};
 stable_sort(p.begin(),p.end(),[&](int i,int j){return d(i)<d(j);});
 uint32_t best=UINT32_MAX;
 auto rec=[&](auto&& self,int l)->void{
  if(l==8){
   uint32_t mask=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)mask=(mask<<1)|(a[p[i]]>>p[j]&1);
   best=min(best,mask);return;
  }
  int r=l+1;while(r<8&&d(p[r])==d(p[l]))++r;
  do{self(self,r);}while(next_permutation(p.begin()+l,p.begin()+r));
 };
 rec(rec,0);return best;
}
int main(){
 constexpr int n=8,full=255;
 V base{};for(int i=0;i<n;i++)base[i]|=1<<((i+1)%n);
 vector<pair<int,int>> free;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(!(base[i]>>j&1)&&!(base[j]>>i&1))free.push_back({i,j});
 assert(free.size()==20);
 map<uint32_t,pair<int,V>> hits;
 for(int mask=0;mask<(1<<free.size());mask++){
  V a=base; for(int i=0;i<(int)free.size();i++){auto [u,v]=free[i];if(mask>>i&1)a[u]|=1<<v;else a[v]|=1<<u;}
  int dp[256][n]={};for(int i=0;i<n;i++)dp[1<<i][i]=1;
  for(int s=1;s<full;s++)
   for(int z=s;z;z&=z-1){int i=countr_zero((unsigned)z);
    int c=dp[s][i];if(!c)continue;
    for(int q=a[i]&~s;q;q&=q-1){
     int b=q&-q,j=countr_zero((unsigned)b);dp[s|b][j]+=c;
    }
   }
  int H=0;for(int i=0;i<n;i++)H+=dp[full][i];
  if(H!=63)continue;
  auto& cell=hits[canon(a)];++cell.first;cell.second=a;
 }
 int total=0;
 for(auto [key,cell]:hits){cout<<key<<' '<<cell.first<<" rows";for(int x:cell.second)cout<<' '<<x;cout<<'\n';total+=cell.first;}
 assert(hits.size()==2 && total==16);
 assert(hits.at(16777752).first==8 && hits.at(17039368).first==8);
 cout<<hits.size()<<" classes / "<<total<<" fixed-ring completions\n";
}
