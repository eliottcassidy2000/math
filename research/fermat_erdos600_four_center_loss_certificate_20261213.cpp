#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <queue>
#include <set>
#include <tuple>
#include <vector>
using namespace std;
int pc(int x){return __builtin_popcount(x);}
int A[]={0,19,7,3,1}, tags[32][4], vals[32], delta[24], lb[25];
vector<tuple<int,int,int>> bad, tight; // tight stores left type, right type, shared center
vector<tuple<int,int,int>> extra;
vector<int> forest[32];
set<pair<int,int>> found;
long long tried=0, completed=0;
int mod5(int x){return ((x%5)+5)%5;}
void finish(int idx,int b,int c,int cost){
 if(idx==(int)extra.size()){
  if(b%2==0&&c%2==0)found.emplace(mod5((b+c)/2),cost);
  return;
 }
 auto [v,L,w]=extra[idx];
 for(int j=0;j<=L&&cost+j*w<=18;j++)
  finish(idx+1,b+j*(v<16),c+j*(v>=16),cost+j*w);
}
void checkCycle(int cost){
 int n[32];copy(vals,vals+32,n);
 for(int u=0;u<32;u++)if(n[u]==999&&!forest[u].empty()){
  queue<int> q;q.push(u);n[u]=0;
  while(!q.empty()){
   int x=q.front();q.pop();
   for(int k:forest[x]){
    auto [s,t,i]=tight[k];int w=x==s?t:s, y=n[x]+(x==s?-delta[k]:delta[k]);
    if(n[w]==999){n[w]=y;q.push(w);}else if(n[w]!=y)return;
   }
  }
 }
 completed++;int b=0,c=0;
 for(int u=0;u<32;u++)if(n[u]!=999){if(u<16)b+=n[u];else c+=n[u];}
 finish(0,b,c,cost);
}
void match(int j,int cost){
 if(cost+lb[j]>18)return;
 if(j==(int)tight.size()){checkCycle(cost);return;}
 auto [s,t,i]=tight[j];
 int c=A[pc(s)],d=A[pc(t%16)], k=tags[s][i]-tags[t][i];
 for(int u=0;cost+u*c+lb[j+1]<=18;u++)
  for(int v=(k+u)&1;cost+u*c+v*d+lb[j+1]<=18;v+=2){
   delta[j]=(k+u-v)/2;match(j+1,cost+u*c+v*d);
  }
}
void check(int cost){
 tried++;fill(vals,vals+32,999);extra.clear();
 for(int v=1;v<32;v++){
  int s=v%16,z=pc(s);if(z!=1&&z!=4)continue;
  int mx=0,mn=999,sum=0;
  for(int i=0;i<4;i++)if((s>>i)&1){mx=max(mx,tags[v][i]);mn=min(mn,tags[v][i]);sum+=tags[v][i];}
  int n=(mx+1)/2;if(n>mn)return;
  vals[v]=n;cost+=(2*z*n-sum)*A[z];if(cost>18)return;
  if(mn>n)extra.emplace_back(v,mn-n,2*z*A[z]);
 }
 lb[tight.size()]=0;
 for(int j=(int)tight.size()-1;j>=0;j--){
  auto [s,t,i]=tight[j];lb[j]=lb[j+1]+(((tags[s][i]-tags[t][i])&1)?min(A[pc(s)],A[pc(t%16)]):0);
 }
 match(0,cost);
}
void enumerate(int at,int cost){
 check(cost);
 for(int j=at;j<(int)bad.size();j++){
  auto [d,s,t]=bad[j];if(cost+d>18)break;
  for(int i=0;i<4;i++)if(((s&t)>>i)&1){++tags[s][i];++tags[t+16][i];}
  enumerate(j,cost+d);
  for(int i=0;i<4;i++)if(((s&t)>>i)&1){--tags[s][i];--tags[t+16][i];}
 }
}
int main(){
 for(int s=1;s<16;s++)for(int t=1;t<16;t++){
  int j=pc(s&t);if(!j||j>2)continue;
  int cost=j*(A[pc(s)]+A[pc(t)])-10;
  if(cost==0){forest[s].push_back(tight.size());forest[t+16].push_back(tight.size());tight.emplace_back(s,t+16,__builtin_ctz(s&t));}
  else if(cost<=18)bad.emplace_back(cost,s,t);
 }
 assert(tight.size()==24);sort(bad.begin(),bad.end());
 enumerate(0,0);
 printf("%lld bad multisets, %lld consistent core profiles\n",tried,completed);
 for(auto [r,c]:found)printf("(%d,%d) ",r,c);
 puts("");
 assert((found==set<pair<int,int>>{{0,0},{0,10},{1,16}}));
}