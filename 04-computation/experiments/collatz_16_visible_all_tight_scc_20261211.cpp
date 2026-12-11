// Exact fully labeled 16-visible-digit tight-edge census.
// Replay: c++ -O3 -std=c++17 this.cpp -o replay && ./replay
// Retained-state reverse-doubling indexing adapted from the archived policy-attractor replay.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <array>
#include <map>
using namespace std;
int ix(int x){return x-x/3-1;}
const int inf=1000000000;
int main(){
 int M=14348907,K=2*M/3,N=3*K,P=3*M;
 vector<int> take(K),order(K);
 for(int j=0,u=1;j<K;++j){u=(u+(u&1)*P)/2;order[ix(u%M)]=j;}
 for(int j=0,u=1,k=0;j<N;++j){if(j%6==2||j%6==4)take[k++]=order[ix((u-1)/3)];u=(u+(u&1)*P)/2;}
 vector<int>().swap(order);
 auto go=[&](auto const& A,auto &B,int cost,int sub){
  auto [lo,hi]=minmax_element(A.begin(),A.end());int w=(int(*hi)-int(*lo))/cost+5;int v=inf;
  for(int j=N-w;j<N;j++){int r=j%6;if(r==2||r==4)v=min(v,int(A[take[2*(j/6)+(r==4)]]));v+=cost;}
  const int *tk=take.data();
  for(int lane=0;lane<3;lane++)for(int j=0;j<K;j+=6){
   auto put=[&](int k){v+=cost;int x=v-sub;if(!lane||x>B[k])B[k]=x;};
   put(j);put(j+1);v=min(v,int(A[*tk++]));put(j+2);put(j+3);
   v=min(v,int(A[*tk++]));put(j+4);put(j+5);
  }
 };
 vector<int> phi(K,inf),newp(K);
 {
  vector<uint16_t> a(K),b(K),saved;
  for(int n=0;n<=326;n++){
   if(n==283)saved=a;
   if(n>=283&&n<326)for(int i=0;i<K;i++)phi[i]=min(phi[i],43*int(a[i])-90*(n-283));
   if(n<326){go(a,b,1,0);swap(a,b);}
  }
  for(int i=0;i<K;i++)assert(a[i]==saved[i]+90);
 }
 for(int t=0;;t++){
  go(phi,newp,43,90);int delta=0;
  for(int i=0;i<K;i++){assert(newp[i]<=phi[i]);delta=max(delta,phi[i]-newp[i]);}
  if(!delta){cerr<<"fixed "<<t<<endl;break;}
  if(t%10==0)cerr<<"iterate "<<t<<" "<<delta<<endl;
  swap(phi,newp);
 }
 vector<int>().swap(newp);
 auto [lo,hi]=minmax_element(phi.begin(),phi.end());int warm=(*hi-*lo)/43+6;
 auto edges=[&](auto consume){
  int best=inf;vector<pair<int,int>> e;
  for(int j=-warm;j<N;j++){
   int jj=j<0?N+j:j,r=jj%6;
   if(r==2||r==4){int to=take[2*(jj/6)+(r==4)],a=phi[to]-43*j;
    if(a<best){best=a;e.clear();}
    if(a==best)e.push_back({j,to});
   }
   if(j>=0){int y=j%K, z=best+43*(j+1);assert(z<=phi[y]+90);
    if(z==phi[y]+90)for(auto [offer,to]:e)consume(y,to,j/K,j-offer+1);
   }
  }
 };
 vector<int> start(K+1);
 edges([&](int y,int,int,int){start[y+1]++;});
 map<int,int> degree;for(int i=0;i<K;i++){degree[start[i+1]]++;assert(start[i+1]);start[i+1]+=start[i];}
 cerr<<"edges "<<start[K]<<" deg";for(auto [i,j]:degree)cerr<<" "<<i<<":"<<j;cerr<<endl;
 vector<uint32_t> edge(start[K]); vector<int> cur(start.begin(),start.end()-1);
 edges([&](int y,int to,int l,int c){assert(c<64);edge[cur[y]++]=to+(uint32_t(l)<<24u)+(uint32_t(c)<<26u);});
 vector<int>().swap(cur);vector<int>().swap(take);vector<int>().swap(phi);
 const int mask=(1<<24)-1;
 // Iterative Tarjan.
 vector<int> num(K),low(K),active,comp(K,-1);
 struct F{int x,j;};vector<F> dfs;int ordern=0; vector<int> size;
 for(int i=0;i<K;i++)if(!num[i]){
   num[i]=low[i]=++ordern;active.push_back(i);dfs.push_back({i,start[i]});
   while(!dfs.empty()){
    int x=dfs.back().x;
    if(dfs.back().j<start[x+1]){
     int y=edge[dfs.back().j++]&mask;
     if(!num[y]){num[y]=low[y]=++ordern;active.push_back(y);dfs.push_back({y,start[y]});}
     else if(comp[y]<0)low[x]=min(low[x],num[y]);
     continue;
    }
    if(low[x]==num[x]){
      int z,cnt=0;do{z=active.back();active.pop_back();comp[z]=size.size();++cnt;}while(z!=x);size.push_back(cnt);
    }
    dfs.pop_back();if(!dfs.empty())low[dfs.back().x]=min(low[dfs.back().x],low[x]);
   }
 }
 map<int,int> sz;for(int s:size)sz[s]++;
 assert(sz.size()==3 && sz[1]==9565735 && sz[43]==2 && sz[117]==1);
 cerr<<"SCC sizes";for(auto [i,j]:sz)cerr<<" "<<i<<":"<<j;cerr<<endl;
 map<int, map<int,int>> inner, rev;
 for(int i=0;i<K;i++)if(size[comp[i]]>1){int d=0, lift=0;
  for(int j=start[i];j<start[i+1];j++)if(comp[edge[j]&mask]==comp[i]){d++;lift|=1<<((edge[j]>>24)&3u);}
  inner[size[comp[i]]][d]++;rev[size[comp[i]]][__builtin_popcount(lift)]++;
 }
 for(auto &[s,t]:inner){cerr<<"inner "<<s;for(auto [d,n]:t)cerr<<" "<<d<<":"<<n;cerr<<endl;}
 for(auto &[s,t]:rev){cerr<<"lift "<<s;for(auto [d,n]:t)cerr<<" "<<d<<":"<<n;cerr<<endl;}
 for(int i=0;i<K;i++)if(size[comp[i]]==117){
   vector<uint32_t> relevant;
   for(int j=start[i];j<start[i+1];j++)if(comp[edge[j]&mask]==comp[i])relevant.push_back(edge[j]);
   if(relevant.size()<2)continue;
   assert(relevant.size()==2);
   assert(i==6099928);
   cerr<<"branch "<<i<<"\n";
   for(uint32_t t:relevant){
    int len=0,sum=0;
    cerr<<"word";
    do{
     len++;sum+=t>>26;cerr<<" "<<((t>>24)&3)<<":"<<(t>>26);
     int y=t&mask;if(y==i)break;
     int c=0;for(int j=start[y];j<start[y+1];j++)if(comp[edge[j]&mask]==comp[i]){t=edge[j];c++;}
     assert(c==1&&len<=117);
    }while(true);
    assert((len==43 || len==86) && 43*sum==90*len);
    cerr<<" length "<<len<<" cost "<<sum<<endl;
   }
 }

}
