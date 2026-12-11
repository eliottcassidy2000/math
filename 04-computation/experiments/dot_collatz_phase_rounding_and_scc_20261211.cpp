// Fully labeled optimal-edge SCC census for the ordinary inverse game.
// ./tight 7 12 19 44; ./tight 15 283 43 90
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
struct Sweep{
 int m=1,n,len;vector<int>a;
 Sweep(int d){while(d--)m*=3;n=2*m/3;len=3*n;a.resize(n);
  vector<int> pos(m);int u=1;
  for(int j=0;j<n;j++){u=(u+(u&1)*m)/2;pos[u]=j;}
  u=1;int k=0;
  for(int j=0;j<len;j++){if(j%6==2||j%6==4){assert(u%9==4||u%9==7);a[k++]=pos[(u-1)/3];}u=(u+(u&1)*(3*m))/2;}
  assert(k==n);
 }
 int offer(int j)const{if(j<0)j+=len;int r=j%6;return r==2||r==4?a[2*(j/6)+(r==4)]:-1;}
 template<class T> void step(const vector<T>&x,vector<T>&y,int q)const{
  auto mm=minmax_element(x.begin(),x.end());int w=(int(*mm.second)-int(*mm.first))/q+4,v=1000000000;assert(w<len);
  for(int j=-w;j<0;j++){int g=offer(j);if(g>=0)v=min(v,int(x[g]));v+=q;}
  const int* at=a.data();
  for(int lap=0;lap<3;lap++){
   auto save=[&](int j,int w){if(lap==0||w>y[j])y[j]=w;};
   for(int j=0;j<n;j+=6){
    save(j,v+=q);save(j+1,v+=q);v=min(v,int(x[*at++]));save(j+2,v+=q);save(j+3,v+=q);
    v=min(v,int(x[*at++]));save(j+4,v+=q);save(j+5,v+=q);
   }
  }
 }
 template<class E> void edges(const vector<int>&phi,int q,int c,E emit)const{
  auto mm=minmax_element(phi.begin(),phi.end());int w=(*mm.second-*mm.first)/q+4;
  int best=1000000000;vector<pair<int,int>> ties;
  for(int j=-w;j<len;j++){
   int z=offer(j);
   if(z>=0){int key=phi[z]-q*j;
    if(key<best){best=key;ties.clear();}
    if(key==best)ties.push_back({j,z});
   }
   if(j<0)continue;
   int s=j%n,cost=best+q*(j+1);assert(cost<=phi[s]+c);
   if(cost==phi[s]+c)for(auto [k,z]:ties){int gap=j+1-k;assert(gap<=w && phi[z]+q*gap==phi[s]+c);emit(s,z,j/n,gap);}
  }
 }
};
int main(int argc,char**argv){
 assert(argc==5);int d=stoi(argv[1]),h=stoi(argv[2]),q=stoi(argv[3]),c=stoi(argv[4]);
 assert((d==7 || d==15) && h>=0 && q>=1 && c>=1);
 Sweep S(d);int n=S.n;vector<int> phi(n,-1000000000),psi(n,1000000000);
 {
  vector<uint16_t>A(n),B(n),snap;
  for(int k=0;k<=h+q;k++){
   if(k==h)snap=A;
   if(k>=h&&k<h+q)for(int i=0;i<n;i++){int v=q*int(A[i])-c*(k-h);phi[i]=max(phi[i],v);psi[i]=min(psi[i],v);}
   if(k%50==0)cerr<<"horizon "<<k<<"\n";
   if(k<h+q){S.step(A,B,1);swap(A,B);}
  }
  for(int i=0;i<n;i++)assert(int(A[i])-int(snap[i])==c);
 }
 {
  vector<int> next(n);int iter=0;
  for(;;iter++){
   S.step(phi,next,q);int changed=0;
   for(int i=0;i<n;i++){next[i]-=c;assert(next[i]>=phi[i]);changed+=(next[i]!=phi[i]);}
   cerr<<"bias iteration "<<iter<<" changed "<<changed<<"\n";
   if(!changed)break;
   swap(next,phi);
  }
  auto mm=minmax_element(phi.begin(),phi.end());
  cout<<"states "<<n<<" fixed_bias_updates "<<iter<<" span "<<(*mm.second-*mm.first)<<endl;
 }
 vector<int> off(n+1),target,lab;
 S.edges(phi,q,c,[&](int s,int z,int lane,int e){off[s+1]++;});
 for(int i=0;i<n;i++){assert(off[i+1]>0);off[i+1]+=off[i];}
 target.resize(off.back());lab.resize(off.back());
 {
  vector<int> cursor=off;
  S.edges(phi,q,c,[&](int s,int z,int lane,int e){int k=cursor[s]++;target[k]=z;lab[k]=3*e+lane;});
  for(int i=0;i<n;i++)assert(cursor[i]==off[i+1]);
 }
 cout<<"labeled_edges "<<off.back()<<endl;
 // Compare the separately derived phase minimum, not merely its edge count.
 {vector<int> v(n);S.step(psi,v,q);int errors=0,mn=1000000000,mx=-1000000000;
  for(int i=0;i<n;i++){errors+=(v[i]!=psi[i]+c);int x=phi[i]-psi[i];mn=min(mn,x);mx=max(mx,x);}
  cout<<"phase_minimum_fixed_failures "<<errors<<" bias_difference "<<mn<<" "<<mx<<"\n";
  if(!errors){
   vector<int> cursor=off;long long bad=0,count=0;
   S.edges(psi,q,c,[&](int s,int z,int lane,int e){count++;int k=cursor[s]++;
     if(k>=off[s+1]||target[k]!=z||lab[k]!=3*e+lane)bad++;});
   int shortrows=0;for(int i=0;i<n;i++)shortrows+=(cursor[i]!=off[i+1]);
   cout<<"phase_minimum_edges "<<count<<" mismatched "<<bad<<" size_changed_rows "<<shortrows<<endl;
  }
 }
 // Iterative Tarjan, retaining parallel edge labels.
 vector<int> disc(n,-1),low(n),comp(n,-1),nodes,sizes;
 struct Frame{int v,pos;};vector<Frame> dfs;int tick=0;
 auto enter=[&](int v){disc[v]=low[v]=tick++;nodes.push_back(v);dfs.push_back({v,off[v]});};
 for(int s=0;s<n;s++)if(disc[s]<0){
  enter(s);
  while(!dfs.empty()){
   auto &f=dfs.back();int v=f.v;
   if(f.pos<off[v+1]){
    int w=target[f.pos++];
    if(disc[w]<0)enter(w);else if(comp[w]<0)low[v]=min(low[v],disc[w]);
   }else{
    dfs.pop_back();
    if(low[v]==disc[v]){int w,k=0;do{w=nodes.back();nodes.pop_back();comp[w]=sizes.size();k++;}while(w!=v);sizes.push_back(k);}
    if(!dfs.empty()){int w=dfs.back().v;low[w]=min(low[w],low[v]);}
   }
  }
 }
 vector<int> inside(sizes.size()),branch(sizes.size());int internal=0,branches=0;
 for(int v=0;v<n;v++){
  int k=0;for(int j=off[v];j<off[v+1];j++)if(comp[target[j]]==comp[v])k++;
  inside[comp[v]]+=k;internal+=k;
  if(k>1){branch[comp[v]]++;branches++;}
 }
 map<pair<int,int>,int> counts;
 for(size_t i=0;i<sizes.size();i++)if(inside[i]){assert(sizes[i]%q==0||branch[i]>0);counts[{sizes[i],inside[i]}]++;}
 cout<<"SCCs "<<sizes.size()<<" internal_edges "<<internal<<" branch_vertices "<<branches<<"\n";
 for(auto [shape,k]:counts)cout<<"cyclic "<<shape.first<<" internal "<<shape.second<<" count "<<k<<"\n";
 if(branches)for(int v=0;v<n;v++){
  vector<int>e;for(int k=off[v];k<off[v+1];k++)if(comp[target[k]]==comp[v])e.push_back(k);
  if(e.size()>1){
   cout<<"witness "<<v<<" bias "<<phi[v]<<" component_size "<<sizes[comp[v]]<<"\n";
   for(int k:e){
      cout<<" next "<<target[k]<<" lane "<<lab[k]%3<<" gap "<<lab[k]/3<<" bias "<<phi[target[k]]<<"\n";
      int u=v,steps=0,cost=0;cout<<" return_gaps";
      do{cout<<" "<<lab[k]/3;cost+=lab[k]/3;steps++;u=target[k];if(u==v)break;
        int z=-1;for(int l=off[u];l<off[u+1];l++)if(comp[target[l]]==comp[v]){assert(z==-1);z=l;}
        if(z<0 || steps>sizes[comp[v]])break;k=z;
      }while(true);
      cout<<" length "<<steps<<" cost "<<cost<<"\n";
   }
   break;
  }
 }
}
