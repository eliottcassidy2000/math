# Preserve linked wheel alternatives to acquire the exact row-110 seed

[Weil's 47-wheel acquisition](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md) reduces the 262,144-gap exact seed task to 2,497 online queries after projecting the wheel to independent height boxes. **Keep the edges** of the wheel position graph and the count drops to **44 exact raw queries** on the same 47-wheel. With tests through 1,021 it drops to **three**. Both certificates preserve the earlier leading wall and give the exact whole row 110 and a binary row at 112. They use bands, parities and the starting prime 3; no intermediate or final prime position is read. The true values are used only to simulate the specific query replies.

## Two places to preserve linkage

**After a query.** The layers of the position DAG distinguish the raw gap's two possible edge labels. A query removes the edges at one layer with the wrong label. Propagate zero in-degree or out-degree, with the root and any terminal exempt from the appropriate condition. The surviving edges are precisely the ones on complete compatible paths. Each edge can be removed only once, and also supplies inference at other layers when only one label is left.

**Before the long staircase.** For depths J−1 and J, compute each output on every directed path through its short window, not every independent choice of gap. Every such path extends to the full tape because its edges lie in the pruned position graph. Thus the projected minimum and maximum are exact coordinate bounds under the current linked model. Propagate the ordinary and shared-middle two-row envelopes from those two verified rows to depth 110. When a seed or earlier wall cell is unresolved, trace it back to one of the projected windows, and query an ambiguous raw gap whose two branches minimize the worse output spread there. No choice depends on an unseen reply. Changed wheel edges, even when they do not remove a raw label outright, trigger recomputation of their affected projections.

The independent verifier rebuilds forward and backward reachability after imposing only the recorded answers, checks **each** surviving edge against that reconstruction, and rebuilds the projected rows and all later envelopes. At row 110 the envelopes are singletons and satisfy the required odd binary lane and cap 2. Exact continuation reaches binary at row 112.

## Verified acquisition totals

| test primes through | linked projection depth J | exact queries | still ambiguous raw heights |
|---:|---:|---:|---:|
| 47 | 5 | 817 | 24,343 |
| 47 | 9 | 407 | 25,134 |
| 47 | 13 | 250 | 25,435 |
| 47 | 21 | 122 | 25,682 |
| 47 | 37 | **44** | **25,833** |
| 1,021 | 13 | 14 | 1,724 |
| 1,021 | 37 | **3** | **1,744** |

For comparison, keeping the graph **only to propagate queries**, but still boxing each gap independently before folding, gives 1,577 exact queries through 47 or 87 through 1,021. The much larger gain comes from using the linked *paths inside the difference cones*. The remaining raw ambiguities are linked by the wheel; the claim is not that the entire remaining Cartesian product gives that seed.

One named position graph serves as the CRT rail, the product-to-path replacement keeps the missing local relation, and the exact short cones hand a certified row to the established long box transfer. This is a finite arithmetic acquisition certificate, not a proof of indefinite renewal.

## Replay

Save the following as a C++17 file, compile with `-O3`, and run `./seed 47 37` and `./seed 1021 37`. The prime sieve in the fixture supplies the observations and honest callback replies, not additional measurements to the policy.

```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <numeric>
#include <random>
using namespace std;
using B=uint8_t;
constexpr int K=110,N=262144;
int dist(int l,int h,int d){if(l>0)return l;if(h<0)return -h;int r=(-l)&(d-1);return min(r,d-r);}
int near(int l,int h,int q){return q<l?l-q:q>h?q-h:(q-l)&1;}
struct Box{B l,h;};
Box update(Box a,Box b,Box p,Box q,Box r,int t){
 if(a.l==a.h&&b.l==b.h){B d=abs(int(a.l)-int(b.l));return {d,d};}
 int L=max({(a.l^b.l)&1,int(a.l)-b.h,int(b.l)-a.h}), H=max(int(a.h)-b.l,int(b.h)-a.l);
 if(t>=2&&L<H){
   int P=p.h,R=r.h,x=p.l,z=r.l,y=q.l,Y=q.h;
   auto hi=[&](int f){return max(max(f-x,P-f)-near(z,R,f),max(f-z,R-f)-near(x,P,f));};
   H=min(H,max(hi(y),hi(Y)));
   L=max(L,min(dist(x-R,P-z,2),dist(x+z-2*Y,P+R-2*y,(x==P&&z==R)?4:2)));
 }
 assert(L<=H&&L>=0);return {B(L),B(H)};
}
void verify(istream& f,bool same){
 vector<Box> two(N),one,z;
 int widen=0;for(auto& q:two){int l,h;assert(bool(f>>l>>h));assert(l>=1&&h>=l&&h<=255&&((h-l)&1)==0);q={B(l),B(h)};widen+=(l<h);}
 assert(two[0].h<=1);
 one.resize(N-1);for(int i=0;i<N-1;i++)one[i]=update(two[i],two[i+1],{},{},{},1);
 assert(one[0].h<=1);
 for(int t=2;t<=128;t++){
   z.resize(one.size()-1);
   for(int i=0;i<(int)z.size();i++)z[i]=update(one[i],one[i+1],two[i],two[i+1],two[i+2],t);
   assert(z[0].h<=1);
   if(t==110)for(int i=0;i<(int)z.size();i++){assert(z[i].h<=((i&1)?1:2));if(same)assert(z[i].l==z[i].h);}
   if(t==128)for(auto v:z)assert(v.h<=1);
   swap(two,one);swap(one,z);
 }
 cout<<"verified by full linked replay: "<<widen<<" widened raw entries\n";
}


struct Node{int value,lev,in=0,out=0;vector<int> ie,oe;};
struct Edge{int u,v,i,b;bool live=true;};
int main(int argc,char** argv){
const int wheel=argc>1?atoi(argv[1]):47, J=argc>2?atoi(argv[2]):9;
vector<int> primes;vector<B> comp(3700000);
for(int i=2;i<int(comp.size())&&primes.size()<N+2;i++)if(!comp[i]){
 primes.push_back(i);if(1LL*i*i<(int)comp.size())for(int j=i*i;j<int(comp.size());j+=i)comp[j]=1;
}
assert(primes.back()==3681151);
vector<Box> raw(N),band(N);int cap=3,eligible=0;
for(int j=0;j<N;j++){int x=(primes[j+2]-primes[j+1])/2,l=x<3?x:3+4*((x-3)/4)+((x-3)&1),h=l+2*(x>=3);
 raw[j]={B(x),B(x)};band[j]={B(l),B(h)};cap+=2*h;eligible+=(l<h);}
vector<B> allowed(cap+1,1);
for(int p:primes)if(p>2&&p<=wheel)for(int x=2*p;x<=cap;x+=p)allowed[x]=0;
vector<Node> nodes;vector<Edge> ed;vector<vector<int>> layer(N+1),E(N);
vector<array<int,2>> cnt(N);
nodes.push_back(Node{3,0});layer[0].push_back(0);int wide=1;
for(int j=0;j<N;j++){
 for(int u:layer[j])for(int b=0;b<=int(band[j].h!=band[j].l);b++){
  int pos=nodes[u].value+2*(b?band[j].h:band[j].l);if(!allowed[pos])continue;
  auto it=find_if(layer[j+1].begin(),layer[j+1].end(),[&](int v){return nodes[v].value==pos;});
  int v;if(it==layer[j+1].end()){v=nodes.size();nodes.push_back(Node{pos,j+1});layer[j+1].push_back(v);}else v=*it;
  int e=ed.size();ed.push_back({u,v,j,b});nodes[u].out++;nodes[u].oe.push_back(e);nodes[v].in++;nodes[v].ie.push_back(e);cnt[j][b]++;E[j].push_back(e);
 }
 assert(!layer[j+1].empty());wide=max(wide,int(layer[j+1].size()));
}
vector<int> queue,force,changed,readBit(N,-1);
auto prune=[&](){
 while(!queue.empty()){int k=queue.back();queue.pop_back();auto &e=ed[k];if(!e.live)continue;e.live=false;changed.push_back(e.i);
  if(--cnt[e.i][e.b]==0){assert(cnt[e.i][1-e.b]>0);force.push_back(e.i);}
  auto &u=nodes[e.u],&v=nodes[e.v];
  if(--u.out==0)for(int y:u.ie)if(ed[y].live)queue.push_back(y);
  if(--v.in==0)for(int y:v.oe)if(ed[y].live)queue.push_back(y);
 }
};
for(auto &u:nodes)if(u.lev<N&&!u.out)for(int e:u.ie)queue.push_back(e);

prune();force.clear();changed.clear();
int initAmb=0,queries=0,narrows=0;
for(int j=0;j<N;j++)initAmb+=(cnt[j][0]>0&&cnt[j][1]>0);
vector<vector<Box>> a(K+1);
vector<int> word(J+1),bits(J+1);

long long pathCalls=0;
vector<vector<B>> nom(J+1);nom[0].resize(N);
for(int i=0;i<N;i++) nom[0][i]=cnt[i][0]?band[i].l:band[i].h;
for(int t=1;t<=J;t++){nom[t].resize(N-t);for(int i=0;i<N-t;i++)nom[t][i]=abs(int(nom[t-1][i])-nom[t-1][i+1]);}
vector<vector<int>> diag(J+2,vector<int>(J+2));
auto project=[&](int j,int t,int *pick)->Box{
  int lo=cap,hi=0,all=0;
 if(!pick){bool fixed=true,same=true;for(int i=j;i<=j+t;i++){
  if(cnt[i][0]&&cnt[i][1]){fixed=false;break;}
  if((cnt[i][0]?band[i].l:band[i].h)!=nom[0][i])same=false;
 }
 if(fixed&&same)return {nom[t][j],nom[t][j]};}
  vector<array<array<int,2>,2>> mm;
  if(pick)mm.assign(t+1,{{{{cap,-1}},{{cap,-1}}}});
  vector<int> row(t+1);
  auto visit=[&](auto &&self,int step,int u)->void{
    if(step==t+1){
      int x=diag[step][t];lo=min(lo,x);hi=max(hi,x);all++;
      if(pick)for(int k=0;k<=t;k++){auto &v=mm[k][bits[k]];v[0]=min(v[0],x);v[1]=max(v[1],x);}
      return;
    }
    for(int k:nodes[u].oe)if(ed[k].live){
      int b=ed[k].b;word[step]=b?band[j+step].h:band[j+step].l;bits[step]=b;
      auto &z=diag[step+1]; auto &w=diag[step]; z[0]=word[step];
      for(int k=0;k<step;k++)z[k+1]=abs(w[k]-z[k]);
      self(self,step+1,ed[k].v);
    }
  };
  for(int u:layer[j])if((j==0||nodes[u].in)&&nodes[u].out)visit(visit,0,u);
  assert(all&&hi<=255);
  if(pick){int val=1000000000;
   for(int i=0;i<=t;i++)if(cnt[j+i][0]&&cnt[j+i][1]){
    int v=max(mm[i][0][1]-mm[i][0][0],mm[i][1][1]-mm[i][1][0]);
    int u=(mm[i][0][1]-mm[i][0][0])+(mm[i][1][1]-mm[i][1][0]);
    int score=v*512+u;
    if(score<=val){val=score;*pick=i+j;}
   }
  }
  pathCalls+=all;
  return {B(lo),B(hi)};
};
auto build=[&](){
 vector<vector<Box>> r(K+1);for(int t=J-1;t<=K;t++){r[t].resize(N-t);
  for(int i=0;i<N-t;i++)r[t][i]=t<=J?project(i,t,nullptr):update(r[t-1][i],r[t-1][i+1],r[t-2][i],r[t-2][i+1],r[t-2][i+2],2);}
 return r;
};
a=build();
auto pick=[&](int t,int i){
 int u=i;
 for(;t>J;t--){Box a0=a[t-1][u],a1=a[t-1][u+1];if(a0.l==a0.h||(a1.l!=a1.h&&a1.h-a0.l>=a0.h-a1.l))u++;}
 int j=-1;project(u,t,&j);
 if(j>=0)return j;
 for(int k=i;k<=i+K;k++)if(cnt[k][0]&&cnt[k][1])return k;
 assert(false);return -1;
};
auto query=[&](int j){
 assert(j>=0&&cnt[j][0]&&cnt[j][1]);queries++;int bit=raw[j].l==band[j].h;readBit[j]=bit;
 for(int e:E[j])if(ed[e].live&&ed[e].b!=bit)queue.push_back(e);prune();assert(!changed.empty());force.clear();
 sort(changed.begin(),changed.end());
 // Limit regeneration to the (small on this tape) union hull of pruned edges.
 int L=changed.front(),H=changed.back(),l1=N,h1=-1,l2=N,h2=-1;
 for(int t=J-1;t<=K;t++){
  int A=t<=J?max(0,L-t):max(0,min(l1-1,l2-2)),
      B=t<=J?min(N-t-1,H):min(N-t-1,max(h1,h2)), l=N,h=-1;
  if(t>J&&h1<0&&h2<0)break;
  for(int i=A;i<=B;i++){
   Box v=t<=J?project(i,t,nullptr):update(a[t-1][i],a[t-1][i+1],a[t-2][i],a[t-2][i+1],a[t-2][i+2],2);
   if(v.l!=a[t][i].l||v.h!=a[t][i].h){l=min(l,i);h=i;a[t][i]=v;}
  }l2=l1;h2=h1;l1=l;h1=h;
 }
 changed.clear();
 assert(!cnt[j][0]||!cnt[j][1]);
};
for(int t=0;t<J-1;t++)while(project(0,t,nullptr).h>1)query(pick(t,0));
for(int t=J-1;t<K;t++)while(a[t][0].h>1)query(pick(t,0));
for(int j=0;j<N-K;j++)while(a[K][j].l!=a[K][j].h)query(pick(K,j));
int remain=0;for(int j=0;j<N;j++)remain+=(cnt[j][0]>0&&cnt[j][1]>0);
cout<<"wheel "<<wheel<<" J "<<J<<" width "<<wide<<" vertices "<<nodes.size()<<" initial "<<initAmb<<" queries "<<queries<<" implied_after "<<initAmb-queries-remain<<" remain "<<remain<<" paths "<<pathCalls<<"\n";
if(argc>3){ofstream f(argv[3]);for(auto &x:a[K])f<<int(x.l)<<" "<<int(x.h)<<"\n";}

vector<B> fw(nodes.size()),bw(nodes.size());fw[0]=1;
for(int i=0;i<N;i++)for(int k:E[i]){const auto &e=ed[k];if(fw[e.u]&&(readBit[i]<0||readBit[i]==e.b))fw[e.v]=1;}
for(int v:layer[N])bw[v]=1;
for(int i=N-1;i>=0;i--)for(int k:E[i]){const auto &e=ed[k];if(bw[e.v]&&(readBit[i]<0||readBit[i]==e.b))bw[e.u]=1;}
for(auto &e:ed)assert(e.live==bool(fw[e.u]&&bw[e.v]&&(readBit[e.i]<0||readBit[e.i]==e.b)));
auto test=build();for(int t=0;t<K;t++)assert((t<J-1?project(0,t,nullptr):test[t][0]).h<=1);
vector<Box> v=test[K],q;
for(int j=0;j<(int)v.size();j++)assert(v[j].l==v[j].h&&v[j].h<=((j&1)?1:2)&&v[j].l==a[K][j].l);
int reset=0;
for(int t=K+1;t<=128;t++){vector<Box> y(v.size()-1);for(int i=0;i<(int)y.size();i++){int z=abs(int(v[i].l)-v[i+1].l);y[i]={B(z),B(z)};}
 assert(y[0].h<=1);if(!reset&&all_of(y.begin(),y.end(),[](Box b){return b.h<=1;}))reset=t;v.swap(y);
}
assert(reset&&reset<=128);cout<<"verified by independent edge reachability and full linked replay; binary row "<<reset<<"\n";
}
```
