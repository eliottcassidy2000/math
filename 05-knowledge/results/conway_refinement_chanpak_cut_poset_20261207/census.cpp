#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
const int MAX=11,SIZE=1<<MAX;
using R=array<unsigned,MAX>;
int D[SIZE][MAX],E[SIZE][MAX];
void calc(R a,int n,int d[SIZE][MAX]){
 int F=(1<<n)-1; memset(d,0,(F+1)*sizeof d[0]);
 for(int i=0;i<n;i++)d[1<<i][i]=1;
 for(int s=1;s<F;s++)for(int q=s;q;q&=q-1){
  int i=__builtin_ctz(q),c=d[s][i];if(!c)continue;
  for(int w=a[i]&~s;w;w&=w-1){int j=__builtin_ctz(w);d[s|(1<<j)][j]+=c;}
 }
}
vector<pair<int,int>> marks(R a,int n,int H){ vector<pair<int,int>> marks;
 int F=(1<<n)-1;R ar={};
 for(int i=0;i<n;i++)ar[i]=F^a[i]^(1<<i);
 calc(ar,n,E);
 int W[MAX][MAX]{};
 for(int s=1;s<F;s++)for(int qs=s;qs;qs&=qs-1){
  int i=__builtin_ctz(qs),t=D[s][i];if(!t)continue;
  for(int qr=F^s;qr;qr&=qr-1){int j=__builtin_ctz(qr);W[i][j]+=t*E[F^s][j];}
 }
 // H_new = H + S(z) - E(z) + directed split counts with i not in z and j in z.
 int mn=-1,pl=-1;
 for(int mask=1;mask<F;mask++){
  int u=H;
  for(int b=mask;b;b&=b-1){
    int j=__builtin_ctz(b);u+=E[F][j]-D[F][j];
    for(int c=F^mask;c;c&=c-1)u+=W[__builtin_ctz(c)][j];
  }
  if(abs(u-2*H)==1)marks.emplace_back(mask,u);
 }
 return marks;
}

int keys[1<<21],P[8];
void link(R a,int m,int used,int id){
 if(m==8){
    int x=0,k=0;
    for(int i=0;i<8;i++)for(int j=i+2;j<8;j++,k++)if(a[P[i]]>>P[j]&1)x|=1<<k;
    assert(keys[x]==0||keys[x]==id);keys[x]=id;return;
 }
 int left=m?(a[P[m-1]]&~used):255;
 while(left){int j=__builtin_ctz(left);left&=left-1;P[m]=j;link(a,m+1,used|1<<j,id);}
}
#include <set>
int firstkey(R a,int m=0,int used=0){
 if(m==8){
    int x=0,k=0;
    for(int i=0;i<8;i++)for(int j=i+2;j<8;j++,k++)if(a[P[i]]>>P[j]&1)x|=1<<k;
    return x;
 }
 for(int left=m?(a[P[m-1]]&~used):255;left;left&=left-1){
  int j=__builtin_ctz(left);P[m]=j;int x=firstkey(a,m+1,used|1<<j);if(x>=0)return x;
 }
 return -1;
}
#include <tuple>
void canonical(R a,int m,int used,int &best){
 if(m==8){
    int x=0,k=0;
    for(int i=0;i<8;i++)for(int j=i+2;j<8;j++,k++)if(a[P[i]]>>P[j]&1)x|=1<<k;
    best=min(best,x);return;
 }
 for(int left=m?(a[P[m-1]]&~used):255;left;left&=left-1){
  int j=__builtin_ctz(left);P[m]=j;canonical(a,m+1,used|1<<j,best);
 }
}
int key(R a){int b=1<<21;canonical(a,0,0,b);return b;}
int count8(R a){calc(a,8,D);int h=0;for(int j=0;j<8;j++)h+=D[255][j];return h;}
void bands(vector<R>A,vector<R>B){
 set<int> goal;for(auto a:B)goal.insert(key(a));
 for(int delta=0;delta<=6;delta+=2){
  vector<R> Q=A;vector<int> hist={467,467};vector<tuple<int,int,int>> prev={{-1,-1,-1},{-1,-1,-1}};
  set<int> seen;for(auto a:A)seen.insert(key(a));int found=-1;
  for(int k=0;k<Q.size()&&found<0;k++){
   for(int i=0;i<8&&found<0;i++)for(int j=i+1;j<8&&found<0;j++){
    R a=Q[k];a[i]^=1<<j;a[j]^=1<<i;int h=count8(a);
    if(abs(h-467)>delta)continue;
    int v=key(a);if(!seen.insert(v).second)continue;
    if(goal.count(v))found=Q.size();
    Q.push_back(a);hist.push_back(h);prev.emplace_back(k,i,j);
   }
  }
  cout<<"band "<<delta<<" classes reached "<<seen.size()<<" found "<<found<<endl;
  assert((found>=0)==(delta==6));
  if(found>=0){for(int k=found;k>=0;){auto [p,i,j]=prev[k];cout<<k<<" "<<hist[k]<<" "<<i<<" "<<j<<" rows";for(int t=0;t<8;t++)cout<<" "<<Q[k][t];cout<<endl;k=p;}break;}
 }
}

int main(){
 // Every tournament possesses a directed Hamiltonian path. Fixing its order
 // lets us scan this smaller labeled cube; padding takes smaller orders to 7.
 for(int x=0;x<(1<<15);x++){
  R a={};int k=0;
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
   if(j==i+1||(x>>k&1))a[i]|=1u<<j;else a[j]|=1u<<i;
   if(j!=i+1)k++;
  }
  calc(a,7,D);int h=0;for(int i=0;i<7;i++)h+=D[127][i];assert(h!=467);
 }

 constexpr int n=8; vector<R> rep;vector<int> flags;
 for(int x=0;x<(1<<21);x++){
   if(keys[x])continue;
   R a{};int k=0;
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    if(j==i+1||(x>>k&1))a[i]|=1u<<j;else a[j]|=1u<<i;
    if(j!=i+1)k++;
   }
   calc(a,n,D);int h=0;for(int i=0;i<n;i++)h+=D[(1<<n)-1][i];if(h!=467)continue;
   rep.push_back(a);int id=rep.size(),f=0;
   auto m=marks(a,8,467);
   for(auto [cut,child]:m){f|=child==933?1:2;}
   flags.push_back(f);
   if(f){cout<<"legal "<<id<<" flag "<<f<<" rows";for(int i=0;i<n;i++)cout<<" "<<a[i];cout<<" marks";for(auto [cut,child]:m)cout<<" "<<cut<<":"<<child;cout<<endl;}
   link(a,0,0,id);
 }
 cout<<"classes "<<rep.size()<<endl;
 assert(rep.size()==34);
 vector<R>low,high;int freq[4]={};
 for(int i=0;i<34;i++){++freq[flags[i]]; if(flags[i]==1)low.push_back(rep[i]);if(flags[i]==2)high.push_back(rep[i]);}
 assert(freq[0]==26&&freq[1]==2&&freq[2]==6&&freq[3]==0);
 vector<set<int>> G(rep.size());
 for(int u=0;u<rep.size();u++){
  set<int> adj;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
   R a=rep[u];a[i]^=1<<j;a[j]^=1<<i;
   int key=firstkey(a),v=keys[key];if(v&&v!=u+1)adj.insert(v);
  }
  G[u]=adj; if(flags[u]){R r=rep[u];for(int i=0;i<8;i++)r[i]^=255^(1<<i);cout<<"converse "<<u+1<<" "<<keys[firstkey(r)]<<" "; cout<<"near "<<u+1<<" flag "<<flags[u];for(auto v:adj)cout<<" "<<v<<":"<<flags[v-1];cout<<endl;}
 }
 vector<int> seen(rep.size());for(int i=0;i<rep.size();i++)if(!seen[i]){
   int tag=0;vector<int> q={i};seen[i]=1;
   for(int p=0;p<q.size();p++){int u=q[p];tag|=flags[u];for(int j:G[u])if(!seen[j-1]){seen[j-1]=1;q.push_back(j-1);}}
   assert(tag!=3);if(tag){cout<<"component "<<tag;for(int i:q)cout<<" "<<i+1;cout<<endl;}
 }
 for(int i=0;i<34;i++)for(int side=0;side<2;side++){
  R a=rep[i];if(side==0)a[8]=255;else for(int j=0;j<8;j++)a[j]|=256;
  calc(a,9,D);int h=0;for(int j=0;j<9;j++)h+=D[511][j];assert(h==467);
  int tag=0;for(auto [cut,child]:marks(a,9,h))tag|=child==933?1:2;
  assert(tag!=3);
 }
 cout<<"No one-vertex source/sink padding of any minimal parent has both signs."<<endl;
 vector<pair<int,int>> edits;
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)edits.emplace_back(i,j);
 auto flip=[](R a,pair<int,int> e){auto [i,j]=e;a[i]^=1<<j;a[j]^=1<<i;return a;};
 for(auto a:low){
  for(auto e:edits){
   R b=flip(a,e);auto ix=keys[firstkey(b)];assert(!ix||flags[ix-1]!=2);
   for(auto f:edits)if(f!=e){
    R c=flip(b,f);ix=keys[firstkey(c)];assert(!ix||flags[ix-1]!=2);
   }
  }
 }
 bands(low,high);
}
