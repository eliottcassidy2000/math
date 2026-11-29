// Adapted orbit parametrization from tournament_weak_cut_symmetry_20261129.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Mask=uint32_t;
using B=uint16_t;
struct Atlas{
 int n,p,m=0; B full;
 int code[11][11]{},sgn[11][11]{},rev[11]{};
 vector<pair<int,int>> reps;
 using Table=array<array<Mask,256>,4>;
 vector<Table> gen;vector<Mask> affine;
 Atlas(int n):n(n),p(n/2),full((1u<<n)-1){
  for(int i=0;i<n;++i)rev[i]=i^1;
  if(n%2)rev[n-1]=n-1;
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)code[i][j]=-1;
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if(code[i][j]<0){
   int u=rev[j],v=rev[i]; bool inv=u>v;
   if(inv)swap(u,v);
   code[i][j]=code[u][v]=m++;
   sgn[u][v]=inv;
   reps.emplace_back(i,j);
  }
  vector<int> a(n);iota(a.begin(),a.end(),0);
  auto b=a; swap(b[0],b[1]);add(b);
  for(int k=0;k+1<p;++k){
   b=a;swap(b[2*k],b[2*k+2]);swap(b[2*k+1],b[2*k+3]);add(b);
  }
 }
 bool arc(Mask x,int i,int j) const {
  if(i>j)return !arc(x,j,i);
  return ((x>>code[i][j])&1)^sgn[i][j];
 }
 void add(const vector<int>& v){
  Table t{};Mask off=0;
  for(int j=0;j<m;++j){
   auto [u,w]=reps[j];
   off|=Mask(arc(0,v[u],v[w]))<<j;
   unsigned k=code[min(v[u],v[w])][max(v[u],v[w])];
   unsigned c=k/8,e=k%8;
   for(unsigned a=0;a<256;++a)if((a>>e)&1)t[c][a]|=1u<<j;
  }
  gen.push_back(t);affine.push_back(off);
 }
 Mask image(Mask x,unsigned i) const {
  auto &t=gen[i];return affine[i]^t[0][x&255]^t[1][(x>>8)&255]^t[2][(x>>16)&255]^t[3][x>>24];
 }
 int H(const vector<B>& a) const {
  vector<array<int,11>> dp(full+1);
  for(int i=0;i<n;++i)dp[1<<i][i]=1;
  for(int s=1;s<=full;++s)for(int i=0;i<n;++i)if(dp[s][i]){
   unsigned r=a[i]&~s;
   for(;r;r&=r-1)dp[s|(r&-r)][__builtin_ctz(r)]+=dp[s][i];
  }
  return accumulate(dp[full].begin(),dp[full].end(),0);
 }
 vector<B> rows(Mask x) const {
  vector<B> a(n);
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if(arc(x,i,j))a[i]|=1<<j;else a[j]|=1<<i;
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)assert(arc(x,i,j)==arc(x,rev[j],rev[i]));
  return a;
 }
 bool strongly_connected(const vector<B>& a) const {
  vector<B> b(n);
  for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(a[i]>>j&1)b[j]|=1<<i;
  for(auto ptr:{&a,(const vector<B>*)&b}){
   unsigned q=1u,r=1u;
   for(;q;){unsigned x=q&-q;q^=x;unsigned newbits=(*ptr)[__builtin_ctz(x)]&~r;
     r|=newbits;q|=newbits;}
   if(r!=full)return false;
  }
  return true;
 }

};
#include <unordered_map>
int main(int argc,char**argv){
 int n=argc>1?stoi(argv[1]):10;
 if(n<3||n>10)return 2;
 Atlas A(n);
 unsigned size=1u<<A.m;
 vector<uint16_t> cls(size,0);vector<Mask> work;work.reserve(3840);
 vector<Mask> reps(1,0);
 vector<bool> strong(1,false);
 for(Mask x=0;x<size;++x)if(!cls[x]){
  unsigned id=reps.size();assert(id<65536);
  work={x};cls[x]=id;
  for(size_t k=0;k<work.size();++k)for(unsigned i=0;i<A.gen.size();++i){
   Mask y=A.image(work[k],i);
   if(!cls[y]){cls[y]=id;work.push_back(y);}
  }
  reps.push_back(x);
  strong.push_back(A.strongly_connected(A.rows(x)));
 }
 vector<int> P;
 for(int i=0;i<n/2;++i)P.push_back(2*i);
 if(n%2)P.push_back(n-1);
 for(int i=n/2-1;i>=0;--i)P.push_back(2*i+1);
 Mask base=0,pinned=0;
 for(int k=1;k<n;++k){
  int i=P[k-1],j=P[k],bit=A.code[min(i,j)][max(i,j)];
  Mask e=Mask(1)<<bit;
  if((!A.arc(0,i,j)))base|=e;
  pinned|=e;
 }
 vector<Mask> free{0};Mask gen=(size-1)^pinned;
 for(Mask bits=gen;bits;bits&=bits-1){
  Mask e=bits&-bits;size_t old=free.size();
  for(size_t j=0;j<old;++j)free.push_back(free[j]|e);
 }
 unsigned count=reps.size();
 vector<unordered_map<int,int>> edge(count);
 for(Mask f:free){
  Mask x=f|base;
  if(A.arc(x,P.front(),P.back())){
   int u=cls[x],v=cls[x^gen];
   if(strong[u]&&strong[v])++edge[u][v];
  }
 }
 vector<vector<int>> adj(count);
 for(unsigned u=1;u<count;++u)for(auto [v,w]:edge[u])if(unsigned(v)!=u){adj[u].push_back(v);adj[v].push_back(u);}
 for(auto &row:adj){sort(row.begin(),row.end());row.erase(unique(row.begin(),row.end()),row.end());}
 auto m=[&](int a,int b){auto p=edge[a].find(b);return p==edge[a].end()?0:p->second;};
 uint64_t tri=0,cyc=0,clean=0;array<int,3> ex{};
 for(unsigned a=1;a<count;++a)for(int b:adj[a])if(unsigned(b)>a){
  auto i=upper_bound(adj[a].begin(),adj[a].end(),b),j=upper_bound(adj[b].begin(),adj[b].end(),b);
  while(i!=adj[a].end()&&j!=adj[b].end()){
   if(*i<*j)++i;
   else if(*j<*i)++j;
   else{
    int c=*i++;
    ++tri;
    int u=b,v=c;
    if(!(m(a,u)&&m(u,v)&&m(v,a)))swap(u,v);
    if(m(a,u)&&m(u,v)&&m(v,a)){
     ++cyc;
     if(m(a,u)==1&&m(u,v)==1&&m(v,a)==1&&!m(u,a)&&!m(v,u)&&!m(a,v)&&!m(a,a)&&!m(u,u)&&!m(v,v)){
      if(!clean)ex={int(a),u,v};
      ++clean;
     }
    }
   }
  }
 }
 cout<<n<<" blue orbit vertices "<<count-1<<" strong-only triangles "<<tri<<" with directed cycle "<<cyc
     <<" clean (blue-layer only) "<<clean<<'\n';
 if(n%2)assert(tri==0);
 if(n==10)assert(count-1==8784&&tri==894612&&cyc==108218&&clean==90601);
 if(clean){
  for(int i:ex)cout<<"rep "<<reps[i]<<" H="<<A.H(A.rows(reps[i]))<<'\n';
  for(int k=0;k<3;++k)for(Mask f:free)if(
    A.arc(f|base,P.front(),P.back())&&cls[f|base]==ex[k]&&cls[(f|base)^gen]==ex[(k+1)%3]){
   Mask x=f|base;auto a=A.rows(x);
   cout<<"flag ";
   for(int v:P)cout<<__builtin_popcount(a[v])<<' ';
   cout<<"mask (physical paired labeling) "<<x<<" frame ";
   for(int v:P)cout<<v<<' ';cout<<'\n';break;
  }
 }
}
