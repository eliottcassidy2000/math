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
 int aut(const vector<B>& rows,const vector<int>& score,int i,B used,array<int,11>& g) const {
  if(i==n)return 1;
  int r=0;
  for(int j=0;j<n;++j)if(!(used>>j&1)&&score[i]==score[j]){
   bool ok=true;
   for(int k=0;k<i&&ok;++k)ok=((rows[i]>>k)&1)==((rows[j]>>g[k])&1);
   if(ok){g[i]=j;r+=aut(rows,score,i+1,used|1<<j,g);}
  }
  return r;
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
 int fixed(const vector<B>& a,int i,B done) const {
  if(__builtin_popcount(done)==2*p){
   if(i<0)return 0;
   int j=n%2?n-1:rev[i];return a[i]>>j&1;
  }
  int sum=0;
  for(int j=0;j<2*p;++j)if(!(done>>j&1)&&(i<0||(a[i]>>j&1)))sum+=fixed(a,j,done|1<<j|1<<rev[j]);
  return sum;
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
 int dia(const vector<B>& a) const {
  int d=0;
  for(int i=0;i<n;++i){
   unsigned r=1<<i;
   for(int k=0;k<n;++k){
    if(r==full){d=max(d,k);break;}
    unsigned q=r;
    for(;q;q&=q-1)r|=a[__builtin_ctz(q)];
   }
  }
  return d;
 }
};
int main(int argc,char**argv){
 int stop=argc>1?stoi(argv[1]):10;if(stop>10)return 2;
 for(int n=3;n<=stop;++n){
  Atlas A(n);
  unsigned size=1u<<A.m;
  vector<bool> done(size,false);vector<Mask> work;work.reserve(3840);
  int all=0,strong=0,weak=0,pure=0,weakpure=0;
  map<int,int> bridgehist,autweak,weakdia;map<pair<int,int>,int> witnesses;
  for(Mask x=0;x<size;++x)if(!done[x]){
   work={x};done[x]=true;
   for(size_t k=0;k<work.size();++k)for(unsigned i=0;i<A.gen.size();++i){
    Mask y=A.image(work[k],i);
    if(!done[y]){done[y]=true;work.push_back(y);}
   }
   ++all;
   auto a=A.rows(x);
   vector<int> d;for(unsigned s:a)d.push_back(__builtin_popcount(s));
   auto order=d;sort(order.begin(),order.end());
   int L=99,s=0;
   for(int k=1;k<n;++k){s+=order[k-1];L=min(L,s-k*(k-1)/2);}
   if(!L)continue;
   ++strong;
   unsigned gc=1u<<A.p;for(int i=2;i<=A.p;++i)gc*=i;
   assert(gc%work.size()==0);
   unsigned cent=gc/work.size();
   array<int,11> g{};
   int aut=A.aut(a,d,0,0,g),hf=A.fixed(a,-1,0),h=A.H(a);
   assert(h%aut==0 && hf%cent==0);
   if(h/aut==hf/int(cent))++pure;
   if(L!=1)continue;
   ++weak;
   if(h/aut==hf/int(cent))++weakpure;
   ++autweak[aut];++weakdia[A.dia(a)];
   set<pair<int,int>> edges;
   for(unsigned u=1;u<A.full;++u){
    int val=0;for(int i=0;i<n;++i)if((u>>i)&1)val+=d[i];
    int k=__builtin_popcount(u);
    if(val-k*(k-1)/2!=1)continue;
    int a0=-1,b0=-1;
    for(int i=0;i<n;++i)if(u>>i&1)if(unsigned w=(~u&a[i])){
     assert(a0<0&&__builtin_popcount(w)==1);a0=i;b0=__builtin_ctz(w);
    }
    assert(a0>=0);edges.emplace(a0,b0);
    if(k>=2&&k<=n-2){
      vector<int> small,large;
      for(int j=0;j<n;++j)((u>>j&1)?small:large).push_back(d[j]);
      assert(*max_element(small.begin(),small.end())<*min_element(large.begin(),large.end()));
    }
   }
   set<pair<int,int>> direct;
   for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(a[i]>>j&1){
    auto b=a;b[i]^=1<<j;if(!A.strongly_connected(b))direct.emplace(i,j);
   }
   assert(edges==direct);
   ++bridgehist[edges.size()];
  }
  const int N[]={0,0,0,2,2,8,12,88,176,2752,8784};
  const int S[]={0,0,0,1,1,6,9,79,162,2661,8599};
  const int W[]={0,0,0,1,1,5,6,38,63,631,1462};
  const int D[]={0,0,0,1,0,1,0,2,1,20,9};
  assert(all==N[n] && strong==S[n] && weak==W[n] && weakdia[2]==D[n]);
  if(!weakdia[2])weakdia.erase(2);
  assert(pure==(n==3||n==5) && weakpure==(n==3));
  cout<<n<<" self-converse "<<all<<" strong "<<strong<<" weak "<<weak
      <<" strong pure "<<pure<<" weak pure "<<weakpure<<"\n";
  for(auto const &v:{bridgehist,autweak,weakdia}){
    for(auto [i,j]:v) cout<<i<<':'<<j<<' ';
    cout<<"\n";
  }
 }
}
