#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
using namespace std;
static constexpr int DMAX=255;
struct State{int p,a,b;std::array<uint8_t,DMAX+1> v;};
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):8388608,D=argc>2?atoi(argv[2]):192;
 if(N<1 || D<1 || D>DMAX)return 8;
 int limit=(int)ceil(2.0*N*log(2.0*N));
 vector<uint8_t> C((limit>>1)+1),lo(N),hi(N);
 int j=0,p0=0,last=0;
 for(int p=3;p<limit;p+=2)if(!C[p>>1]){
  if((int64_t)p*p<limit)for(int q=p*p;q<limit;q+=2*p)C[q>>1]=1;
  if(p0){int x=(p-p0)/2;if(x>253)return 4;int a=x<3?x:3+4*((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j==N){last=p;break;}}
  p0=p;
 }
 if(j!=N||last+4LL*N>=limit)return 5;
 vector<int> small;
 for(int p=3;p*p<limit;p+=2)if(!C[p>>1])small.push_back(p);
 auto read=[&](int p)->array<int,2>{
  if(!C[p>>1])return {0,0};
  int a=0,b=0,n=p;
  for(int q:small){
   if(q*q>n)break;
   if(n%q)continue;
   if(a)b=q;else a=q;
   do{n/=q;}while(n%q==0);
   if(n==1)return {a,b};
   if(!C[n>>1])return b?array<int,2>{-1,-1}:array<int,2>{a,n};
   if(b)return {-1,-1};
  }
  if(n>1)return b?array<int,2>{-1,-1}:array<int,2>{a,n};
  return {a,b};
 };
 auto sub=[](int a,int b,int c,int d){return !a||(!b&&(a==c||a==d))||(a==c&&b==d);};
 vector<State> X{{3,0,0,{}}},Y;
 array<int,128> key{};array<array<int,2>,128> val{};
 int peak=1,mx=0;
 for(int t=0;t<N;t++){
  int nkey=0,T=min(t,D);Y.clear();
  for(auto &x:X){
   for(int z:{lo[t],hi[t]}){
    int q=x.p+2*z,k=0;
    if(q>=limit)return 6;
    while(k<nkey&&key[k]!=q)++k;
    if(k==nkey){
     if(nkey==128)return 9;
     key[k]=q;val[k]=read(q);++nkey;
    }
    auto F=val[k];
    if(F[0]>=0){
     int a=x.a,b=x.b;
     for(int r:F)if(r&&r!=a&&r!=b){if(!a)a=r;else if(!b)b=r;else{a=-1;break;}}
     if(a>=0){
      if(b&&b<a)swap(a,b);
      State y{q,a,b,{}};y.v[0]=z;
      for(int i=1;i<=T;++i)y.v[i]=abs(int(y.v[i-1])-int(x.v[i-1]));
      if(t>=D){
       mx=max(mx,int(y.v[D]));
       if(y.v[D]>1){printf("FAIL %d end %d erased %d,%d cell %d\n",t+1,q,a,b,y.v[D]);return 1;}
      }
      auto same=[&](const State& w){return w.p==q && equal(w.v.begin(),w.v.begin()+T+1,y.v.begin());};
      if(none_of(Y.begin(),Y.end(),[&](const State& w){return same(w)&&sub(w.a,w.b,a,b);})){
       Y.erase(remove_if(Y.begin(),Y.end(),[&](const State&w){return same(w)&&sub(a,b,w.a,w.b);}),Y.end());
       Y.push_back(y);
      }
     }
    }
    if(lo[t]==hi[t])break;
   }
  }
  if(Y.empty())return 7;swap(X,Y);peak=max(peak,int(X.size()));
  if((t+1)%(1<<20)==0){printf("rank %d max %d live %zu\n",t+1,peak,X.size());fflush(stdout);}
 }
 printf("PASS N=%d D=%d max=%d endpoint_true=%d rowmax=%d\n",N,D,peak,last,mx);
 for(auto& x:X)printf("end %d label %d,%d\n",x.p,x.a,x.b);
}
