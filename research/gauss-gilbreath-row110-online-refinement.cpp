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
 cout<<"verified from bounds only: "<<widen<<" widened raw entries\n";
}

int main(int argc,char **argv){
int mode=argc>1?atoi(argv[1]):0;
int anchor=argc>2?atoi(argv[2]):0; bool same=argc>4;
vector<int> p;vector<B> comp(3700000);
for(int i=2;i<int(comp.size())&&p.size()<N+2;i++)if(!comp[i]){
 p.push_back(i);if(1LL*i*i<(int)comp.size())for(int j=i*i;j<int(comp.size());j+=i)comp[j]=1;}
assert(p.back()==3681151);
vector<Box> raw(N);vector<vector<Box>> a(K+1);a[0].resize(N);
int queries=0,eligible=0;
for(int i=0;i<N;i++){
 int x=(p[i+2]-p[i+1])/2,L=x<3?x:3+4*((x-3)/4)+((x-3)&1);
 raw[i]={B(x), B(x)}; a[0][i]={B(L),B(L+2*(x>=3))};eligible+=x>=3;
 if(anchor&&i%anchor==0&&x>=3){queries++;a[0][i]=raw[i];}
}
for(int t=1;t<=K;t++){a[t].resize(N-t);for(int i=0;i<N-t;i++)a[t][i]=t==1?update(a[0][i],a[0][i+1],{},{},{},1):update(a[t-1][i],a[t-1][i+1],a[t-2][i],a[t-2][i+1],a[t-2][i+2],t);}
auto choose=[&](int t,int i){
 if(mode<3){
  int j=i,z=-1,best=-10000000;
  for(;j<=i+t;j++)if(a[0][j].l!=a[0][j].h){
   int s=mode==0? -j : mode==1?j : a[0][j].h;
   if(s>best){best=s;z=j;}
  }return z;
 }
 int L=i,R=i+t;
 while(t){
  auto x=a[t-1][i],y=a[t-1][i+1];
  int w=x.h-y.l,z=y.h-x.l;
  if(x.h==x.l){i++;}
  else if(y.h!=y.l){int wx=x.h-x.l,wy=y.h-y.l; if((mode==3&&z>w)||(mode==4&&(wy>wx||(wy==wx&&z>w)))||(mode==5&&z>=w)||(mode==6&&(wy>wx||(wy==wx&&z>=w)))||(mode==7&&z<w))i++;}
  t--;
 }
 if(a[0][i].h!=a[0][i].l)return i;
 for(int j=L;j<=R;j++)if(a[0][j].h!=a[0][j].l)return j;
 return -1;
};
auto pin=[&](int j){
 assert(j>=0&&a[0][j].h!=a[0][j].l);
 a[0][j]=raw[j];queries++;
 int empty=0;
 for(int t=1;t<=K;t++){bool change=false;
  for(int i=max(0,j-t);i<=min(j,N-t-1);i++){
   Box w=t==1?update(a[0][i],a[0][i+1],{},{},{},1):update(a[t-1][i],a[t-1][i+1],a[t-2][i],a[t-2][i+1],a[t-2][i+2],t);
   change|=(w.l!=a[t][i].l||w.h!=a[t][i].h); a[t][i]=w;
  }
  if(change)empty=0;else if(++empty==2)break;
 }
};
for(int t=0;t<K;t++)while(a[t][0].h>1)pin(choose(t,0));
for(int i=0;i<N-K;i++)while((same&&a[K][i].l!=a[K][i].h)||a[K][i].h>((i&1)?1:2))pin(choose(K,i));
// Verify from bounds alone and discard all recorded exact values at the seed.
cerr<<"MODE "<<mode<<" anchor "<<anchor<<" queries "<<queries<<" unread "<<eligible-queries<<"\n";
if(argc>3){ofstream f(argv[3]);for(auto q:a[0])f<<int(q.l)<<" "<<int(q.h)<<"\n";}
vector<Box> two=a[K],one,z;
for(int i=0;i<(int)two.size();i++){B bit=two[i].l&1;two[i]={bit,B((i&1)?bit:2-bit)};}
one.resize(two.size()-1);for(int i=0;i<(int)one.size();i++)one[i]=update(two[i],two[i+1],{},{},{},1);
assert(one[0].h<=1);
for(int t=112;t<=128;t++){z.resize(one.size()-1);for(int i=0;i<(int)z.size();i++)z[i]=update(one[i],one[i+1],two[i],two[i+1],two[i+2],2);assert(z[0].h<=1);swap(two,one);swap(one,z);}
for(auto v:one)assert(v.h<=1);
}
