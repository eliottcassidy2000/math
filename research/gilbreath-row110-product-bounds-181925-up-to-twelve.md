# The exact seed allows 181,925 broad raw boxes without prime tests

The [zero-query linked-wheel certificate](https://github.com/eliottcassidy2000/math/blob/d20af518d2ccba40289aa3c7fd74d87a9ee363a8/research/gilbreath-row110-zero-queries-sharp-1223-wheel.md) keeps the original narrow colors but supplies arithmetic linkage. In the complementary **product-box** model, use no wheel tests and permit far more uncertainty at a retained coarse site. Starting with [Gauss's 155,484 two-choice boxes](https://github.com/eliottcassidy2000/math/blob/1f5fcc683fb19ab95ca795bd0959df127bc0bdd2/research/gauss-gilbreath-row110-155484-coarse-box-certificate.md), a joint widening pass gives **181,925 ambiguous raw heights**, including **121,363 with at least three candidates** and **533 with twelve**. Every independent completion gives the identical row 110, the earlier leading wall, and a binary row at 112. The 80,219 remaining singleton boxes include those initially fixed by the shallow colors.

The new accepted palette is a single step-two interval per site. These are generated colors (and may be much wider than the original four-wide colors), selected offline. Giving two endpoints or an interval name is still an observation; the number of admissible assignments is not the number of bits sent to describe the bank. The independence is real: the Cartesian product of this bank has about **2^318060.50** completions, and verification assumes no prime or endpoint tests at all.

## Widen jointly instead of treating each site as read or unread

Once the original two-choice bank is verified, sweep in the fixed order of the old upper color endpoints. At each site offer one more parity-matched value at the lower end, then at the upper end if the lower offer fails. Continue while either offer passes, up to the current target width. Repeat the sweep with target numbers of options 3, 4, 6, 8, 12. Each trial propagates the entire current joint box with the exact independent shared-middle diamond, preserving required wall caps and all row-110 singletons. It never certifies a widened site with the previous uncertain sites temporarily fixed.

Acceptance is monotone in information in the direction the proof needs: the updated box is a valid upper relaxation for every candidate tape, and a rejected trial leaves the last accepted array unchanged. An independent verification rebuilds every row from the final interval endpoints, including row112. The final counts are:

| choices at site | sites |
|---:|---:|
| 1 | 80,219 |
| 2 | 60,562 |
| 3 | 40,738 |
| 4 | 29,618 |
| 5 | 18,834 |
| 6 | 14,964 |
| 7 | 8,582 |
| 8 | 4,064 |
| 9 | 2,543 |
| 10 | 866 |
| 11 | 621 |
| 12 | 533 |

The readback distinction is useful: the arithmetic graph can avoid exact reads even during acquisition, while the wide product boxes certify many more unrelated alternatives without arithmetic. This is a finite seed certificate, not an infinite supply of seeds.

## Replay

Save and compile as C++17 with `-O3`. Generate using `./wide 2 alternate same bank.txt`, then run the independent bounds-only check `./wide verify same < bank.txt`. The verification mode exits before running a prime sieve.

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
   if(t==112||t==128)for(auto v:z)assert(v.h<=1);
   swap(two,one);swap(one,z);
 }
 cout<<"verified from bounds only: "<<widen<<" widened raw entries\n";
}
int main(int argc,char **argv){
 if(argc>1&&std::string(argv[1])=="verify"){verify(cin,argc>2);return 0;}

 int order=argc>1?atoi(argv[1]):0; bool same=(argc>3);
 vector<int> p;vector<B> composite(3700000);
 for(int i=2;i<int(composite.size())&&p.size()<N+2;i++)if(!composite[i]){
 p.push_back(i);if(1LL*i*i<(int)composite.size())for(int j=i*i;j<int(composite.size());j+=i)composite[j]=1;
 }
 assert(p.back()==3681151);
 vector<vector<Box>> a(K+1);
 vector<Box> raw(N),band(N);
 for(int i=0;i<N;i++){
 int x=(p[i+2]-p[i+1])/2,L=x<3?x:3+4*((x-3)/4)+((x-3)&1);
 raw[i]={B(x),B(x)};band[i]={B(L),B(L+2*(x>=3))};
 }
 a[0]=raw;
 for(int t=1;t<=K;t++){a[t].resize(N-t);for(int i=0;i<N-t;i++)a[t][i]=update(a[t-1][i],a[t-1][i+1],{}, {}, {},0);assert(a[t][0].h<=1);}
 int maxlane[2]={0,0};for(int i=0;i<N-K;i++)maxlane[i&1]=max(maxlane[i&1],int(a[K][i].h));
 assert(min(maxlane[0],maxlane[1])==1&&max(maxlane[0],maxlane[1])==2);
 int cold=maxlane[0]==1?0:1;const auto exactseed=a[K];
 vector<int> seq(N);iota(seq.begin(),seq.end(),0);
 if(order==1)reverse(seq.begin(),seq.end());
 if(order==2)stable_sort(seq.begin(),seq.end(),[&](int i,int j){auto s=[&](int k){return band[k].h;};return s(i)<s(j);});
 if(order>=3){mt19937 rng(order);shuffle(seq.begin(),seq.end(),rng);}
 std::array<std::array<Box,K+1>,K+1> tmp;array<int,K+1> st,en;
 auto trial=[&](int j,Box offer){
   tmp[0][0]=offer;st[0]=en[0]=j;int hmax=0;
   for(int t=1;t<=K;t++){
     st[t]=max(0,j-t);en[t]=min(j,N-t-1);
     auto get=[&](int s,int i){return i>=st[s]&&i<=en[s]?tmp[s][i-st[s]]:a[s][i];};
     for(int i=st[t];i<=en[t];i++){
       Box v;
       if(t==1)v=update(get(0,i),get(0,i+1),{},{},{},t);
       else v=update(get(t-1,i),get(t-1,i+1),get(t-2,i),get(t-2,i+1),get(t-2,i+2),t);
       if((i==0&&v.h>1)||(t==K&&(same?(v.l!=exactseed[i].l||v.h!=exactseed[i].h):(v.h>((i&1)==cold?1:2)))))return false;
       tmp[t][i-st[t]]=v;
     }
   }
   for(int t=0;t<=K;t++)copy_n(tmp[t].begin(),en[t]-st[t]+1,a[t].begin()+st[t]);
   return true;
 };
 int candidates=0,good=0;uint64_t sum=0;
 for(int j:seq)if(band[j].l!=band[j].h){candidates++;if(trial(j,band[j])){good++;sum+=j;}}
 cerr<<"order "<<order<<" prime "<<p.back()<<" lane "<<cold<<" candidates "<<candidates<<" coarse "<<good<<" sum "<<sum<<"\n";

 if(argc>2){int extra=0;for(int j:seq)if(a[0][j].l==a[0][j].h&&raw[j].l>=3){
   B x=raw[j].l;Box alt=(band[j].l==x)?Box{B(x-2),x}:Box{x,B(x+2)};
   if(trial(j,alt)){extra++;sum+=j;}
 }good+=extra;cerr<<"extra "<<extra<<" total "<<good<<" sum "<<sum<<"\n";}
 auto stats=[&](int k){std::array<int,128> f{};for(auto v:a[0]) f[1+(v.h-v.l)/2]++;cerr<<k;for(int j=1;j<128;j++)if(f[j])cerr<<" "<<j<<":"<<f[j];cerr<<"\n";};
stats(2);
for(int target:{3,4,6,8,12}) {for(int j:seq){auto v=a[0][j];while(1+(v.h-v.l)/2<target){if(v.l>2&&trial(j,{B(v.l-2),v.h})){v=a[0][j];continue;}if(v.h<99&&trial(j,{v.l,B(v.h+2)})){v=a[0][j];continue;}break;}}stats(target);}
for(int t=1;t<=K;t++)for(int i=0;i<N-t;i++){
   auto v=t==1?update(a[0][i],a[0][i+1],{},{},{},1):update(a[t-1][i],a[t-1][i+1],a[t-2][i],a[t-2][i+1],a[t-2][i+2],t);
   assert(v.l==a[t][i].l&&v.h==a[t][i].h);
   if(i==0)assert(v.h<=1);
   if(t==K){assert(v.h<=((i&1)==cold?1:2));if(same)assert(v.l==exactseed[i].l&&v.h==exactseed[i].h);}
 }
 // Forget all accepted numerical bounds at the seed except parity, cold lane, and cap two.
 vector<Box> two=a[K],one,z;
 for(int i=0;i<(int)two.size();i++) {
   B parity=two[i].l&1;
   two[i]={parity,B((i&1)==cold?parity:2-parity)};
 }
 one.resize(two.size()-1);for(int i=0;i<(int)one.size();i++)one[i]=update(two[i],two[i+1],{},{},{},1);
 assert(one[0].h<=1);
 for(int t=112;t<=128;t++){
  z.resize(one.size()-1);for(int i=0;i<(int)z.size();i++)z[i]=update(one[i],one[i+1],two[i],two[i+1],two[i+2],2);
  assert(z[0].h<=1);swap(two,one);swap(one,z);
 }
 int M=0;for(auto v:one)M=max(M,int(v.h));assert(M<=1);
 if(argc>=5){ofstream f(argv[4]);for(auto q:a[0])f<<int(q.l)<<" "<<int(q.h)<<"\n";}
 cout<<good<<" widened; row 128 upper cap "<<M<<" on "<<one.size()<<" cells\n";
}

```
