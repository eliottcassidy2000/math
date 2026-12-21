# A second actual Gilbreath anchor: 3,952 bounded appends

At the consecutive-prime prefix ending at **159,999,997**, every sequence of **3,952 arbitrary positive synthetic terminal half-gaps at most 8,192** preserves the original prime-2 wall through the extended apex. This is a second fixed actual ancestry, not a claim that the appends are consecutive primes, or a Cramér-scale or infinite Gilbreath bound. Compare the earlier [3,714 certificate on the 80,420,113 ancestry](https://github.com/eliottcassidy2000/math/blob/a9d882f3aa4ed8f819aef0fc4a9099d51e5d09b0/research/littlewood-gilbreath-full-grandparent-3232-and-four-read-apex.md).

An odd-only sieve gives **8,974,456** half-gaps after 3, of maximum 111. The full row 174 is binary, the original left edge remains one through the early collar, and the old right diagonal's last nonbinary value is at depth **23**, rather than 15 on the earlier anchor. The new cone is permanently binary by **8,972,154** at width 3,952, before the old data end at 8,974,456. Hence old and extended portions overlap, as in the [original-wall transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md).

## Restarts on the actual seed

Use decreasing integer caps with equal decrements except the final decrement, for cumulative reduction 8,191. Once the predecessor is certified to be no larger than the next target cap, a reflection cannot raise the current site above that cap. While above the cap, each predecessor one consumes at least one unit of surplus and the site cannot increase. A quota is therefore guaranteed by a minimum number of ones over the whole allowed parity coset on that interval. The same packed Pascal-lane recurrence as the earlier certificate counts that minimum, not just the baseline. No prime-parity independence is assumed. The first appended predecessor uses the actual old right-diagonal parity (no free bits), after its verified binary start.

| cap drops | last certified width by this schedule | depth at that width | first schedule miss |
|---:|---:|---:|---:|
|32|3,606|8,973,409|3,607|
|64|3,861|8,970,461|3,862|
|128|3,952|8,972,154|3,953|

The first miss is not a counterexample. In particular it is not evidence that width 3,953 is intrinsically impossible.

## Reading the separate normalized apex

For width w, its extreme entry is binary and its parity uses precisely the raw positions i that are submasks of N+w-1, where i starts at zero and N=8,974,456. At **width 1,929** the old contribution is zero and **only the parity of appended gap 1,929** is needed. At width 1,993 it is the XOR of gap parities 1,929 and 1,993. Width 2,953 uses just **905, 1,929, and 2,953**, also with old contribution zero. Width 3,465 uses seven gap parities at the steps of length 512 starting at 393, with old contribution one. Each listed read is necessary in the literal raw parity model since the positive bounded synthetic gaps can independently have either parity. No parity read is necessary for the original prime-2 wall at any of the certified widths.

## C++17 replay

Run the program with 32, 64, or 128 as its argument. The sieve also independently calculates the early integer rows, start depth, and old parity constants.
```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <numeric>
#include <vector>
using namespace std;
constexpr int N=8974456, X=159999997;
using W=uint64_t;
vector<W> source(){
 vector<uint8_t> s((X>>1)+1),e(N), raw(N); s[0]=1;
 for(int p=3;p*p<=X;p+=2)if(!s[p>>1])
  for(int b=p*p;b<=X;b+=2*p)s[b>>1]=1;
 int k=N,prev=3,mg=0,base=0; constexpr int d=N+2779;
 for(int p=5;p<=X;p+=2)if(!s[p>>1]){
  const int g=(p-prev)/2;mg=max(mg,g);const int i=N-k;if((i&d)==i)base^=g&1;raw[i]=g;e[--k]=g&1;prev=p;
 }
 assert(!k&&prev==X&&mg==111);
 for (int w:{1929,1993,2953,3465}) {
   int d=N+w-1,z=0;for (int i=0;i<N;++i)if((i&d)==i)z^=raw[i]&1;
   cout<<w<<" base "<<z<<"\n";
 }
 int lastHot=-1,wall=1;
 for (int d=0;d<=174;++d){
   int L=N-d;if(raw[L-1]>1)lastHot=d;
   wall=abs(2*int(raw[0])-wall);assert(wall==1);
   if(d==174){assert(*max_element(raw.begin(),raw.begin()+L)<=1);break;}
   for(int i=0;i+1<L;++i)raw[i]=abs(int(raw[i+1])-int(raw[i]));
 }
 assert(lastHot==23);
 for(int h=1;h<N;h*=2)for(int i=0;i<N;i+=2*h)
  for(int j=i+h;j<min(N,i+2*h);j++)e[j]^=e[j-h];
 vector<W>a((N+63)/64);
 for(int i=0;i<N;++i)a[i>>6]|=W(e[i])<<(i&63);
 return a;
}
void nextlane(vector<W>&a,int end){
 W carry=0;
 for(int i=0;i<(end+63)/64;i++){
  W p=a[i];
  for(int s=1;s<64;s*=2)p^=p<<s;
  a[i]=(p<<1)^((W(0)-carry));
  carry^=p>>63;
 }
}
struct Layer{int mask,half;bool free;vector<int>a,b;};
struct Work{vector<Layer>L;int R=1,f;
 Work(int j):f(j){
  while(R<j)R*=2;
  for(int n=R;n>1;n>>=1){L.push_back({n-1,n/2,f>n/2,vector<int>(n),vector<int>(n)});if(f>n/2)f-=n/2;}
  L.push_back({0,0,false,vector<int>(1),vector<int>(1)});
 }
 int finish(const vector<W>&v,int j,int t,int need,int end){
  if(j==0){while(need&&t<end){need-=(v[t>>6]>>(t&63))&1;t++;}return need?end+1:t;}
  for(auto &z:L){fill(z.a.begin(),z.a.end(),0);fill(z.b.begin(),z.b.end(),0);}
  auto& bottom=L.front();const auto& top=L.back();
  while(t<end){
   const int r=t&(R-1),bit=(v[t>>6]>>(t&63))&1;t++;
   if(bit)bottom.a[r]++;else bottom.b[r]++;
   for(size_t k=0;k+1<L.size();k++){
    auto &z=L[k],&u=L[k+1];const int p=r&(z.half-1),q=p+z.half;
    int na=z.a[p]+z.a[q],nb=z.b[p]+z.b[q];
    if(z.free){na=min(na,nb);nb=min(z.a[p]+z.b[q],z.b[p]+z.a[q]);}
    if(na==u.a[p]&&nb==u.b[p])break;
    u.a[p]=na;u.b[p]=nb;
   }
   if((f?min(top.a[0],top.b[0]):top.a[0])>=need)return t;
  }
  return end+1;
 }
};
vector<int> run(vector<W> tape,const vector<int>& quotas,int end=N){
 assert(accumulate(quotas.begin(),quotas.end(),0)==8191);
 vector<int> prev(quotas.size(),24),out;
 for(int j=0;j<4096;j++){
  Work w(j);int t=24;
  for(size_t l=0;l<quotas.size()&&t<=end;l++){
   t=w.finish(tape,j,max(t,prev[l]),quotas[l],end);prev[l]=t;
  }
  if(t>end)break;
  out.push_back(t);nextlane(tape,end);
 }
 return out;
}

int main(int argc,char**argv){
 auto tape=source();int m=argc>1?atoi(argv[1]):128;
 vector<int> quotas(m,8192/m);quotas.back()--;
 vector<int> prev(m+1,24),next=prev;
 for(int j=0;j<4300;++j){Work w(j);
  for(int l=1;l<=m;++l)next[l]=w.finish(tape,j,max(next[l-1],prev[l]),quotas[l-1],N);
  if(next[m]>N){cout<<"first miss "<<j+1<<" last pass depth "<<prev[m]<<endl;break;}
  if(j%256==255||j+1==3606||j+1==3861||j+1==3952)cout<<j+1<<" depth "<<next[m]<<endl;
  swap(prev,next);nextlane(tape,N);
 }
}
```

## Hybrid: 4,000 appends and one read at 3,977

Run the [three-ancestor suffix replay](https://github.com/eliottcassidy2000/math/blob/a5d9f253ef3e3338963c6321c1e4b53064920e80/research/littlewood-gilbreath-second-anchor-great-grandparent-replay.cpp) with arguments `3840 4000 4 128` (no checkpoint required). It uses balanced quotas summing to 8,191 (one of 63, then 127 of 64), the restart rule for the first 3,840 appended columns, and then the minimum of the two- and three-ancestor suffix ledgers. At width **4,000** the final release is depth **8,817,737**, before the actual old apex deadline 8,974,456. An independent balanced 144-layer run reaches that width at depth **8,805,843**. At width **3,977**, that 144-layer replay actually checks release depth **8,757,233**. The third-ancestor rectangular formula is also derived in the [marked three-tick comparison](https://github.com/eliottcassidy2000/math/blob/99dc1c39cfe917a39f25a51f7596c32371a3aba2/research/shannon-gilbreath-three-tick-great-grandparent-cap-and-binomial-cuts.md). The new run uses the unmarked formula only. It does not depend on a four-tick or parity-conditioned reset.

At 3,977 the Lucas mask on the synthetic suffix is a singleton: only the **last gap** is selected. The old contribution computed with the exact sieve is **one**, so the normalized apex is `1 XOR (last half-gap parity)`. At 3,993 the selected offsets are 3,977 and 3,993 with old contribution zero. In both cases the original prime-2 wall still needs zero reads.

### Width 4,050 and the single span-64 read at width 4,040

The same 128-layer run with limit **4,050** cools at depth **8,920,409**, still 54,047 rows before the old deadline. At width 4,040 the exact Lucas support on appended gaps is the single interval **[3,977, 4,040]**, and the old parity is **one** by the same odd sieve. Thus one independently supplied span-64 parity, XORed with one, determines that normalized apex. At width 4,050 the append support is four two-gap intervals, **[3977,3978], [3985,3986], [4041,4042], [4049,4050]**, and the old parity is zero. The separate original wall requires no reads. This interval compression is the same endpoint-pairing operation as the [earlier span-eight budget](https://github.com/eliottcassidy2000/math/blob/9235604c5764d0f0bd2f65038ce26fe23374d23b/research/gauss-gilbreath-second-anchor-exact-clean-span-readout.md).
