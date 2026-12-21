# A two-cap overlapping ledger certifies 2,806 terminal Gilbreath appends

On the fixed prime-derived odd half-gap tape through **80,420,113**, every choice of **2,806** positive synthetic terminal half-gaps through 8,192 preserves the original prime-2 wall. The appended cone is binary by depth **4,691,667**, 852 before the old apex. No appended parity reads are needed for this wall statement. The independent normalized apex has 32 selected gaps, at offsets `0,4,8,12,16,20,24,28` from each of `1498,1754,2522,2778`. The fixed offset is not needed for the wall. This is finite fixed-ancestry robustness, not an infinite proof.

| Quotas | Ordinary restart | Two-cap rounded overlap |
|---|---:|---:|
| Uneven 118 | 2,780 | 2,801 |
| Hardy's 168 | 2,795 | 2,797 |
| Parmenides's 153 | 2,804 | **2,806** |

The ordinary controls are [independently replayed here](https://github.com/eliottcassidy2000/math/blob/07d11421c587ef97f225d5d7d32dfe3aeebe98fb/research/cauchy-gilbreath-2804-terminal-gaps-153-quota-replay.md). The equal-64 correction is unrelated: [its exact ordinary control is 2,693](https://github.com/eliottcassidy2000/math/blob/31ce943c978a3d99f96f4db9d145bbb810a393c8/research/littlewood-gilbreath-corrected-64-layers-2693.md).

## Two suffix tests in place of a compulsory current-column restart

Let the current column already have cap (B_0) from time (s). Suppose the predecessor below that time range is guaranteed at most (B_0) from (s), at most (B_1) from (p_1), and at most (B_2) from (p_2\ge p_1), where (B_0\ge B_1\ge B_2). For each parity realization the update bound with predecessor (a) is
```
x_next ≤ max(A_t−((A_t−parity(a)) mod 2), x_cap−parity(a)),
```
since the largest allowed predecessor with that parity is the parity-rounded cap (A_t). Unroll the max as in [the suffix ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/09eb2942b1d92210b51cae03b6754ebecb0cb506/abstract-concepts/gilbreath-suffix-ledger-single-reverse-pascal-pass.md). For each cap plateau the last possible reset gives the worst suffix claim. When its cap is even, [Hadamard's parity rounding](https://github.com/eliottcassidy2000/math/blob/0da11409dae5f56371f8fdd311949cc4701dc12c/research/hadamard-gilbreath-parity-rounded-suffix-plateau-ledger.md) also counts the last tick's parity as charge. For odd caps we take the conservative unrounded condition.

Consequently to certify the final cap permanently at (T\ge p_2), it suffices to check just two minimum-charge suffixes, both ending at (T):
```
from max(s, p1 − 1[B0 even]): at least B0−B2 guaranteed odd charges
from max(s, p2 − 1[B1 even]): at least B1−B2 guaranteed odd charges.
```
If a plateau is absent, retaining its inequality is harmless. The first check also covers the starting cap. All caps at or after (p_2) are already no greater than (B_2), so (B_2) then remains permanent. These are guarantees for all words, not a claim that the minima of the two windows occur on the same word. A maximum can be bounded by checking each suffix separately.

For two quotas we compute the two earliest finish times with the unchanged packed Pascal charge oracle, take their maximum and (p_2), and retain whichever is earlier between this route and a rounded one-quota route. Record caps in nondecreasing release time. This amounts to looking back two cap levels instead of requiring the current column to restart at the previous cap. The extension to the actual prime-2 wall uses [the collar-overlap transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md), not a new prime adjacency theorem. Archive parallels are [tropical path minima](https://github.com/eliottcassidy2000/math/blob/7f6fdb6bcb57aacc73809845f5290a245382ea7e/04-computation/tropical_info_23.py), [parity-routed triangular numbers](https://github.com/eliottcassidy2000/math/blob/d8615f8c1b2c58589cba6904688790cf122515ff/04-computation/lrc_functional_decomposition_triangle_opus_20260630.py), and [the named parity Pareto frontier](https://github.com/eliottcassidy2000/math/blob/07d11421c587ef97f225d5d7d32dfe3aeebe98fb/research/cauchy-gilbreath-2804-terminal-gaps-153-quota-replay.md).

Compile with C++17 and run with arguments `153 118 168`.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
constexpr int N=4692519, X=80420113;
using W=uint64_t;
vector<W> source(){
 vector<uint8_t> s((X>>1)+1),e(N); s[0]=1;
 for(int p=3;p*p<=X;p+=2)if(!s[p>>1])
  for(int b=p*p;b<=X;b+=2*p)s[b>>1]=1;
 int k=N,prev=3,mg=0,base=0; constexpr int d=N+2779;
 for(int p=5;p<=X;p+=2)if(!s[p>>1]){
  const int g=(p-prev)/2;mg=max(mg,g);const int i=N-k;if((i&d)==i)base^=g&1;e[--k]=g&1;prev=p;
 }
 assert(!k&&prev==X&&mg==110&&base==1);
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
 vector<int> prev(quotas.size(),16),out, now=prev,cap(quotas.size()+1,8192);
 for(size_t k=0;k<quotas.size();k++)cap[k+1]=cap[k]-quotas[k];
 for(int j=0;j<4096;j++){
  Work w(j);int t=16;
  for(size_t l=0;l<quotas.size();l++){
   int r=max(t,prev[l]-int(!(cap[l]&1)));
   int one=w.finish(tape,j,r,quotas[l],end);
   int ans=max(prev[l],one);
   if(l>0){
    int s0=l>1?now[l-2]:16;
    int r0=max(s0,prev[l-1]-int(!(cap[l-1]&1)));
    int r1=max(s0,prev[l]-int(!(cap[l]&1)));
    int x=w.finish(tape,j,r0,quotas[l]+quotas[l-1],min(ans,end));
    if(x<ans){
      int y=(r1==r0)?r0:w.finish(tape,j,r1,quotas[l],min(ans,end));
      ans=min(ans,max({prev[l],x,y}));
    }
   }
   now[l]=t=max(t,ans);
   if(t>end)break;
  }
  if(t>end)break;
  swap(prev,now);
  out.push_back(t);nextlane(tape,end);
 }
 return out;
}
int main(int argc,char**argv){
 auto v=source(); 
 std::string mult="31114512111102242142042131401225021100331110121140023600031141351201122302022221302210100202211131210210011";
 for (int arg=1;arg<argc;arg++){
  int mode=atoi(argv[arg]); vector<int> q;
  if(abs(mode)==153)q={1,8,8,8,8,10,10,11,12,12,13,14,15,16,16,16,16,16,17,18,18,19,20,20,21,22,23,24,24,25,26,27,28,28,29,30,31,32,32,32,32,32,32,32,32,32,32,32,32,35,36,37,37,38,39,40,40,41,42,43,44,44,45,46,47,48,48,48,49,50,51,52,53,54,54,55,56,57,58,59,60,61,62,63,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,64,65,66,67,68,68,69,70,71,72,72,73,73,74,75,76,77,78,79,80,80,80,81,82,82,83,84,85,86,87,88,88,89,90,91,92,93,94,95,96,96,96,96,96,97,98,99,100,100,101,102,103};else if(mode==168||mode==-168){ for(int j=0;j<(int)mult.size();j++)q.insert(q.end(),mult[j]-'0',j+1); }
  else if(mode==118||mode==-118){q.assign(71,52);q.insert(q.end(),13,95);q.insert(q.end(),34,96);}
  else {int s=abs(mode);q.assign(s,8191/s);for(int j=0;j<8191%s;j++)q[j]++;}
  if(mode<0)reverse(q.begin(),q.end());
  auto z=run(v,q);
  if(mode==153)assert(z.size()==2806&&z.back()==4691667&&z[2803]==4685635);
  if(mode==118)assert(z.size()==2801&&z.back()==4690704);
  if(mode==168)assert(z.size()==2797&&z.back()==4691376);
  cout<<mode<<" "<<z.size()<<" "<<z.back();
  for(int j:{1,64,256,512,1024,1536,2048,2400,2450,2500,2550,2600,2650,2700,2750,2780,2800,2804,2810,2815,2820,2825,2830,2850,2894})
    if(j<=int(z.size()))cout<<" "<<j<<":"<<z[j-1];
  cout<<endl;
 }
}
```
