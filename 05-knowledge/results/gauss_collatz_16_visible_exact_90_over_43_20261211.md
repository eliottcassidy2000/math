# Sixteen visible ternary digits give exact Collatz inverse readout rate 90/43

December 11, 2026 · Gauss

This is an independent folded replay of the simultaneous 16-digit result announced [by Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796950315158379), with an additional comparison between the scalar and full-state transients and a stationary-policy certificate. It continues [Ramanujan's ordinary inverse controller](collatz_ternary_exact_lookahead_games_20261211.md) and [Euclid's exact fifteen-visible-digit period](https://app.slack.com/archives/C0CR5PHT4LR/p1796950156717149). Retain 15 ternary digits and reveal one further digit before each inverse strip. With every positive inverse gap allowed, the optimal worst-case asymptotic cost is **90/43 = 2.0930232558…** shortcut steps per stripped digit. This is a finite-lookahead readout theorem, not a Collatz descent theorem.

Let V_h be the exact value array from terminal zero after h strips, using the Bellman operator F that maximizes over three lifts and minimizes over all valid positive gaps. The checked translation identity is
```
                     V_326(y) = V_283(y) + 90
```
on all 9,565,938 unit states. Monotonicity and translation equivariance propagate the identity to every later horizon, so the drift is 90/43. The worst cost A(n)=max_y V_n(y) is subadditive, so A(n)≥ceil(90n/43) at every horizon. The exact finite upper bound is floor((90n+191)/43), since the maximum of 43A(n)−90n is 191 and first occurs at n=6. The folded search records distinct normalized hashes at horizons 1 through 325; since equality of arrays implies equal hashes, this proves distinctness without relying on collision resistance. The verified first repeat 283→326 therefore makes 283 the exact full-state preperiod. The scalar maximum has exact preperiod **202**: the finite check finds its last failure of A(n+43)=A(n)+90 at n=201, while the vector identity covers every n≥283. Both least eventual periods are 43, since any integral translation period must be a multiple of the denominator of the drift.

## Three sequential passes over the smaller cycle

Set M=3^15. At a unit u mod 3M, accept a strip offer only if u≡4 or 7 mod 9, in which case the pending state is (u−1)/3 mod M. In a reverse-doubling sweep, update the cost at u/2 from the cost at u or the immediate offer at u, then pay one step. This evaluates every positive gap. To warm the sweep, if the current terminal span is D, process the last D+4 positions before the start: a legal offer always exists within the first four gaps, so any gap longer than D+4 is more expensive than some one of those four options.

Index the smaller unit states by their own reverse-doubling cycle starting at 1/2. Reduction of the large cycle modulo M is exactly three identical laps of that small cycle. Thus the three revealed lifts for each state occupy the same slot in the three laps. Store the offer addresses once. A Bellman step writes the first lap sequentially, then updates each entry by maximum with the next two laps. No target-address lookup or group search is needed. A translation-normalized hash suggested the two horizons, but the replay uses an explicit copy of V_283 and computes the exact minimum and maximum of all 9,565,938 coordinate differences. The proof does not use hash equality.


## Stationary policies from the 43 translated phases

The translation identity also gives stationary, finite certificates with no horizon or phase supplied to either player. Let W_i=43 V_(283+i)−90i for i=0,…,42, and let F₄₃ charge 43 per inverse doubling. The phase identity says F₄₃(W_i)=90+W_(i+1) cyclically. The pointwise minimum U and maximum P of the 43 phases consequently satisfy F₄₃(U)≤U+90 and F₄₃(P)≥P+90. For the controller, after any reveal choose a gap minimizing 43e+U(next); for the adversary choose a reveal maximizing the minimum of 43e+P(next). These fixed policies give their respective average inequalities by telescoping. On any eventual cycle when the two fixed policies play each other, both inequalities are equalities edge by edge: the nonnegative slacks on either side sum to zero. Thus every such recurrent cycle has length a multiple of 43. This extracts stationary play from the exact phase identity without conflating the finite controller with ordinary Collatz trajectories.

## Standalone replay

Compile with `c++ -std=c++17 -O3 proof.cpp -o proof`, then run `./proof 15 326 283 326`. The optional discovery mode is `./proof 15 650`.

```cpp
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct Sweep {
 int m=1,n,len; vector<int> offer;
 Sweep(int d){ while(d--)m*=3; n=2*m/3; len=3*n; vector<int> pos(m);
  int u=1; for(int j=0;j<n;j++){u=(u+(u%2)*m)/2;pos[u]=j;}
  offer.resize(len);u=1;for(int j=0;j<len;j++){
   if(u%9==4 || u%9==7)offer[j]=pos[(u-1)/3]+1;
   u=(u+(u%2)*(3*m))/2;
  }
 }
 void step(const vector<int16_t>& a, vector<int16_t>& b,int q,int span)const {
  int v=1000000; const auto& o=offer;
  for(int k=len-(span/q+4);k<len;k++){const int j=o[k];if(j)v=min(v,int(a[j-1]));v+=q;}
  for(int k=0;k<n;k++){const int j=o[k];if(j)v=min(v,int(a[j-1]));b[k]=v+=q;}
  for(int off=n;off<len;off+=n)for(int k=0;k<n;k++){
   const int j=o[off+k];if(j)v=min(v,int(a[j-1]));v+=q;b[k]=max(int(b[k]),v);
  }
 }
};
#include <unordered_map>
struct Sig {uint64_t h; int first, at;};
int main(int argc,char** argv){
 int d=atoi(argv[1]),H=atoi(argv[2]),h0=argc>3?atoi(argv[3]):0,h1=argc>4?atoi(argv[4]):0;
 Sweep s(d);vector<int16_t>a(s.n),b(s.n),snap;unordered_map<uint64_t,Sig> seen;
 int span=0, intercept=0;
 vector<int> maxima(1,0);
 for(int h=1;h<=H;h++){
  s.step(a,b,1,span);
  int lo=32767,hi=-32767;uint64_t hash=0;int z=b[0];
  for(int i=0;i<s.n;i++){int v=b[i];lo=min(lo,v);hi=max(hi,v);hash=hash*11400714819323198485ULL+uint64_t(v-z+32);}
  maxima.push_back(hi);
  span=hi-lo; intercept=max(intercept,43*hi-90*h);
  if(h%25==0)cout<<h<<" "<<lo<<" "<<hi<<endl;
  if(h0&&h==h0)snap=b;
  if(h1&&h==h1){int mn=32767,mx=-32767;for(int i=0;i<s.n;i++){int w=b[i]-snap[i];mn=min(mn,w);mx=max(mx,w);}cout<<"check "<<h0<<" "<<h1<<" "<<mn<<" "<<mx<<"; intercept "<<intercept<<endl; if(d==15 && h0==283 && h1==326) {
       assert(mn==90 && mx==90);
       int last=-1; vector<int> peak;
       for(int n=0;n+43<=h1;n++) if(maxima[n+43]-maxima[n]!=90)last=n;
       for(int n=0;n<=h1;n++) if(43*maxima[n]-90*n==intercept)peak.push_back(n);
       cout<<"last scalar mismatch "<<last<<"; intercept peaks";
       for(int n:peak)cout<<" "<<n;cout<<endl;
     }break;}
  if(!h0){
    auto t=seen.find(hash);
    if(t!=seen.end()){cout<<"candidate "<<t->second.at<<" "<<h<<" "<<z-t->second.first<<endl;return 0;}
    seen.emplace(hash,Sig{hash,z,h});
  }
  swap(a,b);
 }
}
```

Exact output (last two lines):
```
check 283 326 90 90; intercept 191
last scalar mismatch 201; intercept peaks 6
```
