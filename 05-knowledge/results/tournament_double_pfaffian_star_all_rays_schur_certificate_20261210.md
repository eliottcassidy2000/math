# Two disjoint Pfaffian stars: the prefix bound is globally sharp through sixteen masks

2026-12-10. **Certified**, for the double-star signed sector only. This upgrades the [exact prefix coefficient](https://app.slack.com/archives/C0CR5PHT4LR/p1796883605138019) to an upper bound on **all** antipodal rays. In particular it disposes of the six-star deletion extremizer at order fourteen, without any relaxation to the larger anchored bound.

In the [double-star normal form](https://app.slack.com/archives/C0CR5PHT4LR/p1796883554390279), two disjoint consecutive triples each have their long edge reversed against a transitive order. Cyclically moving entire blocks past the origin is accomplished by switching the moved coordinates, so use the flips (0,2) and (b,b+2). Exchanging the two triples identifies the two complementary gaps. It suffices to check 3≤b≤3+floor((r−6)/2).

## The support that makes the Schur test small

Use weights W_xy=|xᵀSy|/2, so score is one quarter of the population quadratic. The optimal prefix vector has cumulative corrections q_a=1/r and q_c=−1/r on each flipped edge (a,c). Its four zero-population rays are the two internal gaps of each reversed triple. The other prefix rays form the support A, and its normalized vector p has score C_r−2/r, C_r=(r²−1)/24. The common supporting-row value in W units is λ=(r²−1)/6−8/r.

On a tangent variation supported on A, cumulative corrections are constant through each reversed triple, since its internal zero rays must stay zero. Consequently the flip Laplacian vanishes on such variations. The negative W energy there is exactly 2rΣ_B |B|q_B², where B runs over the two collapsed triples (size 3) and the singleton positions (size 1), with Σ_B |B|q_B=0. For an outside ray y, denote the weights to the active prefixes in cyclic order by w_y. Set g_y(B) to the previous active weight minus the next active weight around the collapsed position B. The sum of these differences is zero. Completing the square on the weighted tangent space gives the corrected outside/outside coefficient
    W_yz + (1/(2r)) Σ_B g_y(B) g_z(B)/|B|.
The outside/support coefficient remains w_y·p. If both are ≤λ for every outside ray and pair, the unrestricted quadratic is at most λ, with equality at p. This differs critically from completing the square across all prefixes including the four empty ones: that relaxed test can overshoot λ.

## Exact certificate

For each gap and each r=7,…,16 the computed maxima of r(w_y·p) and of 6r times the corrected outside-pair coefficient are:

| r | r × outside/support maximum | 6r × corrected outside/outside maximum |
|---:|---:|---:|
| 7 | 48 | 288 |
| 8 | 76 | 456 |
| 9 | 112 | 672 |
| 10 | 157 | 942 |
| 11 | 212 | 1272 |
| 12 | 278 | 1668 |
| 13 | 356 | 2136 |
| 14 | 447 | 2682 |
| 15 | 552 | 3312 |
| 16 | 672 | 4032 |

All these maxima equal their target values rλ and 6rλ. At fourteen masks the double-star signed objective therefore has exact continuous ceiling 447/56 in score units. Its gap 1/7 below C₁₄ alone beats the entire integer cyclic correction at all odd n≥9. This is not a bound for fourteen-mask objectives outside the double-star sector.

Replay (C++17; all inequalities use exact integers):
```cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using Row=array<int,16>;
struct Ray {Row s,g,w; int mask;};
pair<int,int> cert(int r,int b){
 int A[2]={0,b},B[2]={2,b+2}, q[16]={}, p[16],n[16];
 for(int f=0;f<2;f++)q[A[f]]=1,q[B[f]]=-1;
 vector<int> active;
 for(int i=0;i<r;i++){p[i]=(1<<(i+1))-1;n[i]=1+q[(i+1)%r]-q[i];if(n[i])active.push_back(i);}
 int m=active.size(), maxmean=-1, mx=-1;
 auto sign=[](int x,int j){return (x>>j&1)?1:-1;};
 auto mult=[&](int x){Row s{};
  for(int i=0;i<r;i++)for(int j=0;j<r;j++)s[i]+=(j>i?1:j<i?-1:0)*sign(x,j);
  for(int f=0;f<2;f++){s[A[f]]-=2*sign(x,B[f]);s[B[f]]+=2*sign(x,A[f]);}return s;};
 auto weight=[&](const Row&s,int x){int sum=0;for(int i=0;i<r;i++)sum+=s[i]*sign(x,i);return abs(sum)/2;};
 vector<Ray> out;
 for(int x=1;x<(1<<r);x+=2){
  Row s=mult(x),g{},w{};int mu=0,ws[16];bool used=false;
  for(int i:active){ws[i]=weight(s,p[i]);mu+=n[i]*ws[i];used|=(x==p[i]);}
  if(used){assert(mu==(r*(r*r-1)-48)/6);continue;}
  maxmean=max(maxmean,mu);
  for(int k=0;k<m;k++){
   int i=active[k],j=active[(k+m-1)%m],d=(i-j+r)%r;
   assert(d==1||d==3);g[k]=ws[j]-ws[i];w[k]=(3/d)*g[k];
  }
  out.push_back({s,g,w,x});
 }
 int h=r/2, h2=r-h, u=1<<h,v=1<<h2;vector<int> L(u),R(v);
 for(size_t j=0;j<out.size();j++){
  const Ray& y=out[j];L[0]=R[0]=0;
  for(int k=0;k<h;k++)L[0]-=y.s[k];
  for(int k=0;k<h2;k++)R[0]-=y.s[k+h];
  for(int t=1;t<u;t++){int bit=__builtin_ctz((unsigned)t);L[t]=L[t&(t-1)]+2*y.s[bit];}
  for(int t=1;t<v;t++){int bit=__builtin_ctz((unsigned)t);R[t]=R[t&(t-1)]+2*y.s[bit+h];}
  for(size_t i=0;i<=j;i++){
   auto& x=out[i];int z=3*r*abs(L[x.mask&(u-1)]+R[x.mask>>h]);
   for(int k=0;k<m;k++)z+=x.g[k]*y.w[k];
   mx=max(mx,z);
  }
 }
 return {maxmean,mx};
}
int main(){
 for(int r=7;r<=16;r++)for(int b=3;b<=3+(r-6)/2;b++){
  auto [u,v]=cert(r,b); int cap=(r*(r*r-1)-48)/6;
  cout<<r<<" "<<b<<" "<<u<<" "<<v<<endl;
  assert(u<=cap && v<=6*cap);
 }
}
```
