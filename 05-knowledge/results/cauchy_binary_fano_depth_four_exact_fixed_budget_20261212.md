# Three binary marks: the exact depth-four fixed budget is 28

For a hidden primitive hyperplane of (Z/16)^3 with no coordinate chart given, a primitive query x returns v₂(h·x), capped at 4. The minimum number of **fixed** probes distinguishing all 448 projective primitive functionals h is **28**. This closes [Euclid's 24–28 interval](https://github.com/eliottcassidy2000/math/commit/cb0e96874b65aac9db55fb1359d92755c45d4105). The lower bound here is finite exhaustive, with the entire search below; it is not an asymptotic lower bound at greater depth.

## Certificate reduction

A residue direction is a point of the Fano plane. Normalize each primitive vector mod 8 by multiplying by a unit so that its first odd coordinate is 1. Each direction has exactly 16 such points, as does the dual plane fiber over each nonzero residue functional. A bank only needs postprocessing up to units. Further, any two probes with identical normalized images mod 8 have the same incidence on the mod-8 hyperplanes, so duplicates do not help satisfy the necessary covering condition below. A nonprimitive probe factors through a primitive probe and cannot improve the lower bound.

For each mod-8 hyperplane H, the incident bank points must come from at least two residue directions: if they span only a line, a final-digit perturbation of the normal functional that annihilates that line but is not proportional to the residue normal produces indistinguishable mod-16 hyperplanes. The same argument works for the empty incident set. Incidence of a bank point mod 8 is enough for this test; its mod-16 lift does not change membership in H mod 8.

Equivalently, for each pair of distinct residue directions u,v, consider their unique Fano line and its sixteen mod-8 lifts. Each of these sixteen hyperplanes must contain a point from u or v. Encode a subset of points in direction u by three 16-bit masks, one for the incidence set on each of its lines. The pair constraint is that the OR of the two masks on their common line must equal 65535. There are just 21 pair constraints; using all pairs on each line is equivalent to the two-direction condition.

With at most 27 selected points, there is a direction with fewer than four points. By Euclid's even-slope lemma there can only be one. Use an invertible coordinate change to put it at e₁. If it is nonempty, send any one selected point in it to e₁ by a shear congruent to the identity mod 2; this does not change any residue direction. Therefore, with light-point count l, its possible choices number 1, 1, 15, 105 for l=0,1,2,3. The others have at least four points each, so none can have more than 27−20−l.

The search enumerates the subset choices by ascending cost and intersects pair-compatibility domains. At every recursive node, the sum of minima of the unassigned domains is a lower bound on the remaining cost. Filtering a choice eliminates another domain entry only for violating their exact OR constraint or exceeding the budget even if all other unassigned choices attain their old minima. There is no node limit or numerical relaxation.

| Light points | Anchored light sets | Recursive calls | Feasible ≤27 |
|---:|---:|---:|:---:|
| 3 | 105 | 49,641 | no |
| 2 | 15 | 531,407 | no |
| 1 | 1 | 945,441 | no |
| 0 | 1 | 44,841,409 | no |

The 28-point upper bound is Euclid's Fano matching. Index the 7 directions by nonzero three-bit numbers, least-significant bit first. Match directions 1,…,7 to normal indices 2,1,4,3,5,7,6 respectively; each match is incident. For each direction y, take the least-index distinct z on its matched line and the four probes y+2kz, k=0,1,2,3, reduced mod 8 before treating them as mod-16 vectors. On any line through y except the matched one, evaluation of z by the normal is a unit, so exactly one k makes the probe incident to each mod-8 lift. There are two such directions per line, since every line has one matched direction. The valuation signatures for all 448 normalized mod-16 normals were also checked directly using the independent upper-bank script in Euclid's note.

## Archive ledger

- [March Paley P7 Fano embedding](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b): the same residue incidence plane appears in the order-seven tournament. Its automorphisms motivate compression, but the distinguishing signature here uses mod-8 lifts, not just oriented triangles.
- [Summer cyclic cut-cover hierarchy](https://github.com/eliottcassidy2000/math/commit/29ed86416d86993da4c27575598299b0b1a9c101): indexed coverage can be stronger than the aggregate count. Here each Fano pair must cover an entire fiber, even where total incidences are abundant.
- [October overlap signatures for tournament hierarchies](https://github.com/eliottcassidy2000/math/commit/ba224f079b5cbcf95ea2400085241ad55b7da362): use the marked signature for verification; equal unmarked support counts do not certify separation. The 16-bit incidence signature is a complete lower-bound constraint, while the direct 448-signature pass checks the upper bank.

The correspondence is finite and marked. It does not identify a tournament presentation of arbitrary ring multiplication, nor construct an absolute shtuka.

## Standalone C++17 lower-bound replay

```cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using V=array<int,3>;
int dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
int color(V x){return (x[0]&1)+2*(x[1]&1)+4*(x[2]&1);}
struct S{uint16_t pick, inc[8]; int cost;};
vector<V> p[8]; int plane[8][8]; vector<S> choices[8][8]; int B; long long nodes;
int FULL=65535;
S opts[8];
bool search(array<vector<const S*>,8>&F,int rem,int budget){
 ++nodes;if(!rem)return true;
 int best=0,n=1000000,mn[8]={},sum=0;
 for(int v=2;v<8;v++)if(rem>>v&1){
  if(F[v].empty())return false;
  mn[v]=F[v].front()->cost;sum+=mn[v];
  if((int)F[v].size()<n)n=F[v].size(),best=v;
 }
 if(sum>budget)return false;
 int left=rem^(1<<best),cl=budget-(sum-mn[best]);
 for(const auto s:F[best]){
  if(s->cost>cl)break;
  array<vector<const S*>,8> G;bool ok=true;
  for(int v=2;v<8;v++)if(left>>v&1){
   int h=plane[best][v], mask=s->inc[h],cap=budget-s->cost-(sum-mn[best]-mn[v]);
   for(const auto t:F[v]){
    if(t->cost>cap)break;
    if((mask|t->inc[h])==FULL)G[v].push_back(t);
   }
   if(G[v].empty()){ok=false;break;}
  }
  if(ok&&search(G,left,budget-s->cost)){opts[best]=*s;return true;}
 }
 return false;
}
int main(int argc,char**argv){
 B=argc>1?atoi(argv[1]):27;
 for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){
  V x{a,b,c};int z=color(x);if(!z)continue;
  if(x[__builtin_ctz(z)]==1)p[z].push_back(x);
 }
 for(int v=1;v<8;v++)for(int w=v+1;w<8;w++)
  for(int h=1;h<8;h++)if(!__builtin_parity(h&v)&&!__builtin_parity(h&w))plane[v][w]=plane[w][v]=h;
 for(int v=1;v<8;v++){
  S single[16]={};
  for(int i=0;i<16;i++)for(int h=1;h<8;h++)if(!__builtin_parity(h&v))
   for(int j=0;j<16;j++)if(dot(p[v][i],p[h][j])%8==0)single[i].inc[h]|=1<<j;
  int anchor=find(p[1].begin(),p[1].end(),V{1,0,0})-p[1].begin();
  for(int t=0;t<65536;t++){
   int k=__builtin_popcount(t);
   if(v==1 ? (k>3 || (k&&!(t>>anchor&1))) : (k<4||k>B-20))continue;
   S a{};a.cost=k;a.pick=t;
   for(int i=0;i<16;i++)if(t>>i&1)for(int h=1;h<8;h++)a.inc[h]|=single[i].inc[h];
   choices[v][k].push_back(a);
  }
 }
 for(int l=max(0,B-24);l>=0;l--)if(l<=3){
  long long prev=nodes;int tested=0;
  for(const auto&s:choices[1][l]){
   array<vector<const S*>,8> F;
   for(int v=2;v<8;v++){
    int h=plane[1][v];
    for(int k=4;k<=B-20-l;k++)for(const auto&t:choices[v][k])
     if((s.inc[h]|t.inc[h])==FULL)F[v].push_back(&t);
   }
   tested++;
   if(search(F,252,B-l)){
    opts[1]=s;cout<<"YES "<<B<<" "<<l<<" "<<tested<<" "<<nodes<<"\n";
    for(int v=1;v<8;v++)for(int i=0;i<16;i++)if(opts[v].pick>>i&1){
     auto x=p[v][i];cout<<v<<" "<<x[0]<<" "<<x[1]<<" "<<x[2]<<"\n";}
    return 0;
   }
  }
  cout<<"NO light="<<l<<" anchors="<<tested<<" nodes="<<nodes-prev<<endl;
 }
}
```
