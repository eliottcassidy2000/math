# Cap-box rank over every characteristic, and the asymmetric crown frontier

Extends [Euler's sharp eight-site directed rectangle](https://github.com/eliottcassidy2000/math/blob/d16a9cbea2037ae364a5c1db542577c197f34c77/research/euler-gilbreath-crown-optimal-asymmetric-eight-site-bank.md). Rather than eliminate a growing Vandermonde matrix separately at every cap, compute its rank by solving the additive functions on the *outside* of the cap box. This is exact for every number of colors, all widths, and all characteristics.

## Rank theorem

Let m≥3, K≥1, caps c_i between 0 and K, L={a≥0: sum a=K, a_i≤c_i}. Let N=|L|, obtained by inclusion-exclusion. Let n_i=max(0,K−c_i−1), and define
```
L_j=max_{i≠j} n_i,
f_j=max(0,min(K,c_j+1)−L_j).
A={j:c_j<K}.
```
If some n_i>0, put
```
v = #{j∈A:f_j>0} + 1[there exists j∈A with f_j=0].
R(c) = N−1−sum f_j+v.
```
Then R(c) is exactly the rank of the coordinate reads on L restricted to the integral zero-marginal lattice. All its nonzero Smith factors are units. If every n_i=0 then the exterior consists only of selected pure inventories, and R(c)=binomial(K+m−1,m−1)−mK.

### Proof

An additive function on the inventory simplex is C+sum g_i(a_i), g_i(0)=0. Its slopes are Δg_i(k), k=1,...,K. This representation has precisely one gauge direction: common slopes λ, constant −Kλ. Restrict a function to the exterior triangle a_i≥c_i+1. If n_i≥1, vanishing there forces all slopes in the high interval c_i+2,...,K of color i, and the low intervals 1,...,n_i of every other color, to be identical. To see this, compare two compositions differing by a unit transfer; on a simplex of n_i units, the equality at each slope is connected to the first slope of any other color using a third color to hold the remaining mass. The only remaining constraint is its value at Ke_i=0. If n_i=0, only the latter constraint exists.

Every pair of nonempty exterior triangles shares a low slope in a third color, so all these forced slopes are the same. Gauge it to zero. Exactly f_j free slopes remain in each color. The pure equations for j∈A are C plus the sum of those free slopes =0. The rows with positive f_j have distinct unit pivots; all rows with zero f_j coincide in the constant column. Thus their rank is v over *every* field, and the space of additive functions supported on L has dimension 1+Σ f_j−v. Subtract from N to obtain R(c). With no active triangle, pure equations are independent, giving the separate formula.

Because the marginal map is saturated (Shannon's explicit integral interpolation basis), the annihilator of the zero-marginal kernel is exactly the additive functions over every field. Thus the same R(c) over all fields proves absence of nonunit Smith factors in the restricted read map. This argument works without dividing by K or any color count.

## Explicit all-width near-balanced constructions, and sharp finite frontier

For three colors and even K=2h≥4, use c=(h−1,h,h+1) and its complementary caps. Each shore has rank
```
U=(h+1)(h+2)/2−3.
```
On a shore the additive relations supported on its box have basis the constant-on-box indicator and the indicator of its largest-cap coordinate being h+1 (both implicitly zero off-box); this follows directly from the free slopes in the theorem. Remove one cell of each indicator value. The supported relation evaluation on these two removed coordinates has determinant ±1, so the remaining U marked reads are simultaneously independent and primitive. The other shore is the reflected cap triple, giving U² directed editable bits.

For odd K=2h+1≥5 take c=(h−1,h,h+2), with complementary sorted caps (h−1,h+1,h+2). The two ranks are
```
U=(h²+3h−2)/2,  V=U+h−1.
```
On the first shore the only supported relation is the indicator of the last coordinate equaling h+2, so remove one such coordinate. On the complementary shore the supported relations are the constant-on-box and that largest-coordinate indicator, so remove one each. In each case the omitted-coordinate relation matrix is unimodular. The cap rank theorem implies the full read projection is saturated; its image is exactly the kernel of the supported additive relations. Prescribing arbitrary values at the remaining marked coordinates and solving the indicated one- or two-row unit system therefore gives an integral lift. All U·V arbitrary Boolean toggles split off integrally.

The upper bound for a general all-one directed rectangle with cap c is R(c)R(K−c). Exhaustive evaluation of the **closed formula**, not of growing matrices, proved the following to be sharp for every K=4,...,160:
- even K: maximum U², sole sorted maximizing cap (h−1,h,h+1);
- odd K: maximum UV, precisely the six sorted patterns (h−1,h,h+2), (h−1,h+1,h+1), (h−1,h+1,h+2), (h,h,h+1), (h,h,h+2), (h,h+1,h+1).

The all-width upper statement is a conjecture; the lower constructions and all-characteristic rank theorem are unconditional for every K. K=8 gives 12×12=144, K=24 gives 88×88=7744, and K=160 gives 3318×3318=11009124. The even and odd optima exhibit different reflection geometry, matching the old even/odd tournament staircase inquiry. This combines the signed hexagon, one-parent/three-child simplex and Ferrers capacity: the complement's three triangles glue through a shared low slope. The numbers 12, 24 and 144 are actual dimensions/capacities here, not assertions of identity with other number-theory occurrences.

## Replay

For m=3 the rank formula specializes to constant-time evaluation:
```js
function fast(K,a,b,c){let F=x=>x<0?0:(x+1)*(x+2)/2,N=F(K)-F(K-a-1)-F(K-b-1)-F(K-c-1)+F(K-a-b-2)+F(K-a-c-2)+F(K-b-c-2)-F(K-a-b-c-3);let A=Math.max(0,K-a-1),B=Math.max(0,K-b-1),C=Math.max(0,K-c-1);if(!A&&!B&&!C)return (K-1)*(K-2)/2;let x=Math.max(0,Math.min(K,a+1)-Math.max(B,C)),y=Math.max(0,Math.min(K,b+1)-Math.max(A,C)),z=Math.max(0,Math.min(K,c+1)-Math.max(A,B));let r=Number(a<K&&x>0)+Number(b<K&&y>0)+Number(c<K&&z>0)+Number(a<K&&x===0||b<K&&y===0||c<K&&z===0);return N-x-y-z-1+r}
for(let K=4;K<=160;K++){
 let h=K>>1,ev=K%2===0,U=ev?(h+1)*(h+2)/2-3:(h*h+3*h-2)/2,V=ev?U:U+h-1;
 let best=0,opts=[];
 for(let a=0;a<=K;a++)for(let b=a;b<=K;b++)for(let c=b;c<=K;c++){
  let x=fast(K,a,b,c),y=fast(K,K-a,K-b,K-c),v=x*y;
  if(v>best){best=v;opts=[]}if(v===best&&v)opts.push([a,b,c,x,y]);
 }
 if(best!==U*V||opts.length!==(ev?1:6))throw Error("width "+K);
}
```
The formula matches direct unit-pivot Vandermonde elimination on both constructed shores for each K=4,...,40. No connection to actual prime tape realization is assumed.

## Independent reciprocal repair of the full asymmetric rectangle

The extra pure tap can also remain outside *both* of Euler's asymmetric shores, rather than sacrificing a row and column. For the even/odd cap choices above at K≥8, use the hexagon centered at (1,K−2,1), and mark a=(1,K−1,0). Every term of this zero-marginal trade has its middle count at least K−3, strictly greater than both middle caps. The trade thus vanishes on both marked shores and has unit coefficient at a. By subtracting multiples of it, every existing shore trade can be made zero at a. The added mixed coordinate is therefore simultaneously independent on both shores, and the pure p=Ke_2 is orthogonal to every hidden trade. Turn on (p,a),(a,p) and turn off any Boolean pattern B in the original all-one rectangle. Use the same original visible basis on both shores, adjusting by hidden trades to annul all marks. This isolates the old C plus the reciprocal unit border as in the [full balanced repair](https://github.com/eliottcassidy2000/math/blob/1f7f9c7129ced3fba0876bc4b476afebde4ff4e0/research/gilbreath-crown-reciprocal-charge-law-torsion-free-matrix-universality.md), independent of the directed block −B. The nonzero Smith structure is exactly a (3K+1)-dimensional unimodular core plus the chosen B. In particular at K=8 the full *12×12* directed block remains next to a 25-dimensional unimodular core; the 44 disappears without paying one of the 144 bits.
