# Staircase legs, reflected power blocks, and the first obstruction

**Proved:** exact linear and square families; no touching equal-length-difference-one balance in powers 3 through 14; for every fixed d≥3 only finitely many candidate lengths with an explicit bound. **Finite-exact:** no balance through degree 1000. This concerns positive consecutive blocks, not unrestricted equal sums of like powers. [Felten and Müller-Stach, Theorem 1](https://doi.org/10.4171/EM/284) already proves the full no-touch result for every d≥3 and every r; the explicit real-pivot bracket and the modular replay here are independent quantitative refinements, not a claim of solving an open problem. See also their Proposition 4 for the arithmetic role of the marked center. The [gapped-square follow-up](https://github.com/eliottcassidy2000/math/commit/67ffa579e70bdcc60b996d482f93d12d9d40b7ca) gives exact positive-gap repairs.

## One staircase, two legs, one marked center

For triangular numbers T_r=r(r+1)/2, the identities T_r+T_(r−1)=r² and T_r−T_(r−1)=r specify the two complementary staircases in a square. A square L-shell has 2r+1 cells: its legs contribute r+1 and r without double-counting the corner. Two successive diagonal strips in the stepped triangular diagram have those same sizes, so T_(r+1)−T_(r−1)=(r+1)²−r². This is a size and layer dictionary; gluing the cells to different neighbors need not preserve a path count. Compare the [archived Young-diagram encoding](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd).

For the adjacent blocks, write the seam as X: the longer block is X−r,…,X and the shorter is X+1,…,X+r, with X>r. Each reflected pair contributes an odd finite difference and leaves the center unmatched. Set R=r(r+1) and S_j=Σ_(u=1)^r u^j. The exact balance is

    X^d = 2 Σ_(j odd, 1≤j≤d) binom(d,j) S_j X^(d−j).

After dividing by X^d the right side strictly decreases from infinity to zero for X>0. Hence there is one positive real center. For d=1 it is X=R, with first term r². For d=2 it is X=2R, with first term r(2r+1); this gives 3²+4²=5² and 10²+11²+12²=13²+14² in the same arithmetic family. These lengths differ by one; the [older 3:1 Pell rail](https://github.com/eliottcassidy2000/math/commit/70250fa1a08a2f581d72dec58bcf2d972b84f72c) imposes a different length constraint.

## Sharp first correction and a finite obstruction in every higher degree

For d≥3 write X=dR+δ and α=(d−1)(d−2)/(12d). Then

    0 < δ < α,
    0 < α−δ < 2α²/(dR).

In particular δ tends to α as the staircase grows. Since α is not an integer (integer α would imply d divides 2), this eventually obstructs an integer center in **every fixed higher degree**. For d≤14 one has α<1, so no length works.

**Proof.** The j=3 term alone contributes α(dR/X)² to δ, since S₃=R²/4. The other terms are positive. For d=3,4 there are no higher terms, so δ<α follows immediately. For d≥5 evaluate the right side of the δ-equation at X₀=dR+α. Divide the j≥5 tail by the j=3 term. Since S_(2h+1)≤r^(2h−2)S₃ and binom(d,2h+1)/binom(d,3)≤6d^(2h−2)/(2h+1)!, the relative tail is at most

    6 Σ_(h≥2) (r/R)^(2h−2)/(2h+1)!
      ≤ [1/(20(r+1)^2)] / [1−1/(42(r+1)^2)]
      < 1/(19(r+1)^2).

On the other hand (X₀/(dR))²−1≥2α/(dR)≥(2/25)/R>1/(19(r+1)²), using d≥5. Thus the right side at X₀ is strictly less than α. That side is decreasing in X while δ increases, giving δ<α. Finally δ≥α(1+δ/(dR))^(−2)>α−2αδ/(dR)>α−2α²/(dR).

**Exact finite sieve.** Let a=(d−1)(d−2), b=12d, and s=a mod b>0. An integer center would have δ an integer from 1 through floor(a/b), so necessarily

    R ≤ 2a²/(b d s).

More precisely a candidate integer j=δ must satisfy (a−bj)b d R≤2a². The replay enumerates every such candidate through d=1000: 17,852 candidates pass the real interval bound, 219 survive mod 97, two survive mod 101 as well, and none survive mod 103. This is exact and exhaustive in that degree range, not an all-degree exclusion.

## What still grows, and what does not

Odd cycles of length 2r+1 have a root and two legs at each successive distance from it; even cycles have a second unmatched antipodal vertex. This is the precise marked parity dictionary behind the paired block calculation, and degree-two Moore equality holds for the odd cycles. In the staircase sum the two legs cancel their even Taylor terms. The first two powers see only one surviving odd layer, while the cubic sees its next moment. Neither signed-moment cancellation nor the cycle count asserts a planar drawing: K₅ and K₃,₃ are different obstructions, and the marked-center count alone cannot distinguish or generate their embeddings.

The obstruction does not apply to nonconsecutive summands. For example

    1³+3³+17³=13³+14³,
    1⁴+2⁴+5⁴+24⁴=11⁴+17⁴+22⁴,
    1⁵+2⁵+3⁵+12⁵+33⁵=5⁵+20⁵+26⁵+30⁵

are positive and disjoint; scaling gives infinite rays for those exact side sizes. A separate all-degree construction makes the required count difference one, but not the desired sizes d versus d−1. Partition 0,…,2^(d+1)−1 by the parity of binary digit sum. The signed polynomial is ∏_(j=0)^d(1−z^(2^j)), which vanishes to order d+1 at 1. Applying (z d/dz)^d and evaluating at 1 proves equal d-th moments. Delete 0, which changes the count but not the moment, leaving positive sets of sizes 2^d and 2^d−1. The recursive doubled cube is the bookkeeping geometry here; it does not prove the minimal linear-cardinality pattern for arbitrary d.

A second reason the Pythagorean layer is special: for even d≥4, a real linear isometry of Σ x_i^d must be a signed permutation, since the x_i^(d−2)x_j² coefficient forces each pair of distinct columns to have disjoint supports. The quadratic form has a continuous orthogonal group instead. So a Euclidean gluing operation available at degree two cannot simply be assumed to preserve higher-power balances.

## An exact odd/even tournament growth layer

On n ports prescribe a reflection with p mirror pairs and f∈{0,1} fixed ports. Impose reverse every arc when applying the reflection (a self-converse marked board, not an unmarked isomorphism class). Each unordered edge fixed by the reflection is a mirror pair; its orientation is free because its endpoints are interchanged. Every other unordered-edge orbit has size two and uses one free sign. The number of free signs is therefore (binom(n,2)+p)/2, exactly p² at n=2p and p(p+1) at n=2p+1.

The bit gains from order 2p to 2p+1 to 2p+2 are p and p+1. Adding a fixed center gives a sign per old mirror pair. Pairing that center with a new port next frees the previously constrained second sign on each old pair, and adds the sign of the new mirror edge. This second operation extends marked bit coordinates; deleting the added vertex is not an inverse on every even board. Across both steps the gain is 2p+1, the same square L-shell as at the start. Separating the single steps retains the center information the two-step area relation hides.

## Exact finite replay

```js
function pm(x,d,p){let v=1;for(;d;d>>=1,x=x*x%p)if(d&1)v=v*x%p;return v;}
let candidates=0,filters=[0,0,0],hits=[]; const M=[97,101,103];
for(let d=3;d<=1000;d++){
 const a=(d-1)*(d-2),b=12*d,rem=a%b,D=Math.floor(a/b);
 if(D===0)continue;
 const table=M.map(p=>Array.from({length:p},(_,x)=>pm(x,d,p)));
 for(let r=1; b*d*rem*r*(r+1)<=2*a*a;r++){
  const R=r*(r+1), base=d*R;
  for(let j=D;j>=1&&(a-b*j)*b*d*R<=2*a*a;j--){
   candidates++;
   const X=base+j; let ok=true;
   for(let i=0;i<M.length&&ok;i++){const p=M[i],v=table[i];let t=-v[X%p];
    for(let h=1;h<=r;h++)t+=v[(X+h)%p]-v[(X-h)%p];
    ok=t%p===0;if(ok)filters[i]++;
   }
   if(!ok)continue;
   let bx=BigInt(X),e=BigInt(d), S=-(bx**e);
   for(let u=1;u<=r;u++){const j=BigInt(u);S+=(bx+j)**e-(bx-j)**e;}
   if(S===0n)hits.push([d,r,X]);
  }
 }
}
console.log({candidates,filters,hits});
```
