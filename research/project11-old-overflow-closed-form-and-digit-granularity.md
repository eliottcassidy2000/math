# When can the old stage pay an overflow monomial?

The [exact split-stage recursion](https://github.com/eliottcassidy2000/math/blob/c8dd38737206cf5fab49d8c3957409e3dfa6ea4f/research/project11-old-stage-overflow-exact-split-recurrence.md) keeps old high-relation supports that can reappear after multiplication. There is a closed form for the precise earlier cutoff needed, including **unequal** relation and free weights when the relation block is no more expensive. In the opposite ordering the digit granularity can genuinely matter, even when relation weight, surviving weight and aggregate τ-weight all agree.

Fix one overflow monomial m in a split Witt chart, and write d for its relation weight, y for its free weight, u=d+y for total weight. The only case needing old high-relation support is d≥1, y>k, u≤2k. A usable old term is a divisor h of m with relation weight ≥1 and total weight in [u−k,k]; its complement is the multiplier. Let Γ be the largest earlier τ-cap. The old layer pays for m exactly when the least τ-cost of such a divisor is at most Γ.

## Closed form when the free block is at least as expensive

Suppose the free variables all have weight τ_Y and every relation variable has weight at most τ_Y (the relation weights need not agree). Let τ(D) be the τ-weight of the entire relation part of m. Then the exact cost is
```
τ(D) + τ_Y (y−k).
```
**Attainment:** keep every relation digit in the old divisor. From the free part extract a multiplier of weight exactly k, using base-p grouping. Indeed each digit weight is a power of 1/p at most one, and any finite such multiset with total ≥k contains k groups of total one. The remaining free weight y−k belongs to the divisor. Its total is u−k≤k.

**Optimality:** for any other divisor remove relation weight r from the full relation part. This saves at most τ_Y r on its τ-cost, but the total lower bound u−k forces at least y−k+r of free weight, costing the same amount back. This proof covers arbitrary mixtures of Witt levels and gives an explicit old-term witness before checking any branch coefficient cancellation. In particular for uniform τ the entire previously paid overflow slab has the exact boundary
```
d≥1,   y>k,   u≤2k,   τ(u−k)≤Γ.
```
In the [p=5, k=4 example](https://github.com/eliottcassidy2000/math/blob/c8dd38737206cf5fab49d8c3957409e3dfa6ea4f/research/project11-old-stage-overflow-exact-split-recurrence.md), D²X⁶ first becomes affordable exactly at the earlier cap Γ=1, not just at some sufficient earlier bound.

## Reverse the prices and the two weight totals can fail

Use p=3, depth two, k=2, τ_D=1/4, τ_Y=1/12. In both examples the relation part has multiset of digit weights {1,1/3}. Both free parts have weight 7/3. In the coarse state its weights are {1,1,1/3}; in the fine state they are seven copies of 1/3. Thus d=4/3, y=7/3, u=11/3 and τ(m) coincide.

In the fine state the old divisor can keep relation weight 1 and free weight 2/3, attaining cost **11/36**, the lower bound from d_h≥1 and total ≥5/3. In the coarse state it cannot take exactly 2/3 of free weight: with relation weight 1 it must take free weight at least 1, costing **1/3** total; keeping relation weight 4/3 and free weight 1/3 is dearer. Thus any earlier cap strictly between 11/36 and 1/3 separates the two monomials. This is a local support fixture at an allowed prime p>k, not a claim that either particular monomial is forced by the source's analytic input tuple.

For general τ, a finite exact compiler keeps two subset tables: the cheapest relation submultiset of each weight a/q and the cheapest free submultiset of each weight b/q, where q=p^(n−1). Minimize their sum over a≥q and q(u−k)≤a+b≤qk. Empty weights receive infinite cost. A pair of bounded subset recurrences computes the tables and backtracking supplies the literal old term and multiplier. This retains digit granularity without generating all old high-D coefficients. The replay below checks the closed forms and the two explicit states. It does not bound the low-relation recurrence or eliminate cancellations in arbitrary factor products.

[Weight-ordered frame](https://github.com/eliottcassidy2000/abstract-structures/blob/1f9023e60029834a6eff45a58e36186b9927d4a5/translations/absolute-shtuka/weight-ordered-affine-witt-frame.md) preserves the load order before measuring this debt. [Named seam costs](https://github.com/eliottcassidy2000/abstract-structures/blob/334667a4129076e198ceaa2043a9a281e0f4e5f0/abstract-concepts/finite-transfer-cost-separability-and-seam-matching.md) retain a joint index that separate end costs lose. The [relative Helly atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3fce52626e01c6665f2c782f1cdcc3037724e365/translations/absolute-shtuka/pinned-output-affine-factor-helly.md) distinguishes identifying a cheap certificate from choosing which witnesses pay it. Here the relevant common object is an actual divisor of the named overflow monomial.

```js
(function(){
function best(D,Y,q,k,wd,wy){
 const d=D.reduce((s,x)=>s+x,0),y=Y.reduce((s,x)=>s+x,0), w=d+y;
 if(d<q||y<=k*q||w>2*k*q)return Infinity;
 const inf=1e9,A=Array(k*q+1).fill(inf),B=A.slice();A[0]=B[0]=0;
 for(const [bank,F,t] of [[D,A,wd],[Y,B,wy]]) for(const x of bank)
  for(let j=k*q;j>=x;j--)F[j]=Math.min(F[j],F[j-x]+t*x);
 let ans=inf;
 for(let a=q;a<=k*q;a++)for(let b=Math.max(0,w-k*q-a);a+b<=k*q;b++)ans=Math.min(ans,A[a]+B[b]);
 return ans;
}
let seed=18293;
function coin(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>8)%n;}
let checks=0;
for(const p of [2,3,5])for(let e=1;e<=2;e++)for(let j=0;j<150;j++){
 const q=p**e,k=2+coin(4);
 const mk=()=>Array.from({length:3+coin(12)},()=>p**coin(e+1));
 const D=mk(),Y=mk(),d=D.reduce((s,x)=>s+x,0),y=Y.reduce((s,x)=>s+x,0);
 if(d<q||y<=k*q||d+y>2*k*q)continue;
 if(best(D,Y,q,k,2,2)!==2*(d+y-k*q))throw Error("uniform");
 if(best(D,Y,q,k,1,3)!==d+3*(y-k*q))throw Error("ordered two-block");
 checks++;
}
if(best([3,1],[3,3,1],3,2,3,1)!==12)throw Error("coarse");
if(best([3,1],Array(7).fill(1),3,2,3,1)!==11)throw Error("fine");
return checks;

})();
```
