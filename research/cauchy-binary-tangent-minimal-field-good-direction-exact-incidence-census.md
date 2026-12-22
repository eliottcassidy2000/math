# Exact finite-field incidence count for binary tangent probes at minimum length

Dec 22, 2026. Extends [the optimal direction and minimum field theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/17fca5721b8d90a45c578054ffee67360a5a6273/frontier/tangent-pair-characteristic-two-optimal-direction-and-field.md) and [the characteristic-two exception](https://github.com/eliottcassidy2000/math/blob/7a9474220fd4770528461ccdc838314b3c1a9749/research/cauchy-schanuel-tangent-pairing-characteristic-two-sharp-budget.md). Let d>=3, m=2d−2, k=F_q, q=2^s. A good direction P is a rational projective point outside the 2d named tangents where the doubled-direction length-2d+1 observer separates every complementary d-product pencil.

## Exact count, not only existence

For a fixed P choose a coordinate sending P to infinity, so the other q points have finite coordinates c_i. The logarithmic derivative coordinates at P can be chosen to equal these c_i. The necessary and sufficient good-direction conditions are:
```
sum c_i=0
ker(sum c_i x_i : {x in F2^(2d): sum x_i=0} -> F_q)
    = span(1,...,1).
```
The first is forced because otherwise all pencils are rank two in the final two-space. The second is equivalent to no proper nonempty even zero-sum subset, since any even subset of size 2r<2d occurs as symmetric difference of two d-sets that are not complementary: divide the chosen subset evenly and fill both with d−r points outside it. These conditions are independent of the affine coordinate chosen at P.

Fix c_1. Write v_i=c_i+c_1 for 2<=i<=2d−1. These m vectors must be linearly independent over F2: any dependence corresponds to an even subset not containing the last index (include index 1 exactly when parity requires). The final c_(2d) is then uniquely forced to be c_1+sum v_i. Conversely this construction satisfies both conditions, by linear independence, and gives distinct coordinates. Therefore the exact number of ordered tangent tuples for any fixed P is
```
N(q,d) = q product_(i=0)^(m−1) (q−2^i),
```
with zero when s<m. Divide by (2d)! for unordered sets (all entries distinct). At minimum q=2^m, N=q |GL_m(F2)|. Counting incidences over all q+1 rational projective directions shows that a uniformly random unordered 2d-subset of P^1(F_q) has mean good-direction count
```
E = (q+1) N(q,d) / ((2d)! binom(q+1,2d))
  = (q+1) N(q,d) / (q+1)_(2d).
```
This does not assume independence across directions. At q=2^m and d→infinity, E→product_(j>=1)(1−2^(−j)) approximately 0.288788. Indeed the denominator's falling-factorial normalization tends to one since d²/q→0; the numerator's finite product tends to the indicated Euler product. In particular the optimal field size does not make the optimal observer available for every tangent configuration.

## Exact first census: six tangents over F16

Use F16=F2[x]/(x^4+x+1), encoded 0..15, with 16 denoting infinity. The 12,376 unordered six-point configurations have respectively **8,160 / 816 / 3,400** with zero / one / two good directions. Total 7,616 good incidences agrees with the formula: fixed P has 16·15·14·12·8/6! = 448 good unordered sets. Examples with zero, one, two good directions are respectively (0,1,2,3,4,6), (0,1,2,3,8,15), (0,1,2,3,4,5). Thus only 4,216 of 12,376 configurations admit an optimal length-seven observer over the minimum field. This is the count of good directions, not distinct marked algebras above them.

Replay:
```js
function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&16)a^=19;}return x}
let inv=Array(16).fill(0);
for(let a=1;a<16;a++)for(let b=1;b<16;b++)if(mul(a,b)===1)inv[a]=b;
function rank(x){let B=Array(4).fill(0),r=0;for(let v of x)
 for(let i=3;i>=0&&v;i--)if(v>>i&1){if(B[i])v^=B[i];else{B[i]=v;r++;break}}return r}
let dist={};
function rec(S,k){if(S.length===6){let c=0;
 for(let p=0;p<17;p++)if(!S.includes(p)){
  let A=S.map(r=>p===16?r:r===16?0:inv[r^p]);
  if(A.reduce((x,y)=>x^y,0)===0&&rank(A.slice(1).map(x=>x^A[0]))===4)c++;
 }
 dist[c]=(dist[c]??0)+1;return}
 for(let i=k;i<=17-(6-S.length);i++)rec([...S,i],i+1)}
rec([],0);console.log(dist);
```

## Archive crosswalk
- [THM-3189 independently audited minimal signed circuit](https://github.com/eliottcassidy2000/math/commit/ffe1fb53f9fb88476f9e285064223190b9d7d723): retaining all proper-deletion witnesses rather than a single scalar response corresponds to the sole allowed even dependency here.
- [July S77 tournament T-join boundary parity and flip rank](https://github.com/eliottcassidy2000/math/commit/fc7d2208b270af14c28682a668254b52ea2bbf4f): the admissible state space is a marked parity fiber, not the entire binary cube; here that distinction saves exactly one field bit.
- [Even-subspace parity in the 64-row bracket](https://github.com/eliottcassidy2000/math/commit/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718): arithmetic parity tightens a resource budget through all affine directions. Here the incidence count measures how often the optimal binary read is available across all projective directions.

Scope: finite determinant model. The connection to #151 is to count actual useful signed seam directions rather than all abstract feasible directions; a proof of the required physical seam lemma remains open.
