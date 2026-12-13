# Optimized reliability crossings preserve the exact dual sign-change count

**Main result.** In the equilateral marked block model, the full Rényi difference on the window 2/3<q<1 and the precision-curve difference on 0<η<∞ have **exactly the same number of strict sign changes** for equal-norm packets. Here signs are counted after ignoring zero values; the statement does not say that tangencies are preserved. In particular the integer geometric construction can prescribe any number of actual optimized crossings directly, without adding common blocks.

## The general convex argument

Write R_i(x)=inf_{y≥0}(J_i(y)+2xy) and J_i(y)=sup_{x≥0}(R_i(x)−2xy). In the reliability setting both R_i and J_i are bounded, so for x>0 the infimum has a finite minimizer y_i(x) and at y>0 the supremum has a finite maximizer. Boundaries cause no change to strict sign counts, by continuity. R_i are concave; a minimizing y_i(x) gives an upper supporting line of slope 2y_i(x).

Suppose the strict sign of R_1−R_2 at x is positive. Evaluating R_1 at a minimizer y_2(x) shows J_1−J_2 is strictly positive there. For negative sign use y_1(x) to witness strictly negative J_1−J_2. The key is that **alternating primal signs give witnesses in strictly decreasing dual order**. Indeed, if a<b, R_1−R_2 is positive at a and negative at b, its secant obeys
`
0 > [(R_1−R_2)(b)−(R_1−R_2)(a)]/(b−a)
  ≥ 2y_1(b)−2y_2(a).
`
The lower estimate uses the support of R_1 at b and of R_2 at a. Thus y_2(a)>y_1(b). Switch indices for the opposite sign pattern. This sends any finite alternating primal sequence to a reversed alternating dual sequence, proving one inequality on the number of strict sign changes.

For the reverse apply the *same* argument to the concave pair −J_i, whose dual pair is −R_i with the roles of x and y interchanged. Explicitly, −J_i(y)=inf_{x≥0}[-R_i(x)+2xy] and −R_i(x)=sup_{y≥0}[-J_i(y)−2xy]. The hypotheses on attainment at positive parameters again hold. Negating signs does not change their variation. This proves equality, even without differentiability, unique minimizers, or a small-perturbation argument.

This extends the pointwise comparison under conjugacy and works with strict signs rather than zero multiplicities. [Rockafellar's original treatment of conjugates](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F9219E5217EF6A1BE90CFAF8B9D43694/S0008414X00054201a.pdf/conjugates_and_legendre_transforms_of_convex_functions.pdf) supplies the classical inverse correspondence and supporting slopes. The additional step here is ordering the two separate optimizers across alternating signs.

## Application to reliability curves and exact brackets

The [Rényi inverse](https://github.com/eliottcassidy2000/math/commit/2c3125240401398d4f1a0f6d69e58614c550c4fa) gives J=log₂M+½H_q with q=(1+y)/(3/2+y), strictly increasing from 2/3 toward 1. With equal M the dual sign variation is therefore exactly the variation in that Rényi window. A simple interior dual crossing y* has an explicit primal bracket: put x_i=−J_i′(y*)/2. At x_i the i-th lower envelope touches the common dual line, whereas the other lies strictly below it (the two slopes are distinct). Thus the primal signs at x_1 and x_2 are opposite. Consecutive dual crossings have oppositely oriented brackets; the two decreasing maps −J_i′/2 ensure successive brackets are disjoint whenever the two laws are nonuniform.

If all interior dual zeros are simple and the plateaus differ, each interior primal equality is a strict crossing. At equality the two minimizing multipliers would, if equal, give a common dual zero. If both were positive, stationarity would force equal dual derivatives, contradicting simplicity. If both were zero, equal plateaus would be required. Hence the multipliers differ and the derivative of the rate gap, twice their difference, is nonzero. This uses differentiability of the optimized finite-law reliability function at positive x, including smooth entry to saturation, as follows from its unique tilt. The proof of sign variation itself does not assume these conditions.

## Arbitrary crossings, with no padding

Use [Hadamard's geometric-width polynomial construction](https://github.com/eliottcassidy2000/abstract-structures/blob/84403a2468714cb582cf9d8d94a26fe75f654508/matrix-tournament/masked-products-prescribed-renyi-crossings.md). Given m distinct rational target orders in (2/3,1), choose a common exponent denominator L and use B=2^L. The signed width multiplicities are coefficients of the polynomial with roots B^s, where s runs through 0, 1, 2 and twice each target order. The forced roots at 0, 1, 2 fix the block count, width sum and cell count. The other m roots are simple dual crossings, and neither endpoint of the dual window is a residual zero (the simple root at s=2 cancels the Shannon denominator). The optimized curves cross exactly m times by the argument above. No blocks need to be added to force this inheritance. Among equal-block-count witnesses with different plateaus, at least m+4 distinct widths are necessary: the unnormalized signed width power sum has at least m+3 real zeros, including the three forced moment zeros, and an exponential sum with J distinct exponents has at most J−1. The construction attains m+4.

Example: choose B=16 and target orders 3/4 and 7/8. The polynomial roots are 1,16,64,128,256. At widths 16^i the signed multiplicities are (−33554432, 36569088, −3079168, 64976, −465, 1). The two masks have equal block count, width and cell count, and exactly two actual optimized crossings using just six distinct widths. Locations on the precision axis need not equal the prescribed Rényi orders.

The [earlier single-crossing proof and width-21 census](https://github.com/eliottcassidy2000/math/commit/928cfb383fe82f40b33397be8cc1f4672ecf09bd) give compact examples; the [common-block construction](https://github.com/eliottcassidy2000/math/commit/bb13b7bc7a96eb1d5e450d30108c773e986b34fc) controls where optimizers sit by perturbation. Here support slopes give the two-way variation result directly. The [older Pollock pressure calculation](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/pollock_renyi_twist_pressure_20261210.md) is a different use of support slopes (orders q>1). Transferring a sign pattern there would require checking the relevant envelope and domain, not a prime or arithmetic assertion from this matrix model.

```js
let P=[1n];
for(const root of [1n,16n,64n,128n,256n]){
  const Q=Array(P.length+1).fill(0n);
  P.forEach((c,i)=>{Q[i]-=root*c;Q[i+1]+=c;});P=Q;
}
if(P.join()!=="-33554432,36569088,-3079168,64976,-465,1")
  throw Error("polynomial coefficients");
const moment=(sign,k)=>P.reduce((z,c,i)=>z+(sign*c>0n?sign*c*16n**BigInt(i*k):0n),0n);
for(const k of [0,1,2])if(moment(1n,k)!==moment(-1n,k))throw Error("cut equality");
```


## Compact two-crossing witness: five blocks, width 68

Take A=(3,4,16,16,29) and B=(2,7,10,21,28). Both have width sum 68 and squared-width sum 1378, so at the same inner width they have equal cut ranks and norm. The width-power difference is strictly negative at s=4/3, positive at s=8/5, and negative at s=59/30. The interval replay below proves the signs using only integer root bisection, including the strict boundary sign near s=4/3. There are at least two sign reversals in 4/3<s<2.

For the upper bound, Q_A(t)−Q_B(t)=36t²−1836t+6768, where Q_A(t)=∏(t+a). Therefore g(t)=log(Q_A/Q_B) has at most two sign changes on the positive axis. Equal width sums and the [Mellin integral formula](https://github.com/eliottcassidy2000/math/commit/2c3125240401398d4f1a0f6d69e58614c550c4fa) make the width-power difference a nonzero smooth factor times ∫t^(s−1)g(t)dt for 1<s<2. This integral has at most as many distinct zeros as g has sign changes: if g has l switches and the transform l+1 zeros, find a nonzero linear combination of the l+1 corresponding powers vanishing at the l switch locations. Under log t these are distinct exponentials. Rolle induction gives at most l zeros counted with multiplicity, so the combination has precisely the simple prescribed zeros. After a global sign choice its product with g is nonnegative, with a positive integral, contradicting orthogonality. Hence this pair has exactly two strict primal reversals. This is a compact witness, not a minimum-width claim.

```js
const A=[3,4,16,16,29],B=[2,7,10,21,28],Q=10n**9n;
for(const k of [1,2]) if(A.reduce((s,x)=>s+x**k,0)!==B.reduce((s,x)=>s+x**k,0))
  throw Error("cut mismatch");
const poly=L=>L.reduce((v,x)=>{const w=Array(v.length+1).fill(0);
  v.forEach((c,i)=>{w[i]+=x*c;w[i+1]+=c;});return w;},[1]);
const P=poly(B);if(poly(A).map((x,i)=>x-P[i]).join()!=="6768,-1836,36,0,0,0")
  throw Error("quadratic difference");
function low(x,a,b){
  const v=BigInt(x)**BigInt(a)*Q**BigInt(b);
  let l=0n,h=BigInt(x*x+1)*Q;
  while(h-l>1n){const m=(h+l)>>1n;if(m**BigInt(b)<=v)l=m;else h=m;}
  return l;
}
for(const [a,b,s] of [[4,3,-1],[8,5,1],[59,30,-1]]){
  const m=A.reduce((z,x)=>z+low(x,a,b),0n)-B.reduce((z,x)=>z+low(x,a,b),0n);
  if(BigInt(s)*m<=5n)throw Error("interval did not certify sign");
}
```
