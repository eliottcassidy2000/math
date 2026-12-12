# Real moment sampling at zero: a Descartes comparison replaces Schur

2026-12-12. [Hadamard's real-power result away from zero](https://github.com/eliottcassidy2000/math/commit/5e55a914cc9e8014a97e8e67b95531dc0306743a) and the [integer zero-boundary results](https://github.com/eliottcassidy2000/math/commit/1ecff48d6398638ec4079f8516a8ac551fa51cc9) leave the real-power endpoint. A zero-counting comparison now gives it; no Schur polynomial or integer spacing is needed.

**Theorem.** Take k sorted parts in [0,1], equal total and h exact marked proper cuts, with q=k−h≥2. Sample real moment degrees 1=j₁<j₂<⋯<j_q=D. If ε is their maximum error besides the exact total, then the sup part error is
```
O_(k,j₂,…,j_q)( ε^(1/max(q,D)) ).
```
The exponent is sharp uniformly over cut patterns for pairs with exact shared total; the total need not be bounded away from zero. Away from zero the sharp uniform exponent is 1/q. In particular when real powers are densely sampled with D<q, the positive-center obstruction dominates the origin rather than the reverse.

## Exponential interpolation monotonicity

For a₀<⋯<a_b and prescribed 0<r₁<⋯<r_b≤1, let P(t)=Σ c_j t^a_j have those roots and leading coefficient c_b=1. This is well-defined: the homogeneous system with highest term absent has at most b−1 zeros by the exponential Descartes rule. Normalize by t^a_b and set u=log t. Then f(u)=P(e^u)e^(−a_b u) has largest exponent zero, coefficient 1 there, and roots v_i=log r_i.

The needed version of Descartes says a real exponential sum with increasing exponents has at most as many real zeros, with multiplicity, as sign changes of its nonzero coefficients. For self-containment divide out the smallest exponential and differentiate, then induct. Ordinary Rolle loses at most one zero. If the first two coefficient signs agree, the divided sum starts at its nonzero limiting constant and initially moves away from zero; before any first zero its derivative must also vanish at least once. That is the missing zero in precisely the case with no extra coefficient sign change. Thus a sum using b+1 exponents and vanishing at b distinct points has alternating coefficient signs and simple roots.

Hold the largest exponent at zero and move *one lower exponent left* without passing its predecessor. The old and new normalized functions each interpolate at the b roots. Their difference loses the constant, and has at most b+1 distinct exponent slots (only one slot has been replaced). It is nonzero because the replaced coefficient was nonzero. It has b roots, so by Descartes every coefficient in the union is nonzero and sign-alternating. If the moved exponent was the j-th slot (starting at zero), its new slot is still at position j, and has sign (−1)^(b−j) from the new interpolant. Alternation thus forces the coefficient of the *largest* exponent of the difference to be positive. Therefore the difference has the same sign as either interpolant on every component between the prescribed roots. This proves that moving a lower exponent left can only increase |f| pointwise.

Put η=min_(j<b)(a_(j+1)−a_j) for b≥1. Start from the normalized equally spaced exponents −bη,…,−η,0 and move the lower exponents one by one, lowest first, to a_j−a_b. They only move left and none pass a neighbor. The benchmark interpolant is the product ∏(1−e^(−η(u−v_i))). Thus
```
|P(t)| ≥ t^a_b ∏_(i=1)^b |1−(r_i/t)^η|,       t>0.
```
For b=0 the empty-product formula is equality. There is also a uniform coefficient bound independent of the nodes. The derivative of f has b terms and at most b−1 roots; Rolle already finds all of them between consecutive v_i. Since f tends to 1 at +∞ and has no further critical point, 0≤f(u)≤1 for u≥0. Evaluating P at t=e^j, j=0,…,b, bounds each evaluation by e^(j a_b). The resulting fixed coefficient matrix is an ordinary Vandermonde on e^a_i, so it bounds the coefficient norm by a constant depending only on the exponents. Coalescing r_i and approach to the origin do not affect this bound.

## Moment inversion and sharpness

The signed-count primitive K from the [global run argument](https://github.com/eliottcassidy2000/math/commit/291d928a5086c3be94f3caf766eb25ef08ec9f5e) has at most q−2 sign transitions from the exact cuts and the equal total alone. Indeed l sign runs of the signed count contribute at most l−2 crossings, or at most l−2−2B if B separating run boundaries have zero primitive value; at least h−(k−l) of those boundaries are zero. Take its b actual sign-transition points for the roots r_i just used and exponents a_i=j_(i+2)−2. These exponents may be negative but are all >−1. At a displacement peak one has a subinterval of length comparable to Δ=max_i|x_i−y_i| where |K|, t, and each distance |t−r_i| are bounded below by a constant times Δ. This follows from the k-Lipschitz primitive, its peak ≥Δ/2, and its zero boundary values. Using |1−v^η|≥c_η min(1,|1−v|) for v≥0, the product bound there is at least a constant times
```
Δ^b t^(a_b−b) ≥ const · Δ^max(b,a_b).
```
The sign of P is alternating at the designated points, so ∫|KP|=|∫KP| after an overall sign choice. Integration by parts gives each ∫ t^(j−2) K from the degree-j moment error divided by j(j−1). The bounded coefficient norm therefore forces ε≳Δ^max(b+2,j_(b+2))≥Δ^max(q,D). Away from zero the t factor costs only a constant, and the exponent improves to q in this last inequality.

For the zero-boundary lower example when D≥q, put q parts into a bottom block and leave h larger singleton spectators. The sparse moment map on strict positive bottom parts has a nonsingular generalized Vandermonde Jacobian by Descartes, so the last sampled moment can vary while all those before it agree. Scale both bottom lists toward zero. Their marks and first moment remain equal, displacement scales linearly, and precisely the degree-D error scales as t^D. For the positive-center lower example (needed when q≥D), use the [full-rank marked Jacobian for consecutive ordinary moments](https://github.com/eliottcassidy2000/math/commit/291d928a5086c3be94f3caf766eb25ef08ec9f5e) to vary ordinary moment q while fixing all earlier ordinary moments and any prescribed cuts. Compress the two profiles toward a common positive center. Taylor expansion produces error O(t^q) in all sampled real powers; at least one has a nonzero q-th derivative there since q distinct sampled degrees cannot all be integers below q. Thus the positive-center construction works for every fixed cut choice. These claims do not assert fixed-unit-total sharpness for every cut pattern at zero.

**Receipt.** The exact code checks the equally spaced lower comparison on 258 rational-power grids. Use t=(x/18)² and real exponents a_j=A_j/2, so the relevant inequalities reduce exactly to integer powers of x with a common scaling; no floating point is needed. The real-exponent theorem uses Descartes, not an extrapolation of the grids. Run in Node; successful completion is silent.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
function det(A){if(!A.length)return 1n;return A[0].reduce((p,x,j)=>p+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);}
const abs=x=>x<0n?-x:x;
let cases=0;
for(const aa of [[0,3],[1,4],[0,2,7],[2,5,9],[0,2,4,8],[1,4,5,9]]){
 const A=aa.map(BigInt),b=A.length-1,eta=BigInt(Math.min(...aa.slice(1).map((x,i)=>x-aa[i])));
 for(let mask=0;mask<1<<9;mask++){
  const R=Array.from({length:9},(_,i)=>BigInt(i+1)).filter((_,i)=>mask>>i&1);
  if(R.length!==b)continue;
  const M=A.map((_,j)=>det(R.map(x=>A.filter((_,i)=>i!==j).map(e=>x**e))));
  ok(M[b]>0n,"highest minor");
  for(let x=1n;x<=18n;x++){
   const P=A.reduce((s,e,j)=>s+((b+j)%2?-1n:1n)*M[j]*x**e,0n);
   const ref=x**(A[b]-BigInt(b)*eta)*R.reduce((p,r)=>p*(x**eta-r**eta),1n);
   ok(P*ref>=0n&&abs(P)>=M[b]*abs(ref),"sparse/reference comparison");
  }
  cases++;
 }
}
ok(cases===258,"wrong count");
```
