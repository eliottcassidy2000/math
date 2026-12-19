# The locked twelfth column and the asymptotic size of the product

Using [Euler's unrestricted eleven-column optimum](./absolute-shtuka-projective-prefix-exact-eleven-global-product.md), keep its displayed eleven directions. The only cheapest twelfth direction in that chart is **(1,−3)**. Its incident determinant product is **1,587,600**. Thus the twelve-column unrestricted minimum satisfies
```
6021·B_12 ≤ M_12 ≤ 850500·B_12,
B_12 = 334,493,080,879,104,000,000.
```
The upper endpoint is exactly the locked optimum, not an unrestricted claim. The methods also give a uniform leading growth law:
```
log M_N = (N²/2) log N + O(N²),
log B_N = (N²/2) log N + O(N²),
```
where M_N is the minimum product of the absolute determinants for N distinct primitive integral projective directions, and B_N the product of all separate local minima.

## Twelve-column boundaries

With a vertical direction and ten finite slopes in the eleven-frame, exempt the nearest finite slope. The other nine are separated from the new slope by at least half their distance to the exempt slope. The lower bound for a new primitive column (x,y) is therefore `x^10 (1575/32)/512`, computed from the minimum old-slope product. It exceeds 1,587,600 at x≥6. All finite old slopes are in [−2,4]; if `y≤−2x−5` or `y≥4x+5`, all ten finite factors are at least five, so the product also exceeds the incumbent extension. Enumerate the remaining x=1,…,5 and y=−2x−4,…,4x+4. Only (1,−3) attains the bound.

For any twelve-frame, multiplying the products of the twelve eleven-subframes gives its total product to the tenth power (each pair is omitted twice). Each subframe has product ≥M_11, and the twelve-product is a multiple of B_12. Hence its ratio to B_12 satisfies `(k B_12)^10 ≥ M_11^12`, giving k≥6021. The separate 2,3,5,7 valuations at size twelve are 24,12,6,4 by [balanced projective digit counts](./absolute-shtuka-projective-prefix-optimal-pair-energy.md).

```js
const W=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[1,3],[2,3],[1,4]],F=W.filter(([x])=>x);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), D=([a,b],[c,d])=>Math.abs(a*d-b*c);
for(const v of F){
 const P=F.reduce((s,w)=>v===w?s:s*D(v,w),1);
 if(P*32<1575*v[0]**9)throw [v,P];
}
if(1575*6**10<=1587600*32*512 || 5**10<=1587600)throw "range";
const good=[];
for(let x=1;x<6;x++)for(let y=-2*x-4;y<=4*x+4;y++){
 const d=W.reduce((s,w)=>s*D([x,y],w),1);
 if(d&&d<=1587600&&gcd(x,y)===1)good.push([x,y,d]);
}
if(JSON.stringify(good)!=="[[1,-3,1587600]]")throw good;
const Q=179192721899520000000n,B=2n**24n*3n**12n*5n**6n*7n**4n;
if((6020n*B)**10n>=Q**12n||(6021n*B)**10n<Q**12n||Q*1587600n!==850500n*B)throw "product bounds";
```

## Why the unrestricted and local products have the same leading growth

At prime p, the local valuation minimum is a sum over the levels of capacity L=(p+1)p^(j−1)<N. The contribution at one level is `(N²/L − N + r(1−r/L))/2`, where r=N mod L. The difference from N²/(2L) is O(N). Summing the geometric main terms to infinity costs a further O(N) per prime because the first omitted L≥N. Thus
```
log B_N = (N²/2) Σ_(p≤N) [p log p/(p²−1)] + O(N²).
```
Indeed the error summed over active levels is bounded by O(N log N · π(N))=O(N²), and the omitted-tail error by O(N Σ_(p≤N)log p)=O(N²). Adding p≤N with no active level contributes only another O(N²). The needed elementary Chebyshev bound follows from primes in (m,2m] dividing binom(2m,m), and dyadic summation; it gives θ(N)=O(N), π(N)=O(N/log N), and ψ(N)=O(N) after adding prime powers.

The sum of p log p/(p²−1) differs by O(1) from Σ_(p≤N) log p/p. The latter is log N+O(1): write log(N!)=Σ_(d≤N) Λ(d) floor(N/d), replace the floor at O(ψ(N)) cost, divide by N, and remove the bounded sum of higher prime powers. This proves the local asymptotic.

For the unrestricted upper bound choose m=ceil(2√N). At least m²/4 pairs in [1,m]² are primitive: nonprimitive pairs are bounded by m² Σ_(d≥2)d^(−2)≤3m²/4. Distinct primitive positive pairs give distinct directions; every absolute determinant is at most m². Taking N such columns proves log M_N≤binom(N,2)log(m²)=(N²/2)log N+O(N²). The lower bound follows from B_N dividing every admissible product. In particular the ratio can already be large at small N, while the asymptotic logarithmic excess is at most order N². No second-order constant is determined.

The [nonunit HNF chart](./absolute-shtuka-projective-global-product-hnf-certificate.md) is the exact-search fallback without a locked frame. The [chorded Young disk](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) similarly uses primitive and total lattice counts for different geometric questions. The [five-direction stability result](./absolute-shtuka-projective-eleven-five-column-stability.md) keeps earlier names, unlike the asymptotic square construction. This is a determinant-product estimate, not the proposed global arithmetic height inequality.
