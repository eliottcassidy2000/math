# Minimal width support for Rényi crossings forces a Chebyshev boundary

The [moment-matched block construction](https://github.com/eliottcassidy2000/math/commit/2c87e2b38434ec9c0b7ebf31a90f0a5046028cee) uses binomial multiplicities and equally spaced widths. That arrangement is not essential: **every** nontrivial pair on the smallest possible number of distinct widths has exactly the same Rényi crossings, up to reversing which law wins.

Fix k≥3. Compare two multisets of positive widths with matching power sums of orders 0,…,k−1, after canceling common widths with multiplicity. The condition includes equal numbers of blocks, equal total widths, and equal cell count S=Σ_i x_i². For each multiset take probabilities x_i²/S, one entry per block.

1. The union of the two distinct-width supports must have at least k+1 widths. At exactly k+1 widths a unique signed multiplicity vector exists up to scale, namely the barycentric weights. The Rényi entropies cross exactly at q=j/2 for j=1,3,4,…,k−1, with no equality at Shannon order q=1. This statement holds for all choices of the k+1 positive nodes, not just arithmetic progressions.
2. Each multiset must have at least k blocks counting multiplicity. If there are exactly k blocks on each side **and** just k+1 distinct widths in the union, the widths are affine images of the extrema of the degree-k Chebyshev polynomial. Thus for k≥4 no rational widths, in particular no integer widths, can achieve both lower bounds at once.
3. The next possible block count k+1 is actually attainable at k=5: the two six-block multisets
```
{1,5,5,5,10,10}   and   {2,2,7,7,7,11}
```
match all moments through order four on just six widths. They give all three crossings with six blocks per side, rather than the sixteen used by the binomial stencil. The integer six-block count is optimal at this support size.

## Minimal support and universal crossings

If there are s≤k distinct widths, the first s moment equations form a square Vandermonde system on the signed weights, forcing all to be zero. At ordered nodes x_0,…,x_k the first k moment equations have rank k, and their kernel is
```
w_i = C / ∏_(j≠i) (x_i−x_j).
```
Indeed their action on evaluations is C times the divided difference of order k, which kills polynomials of degree less than k. Rational nodes give rational weights, so clearing denominators gives an integer multiset pair for every set of rational nodes.

For q≠1 the sign of the Rényi difference is the sign of the divided difference of x^(2q) times C/(1−q). The generalized mean-value theorem for divided differences gives exactly the sign of the kth derivative on the positive node interval. This has the fixed sign of (2q)(2q−1)…(2q−k+1), or is identically zero. The factor at q=1 cancels. At q=1 directly use the divided difference of x² log(x²); its kth derivative is 4(−1)^(k−3)(k−3)!/x^(k−2), so Shannon entropy differs strictly. Each other positive root of the product is a genuine change of sign. This is a universal sign law at minimum distinct support, not a claim about arbitrary larger support.

## When both lower bounds are attained

Write m for the common block count. For m<k, Newton's identities recover all coefficients of the degree-m monic width polynomial from the matched sums, forcing identical multisets. If m=k, the two polynomials differ by a nonzero constant. After scaling and shifting vertically, their roots are the two level sets Q=1 and Q=−1 of a single degree-k polynomial Q. Both level polynomials have all real roots and disjoint root sets.

For a real-rooted polynomial, its derivative has one simple zero between successive distinct roots, and any repeated derivative zero lies at one of its roots (Rolle plus counting multiplicities). Applied to Q−1 and Q+1, this implies all zeros of Q' are simple, since the two root sets are disjoint. Hence the multiplicities at width nodes are at most two. There are 2k roots counting multiplicity across both levels and k+1 distinct nodes, so exactly k−1 nodes are double and two are single. The two extremes must be single: if the smallest node were a derivative zero, it would lie strictly below all roots of the other level polynomial, whose derivative has no zero there. Likewise for the largest node.

Normalize the extreme nodes to −1 and +1. Comparing roots and leading coefficients now gives
```
Q(x)^2 − 1 = (x²−1) Q'(x)^2/k².
```
Differentiating and canceling Q' gives the [Chebyshev differential equation](https://dlmf.nist.gov/18.8). Equivalently set x=cos θ to get g''+k²g=0 with g'(0)=0 and g(0)=±1. Thus Q(cos θ)=±cos(kθ); the nodes are the extrema cos(jπ/k) with endpoint multiplicity one and interior multiplicity two. Conversely these two level sets give identical first k−1 sums by Newton. If the original widths were all rational, normalization by the rational extremes would make cos(π/k) rational. But 2cos(π/k) is a root-of-unity sum and hence an algebraic integer strictly between 1 and 2 for k≥4. It cannot be rational. This excludes equality in the double minimum even for rational widths.

## Integer checks

At k=3, three blocks per side are attainable on widths 1,2,4,5 with signed multiplicities (1,−2,2,−1); these are the affine Chebyshev extrema. At k=5 the widths 1,2,5,7,10,11 have signed multiplicities (1,−2,3,−3,2,−1), yielding the claimed next-best solution.

```js
for(const [k,x,w] of [[3,[1,2,4,5],[1,-2,2,-1]],
                     [5,[1,2,5,7,10,11],[1,-2,3,-3,2,-1]]]){
 const s=j=>x.reduce((z,v,i)=>z+BigInt(w[i])*BigInt(v)**BigInt(j),0n);
 if(Array.from({length:k},(_,j)=>s(j)).some(t=>t!==0n)||s(k)===0n)
   throw Error("moment mismatch");
 const b=x.map((v,i)=>BigInt(w[i])*x.reduce((z,u,j)=>i===j?z:z*BigInt(v-u),1n));
 if(!b.every(z=>z===b[0]))throw Error("not barycentric");
 console.log(k,String(s(k)),w.filter(z=>z>0).reduce((a,b)=>a+b,0));
}
```
