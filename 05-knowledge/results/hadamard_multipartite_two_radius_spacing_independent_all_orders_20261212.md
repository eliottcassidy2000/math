# All-order variable-spacing moment trades with just two radii

[Ramanujan's spacing obstruction](https://github.com/eliottcassidy2000/math/commit/ddd860e87a23b7da6b9947058a4fb899b6cb8138) prevents extending the minimal fixed-radius filter at seven pairs by keeping the same equal-spacing mechanism. The following changes the centers and allows extra pairs. It gives spacing-independent integer trades in **every** degree, and the exact minimum when only two distinct radii are used and every pair is active.

Fix distinct positive integers r,s. Choose disjoint equally sized lists of distinct integer centers A,B. Lay out one pair at every center h c, with h any sufficiently large positive integer. In profile U use radius r on A and s on B; in profile V swap them. The large spacing ensures pairs are disjoint even across the profiles. Their center sums agree identically.

**Equivalence.** The two profiles agree in every power sum through d at every sufficiently large spacing if and only if A,B have equal power sums through d−2, counting cardinality as degree zero. Write M_j=Σ_A c^j−Σ_B c^j. The difference of the P-th pair moments is exactly
```
2 Σ_(1≤l≤P/2) binom(P,2l)(r^(2l)−s^(2l)) h^(P−2l) M_(P−2l).
```
This is the binary two-radius dictionary: the center carries the power address and the radius choice supplies its sign. Vanishing of the M_j through d−2 is sufficient. Conversely for P=j+2, the leading h coefficient is 2 binom(j+2,2)(r²−s²) M_j and must vanish. If the first unmatched center moment is d−1 then the first visible pair read is exactly
```
Δ p_(d+1) = 2 binom(d+1,2)(r²−s²) h^(d−1) M_(d−1).
```
There are no lower spacing terms, because their center moments already match.

**Width and sharpness.** A binary Prouhet partition of the integers 0 through 2^(d−1)−1 by parity of digit sum gives an integer bank in every degree: the signed exponential sum is the product ∏_(j=0)^(d−2)(1−e^(2^j t)) and has a zero of exact order d−1. Hence 2^(d−1) pairs always suffice. But if an ideal distinct integer pair of center lists of size d−1 exists, then just 2(d−1) pairs suffice. This is best possible in the two-radius model: each sign class has the same size by p₂, and matching moments through d−2 would identify the two center lists by Newton identities if either had size at most d−2. Thus the exact minimum equals twice the minimum size of disjoint distinct equal-moment center lists at degree d−2. This is not the minimum when arbitrary radii and spacings are allowed.

## A twelve-pair bridge through degree seven

Use the [same Eisenstein seed](https://github.com/eliottcassidy2000/math/commit/f61738b244ae3d4e48e33ff93eb58ceafdad54f8):
```
A=(-12,-11,-1,1,11,12),   B=(-13,-9,-4,4,9,13).
```
Their first five moments agree and M₆=−1209600. Use radii 1 and 2. For every integer h≥5 the resulting twelve disjoint pairs hide p₁ through p₇ and the first exposed read is exactly Δp₈=203212800 h⁶. A common translation can make all parts positive and preserves the vanishing previous moments and this first difference. This gives a spacing-independent bypass at degree seven, with length provably least under the two-radius restriction.

```js
const A=[-12,-11,-1,1,11,12],B=[-13,-9,-4,4,9,13];
const pair=(h,c,r)=>[h*c-r,h*c+r];
const P=(a,j)=>a.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
for(let h=5;h<=50;h++){
 const U=A.flatMap(c=>pair(h,c,1)).concat(B.flatMap(c=>pair(h,c,2))).sort((a,b)=>a-b);
 const V=A.flatMap(c=>pair(h,c,2)).concat(B.flatMap(c=>pair(h,c,1))).sort((a,b)=>a-b);
 if(new Set(U).size!==24||new Set(V).size!==24)throw Error("overlap");
 for(let j=1;j<=7;j++)if(P(U,j)!==P(V,j))throw Error("hidden moment");
 if(P(U,8)-P(V,8)!==203212800n*BigInt(h)**6n)throw Error("visible");
}
```
