# Separated pairs: a sharp sign-change lower bound and a six-pair p6 collision

**Proved:** Any nontrivial separated fixed-center pair collision through p_m needs at least m active pairs, and equality forces alternating radius changes. Six integer pairs attain this at m=6. This extends [Hadamard's all-pairs p5 example](https://github.com/eliottcassidy2000/math/blob/093a4ecc056cf14d2e4b9d5ece715ca545ce02d6/05-knowledge/results/hadamard_multipartite_integer_p4_all_supports_p5_five_pairs_20261212.md) and the three-pair obstruction discussed by Parmenides. Other integer block shapes through p5 or p6 are not classified here.

## A proof at every degree

At center c, compare radii r and s. The difference of call functions,
```
h(t)=(c-r-t)_+ +(c+r-t)_+ -(c-s-t)_+ -(c+s-t)_+,
```
vanishes outside [c−max(r,s),c+max(r,s)]. Within, it has the sign of r−s, since for fixed c and t the sum of the two positive parts increases with radius. For r≠s, this sign is strict on a nonempty open interval. Assume each profile separately consists of ordered disjoint pairs (touching endpoints is harmless). The wider intervals supporting these functions can overlap, but only between neighbors and only when they come from different profiles, so their signs are opposite. For clarity, their left and right endpoints are increasing with center (take minima of left endpoints and maxima of right endpoints in the two ordered profiles). No three wider intervals overlap in their interiors, by the pigeonhole principle; the overlap of two neighbors lies strictly between their centers, since either profile's left pair ends before the right center and vice versa. On that overlap, the left hinge has nonincreasing absolute value while the right hinge has nondecreasing absolute value. Hence there is at most one sign transition, and no extra transition can be introduced. Each active center has an open region of its own sign. The sum H therefore has exactly the sign changes of the active radius-change sequence, ignoring zeros.

If the two profiles agree in the first m power sums, then for every polynomial Q of degree ≤m−2 we have integral Q(t)H(t)dt=0. To see it, take a double antiderivative of Q and integrate twice by parts in the distributional identity for H''. The second derivative is the difference of the two finite point measures. All boundary terms vanish by compact support. Constants and linear terms in the antiderivative do not matter because the cardinalities and first moments already agree.

If there were at most m−2 sign changes, put one simple root in every sign-changing gap and multiply the resulting polynomial by an overall sign. QH is nonnegative everywhere and strictly positive on a nonempty interval. This contradicts orthogonality. Hence there are at least m−1 sign changes, requiring at least m active pairs. At equality every active sign must alternate. This only uses order and exact pair means; no uniform spacing, integrality, or fixed maximum radius is needed.

## Six explicit integer pairs

Let t=k(−5,−3,−1,1,3,5), for integer k≥7. At these centers take radii
```
R=(3,3,9,1,7,1)
S=(1,7,1,9,3,3).
```
In each profile the sorted intervals are disjoint, since twice k exceeds every adjacent sum of radii in that profile (the greatest is 12). The wider envelopes are disjoint for k≥10, but this is not required by the sign-change argument. Choose any common integer translation greater than 5k+3 for positive parts. R and S are reflections of each other across 0 on the centered scale, so all centered even moments agree. Squared-radius differences and sums are
```
Delta=8(1,-5,10,-10,5,-1)
L=(10,58,82,82,58,10).
```
The fifth finite-difference filter Delta kills the first five center monomials. The third moment follows since its difference is 6 sum(t Delta). For the fifth, the difference is 20 sum(t³ Delta) + 10 sum(t Delta L), and the second term vanishes because 10−3*58+2*82=0. The first moment agrees by construction. The p7 difference, from the binomial expansion and (r^6−s^6)=Delta(3L²+Delta²)/4, is
```
p7(R)-p7(S) = -1290240 k (k²−1)(k²−4).
```
It never vanishes in the separated regime. Translating does not affect the difference at p7, since the earlier moments agree. Both profiles agree on cuts between pairs and disagree on all six cuts inside pairs. Common singletons may be inserted in the gaps after integral dilation, without changing the moments or the active cut pattern. No need to claim realizability beyond the all-pairs pattern.

## Replay

```js
const C=[-5,-3,-1,1,3,5], R=[3,3,9,1,7,1], S=[1,7,1,9,3,3];
const P=(a,j)=>a.reduce((v,x)=>v+x**BigInt(j),0n);
let cases=0;
for(let k=7n;k<=300n;k++)for(const off of [0n,5n*k+4n,1000000000n]){
 const f=r=>C.flatMap((x,i)=>{const t=BigInt(x)*k+off,z=BigInt(r[i]);return [t-z,t+z]});
 const a=f(R),b=f(S);
 if([a,b].some(x=>x.some((w,i)=>i&&w<=x[i-1])))throw Error("ordered");
 for(let i=0;i<a.length;i+=2)if(a[i]+a[i+1]!==b[i]+b[i+1]||a[i]===b[i])throw Error("cuts");
 for(let j=1;j<=6;j++)if(P(a,j)!==P(b,j))throw Error("moments");
 if(P(a,7)-P(b,7)!==-1290240n*k*(k*k-1n)*(k*k-4n))throw Error("p7");
 cases++;
}
console.log(cases);

```
Output: 882 exact instances, including three translations at every checked spacing.
