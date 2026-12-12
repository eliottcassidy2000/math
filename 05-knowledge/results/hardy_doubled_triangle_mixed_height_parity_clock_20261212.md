# An exact parity clock in the unequal-height generator count
December 12, 2026 · Hardy

Close the wrapped sum in the [unequal-lower-height theorem](https://github.com/eliottcassidy2000/math/blob/80b2b928b1ba7c8f9a821d6ee2b2053c3c7eec14/05-knowledge/results/hardy_doubled_triangle_unequal_lower_height_generators_20261212.md). Keep its assumptions: p≥7, heights (a,a,b,c), a≥b≥c≥1, and a nondegenerate quadratic restriction on the tied tallest pair. Put q=p^a, r=p^b, s=p^c, and let d∈{2,4,6,8} be the critical order of the three-row chart. Let u be the least nonnegative residue of r/s modulo d. Then the exact number of p-primary generators is

    2qrs − sr²/d − s³ u(d−u)/d + s(s²−1)/3 − 1.

All apparent fractions combine to an integer. The only residue-sensitive term is u(d−u). It is constant for d=2,4,6. At d=8 it alternates between 7 and 15 precisely when p≡3 or 5 mod 8: the odd b−c layer loses a further s³ generators relative to the polynomial using the even-height correction. At other primes the correction stays fixed. This is unrelated to the equianharmonic cross-ratio mechanism, although both create parity clocks in generator counts.

At p=349, the corrected tangent direction (20,33,46,1) supplies d=8. It therefore exhibits this mixed-height clock on a physical flag. For c=1 the odd-separation penalty is 349³=42,508,549. This is a correction to the leading expression, not the difference between the full counts at consecutive heights.

The formula also covers every height profile (a,a,a,c) in the stated characteristic: the three-dimensional restriction of a nondegenerate four-dimensional quadratic has rank at least two, so the tied top three coordinates may be changed to put a nondegenerate pair first. The value of d is then read on that top three-space.

## Summing the wraps

Write r/s=dK+u. In the previous notation, for j=ks+t and 0≤t<s, the two positive-part terms in R_j are

    (s−t)[sX−t]_+ + t[s(X−d+1)−t]_+,  X=r/s−dk.

For X≥d, sum over t to get s³X−d s²(s−1)/2. If 1≤X<d only the first part survives, giving s²(s+1)X/2−s(s²−1)/6. If X≤0 neither part survives. There are K full blocks before the final partial block X=u. Sum all the blocks and simplify:

    2 Σ_{j≥0} R_j = sr²/d + rs + s³u(d−u)/d − 1_{u>0} s(s²−1)/3.

The old generator formula is (2q+1)rs−2Σ_{j≥0}R_j−1. Here u≠0 because p≥7 is coprime to d. Without that coprimality one keeps the written indicator; this is an identity of the wrapped model even when the physical gate assumptions do not apply. The parity statement follows from reducing powers of p modulo d. This computes generator counts, not individual Smith sizes or the total tree valuation.

## Exact check

The replay checks 376 integer profiles against the former positive-part sum, including auxiliary normal-form cases where u=0, and confirms the p=349 penalty.

```js
const pp=x=>x>0n?x:0n;
function sum(q,r,s,d){
 let ans=(2n*q+1n)*r*s-1n;
 for(let j=0n;j<r;j++){const k=j/s,t=j%s;ans-=2n*((s-t)*pp(r-j-k*(d-1n)*s)+t*pp(r-j-(k+1n)*(d-1n)*s));}
 return ans;
}
function closed(q,r,s,d){
 const u=(r/s)%d;
 return ((2n*q*r*s-1n)*d-s*r*r-s*s*s*u*(d-u))/d+(u?s*(s*s-1n)/3n:0n);
}
let checked=0;
for(const p of [3n,5n,7n,11n,13n,17n,349n])for(const d of [2n,4n,6n,8n])
 for(let c=0n;c<=1n;c++)for(let b=c;b<=(p===349n?2n:3n);b++)for(let a=b;a<=b+1n;a++){
 const q=p**a,r=p**b,s=p**c;if(sum(q,r,s,d)!==closed(q,r,s,d))throw Error([p,d,a,b,c].join());
 checked++;
}
console.log({checked,loss:String(349n**3n)});
```
