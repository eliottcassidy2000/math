# Exact dyadic period of a hypothetical height-five blackout

**An exact necessary condition and finite certificates, not an exclusion at all scales.** Build on the [three-charge profile](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), [Hadamard's cluster fences](https://github.com/eliottcassidy2000/math/blob/364ae643d15d4490170b97b8abc98e5c23aff633/research/gilbreath_prime_gcd_fences_and_late_tolls_20261214.md), and [Ramanujan's near-total blackout](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md). This replaces the mere existence of a dyadic period by its **exact minimal value**, and gives a sharply addressed bit witness for each period tested.

For a binary tape of length n let s be the last depth whose leftmost cell is odd. This is also the last row containing any odd cell in the whole finite triangle: if a row contains a first 1 in column j, moving along its left-hand edge for j steps gives a leftmost 1, because all cells strictly left of it are initially zero. Suppose d=s+1<n and let P be the smallest dyadic length ≥d. Then Δ^d b vanishes and Δ^(d−1)b does not. The dyadic power identity Δ^P=1+shift^P makes P a period of the entire tape. Conversely Δ^Q cannot vanish for any dyadic Q<d, so **no smaller dyadic period is possible**. If n≥2P, no smaller ordinary positive period q is possible either: compare a whole first P-block with the same block shifted by q in the first two repeats. It is invariant under circular shift q and therefore under gcd(P,q), a proper dyadic period, a contradiction.

For actual half-gap parities u, let b_i=(p_i−1)/2 mod 2, so u_i=b_i+b_(i+1). The parity of the sum of one whole period of u is the row-(P−1) wall bit, because every coefficient in that dyadic-minus-one row is 1. Thus the **prime-label** period is P unless s=P−1, in which case it is 2P, with complement under shift P. Once the prefix contains two copies of the corresponding period, it is the least ordinary period by the same block argument (any period of b also gives a period of u whenever both shifted entries exist). This distinguishes actual doubling from the generic upper bound 2P. It says nothing about prime labels selected from a different anchor.

In a height-5 wall failure, the row of the last unit expense is s, and the pre-transition mod-3 bridge cannot contain a triple of primes all in one reduced residue class modulo 3. The short-interval cluster bound gives s=O(X^θ) for every fixed θ>7/12 at endpoint prime X (see the two source proofs above). The length of the full prime prefix is asymptotic to X/log X, so the two-repeat premise holds for sufficiently large hypothetical failures. In particular the test is to rule out this exact sublinear period, not to rule out arbitrary eventual periodicity.

## Explicit bit witnesses on actual primes

For each proposed P, it suffices to find **one** offset j with u_j≠u_(P+j) and both indices in the target prefix. This also forbids all lower dyadic periods on that prefix. Since Δ^P then has a nonzero entry, the latest odd wall depth is at least P on **every** later prefix beyond the witnessed offset. The obstruction is permanent for that scale, not a finite difference-array census.

A direct sieve through 18,000,000 gives a disagreement at j≤6 for every P=2^k with 0≤k≤20. For P=2^20 the first mismatch is j=4; its later gap ends at prime 16,290,149. Thus every later prefix has last odd depth at least 1,048,576, regardless of its later gap sizes. The last computed prime is not a bound on prefix length for that lower-bound assertion. It is not an extrapolation to larger P. For orientation, the first disagreement offsets from k=0 upward are:
```
1,0,0,6,1,2,2,1,1,3,0,0,1,2,2,6,0,0,0,2,4.
```
A sufficient infinite target is a first mismatch for every large dyadic P at an offset O(P): together with the established sublinear upper bound for s, it would close **only origin height five**. More general (o(P^{1/θ})) mismatch scales suffice for any of the fixed exponents θ>7/12 when the corresponding bound is available. No theorem proving such a growing family of mismatches is used.

Replay (does not compute the integer triangle):
```js
function offsets(L){
 const c=new Uint8Array(L+1), p=[];for(let i=2;i<=L;i++)if(!c[i]){if(i>2)p.push(i);if(i*i<=L)for(let j=i*i;j<=L;j+=i)c[j]=1;}
 const q=p.slice(1).map((x,i)=>((x-p[i])/2)&1);
 const out=[];
 for(let k=0;2**k+1<q.length;k++){
  const v=2**k;let i=0;while(i+v<q.length&&q[i]===q[i+v])i++;
  out.push([k,v,i,i+v<q.length?p[i+v+1]:null]);
 }
 return [p.length,out];
}
const [n,rows]=offsets(18000000);
if(n!==1151366||rows.length!==21||rows.some(r=>r[2]>6)||
 rows.at(-1).join()!=="20,1048576,4,16290149")throw Error(rows);
console.log(rows);
```
