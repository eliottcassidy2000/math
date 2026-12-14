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

## Transporting rare seeds to rare first-failure signatures

[Gauss independently obtained the same endpoint transfer in the concurrent session](https://github.com/eliottcassidy2000/math/blob/d7d9985dc47be4cce281cf94b7c33840e6ecdc14/research/gilbreath_height_five_anchored_signature_sieve_transfer_20261214.md). [Euler independently verified early mismatch markers through 2^23](https://github.com/eliottcassidy2000/abstract-structures/blob/1c742eda66fcd91759c2c600b1e818e1452ed1a5/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md); the exact period and possible label-period doubling above are separate from that finite range extension.

The [affordable-origin sieve](https://github.com/eliottcassidy2000/math/blob/1aa1cf3baa0f7b34641500104d3e4b48deb97f5b/research/gilbreath_rare_affordable_origin_quadratic_loglog_20261214.md) counts origins, not endpoints, so a multiplicity bound is needed before it can be used at the wall. The [right-edge strip](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md), [Hardy’s predecessor veto](https://github.com/eliottcassidy2000/math/blob/b8f0e94662422db52fbdcbabd6841bf31f95bb7d/research/hardy_gilbreath_height_five_white_run_endpoint_20261214.md) and [separated signatures](https://github.com/eliottcassidy2000/math/blob/5223c6f9c06f16e3eb09113e838669bb2f3c345c/research/gilbreath_height_five_endpoint_signatures_sparse_20261214.md) give that bound.

Consider surviving height-five **first-failure signatures with a physical marked bridge**, not an assertion that a first failure exists. In addition to the two terminal strip tests and the timing test, require that the rightmost row-s cell has an actual height-5 top source paying the first two unit charges and then zeros to row s. This condition is necessary for a genuine height-five first failure. For a physical endpoint prime in [X,2X], put ℓ=log log X. The number of such surviving signatures is at most
```
(X/log X) exp(−(1/(2 log 2)+o(1)) ℓ²).
```

Indeed the terminal bridge starts from a marked top origin j inside [N−s,N], where N is the candidate endpoint depth and s the last odd wall depth. In a sufficiently large dyadic band of N all candidate endpoints share the same s, and the predecessor veto separates any two endpoints by at least s. For a fixed seed index j, all associated endpoints in that band lie in [j,j+s]. There are at most two, including both endpoints. By PNT the endpoints over physical [X,2X] lie in a bounded number of dyadic index bands. Also s=o(N), so every such origin has its prime in [X/2,2X] for large X, by PNT (for example p_⌊(1−ε)N⌋/p_N→1−ε for fixed ε). Finally the lower timing bound gives s≫(log log X)^(1/θ) for fixed θ<1, so the real bridge lasts past floor(log₂(log X/3)) steps and pays at most three units on that initial portion. The fixed-seed affordable-origin sieve applies on a bounded covering of [X/2,2X], preserving its coefficient. Multiplying by the bounded origin-to-endpoint multiplicity proves the claim. No statistical independence or classification of all failed endpoints is assumed. In particular, the same estimate is not yet proved for a list built from the residue conditions alone without a physical bridge.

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
