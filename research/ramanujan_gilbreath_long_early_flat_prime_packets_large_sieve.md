# Long bounded-gap prime packets rarely have an early constant row

Let L=log X, ℓ=log L. Fix 0<α<1, C>0, and 0≤κ<(1−α)/log 2. Put n=floor(L^α) and r=floor(κℓ). Among starts p in [X,2X], count blocks of n consecutive prime half-gaps, each at most L^C, whose row D^r is constant (zero included), with D the adjacent absolute difference. **The number of starts is at most**
```
X · exp(−(1−α−κ log 2)n ℓ + O(n log ℓ + ℓ²)).
```
All parameters above are fixed apart from X. A lesser depth r'≤r that is already constant automatically meets the test. The theorem gives a rarity bound on actual primes at a growing length, not just a fixed finite wheel or a modeled density. It does not rule out isolated packets or constrain which moving origin feeds the prime-3 wall.

This uses the [old clean-seam sieve](gilbreath-prime-clean-seams-superpolylogarithmic-sieve.md), but replaces its two restricted affine source strings by a single longer packet described through the [inverse-fold register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). Recent [depth-two exact cutoffs](https://github.com/eliottcassidy2000/math/blob/558c40d2c60df108fa7c3bad6eeeb692cf70f9dd/research/gilbreath_depth_two_unit_toll_all_prime_cap_frontier_20261214.md) fix both local cap and depth. Here both can grow, and the conclusion is a uniform upper bound on how many actual prime packets qualify rather than complete exclusion.

## Shape entropy, with the signs kept until the inverse step

Put H=floor(L^C). Fix the first r gaps, each in [1,H], and the common value b of the r-th row, in [0,H]. To append one more gap, follow just the right diagonal of the new r-step cone. Its value is a composition of r fixed maps u↦|u−e|, applied to the new gap. Each map has at most two preimages of any value, regardless of zero or parity. Thus at most 2^r choices for the new gap hit b. The total number of top words is at most
```
H^r (H+1) 2^(r(n−r)).
```
This upper bound does not need to assume a generic ordering or disjoint inverse choices. Its log is at most κ(log 2)nℓ+O(ℓ²). A top word fixes the n+1 distinct offsets of the corresponding primes, all between 0 and 2nH. Consequently we may overcount by dropping the requirement that the resulting primes be consecutive, while retaining all their positions.

## Sieve at growing tuple size

For one fixed offset set of size s=n+1, let ν(p) be its number of residues mod p. Keep only primes z<p≤Y, where z=max(s³,ℓ⁵) and Y=X^(1/(32s)). All required primes exceed Y. The arithmetic large sieve ([Montgomery and Vaughan, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)) bounds the number of translates in [X,2X] by O(X)/G, where at Q=⌊√X⌋ the retained squarefree weight sum is
```
G = sum_{d≤Q, all p|d in (z,Y]} prod_{p|d} ν(p)/(p−ν(p)).
```
The unrestricted product is Z=prod_{z<p≤Y}(1−ν(p)/p)^(-1). Under normalized product weights, a prime is included with probability ν(p)/p, hence the expected log d is at most s sum_{p≤Y}log(p)/p ≤ 2s log Y=L/16 for large X. Markov retains at least half the product weight at d≤Q.

For distinct offsets each residue collision at p requires p dividing a nonzero difference at most 2nH. Charging every possible pair gives
```
sum_{z<p≤Y} (s−ν(p))/p ≤ binom(s,2) log(2nH)/(z log z)=o(1).
```
The estimate is uniform in the word and uses no distribution assumption on prime gaps. Thus
```
log G ≥ s(log log Y−log log z)−O(s)
      ≥ (1−α)sℓ−O(s log ℓ).
```
Combine this with the shape bound. In particular, the inverse-fold freedom costs κ log 2 per site on the log log scale, while the offset sieve pays 1−α per site. Keeping r fixed uses none of that asymptotic price.

If the left edge of the finite block has its last nonzero toll strictly below depth r, row r is actually zero: start at the apex and run backward through rows, using that a row with zero differences is constant and its first entry is zero. So the same bound applies to that more restrictive early-expiration test. This concerns the block's own two boundaries, not a path from a terminal gap to the prime wall. It leaves rare deliberately engineered blocks, such as the [all-prime-admissible triangular tent](ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md) under Dickson, entirely possible; no contradiction exists between rarity and local admissibility.

## Shape replay

```js
const counts=(()=>{
function differences(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
let prefixes=0,branches=0;
for(let C=1;C<=5;C++)for(let r=0;r<=7;r++){
 function visit(A){if(A.length<r){for(let x=1;x<=C;x++)visit(A.concat(x));return;}
  const buckets=new Uint16Array(C+1);
  for(let x=1;x<=C;x++){
   let B=A.concat(x);for(let s=0;s<r;s++)B=differences(B);
   buckets[B[0]]++;branches++;
  }
  if(buckets.some(v=>v>2**r))throw Error("fold inverse");
  prefixes++;
 }
 visit([]);
}
return {prefixes,branches};
})();
if(counts.prefixes!==123044||counts.branches!==586018)throw Error('census mismatch');
```
