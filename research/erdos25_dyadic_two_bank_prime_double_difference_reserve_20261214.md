# A double-difference reserve sharpens the dyadic two-bank guard bill

**PROVED for triple packets with two-prime guards.** For the full prime packet P=[Y,2Y]∩primes, put s=Σ 1/p. There is an absolute A such that the two bank masses can be made to differ by
```
O(Y^−3 (log Y)^A).
```
Consequently the exact bill is s²/4−(1/2)Σ p^−2 plus a nonnegative correction of order O(Y^−6(log Y)^(2A)). This is a two-bank result. [The initial reserve construction](https://github.com/eliottcassidy2000/abstract-structures/commit/981c976a8e668f99b431777a923687d34272bfe8) works for every fixed bank count and gets mass spread O(Y^−2); to go finer in two banks, reserve an opposite pair of the same prime-gap contrast. [Exact guard objective](https://github.com/eliottcassidy2000/math/blob/e32d60672014b4431d29d5dfafeaf78719715e63/research/erdos25_exact_finite_two_prime_guard_partition_20261214.md).

## Equal gaps without a fixed-gap conjecture

Apply [Maynard, Dense clusters of primes in subsets, Theorem 3.4](https://arxiv.org/html/1405.2593v2#S3.Thmtheorem3.4) with m=2, y=x=Y, and a fixed sufficiently large admissible tuple of translates (for example, shifts that are distinct multiples of a product of all primes up to the tuple size). Its output is ≫Y/(log Y)^K starts for some fixed K, with two primes in a bounded-length window. Discard the bounded number near the right endpoint; any window containing such a pair contains a consecutive prime pair of gap at most the fixed window length. Each consecutive pair comes from only boundedly many starts. By pigeonholing, one gap d in this bounded range has ≫Y/(log Y)^K occurrences, with d allowed to depend on Y. Greedy thinning of the prime-list indices by a constant factor makes the chosen pairs disjoint and leaves at least one unreserved prime between consecutive chosen pairs. Discard pairs touching the endpoint primes used below. Split the remaining pairs into two pools of sizes ≫Y/(log Y)^K. No specified gap is asserted to repeat for every Y.

## Two successive reserves

Use the [Baker–Harman–Pintz prime-gap bound](https://www.cambridge.org/core/journals/proceedings-of-the-london-mathematical-society/article/abs/difference-between-consecutive-primes-ii/2EF13261B3B25458A25F41ED74AA2FC2) G=O(Y^0.525). If the prime count is odd, assign one lowest prime to the first bank and the two highest to the second: the three removed primes leave even cardinality and initial imbalance O(G/Y²). If even, start empty. Hold back both pools. Pair the remaining primes consecutively in the reduced order. Gaps remain O(G) because blocked pairs are isolated in the full list, so the reciprocal difference of each such pair is O(G/Y²). Assign one prime of each pair to each bank, orienting to oppose the current imbalance: if its absolute value is x and the next step's size is u, the new value is |x−u|. The bulk leaves O(G/Y²). Use the first pool as ordinary pairs, with step Δ(p)=1/p−1/(p+d) between c/Y² and C/Y². They have enough capacity to exhaust O(G/Y²), leaving imbalance O(Y^−2) once all have been assigned. The scalar fact used here and below is that if the total step size covers the initial residual, greedy orientation leaves at most the largest step (once below that cap it never goes above).

For the second pool, bin its start primes p into intervals of length L=ceil((log Y)^(2K+1)). In each bin, pair the leftmost start with the rightmost, then the second leftmost with the second rightmost, etc. If a bin has m starts, the sum of paired distances is at least floor(m²/4), because distinct starts are integers. With N starts and b=O(Y/L) bins, the total resulting distance is at least (N²/b−b)/4. The possible one leftover ordinary pair per bin must also be assigned: give all leftover pairs the ordinary opposite-imbalance orientation *after the first pool and before the second-stage blocks*. Each has step O(Y^−2), so the imbalance stays O(Y^−2).

In a four-prime block (p,p+d,q,q+d), assign the two constituent pairs opposite orientations. Swapping the banks reverses the resulting signed step, of magnitude |Δ(p)−Δ(q)|. Since −Δ′(t) is between c_d/Y³ and C_d/Y³ throughout each start interval, these step sizes are O(L/Y³). Their total capacity is at least a constant times (N²/b−b)/Y³, which is ≫(log Y)/Y²: indeed N≫Y/(log Y)^K and b=O(Y/L), so N²/b≫Y log Y and b is smaller. Thus greedy orientation assigns every remaining prime and leaves O(L/Y³), giving A=2K+1.

The within-bank pair price squares the imbalance, with exact correction (S₁−S₂)²/4, so no finite optimization approximation is assumed. This does not supply a matching lower bound, cover sparse packets, generalize the improvement to more than two banks, or settle [Erdős #25](https://www.erdosproblems.com/25).

## Exact arithmetic replay

This checks the extreme-pair packing bound on finite integer start sets and verifies the upper and lower double-difference scales by clearing denominators (104,832 contrasted blocks); the two prime-distribution inputs are the cited theorems, not claims from the replay.

```js
let checked=0;
for(let Y=20;Y<=40;Y++)for(let L=3;L<=16;L++)for(let mask=0;mask<256;mask++){
 const d=2,starts=Array.from({length:8},(_,i)=>Y+2*i).filter((_,i)=>mask>>i&1);
 const bins=Array.from({length:Math.ceil(Y/L)},()=>[]);
 for(const p of starts)bins[Math.floor((p-Y)/L)].push(p);
 let total=0;
 for(const ps of bins)for(let j=0;j<ps.length/2-.5;j++){
  const p=ps[j],q=ps.at(-1-j);total+=q-p;
  const num=BigInt(d*(q-p)*(q+p+d)),den=BigInt(p*(p+d)*q*(q+d));
  const Z=BigInt(Y)**3n,dx=BigInt(d*(q-p));
  if(8n*Z*num<den*dx || Z*num>4n*den*dx || q-p>=L)throw Error("contrast");
  checked++;
 }
 if(4*bins.length*total<starts.length**2-bins.length**2)throw Error("packing");
}
console.log(checked);
```
