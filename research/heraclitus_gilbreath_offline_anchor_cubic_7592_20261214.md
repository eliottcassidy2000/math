# A sorted-rank certificate withholding 75.92% at the cubic scale

**Proved construction, not optimality.** In the universal offline distinct-incidence model, write m for the number of eligible primes at most sqrt(X) and h for the number at most X^(1/3), with a fixed wheel cutoff. For all sufficiently large X there is a proper-gcd anchor bank of size at most ceil(2(m−s)/3), where
```
s = 4000 floor(((949/1250) h)/4000).
```
Thus the saving from ceil(2m/3) is at least (0.5061333…−o(1))h. This improves [the sorted-rank 75.8% construction](https://github.com/eliottcassidy2000/math/blob/73dcabeef4ae05cbdd486d1e1613d0afbc256b88/research/gilbreath_offline_anchor_order_statistic_cubic_saving_20261214.md) and the independently reported [75.86% free-role certificate](https://github.com/eliottcassidy2000/math/blob/0419fd60ee8e0d1754e9787d0151672064be5393/research/nemenyi_gilbreath_cubic_factor_bank_four_cycle_interval_matching_20261214.md). This is the universal offline bank, not the all-factor late bank or the cost of a specified set of already factored hot labels.

## Checked rank permutation and proof

Use the first s primes as centers, next s as partners, next 2s as leaves. Let L=2000 and K=20. Divide the center and partner lists into L blocks of s/L entries. Number centers from their smallest end and partners from their largest end. For a center block i use partner block K·pi[floor(i/K)]+i mod K. Pair consecutive primes within each block. Each pair of pairs makes a four-cycle of provisional center×partner products; each vertex has its own distinct two-edge signature. Sort those provisional products across all blocks and append a different leaf to each row in reverse order; each leaf has a distinct singleton signature. No signatures collide across blocks. For the remaining m−4s primes use the two-rows-for-three path and singletons for an incomplete last block. All primes then have nonzero distinct signatures, and squarefree rows certify every target by the existing proper-gcd encoding.

Write α=949/1250 and T=X^(1/3). Uniformly in all these O(h) ranks, the prime number theorem gives p_i/T=i/h+o(1); monotonicity and a finite mesh give uniformity down to i/h=0. Each provisional product in block i, divided by (αT)², is at most (i+1)(2L−j)/L²+o(1) for its partner block j; every block supplies the same number of rows. Sorting preserves coordinatewise domination, so the r-th block of the sorted upper bounds sees leaf values at most αT(4−2r/L)+o(T). The integer replay below checks the entire intervals, not just midpoint rank products. Its normalized cap is 0.9990564233…+o(1), strictly below 1. Remaining two-factor rows fit by the square-root horizon.

```js
const pi=[37,14,23,9,34,1,3,10,32,25,31,29,40,33,4,5,26,28,19,49,20,17,30,6,41,13,7,8,15,11,2,0,36,16,24,35,39,21,12,18,27,22,45,43,47,38,46,42,44,48,52,51,53,54,55,59,56,58,57,62,69,60,66,50,71,64,79,65,68,85,75,82,72,78,67,70,63,87,84,91,76,61,88,80,99,90,74,81,73,94,77,96,83,86,98,89,93,95,97,92];
const L=2000,K=20;
if(pi.length!==100||new Set(pi).size!==100||pi.some(x=>x<0||x>=100))
 throw Error("permutation");
const U=Array.from({length:L},(_,i)=>{
 const j=K*pi[Math.floor(i/K)]+i%K;
 return (i+1)*(2*L-j);
}).sort((a,b)=>a-b);
const M=Math.max(...U.map((x,r)=>x*(4*L-2*r)));
if(M!==18279094400||BigInt(M)*949n**3n>=BigInt(L)**3n*1250n**3n)
 throw Error("integer cap");
console.log(M);
```

The code shape is unchanged. The successful move is to search the outer permutation using **sorted** within-block ceilings, then certify the bottleneck on the full mesh. It is an arithmetic instance of the separation in the older [Ferrers seam sorting work](https://github.com/eliottcassidy2000/math/commit/13fc6fc910bc80dc7058f48e0436a520174369ff): the admissible rearrangement preserves the combinatorial marks but not the extremal numerical cost. The full order-statistic certificate is the needed sidecar; the incidence graph alone does not predict cap feasibility. Compare [the weighted bound](https://github.com/eliottcassidy2000/math/blob/06bf374cf9cc509624b2dea24534ab43a4551484/research/gilbreath_anchor_bank_weighted_cubic_lower_bound_20261214.md) for the opposite direction. Nothing here finds an actual hot address or rules out a Gilbreath wall failure.
