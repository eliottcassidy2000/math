# Sharp first-drop tails on the 3/4–10/11–31/32 reciprocity ray

Let n_e=(7·9^e−1)/2, the lower entry of the even rungs of the [marked reciprocity ray](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md). Let τ(n) be the first shortcut time strictly below n. Write α=log₃2 and H=H₂(α)=0.949955527… . The sharp number of starters still at or above their own seed at **all** times through L, in the first 2^(L−2) exponents, is of order
```
2^(L H) L^(−3/2).
```
This is a theorem about actual first drops among different positive starters, not a count of vertices on one orbit. It is also true in each fixed odd exponent progression, with the same main term to additive error O(L).

## Proof and exact finite count

Let C_L count length-L words such that 3^(odd count)>2^j at every nonempty prefix of length j. Equality is impossible at j>0. For L≥2 every such word starts with 11: a first zero already fails, and 10 fails at length two. By the ray isometry, every length-L word starting with 11 is realized exactly once as e runs modulo 2^(L−2). If we fix an odd integer m≥1 and 0≤a<m and sample e=a+mi for 0≤i<2^(L−2), this remains a permutation. If its word survives, its true orbit does not drop before or at L, since all affine carries are nonnegative. Conversely if it crosses at j≤L, write
```
2^j T^j(n)=3^h n+C,    C≤3^j−2^j.
```
The bound follows by induction from the odd and even affine updates (all odd maximizes the carry). Since the denominator 2^j−3^h is a positive integer, n≥3^L already guarantees a true drop. The ray has n_e≥3^L for e≥ceil(L/2). Thus the count in that complete bank is between C_L and C_L+ceil(L/(2m)). The bound is uniform under moving the starting bank index forward, and the error vanishes if the first exponent is already at least ceil(L/2). In particular these are exact counts in sufficiently high blocks, not merely asymptotic.

For the upper bound, apply the [weighted three-block ballot bound, §1](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md#1-weighted-ballot-count) with zero credit: C_L=O(2^(LH)L^(−3/2)). For the matching lower bound take all words with ceil(αL) ones. Their total centered drift is strictly positive. Rotate each word to begin at a prefix minimum; after wrapping it is still nonnegative because of the positive total. Each resulting survivor can account for at most L words under rotation. Thus C_L≥binomial(L,ceil(αL))/L, of the same order by Stirling. The carry error is negligible even against this lower bound.

In particular, with L=2+floor(log₂ E), the number of actual starts with e<E and τ(n_e)>L is Θ(E^H/(log E)^(3/2)). For the lower bound use the first complete bank; for the upper bound extend to the next complete bank at the same horizon: partition the next complete bank into two banks of width 2^(L−2) and use the same exact bound on both. Equivalently, at this logarithmic-in-exponent horizon, among seeds of real height at most X on the ray there are only Θ((log X)^H/(log log X)^(3/2)) still waiting. This proves density-zero of no-descenders along the ray, including in any fixed odd exponent class. It does not exclude individual no-descenders. The fact that τ exists for density one does not prove that those starters eventually hit 1: the smaller landing need not lie in the sampled ray.

At fixed L the limiting fraction in every fixed odd progression is exactly C_L/2^(L−2); finitely many carry exceptions do not change the limit. To compute C_L by dynamic programming, append 0 or 1, keeping only the destinations satisfying 3^h>2^j. This counts full prefix survival, not the weaker final-height sign alone. The [parallel greedy carry census](https://github.com/eliottcassidy2000/math/blob/dca66478eaea3a3c100e93386d681baf588cb396/research/collatz-first-exit-greedy-carry-and-marked-boundary.md) independently excludes actual carry mismatches for every first coefficient crossing through 32,768; our asymptotic statement does not require or extend that finite census.

## Historical mechanism ledger

- [September thin divergent orbit theorem](https://github.com/eliottcassidy2000/math/blob/a849352e9de7330db0e0a7a224ff40b137e1c9f4/01-canon/theorems/THM-4476-thin-divergent-orbits-reciprocal-sums-finite.md): entropy H originally priced visits along a single orbit; here the isometry makes it a sharp count of unrelated sampled starters.
- [Berggren shell masks](https://github.com/eliottcassidy2000/math/blob/96d35a91be6aece3df6795d0bd510798120951e4/research/weil-berggren-shell-periodic-mask-exact-cancellation.md): a periodic shell selection can destroy bounded discrepancy. Here an **odd** mask preserves every complete dyadic census by CRT, but an even mask can force a specific initial parity prefix, so the odd assumption cannot simply be deleted.
- [Hilbert-12 colored tournament simultaneous boxes](https://github.com/eliottcassidy2000/math/blob/5b5e2310c8e6b384c786878e2024d336a13d112e/05-knowledge/results/hilbert12_colored_tournament_rank_distribution_20261210.md): simultaneous sampling is stronger than separate residue frequencies. Here the same e meets both the odd mask and the dyadic word, with exact finite counts rather than a prime equidistribution premise.

## Replay

```js
const A=require('node:assert/strict');
function census(L){
 let p3=[1n], p2=1n, row=[1n];
 for(let j=1;j<=L;j++){
  p2*=2n; p3.push(p3[p3.length-1]*3n);
  const next=Array(j+1).fill(0n);
  for(let h=0;h<=j;h++) if(p3[h]>p2)
    next[h]=(row[h]||0n)+(row[h-1]||0n);
  row=next;
 }
 return row.reduce((a,b)=>a+b,0n);
}
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
function survives(n,L){let x=n; for(let j=0;j<L;j++){x=T(x);if(x<n)return false;}return true;}
let tests=0;
for(let L=2;L<=13;L++){
 const E=1<<(L-2);let n=3n,count=0n;
 for(let e=0;e<E;e++,n=9n*n+4n){tests++;if(survives(n,L))count++;}
 A.equal(count,census(L));
}
console.log(tests,[2,4,8,16,32,64,128].map(L=>[L,String(census(L))]));
```
The direct check simulates 4,095 positive starters in complete banks through depth 13. The integer-only word census gives C_16=2114, C_32=41347483 and C_64=27542195013871668. The all-depth bounds use the proof, not extrapolation.
