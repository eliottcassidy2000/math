# The sharp inverse near-cap constant at every depth is a Sperner number

[Gauss's inverse cone bound](https://github.com/eliottcassidy2000/math/blob/95c47e214c85b0b1d5c9c4611ebb787594a37987/research/gauss-gilbreath-row174-shallow-inverse-pruning.md) gave sharp constants 1,1,2,3,6,10 through depth six. At every depth d≥1 the exact constant is
\[
C_d=\binom{d-1}{\lfloor(d-1)/2\rfloor}.
\]
More explicitly, take any raw cone of d+1 nonnegative reals in [0,H]. If its d-fold adjacent absolute difference is H−δ, each raw input x satisfies \(\min(x,H-x)\le C_d\delta\). The formula is independent of which directions the dominant path takes.

## One fringe is an append-and-suffix-sum calculation

Follow the larger parent down from the apex, so the apex deficit is the initial deficit plus the sum of discarded sibling heights. Let these nonnegative quantities be δ0 and ℓ1,…,ℓd. Their sum is δ. Use Gauss's nonnegative coefficient recurrence for distance to {0,H}. Fix one coefficient, and follow only the left or only the right extreme profile of each intermediate cone. Drop the apex coordinate from that profile. At the birth time m of ℓ_m, this shortened profile is bounded coordinatewise by m ones: before birth the coefficient is zero; on birth following this side gives ones and the other direction gives no more. For δ0 take m=1, which gives a valid upper envelope at the first step. Afterwards the coefficient at the actual apex of each intermediate cone is bounded by one, as in the original recurrence. For the shortened profile there are just two update operations:

* On an expansion to the **other** side, retain all its entries and append 1 (the previous apex).
* On an expansion to the chosen side, take all suffix sums of its previous entries and append 0 (the new sibling has none of the old coefficient).

For the latter operation, the new entry at row t is the previous same-side extreme summed over rows t through the row just below the previous apex. This is exactly the backward-fringe rule, and explains why the dropped apex is not included in the suffix sum.

## Why switches of direction cannot beat the central binomial

Stop at any time j. Suppose there were a suffix-sum updates and b append-1 updates after the m-ones envelope, so j=m+a+b. The coefficient in the raw extreme is the sum of contributions of the original ones and of the appended ones. Suffix summation on a vector sends a unit at index r to raw coefficient \(\binom{r+v-1}{v-1}\) after v≥1 further applications (iterate Pascal); with zero applications it contributes only if r=0.

The original m ones therefore contribute \(\binom{m+a-1}{a}\) by the hockey-stick identity, including a=0. Number the append-1 steps by s=0,…,b−1. If k_s suffix-sum steps preceded this append, it enters at index \(m+s+k_s\) and has \(a-k_s\) suffix sums left. Its contribution, when \(k_s<a\), is
\[
\binom{m+a+s-1}{a-k_s-1}.
\]
For \(k_s=a\) the contribution is zero, because its index is positive.

Now put \(n_0=m+a-1\). Interpret the starting term as all a-subsets of [n0]. Interpret the term from append s as all choices of \(a-k_s-1\) elements of [n0+s], with the **new** element n0+s+1 adjoined. These families form an antichain in the power set of [j−1]: their sizes are nonincreasing in chronological order because the k_s are nondecreasing, and any set in a later family contains its own new element absent from all earlier families. Within a family all sizes agree. The largest possible antichain has size \(\binom{j-1}{\lfloor(j-1)/2\rfloor}\): a uniform permutation's maximal chain meets at most one of its sets, so the sum of reciprocal binomial coefficients of the sets is at most one.

Every raw site is either the original site or was introduced as an extreme at some j≤d. The central binomial bound is monotone in j, so every coefficient of every raw site is at most C_d. Multiplying this coefficient bound by the total deficit gives the result.

The original binomial-tail witness proves sharpness for *all* d: start at a raw edge with H, then use \(x_i=\delta\binom{i-1}{m-1}\), 1≤i≤d, with m−1 central in row d−1. Choose H so large that all these tail entries are at most H/2 and the selected high path always remains the larger parent. Its sibling heights are the successive differences of the binomial tail, so only the m-th sibling has height δ. The apex is H−δ and the final raw tail entry has distance C_d δ from {0,H}.

This is a theorem for the absolute-difference operator, not a primality or infinite Gilbreath theorem. It justifies the inverse coefficient in a pruning pass at any chosen finite depth without enumerating the 2^d expansions.

## Back to the actual eight-million-gap seams

In Gauss's two-window replay keep all its forward reachability, shared-parent bounds, and parity, replacing only the inverse depth cap and coefficient table. The unresolved counts were:

| Largest inverse depth used | First seam | Second seam | Combined |
|---:|---:|---:|---:|
| 6 | 522 | 257 | 779 |
| 7 | 517 | 257 | 774 |
| 8 | 505 | 254 | 759 |
| 10 | 493 | 254 | 747 |

The all-depth formula therefore prunes another 32 cells at depth ten without an extra read. This is still an interval-envelope calculation, not an exact enumeration of live bad tapes. To reproduce, replace the inverse loop limit `Math.min(t,6)` by `Math.min(t,depth)` and replace the denominator by `C[d]`, computing the central binomial with
```js
const C=[0,1];
for(let d=2;d<=24;d++){
 let k=(d-1)>>1,b=1;
 for(let j=1;j<=k;j++)b=b*(d-j)/j;
 C[d]=Math.round(b);
}
```
In the separate exhaustive coefficient monitor all central values through depth 15 match the proof.

Archive parallels: [the twin-sandwich Catalan cross ratio](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/research/hardy_catalan_cross_ratio_twin_sandwich_rule90_20261214.md) keeps the ordering behind a binomial convolution; [lifetime Ferrers matching](https://github.com/eliottcassidy2000/math/blob/252b28ce157e115c135196e14d8f21d4d309c826/research/shannon-gilbreath-nested-interval-bank-ferrers-count-shortest-pairing.md) exploits nested eligibility instead of listing global choices; [the A000568 frontier](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md) emphasizes which marks must survive before a counting projection.
