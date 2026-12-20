# Online real-cap stability with a named site and the measured losses

[Euler's sharp prefix budget](https://github.com/eliottcassidy2000/math/blob/45eba659bb08a6676649bc023cbb9d6441604527/research/euler-gilbreath-sharp-early-turn-prefix-budget.md) prices the biggest possible coefficient of one loss at an outer site. The [site-specific Sperner bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) gives the corresponding formula for every named site. Together they yield a stronger **online test**: sum the exact charges of the losses already measured, and apply the sharp coefficient bound only to the remaining deficit. It uses two counters and two sums for each side.

## The exact ledger rule

Fix one side, and let q be the named base site's distance from its outer endpoint (so q=n−i for the right side). Set N=n−1−q. Price completions in which the site is strictly on this side of the selected mark. For an unfinished prefix, let e,s count expansions and stays so far, set A=W=0, and let δ_rem be the current high deficit. For a step with measured sibling loss ℓ, execute:
```
E: W ← W + ℓ [A + binom(N−s,e−q)]; e ← e+1.
S: W ← W + ℓ A; A ← A + binom(N−s−1,e−q−1); s ← s+1.
```
Binomial coefficients out of range are zero. The side is impossible once s>N. Otherwise set
```
j = max(0, e−q, floor((N−s)/2)),
U = W + δ_rem [A + binom(N−s,j)].
```
Then U is an upper bound on the named site's distance to the extremes for every such completion. It is the sharp value for the nonnegative path ledger with the observed losses and only the sum of future losses specified. That sharpness refers to the ledger, not the assertion that all completions are realized by real boards with a prescribed apex and prescribed partial losses.

After a complete path there is no further expansion: on the occupied side just use W + δ_rem A to include the final marked deficit. The other side uses its own q and interchanges expansion and stay. If the named site may itself be the final marked site, include the candidate δ_rem for that case (feasibility is just the remaining range of reachable mark indices). The largest among feasible cases is a valid early globally marked-site bound. If the eventual mark is already known to be strictly to one side, no maximum over spurious orientations is needed.

## Why the observed and unobserved terms separate

For an earlier loss at a stay, all its contribution comes from strictly earlier stays that injected part of the remaining deficit. Their summed coefficients are exactly A *before* updating that stay. The current stay injects only into future losses. At an expansion there is also the sibling's new injection; the coefficient is binom(N−s,e−q) after deleting the q inaccessible outer indices, independent of all subsequent turns. This gives W and proves that later estimates should not charge the same early loss again.

For an unread loss the s named stay labels already used supply A. The remaining antichain lives on N−s labels and may use rank only ≥max(0,e−q). By LYM its size is bounded by the stated largest available binomial coefficient. It can attain that coefficient in the ledger: expand to e'=q+j, then inject the whole remaining loss on the next expansion. This is feasible because e'+s≤n−1; after that expansion the right or left side has acquired at least q+1 sites, which is the required orientation of the read. The antichain contribution on unused labels is now the full j-th layer. All earlier charges remain exactly W for this choice of suffix. If the site instead ends up marked, its distance is bounded by the final deficit, itself at most δ_rem.

Archive transfers: [the first-hit cone](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) identifies the point at which one may stop reading; [the archive's Newton precision](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) separates each measured increment from the ambient cap; the [rooted-perspective atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps which side is feasible. Fixed prime half-gaps and the prime-2 wall are outside this synthetic ledger statement.
