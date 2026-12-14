# A factorial saving in the near-logarithmic cold-run sieve

[Weil's actual-prime Bonferroni tail](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) reaches k≈log X/(10000 log log X) observed labels without a first-gap cap. Keeping the factorial in the **integer remainder**, not only the continuous sieve tail, and using the marked sign menu, gives these two sample points:
```
k=floor(log X/(5 log log X)):  O(X exp(−k/12)) actual launches;
k=floor(2 log X/(15 log log X)): O(X exp(−7k/40)) actual launches.
```
There are k−2 successive comparisons of exact full-gap change ±2. This is rarity, not a prohibition or a wall bound.

## General tradeoff

Put L=log X. Use an upper sign base λ=1.229672 from the [wheel-through-13 certificate](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md). For parameters β>2, ρ>0, c>0 and γ>0, set
```
z=L², y=L^β, k=floor(cL/log L), G=exp(γk),
r = least even integer ≥ ρk, a=log(β/2).
```
The same proof gives O(X exp(−γ k)) as soon as all three inequalities are strict:
```
ρβc<1;
ρ log(ρ/(ea))>a;
2γ+log λ<a.
```
In particular the first input controls enumeration error, the second controls the Bonferroni tail, and the third balances marked short-gap tuples against exceptional long-first-gap launches. One can optimize any one of these without claiming the others transfer unchanged to a different encoding.

## Proof

For a fixed increasing list of k offsets and a first gap g≤G, define ν_p as the number of occupied residues of the offsets modulo p. Let D be their nonzero pair-difference product. As in Weil's proof, log D=O(k³); at z=L² the total normalized collision loss is at most log D/(z log z)=o(k). The [prime reciprocal-sum estimate](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) gives sum_(z<p≤y)1/p=a+o(1). Therefore the fully factored main term is at most exp(−(a−o(1))k). The even Bonferroni tail is no more than (e μ/(r+1))^(r+1), where μ=sum ν_p/p≤(a+o(1))k. The second inequality makes this smaller than the stated main scale.

The CRT count for a subset of i distinct sieve primes has an endpoint error bounded by the product of its ν_p, at most k^i. Keep the subset count: there are at most binom(floor(y),i) such subsets. Summing through r gives a remainder
```
O(sum_{i=0}^r binom(floor(y),i) k^i)
 = O((r+1)(e k y/r)^r).
```
For the inequality one can use binom(N,i)≤(eN/i)^i and monotonicity through r≪ky. Since r≈ρk, this error is exp((ρβc+o(1))L), not exp((ρ(β+1)c+o(1))L). In this calculation the integer endpoints of short CRT counts still cost one per residue class. The saving comes entirely from not enumerating ordered prime tuples.

Choose the marked first gap and sign word: O(G λ^k) possibilities. Multiplying the main estimate over that menu gives a rate strictly better than exp(−γk) by the third inequality. Multiplying the integer remainder changes only o(L), so it is negligible by the first inequality. Finally larger first gaps cost at most X/G+1, since the consecutive-prime first-gap intervals are disjoint. No lower bound for occurrences, no assumption on a typical prime gap, and no bound for arbitrary deeper residue-only strips was used.

For the first sample take (β,ρ,c,γ)=(3,3/2,1/5,1/12). For the second take (7/2,41/20,2/15,7/40). In the first case ρβc=0.9; in the second it is 287/300. The other inequalities follow respectively with a=log(3/2) and a=log(7/4). The archive analogy is [the Ferrers seam budget](https://github.com/eliottcassidy2000/math/blob/bd8d2f237d366d5ba1c156d0607363efeedac5d4/05-knowledge/results/chanpak_ferrers_seams_20261115/README.md): the unlabelled selection cost differs from the ordered-address cost. Here the factorial matters even in the signed sieve remainder, where throwing it away spends a fixed fraction of log X.
