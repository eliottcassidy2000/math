# Short actual-prime gate blocks are dissociated; scalar clocks reach nearly the depth

The [one-layer scalar theorem](https://github.com/eliottcassidy2000/math/blob/1ba28ba43ce11056cf96f6d62bab5b40a98a0f26/research/gilbreath_single_comparison_layer_actual_prime_sources_full_scalar_mod_p_20261214.md) uses the actual consecutive-prime gaps as the source tape, freely chooses its first comparison signs, and keeps all later signed differences flat. The [antipodal pairing refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/42e7f20be2f2b81daf678fe877a67186a64761bc/cards/marked-ray-escape/gilbreath-scalar-clock-antipodal-gate-pairing.md) would reach 3N/4 given nonconcentration. In fact the coefficient ratios force much stronger short-block dissociation. This yields **full scalar coverage on a single frozen board for each prime** in the range
```
3N/5 ≤ p ≤ N − N exp(−log N/(200 log log N))
```
for all sufficiently large N. True prime comparisons are not assumed independently selectable.

## Lucas blocks and a nonzero-polynomial test

Write N−1=p+u. On the first Lucas block j=0,…,u the signed binomial coefficient reduces to a known sign times binom(u,j). The second Lucas block j=p,…,p+u carries the same binomial values up to signs. For the actual integer source differences d_i=g_(i+1)−g_i, consider K sites with j,j+1,…,j+K−1 in either block. In testing a collision between two of their subset sums, divide by the nonzero binom(u,j) with j in local block coordinates and clear ∏_{t=1}^{K−1}(j+t). (A flip's common factor 2 is a unit.) The relation becomes
```
Σ_l a_l f_l(j) = 0 mod p,
f_l(X) = (u−X)(u−X−1)···(u−X−l+1) ∏_{t=l+1}^{K−1}(X+t),
0≤l<K,
```
where each a_l is zero or ±d_(j+l); local alternating signs can be absorbed into a_l. If the source differences have |d|≤B<p, then all a_l lie in [−B,B], and any nontrivial collision after dropping zero gates supplies a nonzero coefficient vector. The K polynomials are linearly independent mod p whenever 0≤u and u+K<p: evaluate at X=u−r, r=0,…,K−1. Entries for l>r are zero; the diagonal is r! ∏_{t=1}^{K−1−r}(u+t), a unit. Therefore for every integer candidate vector a≠0 at most K−1 block starts can be bad. Across **all possible contents** of bounded source blocks, the number of collision-prone starts in one Lucas block is at most
```
(K−1)((2B+1)^K−1).
```
No statistical model of prime gaps or independence of adjacent comparisons is used in this count. It treats every permissible bounded source vector adversarially.

## Actual first block supplies enough dissociated groups

Use only the first Lucas block, of u+1 sites, i.e. the small-rank initial segment of the *actual* prime tape. Put B=ceil((log N)^2) and K=floor(log N/(20 log log N)). Its total gap mass is O(u log u) by the prime number theorem, so only O(u/log N) source differences exceed B in magnitude (each large gap affects at most two). The [fixed-depth actual-prime literal-zero sieve](https://github.com/eliottcassidy2000/math/blob/main/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md), summed over dyadic prime-value intervals up to the (u+O(1))-th prime, gives o(u) zero differences. To justify the summation, discard ranks below √u at cost O(√u); the remaining dyadic bounds have uniformly growing log parameter, and their H/log X factors sum to O(u). These uses of the actual prime law are all on the anchored first block, not on a potentially atypical distant interval of only u ranks.

Partition the first block into disjoint length-K groups, dropping a final short remainder. Only O(u/log N) groups contain an over-cap difference, hence this loses o(u/K) groups. Also only o(u/K) groups have more than K/2 zero differences. In the stated prime range u+K<p and u≥N exp(−log N/(200 log log N))−1. The polynomial collision count is at most N^(1/10+o(1)), again o(u/K). Thus at least u/(2K) groups have at least floor(K/2) nonzero gates and fully distinct subset sums of those gates.

Each such group gives at least 2^floor(K/2) different residues. Add the attainable sets of the disjoint groups using the prime-field sumset inequality (there is no coupling of the freely chosen gate signs across groups). The resulting size is at least
```
min(p, 1 + (u/(2K))(2^floor(K/2)−1)) = p,
```
since (log 2)/40 > 1/200 and the extra factor 2K is subexponential on that scale. The initial choice of baseline signs translates the attainable set and does not change coverage. Each outcome is realized by one sign board, not by an integer sum of several boards. The sumset inequality used here follows from interpolation: if |A|=a,|B|=b, a+b−1≤p and A+B fits in a set C of size a+b−2, the polynomial ∏_{c∈C}(X+Y−c) vanishes on A×B but has nonzero coefficient binom(a+b−2,a−1) on X^(a−1)Y^(b−1), contradicting the coefficient identity from two Lagrange interpolations. Reduce larger sets to a+b−1=p for the saturated case.

## Nonconcentration follows, rather than being a hypothesis

For p/N in any fixed compact subinterval of (1/2,1), use a fixed arbitrarily large group length K. In **both** Lucas blocks all but o(N) groups then have no polynomial collisions after dropping zero gates, and a gap cap B=(log N)^2 loses o(N) sites. Inside such a group an antipodal class can occur at most once. Uniformly in the class its total size is at most N/K+o(N), and hence the largest class is o(N). This proves that the pairing step's missing nonconcentration follows from integer smallness plus the marked consecutive Lucas ratios. The longer dissociated blocks give the stronger clock window above.

Three archive routes from unrelated corners: [the Lee–Yang chromatic wall](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/cnp-lee-yang-chromatic-roots-and-the-wall-s689.md) for replacing a heuristic density by a genuine polynomial zero count; [blue/black tournament hubs](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/gn-blue-black-structure.md) for distinguishing repeated classes from a large total degree; and [the two-regime lonely-runner tick](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-c2b-multi-angle-assault-s599.md) for retaining a witness on a short anchored interval rather than assuming a distant marginal is typical. This theorem uses actual prime inputs and one freely signed layer. It neither selects the actual comparison signs nor bounds the true Gilbreath wall height.
