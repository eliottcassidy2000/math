# Minimal degrees and weighted channel costs, including powers of two

Extend the [independent prime-channel packing](https://github.com/eliottcassidy2000/math/blob/165ebc4c0ea46c53210f99fbe873e4c60ef0b598/research/erdos-higher-full-independent-prime-remainder-channels.md) to nonsquarefree thresholds and site-dependent costs. There are two reductions.

**1. Minimal degree rule, valid for arbitrary supports.** In the leading residue-resolved LP one need only use odd primes dividing r and the degree 4 if 4 divides r. Indeed if e divides d then for every residue s
```
d−gcd(d,s) ≥ (d/e)(e−gcd(e,s)).
```
This follows from gcd(e m,s)≤m gcd(e,s). Every divisor d≥3 of r has one of the stated minimal divisors e. Its constraint is implied coefficient-by-coefficient by the degree-e constraint. The same implication holds for the logarithmic right-hand sides in the polylogarithmic box, since F_e≥F_d for large X. Thus larger degrees do not improve this collection of tame pair tests, even for non-isolated supports.

**2. Weighted isolated channels.** Write r=∏p^a_p. Allow at each marked site only remainders s divisible by every prime-power factor of r except possibly one p^a_p. That gives an isolated p-channel. Use e_p=p for p odd, and e₂=4 if 4 divides r; for r even but not divisible by 4 the 2-only remainders are invisible to the minimal tests. A residue in the p-channel is active only if e_p does not divide it. Let
```
w_(i,p) = min_active s allowed at site i (r+s)/(e_p−gcd(e_p,s)).
```
A missing active channel is recorded as missing, not assigned a finite w. If at least two sites miss a channel, then with bounded discarded cofactors that stratum is effectively empty for large starts: their two terms are bounded cofactors times e_p-th powers, and the [fixed-pair height fence](https://github.com/eliottcassidy2000/math/blob/c0af3e04ee7e4e7dde9e59ee5371e83f0e808b36/research/erdos-higher-full-effective-pointwise-remainder-fence.md) applies.

Otherwise its contribution to the sharp leading LP is
```
C_p = sum of the present weights,                       if exactly one site misses;
C_p = min(W_p/2, W_p − max_i w_(i,p)),                   if every site is present,
where W_p = Σ_i w_(i,p).
```
Thus the product of the named coefficients is ≫∏_p F_(e_p)(X)^C_p in the bounded-discard stratum. The sharpness is just for the LP; it does not assert integer starts attaining the budget.

## Why the weighted formula is exact

For the p-tests write y_i for the total normalized tame weight in that channel at site i. Producing y_i costs at least w_(i,p)y_i in coefficient log, and it is attained in the LP by using the cheapest active remainder alone. Tests between pairs read y_i+y_j≥1. If one site is missing, its y_i=0 forces all others ≥1. Otherwise let a be the smallest y_i. If a≥1/2, all halves are optimal in that region. If a≤1/2, only the smallest site can have value below 1/2, and all others must be ≥1−a. Along that segment the cost is affine in a, so it is minimized either at the all-halves vector or by setting a=0 and all others to 1. In the latter case omit the most expensive site's charge. This proves the expression. For the real pair inequalities replace 1 by log F_(e_p)−O(1) in each separate channel. Adding channels does not double-charge a factor; as before a coefficient above a sufficiently large polylogarithmic box already supplies the product lower bound.

With odd p and k≥3 the weights lie strictly between r/(p−1) and 2r/(p−1), so the all-halves optimum always wins for a full channel. Degree 4 has two different tame weights (three for odd remainders, two for 2 mod 4), and the weighted alternative can genuinely win.

## A 40-full example where equal splitting fails

Take three marked supports {5,8}, {5,8}, {30,8}. The degree-4 channel weights are 15,15,35. The degree-5 channel comes from 8 and has weight 12 at each site. Therefore
```
C₂=min(65/2,65−35)=30,  C₅=18,
∏ A_i ≫ F₄^30 F₅^18 = (log X)^48/(log log X)^372.
```
The minimizing formal degree-4 coordinates are (1,1,0): it is cheaper to let the two light sites pay both comparisons than split the burden equally. All degree-5 coordinates are halves. This differs from a missing channel: the costly third site is *allowed* and just unnecessary at the optimum.

The [residue-resolved packing](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/erdos-higher-full-residue-resolved-ramification-packing.md) supplies the per-channel budget; the [quartic tame discriminant weight](https://github.com/eliottcassidy2000/math/blob/a42e074ad3e0aef3ae036d5603ab33cab8b19f26/research/erdos-higher-full-exact-tame-pair-ramification-budget.md) distinguishes odd from twice-even channels; and the [two-ray maximum with marked weights](https://github.com/eliottcassidy2000/math/blob/283cc805e26a2f9531e2b45749a2e7f65af50c73/research/erdos-adjacent-maximizer-atom-conditioned-gaussian-split.md) is a separate example of totals that do not force an equal split. This finite packing optimization is not an all-start bound for the original powerful parts.
