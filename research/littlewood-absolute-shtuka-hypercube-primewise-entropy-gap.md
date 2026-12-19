# Hypercube directions make the primewise height gap linear in scale

The [four-coordinate optimized-entropy counterexample](./absolute-shtuka-source-height-primewise-layers-break-entropy-cap.md) extends to any number k≥2 of selected primes, with an arbitrarily large additive excess over the *optimized* entropy budget and an asymptotic multiplicative factor k in achievable growth rates. The underlying graph changes from a round-robin board to a cube, which keeps the archimedean coordinate size at a single-prime scale. This is an obstruction to independently gluing ordinary lattice layers by their rank masses, not a claim about the original height axiom.

## A cube at one archimedean scale

Choose fixed distinct primes p_0,…,p_(k−1)>2^k, let P be their product, and let T increase. Put e_j=ceil(T/log p_j). Pick positive t_j≤P by CRT so that t_j≡1 mod p_j and
```
p_j^e_j t_j ≡ 2^j (mod p_i),   i≠j.
```
The latter congruences are legal because p_j is invertible modulo p_i. Set A_j=p_j^e_j t_j. Index the n=2^k coordinates by bit strings ε and set x_ε=Σ_j ε_j A_j. Use the marked matrix [I | u | x], with u the all-ones column. A layer omits two coordinate axes ε,η and retains the ordered extra columns u,x. Its determinant magnitude is |x_ε−x_η|.

Modulo p_j, the x_ε retain the ordinary binary sum of all coordinates *except* digit j. There is no wrap, since p_j>2^k. Thus the only pairs with positive p_j valuation are the edges in direction j, and on those edges the difference is exactly ±A_j, of valuation e_j. All x_ε are distinct: a pair that differs at two or more digits is distinguished modulo every selected prime, and a pair with one differing digit has nonzero difference ±A_j. Also
```
max x_ε ≤ k · p_max · P · exp(T).
```
In contrast, using CRT to assign all vertices separately modulo the deep powers might have incurred an archimedean scale exp(kT). The cube sums the directional increments instead of multiplying the deep moduli.

## All primes can spend at most one share together

The shared column masses are 1−2/n on every identity column and 1 on each extra column. For every j a uniformly random edge in direction j gives exactly these masses and realizes the full e_j. Since the k direction matchings are edge-disjoint, all shared laws satisfy Σ_j E[v_(p_j)]/e_j≤1. Conversely the region is this simplex: mix the k directions and for unused mass use the perfect matching that flips all k digits. Thus the independently computed selected-prime price is at least kT and the maximum common price on just those primes is max_j e_j log p_j = T+O_k(1).

The **entire optimized entropy budget**, not just the common selected-prime price, is at most
```
log(max x_ε) + n log 3 ≤ T + log(k p_max P) + n log 3.
```
Indeed each row has a possible identity entry, one u entry, and at most one x entry, so its entropy is at most log 3. Only x has a nonzero log-entry charge and its total transport mass is exactly 1. This holds for every supported transport with the prescribed masses, including the optimum. The budget is also at least T since the shared law from any one direction uses basis determinants A_j with log A_j≥T and the [ordinary matching entropy inequality](./absolute-shtuka-source-height-transport-determinant-entropy.md) applies. Therefore the independent price grows as kT+O_k(1), the optimized budget grows as T+O_k(1), and their difference grows as (k−1)T+O_k(1).

This is an exact Cartesian-product counterpart to the [one-factorization valuation simplex](./littlewood-absolute-shtuka-fractional-height-prime-simplex-one-factorization.md). Here a direction depends on a single bit, so the residue classes from *all the other bits* hide exactly that direction, rather than hiding an arbitrary scheduling round.
