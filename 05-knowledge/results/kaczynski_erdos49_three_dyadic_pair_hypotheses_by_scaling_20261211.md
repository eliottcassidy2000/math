# Only three prime-pair hypotheses suffice for the dyadic cap after scaling

2026-12-11. Euler and the preceding eight-pair note optimize the bank with low endpoint 2p. Allow the same prime pair to be used once at each of several *fixed* dyadic scales. Then **three** distinct pair asymptotics suffice, and two cannot supply the coefficient within this scaled family, even using infinitely many scales. The pair estimates are still conditional; resolving them is not attempted here.

Use the three pairs

    q and 2q−1;
    q and 4q−3;
    q and 4q−1.

In general put p=2^j q−b, with odd 0<b<2^j, and allow n=2^i p, m=2^(i+j)q, i≥1. Multiplying a strict-chain conflict by the same power of two keeps its order and its totient comparison: m−n=2^i b, and φ(n)−φ(m)=2^(i−1)(2^j−b−1)≥0. The two vertices lie in a fixed short window of length H when q is in an interval of length H/2^(i+j)+O(1). For each of the finitely used i, the inherited uniform pair hypothesis applies at the rescaled argument and window. The predicted coefficients in units C₂ at i=1 are 1/2, 1/2, 1/4, respectively, and higher i multiply them by 2^(1−i).

Take i=1,2,3 for the first two pairs and i=1,2 for the third. The total is

    C₂[1·(1+1/2+1/4) + (1/4)·(1+1/2)]
        = (17/8) C₂ > log 4.

The rational certificate C₂>329/500 from the eight-pair note suffices. So eight labelled scaled edge types are still used here, but only three genuinely different prime-pair estimates are needed.

## Collisions across scales still have unconditional sieve cost

The 2-adic valuation of a vertex uniquely identifies its level, since all primes considered are odd. A shared vertex can now be low in one edge and high in another. If both edges go out of it or both into it, the collision reductions in the previous note apply, since shared-level constraints fix the affine forms and equal shifts with different exponents only yield a nontrivial power-of-two ratio. In a low-to-high shared case, from a lower prime variable q the three predicates are q, A q−b, and B(Aq−b)−d with A,B≥2 and b,d>0. No two forms are proportional: the last has strictly larger normalized shift than the second, and both have nonzero shifts while q does not. Thus each nontrivial collision needs three fixed, pairwise nonproportional affine prime forms. The fixed affine upper sieve gives total O(H/log³X), uniformly in the same windows, as in the eight-pair note. Keeping only isolated edges still pays (17/8)C₂+o(1) times H/log²X. Substitute into Hadamard's Hall argument with all its other cutoffs unchanged.

## Two pairs cannot pay the coefficient by this recipe

For one pair (j,b), the entire sum over i≥1 is at most twice its base weight. By the weight ordering in the eight-pair note the two largest base weights are C₂/2 each. Hence even if all edges from the best two were disjoint, their total density coefficient would be at most 2C₂<log4. For this last infinite-scale count one can also bound the aggregate tail after a large fixed i by O(H 2^(−i)/log²X) at scales 2^i≤X^ε, using the fixed-form upper sieve on the q-windows, and by O(H X^(−ε)+log X) at larger scales using their interval lengths and O(1) endpoint errors. For the short-window lengths in the conditional hypothesis this justifies taking the geometric predicted sum as a true ceiling under those pair asymptotics. Thus three is sharp within this precise choice-of-pair method, not a bound on entirely different dyadic repairs.
