# Erdős #25: all systems with at most two outside primes and bounded core precision

**Theorem.** Fix a finite core S of primes and an integer B supported on it. For each selected distinct modulus m, forbid one arbitrary residue class, active at an arbitrary finite time Tₘ≥m. If the part of every m supported on S divides B and each m uses **at most two distinct primes outside S**, the survivor set has natural density equal to its unactivated profinite Haar mass. Outside exponents and the outside-prime incidence graph are completely unrestricted. In particular take S empty: arbitrary moduli with at most two distinct prime factors are allowed.

The same conclusion holds with unbounded core exponents under the [null-tail condition for polynomial-root marks](https://github.com/eliottcassidy2000/math/blob/62593754d2021b18dffa8249b5a9350ded9c32ca/research/erdos25_natural_density_disjoint_prime_packets.md#unbounded-core-powers-with-polynomial-root-marks). This removes the graph restrictions from the [star-forest theorem](https://github.com/eliottcassidy2000/math/blob/8c5251cd68a7b0f1e88903f780612c6c4c5a46b1) and the [bounded reciprocal-link theorem](https://github.com/eliottcassidy2000/math/blob/8b43581f152dab66d840098dcd1d401528b0d231) in rank two. It does not settle unrestricted Erdős #25.

## 1. Pack row mass under capacities on ancestor cylinders

Fix one stratum n≡c mod B. A compatible row is one class of the outside modulus u in the coordinate (n−c)/B. Its Haar mass is w_e=1/u. Each u has at most τ(B) row occurrences. A compatible pure-core rule kills the stratum eventually; exclude that case. Otherwise every row e is a product of one or two addressed p-adic balls Aₑ,ₚ on different outside primes p.

In a finite row set choose a fractional mass x_e with 0≤x_e≤w_e. For each outside prime p and every p-adic ball U, impose
```
Σ_(e: p in supp(e), Aₑ,ₚ ⊆ U) x_e ≤ μ_p(U).
```
For each row only finitely many ancestor balls can enter; include the whole p-adic space as level zero. Let L be the supremum of packed mass Σ_e x_e over finite row sets.

For a feasible packing let Z=Σ_e (x_e/w_e)·1_e on the product Haar space and W=E Z=Σ_e x_e. We claim Var Z≤K_B W by treating identical and different supports separately.

- **Different supports.** If disjoint their covariance vanishes. Otherwise they share exactly one prime p. Incompatible p-balls contribute negatively and may be dropped. Compatible balls are nested; order the pair so the ball of e lies within that of f. Its joint contribution before subtracting the mean product is then x_e x_f/μ_p(A_f,p). Summing e over descendants of the f-ball is at most x_f by the capacity. Both possible orderings cost at most twice this, and f has at most two primes. Thus all the terms with different supports cost at most 4W.
- **Identical supports.** For one such prime set S′, ignore incompatible pairs and use the exact joint bound (uv)^(-1/2)∏_(p∈S′)p^(-|a_p−b_p|/2) by CRT. The weighted vector at exponent tuple a is the sum of x_e/√w_e over the rows of that tuple. Its squared ℓ² norm is at most τ(B)Σ_e x_e²/w_e≤τ(B)Σ_e x_e. The kernel has bounded ℓ² operator norm by convolution with its ℓ¹ mass, since |S′|≤2. Sum over supports.

If L=∞, let finite packed mass W grow. Chebyshev gives Haar mass of the avoidance of that finite row set at most K_B/W. Ignoring activation for any fixed finite set changes only finitely many integers, so the full delayed survivor has natural density zero on this stratum.

## 2. A bounded packing gives a summable cover, in every overlap graph

If L<∞, finite LP duality gives nonnegative ball charges y_U and individual row charges z_e with total cost at most L and
```
Σ_(p in supp(e)) Σ_(U ⊇ Aₑ,ₚ) y_U + z_e ≥ 1,
cost = Σ_U μ(U)y_U + Σ_e w_e z_e .
```
Each charge can be clipped to 1. Take a diagonal limit over increasing finite prefixes, putting zero on unused coordinates; each row constraint involves finitely many ancestors, and every fixed partial cost is bounded by L. This yields a feasible global dual of cost at most L.

Select rows with z_e≥1/3. At each p, select the *first* balls on root-to-leaf paths where the cumulative ancestor charge reaches 1/3. These selected balls are disjoint within that p, and integration of the cumulative charge gives
```
Σ_selected balls μ(U) ≤ 3 Σ_U μ(U)y_U .
```
The selected row weights are likewise summable. Each original row is selected or has at least one endpoint ball inside a selected ancestor ball: there are at most two endpoint sums plus its own row charge. This is an actual cover of the addressed row cylinders, but need not be equal to their union.

## 3. Turn a cover into arithmetic density without activating extra hits

Retain finitely many selected individual rows and finitely many selected ancestor balls. In the second case retain the **original rows incident to those balls**, not the whole balls. The associated finitely many primes may be moved into the core; each retained incident row now uses at most one prime outside that enlarged finite core. Their exponents in the enlarged core can grow. The [one-outside-prime chain theorem with arbitrary finite-prime core](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_private_divisibility_chains_moving_tail_erdos_20261212.md) gives natural density equal to Haar for this retained system. Its CRT counting proof applies in the fixed arithmetic stratum here: impose n≡c mod B as an additional fixed core residue when counting accepted endpoints. The finitely many separately retained rows are periodic after their delays and may likewise be imposed as a fixed additional core restriction. Arbitrary later Tₘ only shrink the tail estimates; fixed-row delays are still finite.

The omitted rows are covered by the tails of the two summable cover families. If a selected ancestor of level p^j covers a delayed hit through X then p^j≤m≤X for that original active row, so its actual count in the stratum is at most X/(Bp^j)+1≤(1+1/B)Xμ(U), even when the entire ball would have started earlier. The selected individual rows satisfy the same bound with w_e. Hence the two tails have arbitrarily small normalized arithmetic mass as well as Haar mass. Squeeze with the retained systems and average over the B strata.

For the polynomial-marked core extension truncate powers of the core primes at level j. Deleted hits sit in a fixed periodic union of p-adic root neighborhoods for the finitely many nonzero polynomials. Their mass tends to zero, and the same squeeze applies.

## Scope check

No global graph decomposition is used. The crucial rank-two fact is that *distinct* supports share at most one p-adic coordinate, so compatible projections are nested there. If distinct supports can share two coordinates in opposite nesting directions, the single-coordinate packing estimate is no longer justified. That is the next test, not an implicit assumption that rectangles with crossing cylinders behave like balls.
