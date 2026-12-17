# The twin-prime triangle deficit: one missing gap, two sufficient scales

**Scope.** An unconditional obstruction in a CRT-sieved model, and an exact reduction for actual primes. Neither proves the needed estimates on primes.

The [unlabelled optimal tournament tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) has triangle deficit Δ=|A−B|(|A−B|+1)/2 at order N=2(A+B)+3. A counts positive starts of prime pairs at distance 2; B is the floored Hardy–Littlewood reference with constant σ=2∏_{p>2}(1−1/(p−1)²). Thus Δ=o(N²) is exactly A/B→1. The tournament part is finished; it supplies no estimate for A. The [twin-sandwich tetrahedron](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) identifies the live mod-3 center, and the [marked wheel/Rule-90 comparison](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/research/weil_twin_sandwich_prime_wheel_coherent_pascal_intertwiner_20261214.md) warns against swapping candidate-center and actual-prime indices. Use precisely that mod-3 cut to isolate the missing arithmetic.

## 1. Delete gap two and even all the other fixed tuple laws cannot recover it

For each real λ≥0 there exists a set S of positive integers with the following properties:
* For each fixed prime p, all sufficiently large members avoid 0 mod p.
* All singleton prime-number-theorem asymptotics in fixed residue classes hold for S.
* For each finite set H of distinct integer shifts containing no pair at distance 2, S obeys the full fixed-pattern Hardy–Littlewood leading term, also in every fixed residue class of the start.
* The gap-two count has leading constant λσ instead of σ; λ=0 can forbid all pairs at distance 2, not just give a zero leading constant.

More generally, for an admissible fixed H multiply its usual leading constant by λ^t, where t=#{h∈H:h+2∈H}. For a zero local constant the conclusion is o(X/log^|H| X) (in fact at most finitely many starts in the model). For λ=0 use 0⁰=1. Consequently the *same* tournament construction on these sets has limit
```
Δ/N² → (λ−1)² / [8(λ+1)²].
```
For instance λ=0 has limit 1/8 despite passing all tests in the first three bullets. This does not say what follows from the other tuple laws *plus the full arithmetic definition of primes*, or from GRH on actual primes.

**Construction.** Divide the integers into disjoint independent blocks. Each live mod-6 pair (6m−1,6m+1) is a single two-site block; all other integers are always off. In a dyadic band [2^j,2^(j+1)) use W_j=∏_{p≤z_j}p with z_j=max(3,⌊log(j+2)⌋), and let v_j=W_j/φ(W_j). Assign a block its band by its lower endpoint. Each site n has marginal r_n=v_j/log n if gcd(n,W_j)=1, otherwise zero. For large j prescribe both cells on with probability λ r_-r_+. The four probabilities are 1−r_-−r_++λr_-r_+, r_-−λr_-r_+, r_+−λr_-r_+, and λr_-r_+. They are valid eventually as v_j≤z_j by the product over all integers from 2 through z_j. Set early blocks all off. No gap-two pair of live sites spans distinct blocks, because two positive integers coprime to 6 at distance 2 must be in the very same pair.

**Expectation.** Away from O_H(1) sites at each dyadic seam, all selected blocks are in the same band. If all shifts survive, independence gives λ^t times the product of their marginals; otherwise the contribution vanishes. For starts x≡a mod q the exact mean over periods of length lcm(W_j,q), after removing the log factors, is λ^t times
```
(1/q) ∏_{p|q} (1−1/p)^(−k) · 1_{a+h ≠ 0 mod p for all h∈H, p|q}
      · ∏_{p≤z_j, p∤q} (1−ν_p(H)/p)(1−1/p)^(−k).
```
Here k=|H|, ν_p counts the distinct shifts, and q is fixed so eventually each p|q lies in the wheel. This follows by CRT, and converges to the usual progression constant: outside primes dividing some nonzero shift difference the factors are 1+O_k(p⁻²). Replacing log(x+h) by log x has relative O_H(1/(x log x)). A complete-period count and partial summation bound the incomplete-period discrepancy on each entire or partial band by O_{H,q,λ}(lcm(W_j,q) v_j^k), since the remaining weight is positive decreasing and bounded. As W_j≤z_j! = exp(o(j)), these errors over all bands through X are X^o(1). Seam errors are O_H(log X). It follows that the expectation is the claimed constant times ∫₂ˣ dt/(log t)^k plus o(X/log^k X). The progression formula for a singleton is exactly the usual prime main term.

**One simultaneous deterministic witness exists.** Starting positions have a dependency graph of degree at most 3k²: two indicators can only be dependent if a site in one pattern equals a site or the partner of a site in the other, which requires their start difference to lie in (H−H)+{−2,0,2}. Thus variance of a count through X is O_H(X), uniformly in X for each fixed H,q,a. At X=m², Chebyshev shows summable failure probabilities for deviation greater than X/log^(k+1) X. Between squares the count changes by at most 2m+1, negligible. Borel–Cantelli and a countable intersection give a single witness satisfying every assertion. This is an existence proof, not an assumption of independence for actual primes. All-wheel local admissibility, single-site equidistribution and every observable that never co-reads the marked pair leave its one coupling parameter free. This is the conditional-rank analogue of the archive's marked vs unmarked register, now exact at the level of infinite asymptotics.

For a finite replay, take W in {6,30,210,2310}, 11 patterns H including {0,2,6,8} and the inadmissible {0,2,4}, λ∈{0,1,2,3}, and eligible marginal r=3/64. Enumerate x mod W, multiply singleton numerators 3 and pair numerators λ·3² (denominator 64^k), using zero for a forbidden cell. The sum in all 176 cases equals 3^k λ^t ∏_{p|W}(p−ν_p). This verifies the local identity, separately from the limiting argument.

## 2. Positive transfer: two log bands suffice on actual primes; one does not

Set b_n=Λ(n)Λ(n+2) and L_c(X)=∑_{X<n≤cX} b_n/n. The triangle-deficit bound is equivalent to just
```
L_2(X) → σ log 2     and     L_3(X) → σ log 3
```
as X→∞ over real endpoints. More generally any two constants >1 with irrational log ratio suffice. In the forward direction the weighted Hardy–Littlewood sum ∑_{n≤X} b_n=σX+o(X) gives the logarithmic limits by partial summation. This weighted statement is equivalent to the original count: numbers involving a proper prime power contribute O(√X log³X), and weights log p log(p+2) can be inserted or removed by partial summation.

For the reverse implication extend L_c to oriented intervals when 0<c<1. The identities L_{cd}(X)=L_c(X)+L_d(cX) and L_{1/c}(X)=−L_c(X/c) give the matching limits on the multiplicative group generated by 2 and 3. This group is dense because 2^m=3^n is impossible for nonzero integers m,n. Positivity squeezes L_c(X) between limits at nearby group elements, giving σ log c for every c>1. On compact [ε,1], the rescaled measures ∑ b_n/n · δ_{n/X} thus converge to σ dt/t: test interval indicators and approximate continuous functions by step functions. Integrating t on [ε,1] gives the limiting rescaled weighted count there as σ(1−ε). For the near-zero tail, L_2(Y) stays bounded as Y→∞. Dyadically splitting (0,εX] shows ∑_{n≤εX} b_n≪εX+O(1): each block contributes at most its upper endpoint times the bound on its log mass; finitely many small endpoints contribute O(1). Now let ε→0.

**Why a second scale is real information.** For any single chosen c write ω=2π/log c. A nonnegative continuous density σ(1+η cos(ω log t)), 0<η<1, gives *exactly* σ log c on every c-band after division by t. Its ordinary cumulative count divided by X has the nonvanishing oscillation ση Re(X^(iω)/(1+iω)). The same counterexample is discrete: let b_n be the integral of this density over [n−1,n] for n≥2. Changing 1/t to 1/n, and rounding the band boundaries, adds O(1/X). Two incommensurate bands kill these scale-periodic aliases; two commensurate bands need not. This is a precise pair of equivalent targets, not an assertion that either prime estimate follows from a theorem on GRH, from ordinary Elliott–Halberstam, or from Tao's [logarithmically averaged Chowla theorem](https://arxiv.org/abs/1509.05422) about Liouville. See [Polymath8's discussion of the sieve parity barrier](https://arxiv.org/abs/1407.4897) for a different, analytic obstruction.

**Next proof target.** Establish uniform asymptotics on the two moving logarithmic bands for the single centered channel (6m−1,6m+1). The synthetic obstruction says what must be sensitive to the simultaneous occupancy, and the log-periodic obstruction says what a single-scale averaging argument cannot recover by positivity alone. Neither addresses prime-index lags in Gilbreath.
