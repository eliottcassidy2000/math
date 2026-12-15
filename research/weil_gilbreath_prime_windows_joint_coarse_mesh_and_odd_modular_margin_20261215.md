# Actual prime windows with a coarse threshold mesh and an odd-modulus margin

**Unconditional at fixed depth.** Fix D≥0 and 0<β<1, and write L=log X, T=L^β. Put a=(1−β)/(4D+7) and H=floor(c_D L^a), with the small constant in the [coarse mesh theorem](https://github.com/eliottcassidy2000/math/blob/df03f21e4ead5e7c744957e0863e4c4222af4a01/research/gilbreath_prime_window_coarse_mesh_near_collision_sieve.md). Choose a fixed α with
```
β + (D+2)a < α < 1.
```
For any odd prime q in [L^α,2L^α], a positive proportion of starting primes in [X,2X] have a consecutive window of H gaps where:

1. The dyadic-labeled named distance sweep has full rank on one mesh of spacing T.
2. Every entry of every normalized half-gap row through depth D has real distance greater than 4T from qZ.

Both persist with a positive margin after simultaneous perturbations of the marked prime positions by T/2^(D+3). With δ=α−β−(D+2)a>0, one can also take a single positive proportion of starts, each of whose windows has property 2 for **all but an O(L^(−δ/2)) fraction** of the primes in that band. This latter conclusion chooses the good moduli after looking at the window; it does not assert that an entire band is simultaneously avoided. Example: D=0 and β=1/2 allow H of order L^(1/14) and α=3/4, with δ=3/28.

## Modular slab average

Keep an anchor offset 0 and r distinct other offsets in [0,Y], with Y comparable to H L. Let A be one of a fixed finite family of nonzero integral linear forms in the offsets, and restrict to dist(A(h),qZ)≤8T. Let d=h_i−h_j be a nonzero labeled pair difference. For any fixed M and sufficiently large q, the weighted slab sum is
```
Σ_eligible (|d|/φ(|d|))^M  ≪_(A,M,r)  (T+1) Y^r/q.
```
If d and A are independent, choose two pivot coordinates for these two equations. A nonzero minor on those coordinates is bounded independently of X, so it is invertible modulo the prime q. For each fixed nonzero d and each of O(T+1) allowed residues of A, fix the other r−2 coordinates. Then both pivot coordinates are determined modulo q; together with the exact equation d, there are O(Y/q+1) solutions in the two coordinates (choose one free integer along the fixed-d line). Summing over d uses the bounded mean of (n/φ(n))^M, giving O((T+1)Y^(r−1)(Y/q+1)). Here Y≥q.

If d and A are proportional, the condition allows O_A(T+1) residue classes for d mod q. Each fixed d leaves O(Y^(r−1)) possible tuples. For any residue a modulo q,
```
Σ_(1≤n≤Y, n≡a mod q) (n/φ(n))^M  ≪_M  Y/q + (log(2Y))^C_M .
```
For a=0, peel off q and use the bounded mean over n/q. Otherwise expand the positive weight as a sum over squarefree divisors l of n with multiplicative coefficients c_M(l), with c_M(p)=(1−1/p)^(−M)−1=O_M(1/p). Only l coprime to q contribute. The residue count is at most Y/(lq)+1. The first sum converges after dividing by l, and the second is at most ∏_(p≤Y)(1+c_M(p))≪(log(2Y))^C_M. This also handles the r=1 stencil. The logarithmic error is absorbed by Y/q uniformly in the claimed power range α<1. Negative d are identical after reflection. Hölder over the fixed set of pair differences bounds the singular-series sum on the same modular slab by the same order, without a pointwise loglog loss.

## From slab witnesses to consecutive windows

The [fixed-size Selberg tuple bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) upper bounds prime witnesses with these offsets by the slab sum times O(X/L^(r+1)+1). A single depth-d folded entry, doubled to use whole prime gaps, is a signed nonzero linear form on at most d+2 prime coordinates; the endpoints have coefficients of absolute value one. Once the block start is added as anchor, there are at most r=d+2 further offsets. At fixed D there are finitely many coefficient words even though the window positions vary. All witnessing stencils are included among these offset tuples, so there is no extra factor for choosing their labels within the window. Offsetting by the anchor is valid because the coefficients of a gap functional sum to zero.

Relative to the number of starting primes, the union bound for violating the odd-modulus restriction in any row through D is O_D((T+1)H^(D+2)/q)+o(L^(−δ))=O_D(L^(−δ)), uniformly for the indicated modulus band. More explicitly, the +1 total is only polylogarithmic in X and so is absorbed. Apply this to the positive-proportion cohort with short span Y and coarse mesh supplied by the previous theorem. For a fixed q the loss tends to zero. For the simultaneous statement, average the bound over band primes and then apply Markov to the fraction of bad moduli at a start; the discarded fraction is O(L^(−δ/2)). No identification of the true chamber distribution is needed.

Avoiding qZ by 8T for the doubled entry suffices for avoiding qZ by 4T for the half-gap entry (since 2qZ⊂qZ). An initial half-gap moves by at most the allowed position perturbation, and d folds amplify the sup-norm error by at most 2^d, so the surviving margin is still greater than 3T. The predecessor theorem supplies rank stability for the very same perturbations.

## Boundaries and archive connections

The [fixed-depth large-divisor sieve](./weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md) attacks divisibility counts, whereas here a prescribed modular neighborhood is excluded throughout a finite growing-width window and combined with the named threshold mesh. The result does **not** rule out runs at fixed small q, every growing modulus simultaneously, growing depths, or a first failure at the prime-2 wall. The [same-class actual panels](https://github.com/eliottcassidy2000/math/blob/cb446a6c2b0fadf374d33a46dab4c94efd113b01/research/gilbreath_partitioned_sieve_fixed_prime_power_phase_extension_20261215.md) deliberately produce the opposite behavior at fixed moduli; there is no conflict in quantifiers. The [dyadic four-way prime witness](https://github.com/eliottcassidy2000/math/blob/efa40bc9deeca52ced872655be18aecec741b96d/research/weil_gilbreath_actual_seven_fold_four_way_threshold_collision_20261215.md) is a structural collision and is not removed by the near-equality sieve; the labeled channels are still needed.
