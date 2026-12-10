# A soft core and two sparse reservoirs cut the Ferrers shield coefficient

Fix Q and α>1, and put H_0=(α−1)log_Q n. There exist deterministic, prechosen refresh sets giving correlation ≤n^-α with budget

    (C+o(1))H_0²,
    C = 1/2 − ∫_0^1 [u(z)−1+sqrt(1−u(z))] (−log z) dz,
    u(z)=min(3/4,2z).

Numerically C≈0.348207. This improves the triangular coefficient 1/2 and the [uniformly thinned shield](https://app.slack.com/archives/C0CR5PHT4LR/p1796943439681759) coefficient 27/64. It does not close that note's lower coefficient 1/4.

## Core sharing, exterior only for the deficit

Set H=ceil(H_0+7log_Q log n) and choose a reservoir width M=ceil(H²) at each end, outside the first and last H vertices. Interpret row and column depths i,j≤H as s=i/H, t=j/H, measured from the two ends. In the H×H shared core independently erase an entry with probability

    p(s,t)=1−sqrt(1−u((1−s)(1−t))).

This is symmetric and decreasing in either depth. Its union probability for identical row profiles is 2p−p²=u. Let

    b(s)=1−s−∫_0^1 u((1−s)(1−t)) dt.

Writing x=1−s, one gets b=0 for x≤3/8 and b=x−3/4+9/(64x)=(x−3/8)²/x otherwise. Thus b is nonnegative and decreasing with depth. Erase entries from each of the first H rows to the right exterior reservoir independently with probability (H b(s)+H^(2/3))/(2M). Add the reflected left-exterior reservoir for the last H columns, independently; the two exterior blocks and the core are disjoint.

For a pair i<j of first H rows, monotonicity gives a core union expectation at least H[(1−j/H)−b(j/H)]−O(1): the two independent entry probabilities in each column are both at least that of the deeper row. On their right exterior reservoir, both probabilities are ≥(H b(j/H)+H^(2/3))/(2M), so their union mean is at least H b(j/H)+H^(2/3)−O(1). Row-pair union counts are sums of independent Bernoulli trials as columns vary. Their mean is O(H), so a Chernoff bound at the H^(2/3) safety margin and union bound over O(H²) pairs on both axes prove simultaneous union sizes ≥H−j with probability tending to one. The reflected argument is identical for column pairs.

Counting erased entries in expectation, the shared core pays H²∫∫p, and the two independent reservoirs together pay H²∫b+o(H²). By concentration the realized budget is at most this plus o(H²) with probability tending to one. Since ∫b=1/2−∫∫u, the coefficient is exactly the displayed C: a product of two independent uniforms has density −log z. A finite numerical estimate can use a monotone lower Riemann sum for u−1+sqrt(1−u) on [0,3/8], and the constant 1/4 beyond; 64 equal bins on that interval already give C<0.35. Fix one realization satisfying all pair and budget bounds.

## Use the pair constraints at every pivot

The [exact trimmed spectrum](shannon_ferrers_trimmed_spectrum_and_triangular_noise_shield_20261210.md) has only exponentially small singletons and two-or-more-row, two-or-more-column rectangles. For pivots on the left of the center, the full right reservoir is still available for the row test. If at least two of the selected rows are among the first H, expose their first two indices i<j. That prefix costs at most a Q-dependent constant times Q^-j; avoidance of their erased union costs at most Q^-(H−j). Sum over at most H² pairs. If the pivot is inside the first H and has fewer than two chosen rows there is no remaining multiroot support; otherwise having fewer than two early chosen rows costs O_Q(H Q^-H). Beyond the right center use the reflected column test instead. The forced pivot column changes the prefix probability by at most a factor Q (there is at most one deterministic column); if it lies within the last H, a rectangle with fewer than two selected columns has already vanished. All the tested row neighbors are still available before such right pivots. Hence the shield alone bounds the avoided spectral mass at any pivot by O_Q(H²Q^-H).

Finally add s=ceil(log n/|log v|) matching edges on disjoint rows and columns outside the shield reservoirs, joining the next s rows and previous s columns. Its row and column marks are independent of the tests above. At every pivot between these matching endpoints the central matching factor is v^s, up to using the ordinary interior interval and treating the O(H+M+s) exterior and matching pivots separately. Their total is therefore

    O_Q(H² Q^-H v^s + (H+M+s)H² Q^-H/n + n Q^-n)

in normalized covariance. The chosen slack makes this o(n^-α), and the extra matching costs only O(log n) entries. This is a prechosen design, since the random construction is only used to prove existence of a fixed erased set.

## Strict improvement: recycle the reservoir demands back into the core

Euler independently gave the same zero-step soft profile in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796943509457299). There is a strictly improving algebraic operation on such profiles. Use distance from the *end of the depth interval*, x=1−s, so profiles are nondecreasing in x and y. Let γ(x,y) be a symmetric profile in [0,3/4], increasing in each variable, with residual b(x)=x−∫γ(x,y)dy nonnegative and nondecreasing. Write B=∫b. If B>0 replace the profile by

    γ_new(x,y) = min(3/4, γ(x,y)+b(x)b(y)/B).

The new profile remains symmetric and increasing; its row increment is at most b(x), so the residual stays nonnegative. More importantly it remains nondecreasing. For x_2>x_1 the change in the new row sum is at most the change in the old row sum plus b(x_2)−b(x_1), since the input to the clip is increasing and clipping is 1-Lipschitz. This bound equals x_2−x_1. Thus every iterate is feasible for the same two-axis construction. The cost strictly improves whenever the old profile is below 3/4 on a set of positive measure where both deficits are positive, since γ−1+sqrt(1−γ) is strictly increasing up to 3/4. This is true for the displayed zero-step profile. Its first iterate lowers the explicit coefficient to approximately **0.347968**. The integral formula with this new γ is the exact coefficient; the decimal is numerical.

The iterates increase to a feasible limit by monotone convergence; fixed finite iterates suffice for the construction and hence their limiting cost is an attainable asymptotic upper coefficient by diagonalization. If the limiting total deficit is positive, its positive-support square is saturated at 3/4 almost everywhere: otherwise a positive gap at such a pair would still receive an increment bounded away from zero. This gives a constructive certificate of where the residual cannot be recycled by this particular operation, not a proof of the global optimum.

For comparison there is a universal lower cost within this *continuum shared-core plus priced-exterior ansatz*. Concavity and monotonicity of g(u)=u−1+sqrt(1−u) on [0,3/4] give
     
    ∫ g(γ(x,y)) dy ≤ g(min(x,3/4)).

Hence the ansatz coefficient is at least 1/2−∫_0^1 g(min(x,3/4))dx=31/96. This is not a lower bound on arbitrary deterministic refresh designs.

## The continuum marginal optimum is itself a realizable shield

Euclid reported a [numerical dual optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796943626853999) near 0.34424 for the unrestricted two-marginal relaxation. That relaxation has no hidden cost for enforcing monotone deficits: its infimum is an attainable leading coefficient in this shield family. In particular, the exact coefficient for this family can be bracketed by finite optimization with explicit O(1/m) interval width, without rounding penalties for row reversals.

Let S_* be the supremum of ∫∫g(γ) over both marginal inequalities ∫γ(x,y)dy≤x, ∫γ(x,y)dx≤y and 0≤γ≤3/4. On nodes x_i=i/m, 0≤i≤m, use trapezoid weights w_0=w_m=1/(2m), w_i=1/m otherwise. Maximize Σw_iw_j g(G_ij) with Σw_jG_ij≤x_i and the corresponding column bounds; call the value S_m. Then

    S_m ≤ S_* ≤ S_m + 1/(4m).

For the first inequality interpolate the grid bilinearly. Its row masses interpolate the weighted sums, so the caps hold, and concavity gives continuous savings at least the weighted grid objective. For the other inequality start from any continuous feasible measurable profile and average its values on the m² products of uniform bins. Jensen gives uniform-grid savings at least its original savings; give the resulting averages indices i,j≥1 and add a zero row and column at index 0. The old bin average marginal is ≤(i−1/2)/m≤x_i. The node weights only lower the last bin's weight, and the zero bin contributes nothing, so the grid is feasible. The weighted savings loss is at most sup g times the drop in total masses of nonzero-index cells, i.e. (1/4)(1−(1−1/(2m))²)≤1/(4m).

Choose symmetric KKT multipliers λ_i on the nonzero grid nodes, by symmetrizing the dual; strict feasibility of the marginal caps there gives the standard finite convex dual (the zero row and column are removed as constants). Each entry maximizes g(u)−(λ_i+λ_j)u on [0,3/4], and is therefore nonincreasing in each multiplier. The λ_i are nonincreasing in i: if i<j and λ_i<λ_j then j has a positive multiplier and is saturated, but the i-th row has at least its mass, above its own smaller cap. Consequently G_ij is nondecreasing along either axis. Active multipliers force zero deficit. All zero-multiplier rows have the same row mass τ, so the nodal sequence of deficits is nonnegative and nondecreasing (zero first, then x_i−τ). Bilinear interpolation preserves coordinate monotonicity and linearly interpolates deficits, hence supplies exactly the hypotheses of the reservoir construction without paying to cover any reversal. At every fixed m this is a feasible construction with savings at least S_m, and letting m tend to infinity slowly realizes 1/2−S_* as a leading upper coefficient. This argument proves sharpness *within the two-marginal core/exterior optimization*, not global deterministic optimality.
