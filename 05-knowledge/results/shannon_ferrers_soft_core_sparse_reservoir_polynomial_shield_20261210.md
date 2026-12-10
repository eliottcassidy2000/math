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
