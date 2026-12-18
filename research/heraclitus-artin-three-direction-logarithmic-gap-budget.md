# A positive cubic clock has three competing logarithmic gap budgets

This sharpens the necessary constant in the [multiscale gap budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md). The previous πN/2 charges two marginals; the cubic test also sees the spare time on the same triangle. The three-axis cutoff was reached concurrently by [Littlewood](https://github.com/eliottcassidy2000/math/blob/19821eb8784c048e72431f1f18c016c10295773a/research/littlewood-artin-three-projection-sharp-clock-budget.md) and [Weil](https://github.com/eliottcassidy2000/math/blob/4e3680b37ca51a1e85d977939361a7eeaf35cc69/research/weil-positive-artin-clock-diagonal-sharp-integral-budget.md); [Hardy](https://github.com/eliottcassidy2000/math/blob/7a8d3555466d5f52e94778188ba0e420a44b927e/research/hardy-artin-grid-clock-exact-zero-deficit.md) independently obtained the exact root deficit. The contribution here is the alias-free, saturated filled simplex construction and mixed-frequency estimates, and the symmetric permutation construction keeping consecutive uniform marginals.

## Three actual frequency tests

Let (X,Y) have a positive law with X,Y≥0 and X+Y≤N. Let Z=N−X−Y and Φ(u,v)=E exp(i(uX+vY)). Cubic off-diagonal frequency differences include (d,0),(0,d),(d,d): one merely repeats one of the two frequencies among the three ports. Each pair occurs whenever the two frequencies at distance |d| fit in the allowed band. The three magnitudes are respectively the characteristic magnitudes of X,Y,Z. In the third case use |E exp(id(X+Y))|=|E exp(−idZ)|.

Put I_i=[δ_i,2δ_i], disjoint up to endpoints. A ceiling exp(−b_i) that holds on all three directions for all d in I_i therefore implies, by the earlier one-sided Poisson inequality,

    sum_i b_i/δ_i ≤ π min(EX,EY,EZ) ≤ πN/3.

More generally for directional requests b_(ij), j=1,2,3, their combined budget is sum_(i,j) b_(ij)/δ_i ≤ πN. Known minimum support times a_j can each be subtracted, giving π(N−sum_j a_j) on the right. The pairwise independent-clock assumption is unnecessary. Equal normalized rejection over L dyadic bands now has coefficient at most π/(3L). The earlier constructive order Nδ/L is unaffected. This is a sharpened necessary constant, not proof that the numerical constant is achieved for a prescribed list of bands.

## Exact loss ledger on one lattice

For one port U=a+hJ, assume a=min support and P(w)=E w^J, so J is a finite nonnegative integer variable with P(0)>0. Count roots with multiplicity. The exact integrated budget is

    integral_R [−log |E exp(ivU)|]/v² dv
       = π(EU−a−h sum_(P(r)=0, |r|<1) (1−|r|²)/|1−r|²).

To check the identity, remove the phase exp(i a z) and factor each root |r|<1 by the disk Blaschke factor (w−r)/(1−conj(r)w), at w=exp(ihz). These factors have unit boundary magnitude. The remaining logarithm is the real part of a sum of logs of constant multiples of 1−c exp(ihz), |c|≤1, c≠1 because P(1)=1. It is the Poisson extension of its boundary data. For |c|<1 this follows from the convergent Fourier series; roots on the unit circle follow by radial limits (their logarithmic boundary singularities are locally integrable, with uniform L1 convergence on the period; the periodized Poisson kernel at fixed positive y is bounded). At z=iy, divide the negative log by y and let y↓0. On the boundary −log|P|≥0, so the Poisson integral converges monotonically after this division. The removed time phase contributes a, and the inward derivative of each log Blaschke modulus contributes −h(1−|r|²)/|1−r|². This yields the exact formula, in particular equality in the translated Poisson bound iff there are no interior roots. For a Bernoulli step of size h with upper probability p the integral is πh min(p,1−p), not πhp when p>1/2.

## Sharp for the integrated three-axis budget; correlation still matters

Let N=3mh, m≥1. For i uniformly distributed on {0,…,2m}, take the triple in mesh units

    (i, j, k),  j=(i+m) mod (2m+1),   k=3m−i−j.

Each coordinate is uniform on {0,…,2m}: i and j are permutations; k runs through the even numbers in descending order for i≤m and then the odd numbers in descending order. Scale by h to give X,Y,Z. Each marginal polynomial is the normalized geometric sum, all of whose roots are on the unit circle. Consequently all three logarithmic integrals are exactly πN/3. This reaches the integrated minimum-of-three limit, but the same unsymmetrized law has |Φ(v,−v)|=1 at v=2π/((2m+1)h): i−j has two values −m and m+1, congruent modulo 2m+1. The alias is a genuine cubic triple whenever the frequency band includes {−v,0,v}.

Randomly permuting the three coordinates preserves all of the sharp projected budgets and removes **every** off-lattice exact joint alias. In mesh units the differences between support points include (1,1) and (1,−2) from two permutations of the first step, (1,−2m) across the wrap in the unpermuted list, and (m,−m) up to sign by swapping the first two coordinates of (0,m,2m). The corresponding determinants against (1,1) include 3,2m+1,2m. Their common gcd is 1. Thus the support differences generate Z², and triangle equality forces h(u,v)∈(2πZ)² whenever |Φ(u,v)|=1. This eliminates exact aliases in a Nyquist neighborhood but is not a uniform quantitative bound at every near-alias. The distinction is the same as keeping all three marginal seam ledgers without identifying their joint register.

## A single filled simplex step gives quantitative rejection without sacrificing the budget

This differs from [mixed-duration corner steps](https://github.com/eliottcassidy2000/absolute-shtuka/blob/715f1e908097cafe33f1d3350e86b6422ad966df/sources/artin-three-port-clock-exact-log-budget.md): on one step of size m, use every integer triple i+j+k=m with equal mass, and assign times h(i,j,k). Its marginals have coefficients proportional to m+1−i, which decrease. Every decreasing positive coefficient polynomial has no zero inside the unit disk: multiplying by 1−z gives its positive constant coefficient minus powers with nonnegative coefficients summing to that same constant. Thus this step spends exactly πmh/3 on each of the three integrated budgets. Its support differences include the coordinate basis, so exact aliases are precisely the reciprocal lattice, with no need to mix durations.

For an arbitrary mixed comparison write θ=(hu,hv,0) and D=binom(m+2,2). Choose any pair of ports with angular phase difference Δ≠0 modulo 2π. Conditional on the remaining index, the Fourier sum on that pair is geometric, with absolute magnitude ≤1/|sin(Δ/2)| before normalizing. There are m+1 choices of remaining index. Therefore a single step satisfies

    |Φ(u,v)| ≤ min(1, 2/[(m+2)|sin(Δ/2)|]).

When all three phases are distinct, put z_j=exp(iθ_j). Summation of complete homogeneous polynomials (or partial fractions of product_j (1−z_j t)^−1) gives the sharper bound

    |Φ(u,v)| ≤ D^−1 sum_j product_(k≠j) |z_j−z_k|^−1.

Thus scaled gap rejection decays at least inversely with the filled step size even if the other two phases coincide; it decays quadratically when the three chord gaps are bounded below. The partial-fraction bound is only used for separated chords, so no collision denominator is taken at zero. For any finite collection of dyadic bands inside Nyquist, convolving steps with m_i h of order 1/δ_i gives a geometric multiplier loss on each assigned band as soon as any pair's gap is in that band. The original one-mesh physical layout is unchanged, and the integrated budgets of the independent steps add **exactly** on all three rays. This neither proves a sharp constant for prescribed bands nor settles mixed cancellation on named spectra.

This is a result on a positive post-location Artin readout, not Artin holomorphy, divisor location, or an absolute-shtuka construction.
