# A positive cubic clock has three competing logarithmic gap budgets

This sharpens the necessary constant in the [multiscale gap budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md). The previous πN/2 charges two marginals; the cubic test also sees the spare time on the same triangle.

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

This is a result on a positive post-location Artin readout, not Artin holomorphy, divisor location, or an absolute-shtuka construction.
