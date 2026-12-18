# An explicit full-dimensional no-finite-slope set for the totient law

This advances the [finite prime-core test](https://github.com/eliottcassidy2000/math/blob/1f633ca2fdaabf6a29a1c503b2d863ac19696904/research/erdos50-totient-tangent-test-and-gilbreath-dyadic-model.md) for [Erdős problem 50](https://conjectures.io/problems/erdos50-erdos-50). It does **not** rule out finite positive derivatives at all other points. The [Tenenbaum–Toulmonde paper](https://projecteuclid.org/journals/functiones-et-approximatio-commentarii-mathematici/volume-35/issue-none/Sur-le-comportement-local-de-la-r%C3%A8partitionde-lindicatrice-dEuler/10.7169/facm/1229442631.pdf) records much stronger local asymptotics at finite totient ratios. Here the centers are genuine **infinite** sparse prime sums, with a dimension computation for the set of centers.

Let μ be the law of X=Σ_p B_p log(p/(p−1)), with independent Pr(B_p=1)=1/p. For every A>2 and every nonempty open interval in (0,∞), there is a compact set C_A in that interval such that:

1. dim_H C_A=1/(A−1);
2. at every x∈C_A, the upper symmetric density limsup_(r→0) μ([x−r,x+r])/(2r) is infinite.

Taking a sequence A↓2 gives a set of full Hausdorff dimension in every open interval, on which a finite derivative is impossible. The smooth change x↦e^−x transfers this to every open subinterval of (0,1) for the totient-ratio CDF. Hausdorff dimension one is compatible with Lebesgue measure zero; this conclusion does not settle the conjecture.

## Positive-mass prime cores

Fix a finite prime selection S0 and take P_i=P_1^(A^(i−1)), with P_1 sufficiently large. The centers are

    x = Σ_(p∈S0) log(p/(p−1)) + Σ_(i≥1) log(p_i/(p_i−1)),
    p_i prime in [P_i,2P_i].

Finite core centers are dense on the positive axis because log(p/(p−1)) tends to zero and its sum over primes diverges. For example, beyond any fixed initial prime range take consecutive terms until the running sum first crosses a target; the overshoot is bounded by the first available term. Choose the core inside the desired interval, then take P_1 large enough to keep the entire Cantor tail inside it.

Truncate the displayed series at level j and call the core center x_j. The deterministic tail x−x_j is at most 3/P_(j+1) for sufficiently large P_1. Set r_j=4/P_(j+1) and Y_j=ceil(4/r_j). In the independent prime model, prescribe the selected primes through level j and exclude every other prime up to Y_j. This event has weight

    ∏_(p≤Y_j)(1−1/p) / ∏_(p∈S0∪{p_1,…,p_j})(p−1).

The remaining random tail has mean ≤2/Y_j≤r_j/2 and is independent. With conditional probability at least 1/2 its sum is at most r_j. All such outcomes are within r_j of x. Mertens' product and the geometric progression of the log P_i give

    μ([x−r_j,x+r_j]) ≥ P_j^(−A/(A−1)+o(1))

uniformly across the choices. The same window divided by r_j therefore grows as at least P_j^(A−A/(A−1)+o(1)), which tends to infinity for A>2.

## Exact dimension of the center set

Let N_j be the number of level-j prefixes. The prime number theorem gives

    log N_j = (A/(A−1)+o(1)) log P_j.

The diameter of each prefix cylinder is O(1/P_(j+1)), giving the upper bound on dimension. For the lower bound assign uniform independent prime choices in each block. Distinct children at level i have separation ≫P_i^−2 from the derivative of log(p/(p−1)) as a function of p; all later choices can shift them by only O(P_(i+1)^−1)=o(P_i^−2). In particular every pair of different level-j cylinders has separation ≫P_j^−2, by applying the bound at their first different level. A ball of radius r between P_(j+1)^−1 and P_j^−1 thus meets at most O(1+rP_j²) level-j cylinders, each of mass 1/N_j. For any s<1/(A−1), this is O(r^s) throughout the range: if r≤P_j^−2 use 1/N_j and the lower endpoint r≥P_j^−A; otherwise use rP_j²/N_j, and maximize its ratio to r^s at r=P_j^−1. The mass distribution principle gives the lower bound.

This construction separates three atlas ideas: [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) suggests retaining the actual selected-prime weight rather than merely the rational center; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) require all nearby window outcomes to match the same finite core; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates a deterministic small tail from the independent random tail that supplies the probability. The cutoff does not rely on any distribution of consecutive primes or solve the finite-positive-derivative problem outside the explicit set.
