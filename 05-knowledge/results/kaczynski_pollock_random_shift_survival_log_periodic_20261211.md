# Random shifted Pollock support survives on a log-periodic scale

For independent Haar shifts in Z_3, let S_n be the probability that their centered-shell supports intersect, and let S(λ) use a Poisson(λ) number of shifts. In the [triadic support model](hadamard_pollock_triadic_all_order_correlation_six_shift_obstruction_20261211.md), every input requires an even valuation. There is a continuous positive bounded function W on (0,∞), with W(9x)=W(x), such that

    S(λ) = λ e^(−λ/4) [ W(λ) + O(e^(−cλ)) ],
    S_n = n (3/4)^n [ (4/3) W(4n/3) + O(log(n)/√n) ].

The second formula follows by an elementary binomial de-Poissonization. We do not assert W is nonconstant. A single specified starting target survives with probability e^(−λ/4) or (3/4)^n; optimizing over the starting 3-adic target earns a linear-in-sample-size factor, with this exact periodic scale. This is local support, not a claim of integral Pollock coverage.

## Poisson clock

Write q=λ/9. The three first-digit branches use disjoint Poisson banks. A branch is live if all its shifts are in one of its three second-digit classes and that class has live descended support. For a specified child, the other two must be empty, giving e^(−2q)S(q). The three events coincide pairwise only when the whole branch is empty. Hence the live-branch probability is

    L=3e^(−2q)S(q)−2e^(−3q),   S(λ)=1−(1−L)^3.

A fixed target is hit by every shift with probability e^(−λ/4) (the Haar mass of even valuations is 3/4). Thus (2/3)e^(−q)/S(q)≤(2/3)e^(−3q/4). Define V(λ)=e^(λ/4)S(λ)/λ. Substitution cancels the exponential and linear scales exactly:

    V(λ)=V(λ/9) G(λ),
    G(λ)=[1−(2/3)e^(−q)/S(q)] [1−L+L²/3].

This multiplier is positive and is 1+O(e^(−cλ)) as λ→∞. The infinite product V(a)·∏_(j≥1)G(9^j a) defines W(a) for 1≤a≤9; it converges uniformly, stays positive, and its endpoint values agree by the recurrence. Continuity follows also from the Poisson probability series. For general λ=9^j a the missing factor tail is exponentially small in λ, proving the first formula.

## Fixed sample size

For one specified first branch, allowing just one of its three second-digit repair classes leaves each shift either outside the first branch with probability 2/3 or inside that selected class with probability 1/9. Given the number K of the latter, the descended survival factor is S_K. Inclusion-exclusion for the three choices gives the one-branch live probability

    L_n=3(7/9)^n E[S_K]−2(2/3)^n,    K∼Bin(n,1/7).

Two separate first branches can both live only if each of those two branches uses one second-digit class. For each pair of chosen classes every shift must then lie in a set of width 5/9; use a union bound over nine choices. Thus S_n=3L_n+O((5/9)^n). Set a_n=S_n/(3/4)^n. Tilting the binomial by (3/4)^K changes its success chance to 1/9 and its normalizing factor is (27/28)^n. Consequently

    a_n=9 E[a_(Bin(n,1/9))]+ε_n,    ε_n=O((8/9)^n).

First differences satisfy Δa_n=E[Δa_(Bin(n,1/9))]+Δε_n, by coupling the next trial. It follows by induction that |Δa_n|=O(log(n+2)): Jensen bounds the comparison expectation by log(n/9+2), and the positive gap to log(n+2) pays the bounded error. In that induction move the atom Bin(n,1/9)=n to the left; the finitely many initial cases are absorbed into the constant.

Poisson mixing gives e^(λ/4)S(λ)=E[a_M] with M∼Poi(3λ/4). At λ=4n/3, the first-difference bound gives |E[a_M]−a_n|=O(√n log(n+2)) by concentration (or Cauchy–Schwarz applied to |M−n| and log(M+n+2)). Divide by n, use the Poisson formula, and then multiply back by (3/4)^n to get the stated fixed-n result.
