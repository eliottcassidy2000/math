# Sharp upper tail and exact window maximum for the fixed-total Pollock factor

Fix an integer S and let M_S be the independent p-adic Haar product over p>5 for the five-cube system sum y_i=S, sum y_i³=V. Write α_p(S,V) for its normalized local factor. Set a=5 for S≠0 and a=6 for S=0. Define

    B_S(y) = ∏_{5<p≤y} max_{v∈Z_p} α_p(S,v),
    K_S = lim_{y→∞} B_S(y)/(log y)^a.

Then 0<K_S<∞, and
     
    (E M_S^k)^(1/k) ∼ K_S (log k)^a,
    log log (1 / Pr(M_S>t)) ∼ (t/K_S)^(1/a).

The *same constant* gives the maximum over every X-consecutive-integer target window, uniformly with |6n+S|≤X^A for fixed A and after deleting the at most three exact rays:

    max_n ∏_{p>5} α_p(S,6n+S) ∼ K_S (log log X)^a.

In addition, for t=t(X)→∞ with L=(t/K_S)^(1/a)≤(1−ε)log log X for fixed ε>0, the empirical fraction Q_X(t) of targets with product >t satisfies log log(1/Q_X(t))∼L, uniformly in these windows. This is a relative logarithmic tail law on a range where an additive Wasserstein comparison does not see the exceedances. These statements concern the local factor only, not existence of integer representations. S=0 is a formal local chart, not a positive-summand shell.

## Local winners and their cost

Use the [three singular fibers](https://github.com/eliottcassidy2000/math/blob/0f094c40da57ecfe28a0c9e903d20138d9513166/05-knowledge/results/cauchy_pollock_singular_fibers_sharp_local_product_20261210.md) and [uniform Haar estimates](https://github.com/eliottcassidy2000/math/blob/7bed47c15cc5af1c0c4d2494305f35b42bbf00bc/05-knowledge/results/cauchy_pollock_local_product_uniform_window_haar_20261210.md). Positivity and continuity give local maxima b_p. For fixed S≠0 and all sufficiently large p, the residue v=S³ mod p has α_p=1+5/p+O(p^-3/2) throughout; this is also the expansion of b_p. For S=0 the winning cylinder is v=0 mod p³, on which α_p=1+(6+χ_5(p))/p+O(p^-3/2), again the expansion of b_p. The cylinder costs p^-1 and p^-3 respectively. At finitely many small primes a prescribed fixed relative accuracy at the maximum is achieved on some p-adic cylinder by continuity, or directly by the finite-level convergence estimates. Since the log errors are summable, [Mertens in arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) gives B_S(y)∼K_S(log y)^a. In particular the constant incorporates actual maxima at every prime, not just the first-order coefficients.

Two useful consequences hold for arbitrary fixed η>0. First there are simultaneous cylinders at all p≤y with product at least e^-η B_S(y) and combined modulus exp(O_η(y)): choose a fixed prime cutoff sufficiently high that the sum of errors on the winning cylinders beyond it is <η/2, then approximate the finitely many initial maxima. Second every tail product beyond y is ≥exp(−O(y^-1/2)), wherever the product exists. Indeed the local first-order coefficients are nonnegative and the uniform log error is O(p^-3/2). The latter bound is valid for both Haar samples and integer targets.

## High moments determine the sharp tail

The preceding cylinders give M_S≥e^(-η-o(1))B_S(y) on an event of probability ≥exp(−O_η(y)), by CRT independence. At y=k/(log k)^2 their cost to the kth root tends to one. For the reverse bound split at y=k. Beyond k use E(α_p−1)=0, E(α_p−1)^2≪p^-3 and |α_p−1|≪1/p. Taylor with bounded k|α_p−1| gives E α_p^k≤1+O(k²p^-3). Thus the contribution of these primes to k^-1 log E M_S^k is O(k sum_{p>k}p^-3)=o(1). Finite products have increasing kth moments by Jensen and independence; Fatou suffices for the infinite-product upper bound. The lower bound comes from the event just constructed. Send η to zero.

For the upper probability at t take integer k near exp((1−δ)L) with L=(t/K_S)^(1/a). The kth-root moment divided by t tends to (1−δ)^a<1, so Markov gives probability at most exp(−c_δ k). For the lower probability take y=exp((1+δ)L) and η small enough that e^-η(1+δ)^a>1. The simultaneous cylinders give probability at least exp(−O_η(y)). Taking two logs and sending δ to zero proves the asymptotic.

## Full windows: pointwise cutoff, not a weak-limit argument

For a target off the exact rays let Δ=(V−S³)(9V−S³)(25V−S³). Uniformly on the window |Δ|≤C_S X^(9A). From the singular expansion the entire log tail past Y is O_A(Y^-1/2+log X/(Y log Y)): at most log|Δ|/log Y exceptional primes occur, and each contributes O(1/Y). Set Y=c log X for a small fixed c>0. The tail is o(1) uniformly. Taking b_p for the first Y primes now bounds the maximum by (1+o(1)) B_S(Y). The winning cylinders through Y have combined period ≤exp(O_η(Y))≤X^1/2 if c is small enough. Every X-window therefore has a target on those cylinders even after the three exclusions. The tail lower bound then gives liminf of the normalized maximum at least e^-η K_S; send η to zero. In fact the scale y proportional to log X is necessary only up to factors which are subpower in log X.

For the tail transfer, fix η>0. Approximate log α_p on a finite initial set uniformly to total error <η by a function of finitely many p-adic digits. At all remaining p≤Y replace log α_p by its first-order term c_p(S,v)/p, depending on at most three digits, with total error <η by choosing the initial set sufficiently large. Call the product of these approximations G. The common period Q is at most C_(S,η) exp(3 θ(Y)), so take c sufficiently small for Q≤X^1/2. The law of G on the window differs in total variation by O(X^-1/2) from its Haar-prefix law; the affine map n↦6n+S permutes all residues mod Q. Trimming at most three points has smaller cost. Pointwise the full integer product is within exp(±(2η+o(1))) of G. On Haar space the tail is bounded below by exp(−o(1)), hence G>t exp(−2η−o(1)) implies M_S>t exp(−4η−o(1)). This gives the upper empirical-probability bound from the Haar tail with shifted threshold. For the lower bound use the winning cylinders directly with y=exp((1+δ)L), choosing δ small relative to ε. Their modulus is exp(O_η(y))=X^o(1), so their proportion in every window is ≥exp(−O_η(y)); the shifted threshold is passed by choosing e^-η(1+δ)^a>1. The O(X^-1/2) discrepancy in the upper bound is negligible at this scale. Send η,δ to zero. This direct lower bound avoids asserting any uniform upper bound on the Haar tail past Y.

## The Haar law has no atoms, uniformly in the choice of S

This also gives a threshold version of the existing weak approximation, independently of the extreme tail. For every sufficiently large prime, including p|S, the full winning disk v=S³ mod p (v=0 if p|S) has measure 1/p and lies above its complement by a log gap ≥c/p. This uses the weaker first-order coefficient ≥4 on the full cubic disk even before the p³ test. Draw independent samples H_p,L_p from these two classes, make the choice by an independent fair bit activated with probability 2/p, and condition on H_p,L_p, the activations, and the tail past y. A log interval of length <c/y can only contain an antichain of the active fair-bit subsets: comparable distinct subsets differ by ≥c/y. The central binomial coefficient bounds the conditional mass by O((1+m)^-1/2) when m bits are active. Its expectation is O((log log y)^-1/2) by the Bernoulli mean ∼2 log log y and a Chernoff lower-tail bound. Consequently the concentration function on log intervals of length h tends uniformly to zero (at most O((log log(1/h))^-1/2)). The deterministic positive lower bound for M_S also transfers this estimate to intervals for the product itself. Coupling with Cauchy's W₂ bound then yields uniform Kolmogorov convergence, for example with error O_A((log log log X)^-1/2). No continuity assumption on the limiting distribution is needed.
