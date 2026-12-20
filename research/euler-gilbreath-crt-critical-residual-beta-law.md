# The critical CRT gauge selects a Beta(3,1) residual law

The [positive finite critical gauge proof](https://github.com/eliottcassidy2000/math/blob/27d943e464fe449ab4b0b67402a076b1a6fe9b7e/research/shannon-gilbreath-crt-critical-gauge-positive-finite.md) builds a probability measure on an explicit fixed-mass prime subtree by assigning the children weights proportional to their critical gauges. The residual read (U=(s-x)/s^{4/3}), normalized by the cap C, has uniform conditional limit Beta(3,1) under this measure. In fact consecutive residuals tend jointly to an independent sequence of these laws in every fixed window. Along almost every branch the empirical residual distribution converges to the same law. This is about the constructed measure, not normalized Hausdorff measure on the entire fiber or the optimizing roster.

Let t=log(1/s) at the current node and keep the feasible band t^(-1) ≤ U ≤ C−t^(-1) from the critical gauge proof. Set α=4/3, β=k+1/3, D=6/(3k+1), and use the gauge g there. For the child with residual U s^α, its relative gauge budget is

    g((U s^α)^β)/g(s^β)
      = [3/C³] · U² · t s^(2/3) · [1+O((log t)²/t)].

This follows by the same logarithmic expansion: βD=2, the exp-square term supplies exactly t, and the remaining log power sets the constant 3/C³. The error is uniform on the band. The shifted prime denominator as a function of U is 1/(s−U s^α), with derivative s^(-2/3)(1+O(s^(1/3))) throughout the band. [Ford–Maynard, Lemma 5.10](https://www.ford126.web.illinois.edu/wwwpapers/prime-producing-sieves.pdf#page=24) supplies the short-interval prime count with summable relative error on a mesh of width t^(-2). For any interval of U values, use complete mesh cells and at most two partial cells. The latter cost O(t^(-2)) in the normalized count, by upper bounding them by their full cells. The two excluded edge bands cost O(1/t) in weighted mass. Dividing the count weighted by child gauges by the total child allowance therefore gives, uniformly for 0≤u≤C,

    Pr(U ≤ u | current prefix) = (u/C)³ + O((log t)²/t).

A single residual is discrete, so this is a CDF bound, not total-variation convergence. For an interval its error is at most twice the CDF bound. Iterated conditioning on rectangular windows gives the independent product limit, since the error tends to zero uniformly with depth. For the almost-sure result fix a rational u/C and subtract the conditional probability from its indicator at each step. These bounded martingale differences have averages converging almost surely to zero, for example by applying the exponential moment bound for bounded increments and Borel–Cantelli. The conditional means tend uniformly to (u/C)³, hence their averages converge to the same value. Intersect these probability-one statements over the rational thresholds and use continuity of the limit CDF.

The exponent 2 in the density is independent of the nonlinear order k because the critical gauge always has βD=2. This is an exact statistical consequence of the same marked residual that supplies the critical gauge, not an assumption that consecutive primes or unconditioned prime gaps behave independently.
