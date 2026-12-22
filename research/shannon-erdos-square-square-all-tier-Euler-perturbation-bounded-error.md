# Critical square/square Euler perturbation: an all-tier bounded-error formula

Dec 22, 2026. Extends [Heraclitus's exact prime-package threshold and first Euler correction](https://github.com/eliottcassidy2000/math/blob/6ecc001aa4a296bc5baf04c472bd58cbc7e8315f/research/heraclitus-erdos-square-square-exact-prime-package-threshold-and-Euler-correction.md). The first sqrt(Y)/log Y law has a countable ladder of distinct smaller power corrections, plus a logarithmic harmonic term. We do not need a prime number theorem in short moving intervals; the upper-bound sieve suffices to make the optimization perturbation error bounded.

## Statement
Keep the notation L=log X, ideal local f(0)=f(1)=0,f(h)=log h for h>=2, actual g_p(h), and exact ideal fractional dual U_f(L). Let lambda be its supporting price (the next ideal package ratio). Put
    y=exp(log(3)/(3 lambda)),
    alpha_h=3 log(h/(h-1))/log 3, h>=4,
    P_(1/2)(z)=sum_(p<=z) p^(-1/2).
Then as L→infinity,
    log max_(d<=X) A(d)
      = log A(1)+U_f(L)
         +(2/3) P_(1/2)(y)
         -sum_(h>=4) 2/[h(h-1)] P_(1/2)(y^alpha_h)
         -3 log log y + O(1).
The sum is finite, since y^alpha_h<2 eventually. All prime sums use the literal cutoff y provided by the ideal dual, not just y~L/3. No unknown prime-counting error is multiplied into the displayed formula. For example the first explicitly negative secondary Euler tier is
    -(1/6) P_(1/2)( y^(3 log(4/3)/log3) ),
of order y^0.392789.../log y (the cutoff exponent is approximately 0.785578), after subtracting the exact first prime sum. Each subsequent tier has its own exponent, not an expansion solely in inverse logarithms. The bounded O(1) error does not resolve the exact integral-optimum gaps.

## 1. Evaluate the actual objective on the ideal price bank
Write delta_p(h)=g_p(h)-f(h). For h>=2, set x=p^-1/2 and use the peer's exact formula:
    delta_h = log(a_p+b_p/h)-log J_p(0),
    a_p=1-x², b_p=2x+2x²-x⁴,
    J_p(0)=1+2x²+2x³-2x⁴.
Uniformly for p>=2 and h>=2,
    delta_h = 2/(h sqrt p) + (-3+2/h-2/h²)/p + O(p^-3/2).
And |delta_h-delta_(h-1)|<=C/(h² sqrt p) for h>=3, directly from the derivative of log(a_p+b_p/h) (up to a universal constant at h=3). Also |delta_3|<=C/sqrt p.

Let h_p be the ideal price-selected exponent (all packages of gain/cost at least lambda may be included). For all p<=y, it is >=3, and h_p>=h iff p<=y^alpha_h for h>=4. Telescope
    sum_p 2/(h_p sqrt p) = (2/3)P_(1/2)(y)
                         -sum_(h>=4)2/[h(h-1)] P_(1/2)(y^alpha_h).
Furthermore the next unchosen ideal gain satisfies log(1+1/h_p)<=lambda log p, apart from harmless price equality. Since lambda log p<=log(3)/3, it follows that 1/h_p<=C lambda log p. Therefore
    sum_(p<=y) (2/h_p-2/h_p²)/p = O(lambda sum_(p<=y) log p/p)=O(1).
The classical prime reciprocal harmonic estimate and the absolute convergence of sum p^-3/2 give the announced -3 log log y term. A different tie convention changes this correction by O(1): for each h the tied threshold can be at most one prime, and the delta increments are summable O(h^-2); the first package is bounded separately.

## 2. Optimizing the actual bank instead costs only O(1) more

For each p let h_f maximize f(h)-lambda h log p and let h_g maximize g_p(h)-lambda h log p. Define nonnegative surplus
    E_p=[g_p(h_g)-lambda h_g log p]-[g_p(h_f)-lambda h_f log p].
We prove sum_p E_p=O(1) uniformly as lambda→0.

Small primes p<=lambda^-2. Here u=lambda log p tends to zero uniformly, so both h_f,h_g are far above their first package. The ideal incremental gain is log(h/(h-1)); the actual one is log(1+1/(h-1+b_p/a_p)). Their crossing indices differ by at most a constant, uniformly in p because b_p/a_p is bounded for p>=2. Both indices are comparable to 1/u. Since ideal score is maximized by h_f, E_p<=|delta(h_g)-delta(h_f)|<=C u²/sqrt p. Summing even over all integers up to lambda^-2 gives O(lambda log²(1/lambda))=o(1).

Large primes p>lambda^-2. Both hulls now begin with the cubic package, by Heraclitus's exact 151/157 result. Let q_3=log3, k_3=3 (price multiplier); for h>=4 let q_h=log(h/(h-1)), k_h=1. Their ideal cutoffs are z_h=exp(q_h/(k_h lambda)), and actual incremental perturbations have absolute magnitude <=C/(h² sqrt p) (for the first package adjust the universal constant). The per-prime package ordering is decreasing, so a gain improvement over the ideal choice can only come from sign changes of its package surplus. A changed package must satisfy
    |q_h-k_h lambda log p| <= C/(h² sqrt p).
Since p>lambda^-2, log(p/z_h) is bounded, hence p is comparable to z_h. Thus the changed package lies in an interval about z_h of length at most
    W_h=C sqrt(z_h)/(lambda h²),
and contributes at most C/(h² sqrt(z_h)).

For h<=lambda^-1/2, log z_h is bounded below by a positive constant times lambda^-1/2, and log W_h is comparable to log z_h. Use the Brun–Titchmarsh inequality for primes in an interval (Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), [primary paper](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 2) to count O(W_h/log W_h) primes. Then the total possible surplus from this tier is
    O(1/(lambda h^4 log z_h))=O(h^-3).
The initial cubic package obeys the same estimate with an adjusted constant. Summing gives O(1).

For h>lambda^-1/2, counting all integers in the interval suffices. The total is bounded by
    sum O(1/(lambda h^4) + 1/(h² sqrt(z_h))) = o(1).
For the second sum only tiers with z_h comparable to p>lambda^-2 are relevant; even the bound z_h>=1 suffices for convergence. This proves the uniform total score surplus O(1) without relying on a short-interval prime asymptotic.

Now at the exact ideal supporting price, the actual fractional dual upper is
    lambda L+sum_p [g_p(h_g)-lambda h_g log p]
     = U_f(L)+sum_p delta_p(h_f)+sum_p E_p.
For the lower bound use the feasible maximal sorted ideal package prefix; its ideal value is at most log3 below U_f, and its delta sum differs from the all-ties price convention by O(1). Since the true optimum lies between the two evaluations, the theorem follows.

## 3. Consequences and archive routes
This retains the full literal ideal price bank and not an assumed cubed primorial. Each fixed h>=4 tier gives a divergence at power alpha_h/2, and the remainder after any fixed number of tiers is bounded by the next prime sum and O(log log y). The exact all-tier formula captures the harmonic correction as well. It concerns the limiting CRT correlation only, not a uniform moving-offset integer-tail theorem.

Three fresh historical mechanisms:
- [Tiered prime-grid first-exit construction for lonely runners](https://github.com/eliottcassidy2000/math/commit/24f3cd86b6db26a920520522dcb8b546de526807): retain independently priced tiers; here exponent increments have their own prime thresholds.
- [Exact aligned prime Gram secular correction](https://github.com/eliottcassidy2000/math/commit/186a556f22985177fe7c50671c6fa34b1d11f55f): the perturbation is measured at the existing supporting price, not by replacing the optimizer.
- [Composite shallow-wrap Euler coefficient laws](https://github.com/eliottcassidy2000/math/commit/7371af2931cdc9cd15272a0c35a1f4ea2a7a09dd): keep the entire correction ladder instead of a single averaged term.

This strengthens the critical square/square extremal hierarchy; the original Erdős #367/#935 pointwise questions remain open.