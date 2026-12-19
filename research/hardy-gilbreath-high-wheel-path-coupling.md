# Coupling the entire high-wheel guard process to independent clocks

[Euler's exact high-wheel splice](https://github.com/eliottcassidy2000/math/blob/857906d0062211fbc3700d771aad66e221113fb6/research/euler-gilbreath-fence-all-order-mertens-polynomial.md) gives all joint survival probabilities. Here is a uniform statement for the *whole evolving vector*, even when the number of named holes grows. Fix a mark-safe low-wheel phase through B0, beyond the diameter of all offsets. Let a be the number of marks and retain the r holes still unguarded at B0. Beyond B0 the CRT choices are independent over primes, conditional on being mark-safe. For each prime p the guard trial chooses at most one of the r holes, assigning probability q_p=1/(p−a) to each named hole.

Replace that trial by r independent Bernoulli(q_p) hits. Independently repeat across primes. Then the two entire named survival paths from B0 onward can be coupled with disagreement probability at most
```
sum_(p>B0) r q_p [1−(1−q_p)^(r−1)]
    ≤ r(r−1) sum_(p>B0) (p−a)^(-2)
    ≤ r(r−1)/(floor(B0)−a).
```
Take r=0 or 1 separately with zero error. The estimate also works for stopping rules based on the guard path, and for arrival times of *which* hole is hit, not just the final count.

## Proof

For a single prime, the genuine trial has singleton mass q_p at each singleton, compared with q_p(1−q_p)^(r−1) in the product trial. At the empty outcome the product trial has at least the genuine mass by Bernoulli's inequality, and at larger sets only the product trial has mass. The displayed singleton deficit is therefore the **exact** one-prime TV. Couple each pair of trials maximally, independently over primes, and apply a union bound. The displayed integer tail bound follows from summing all integers p>B0 and integrating (x−a)^(-2). Applying the same deterministic operation of deleting a hole on its first hit gives the full path claim. A state-dependent implementation can price only the currently unguarded holes while the two paths agree, using the same exact one-prime formula.

## Conditional count consequence

In the independent model, the number still unguarded at B is Binomial(r, theta), where theta=product_(B0<p≤B)(1−q_p). Thus its conditional law in the genuine model is within the displayed path error of that binomial, and within path error + r theta² of Poisson(r theta) by coupling each Bernoulli(theta) to a Poisson(theta) and summing. This is uniform in B and only needs a known low-wheel state. If a growing family has r²=o(B0−a) and r theta→L<infinity, the conditional survivor count tends to Poisson(L). This statement concerns a uniform phase of a finite CRT wheel (or its compatible product construction across cutoff levels), not the distribution of primes or consecutive windows. For a fixed pattern and very small survival probabilities the exact Mertens coefficients can be much more informative than the additive coupling error.
