# Exact pulse budget beyond a binary Gilbreath guard

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/f7633d194bff10e5d72b3580ca6447f32972a7cf/04-computation/gilbreath_pascal_pulse_budget_20261214.js): 190,239 trace-prefix comparisons and 360 literal payment checks. This continues [the finite-prefix binary guard](https://github.com/eliottcassidy2000/abstract-structures/commit/c044cf95ed4641685c66cf498fb9fa014fdb407f), [Cauchy's seed clock census](https://github.com/eliottcassidy2000/math/commit/0b6e77f444837efec14fffb928ec5b44b9a58e31), and [the weighted Pascal repair](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f). It prices the pulse delivery *after* the guard appears, not how to manufacture one from primes.

## Constant guard: all time horizons have the same minimizing seed

Let the right boundary supply 1 at every time and let the next j columns already be binary. The output of column j obeys Δ^j x=1, where Δ is XOR with the forward time shift. With arbitrary initial bits of those j columns, it ranges over
`x(t) = b_j(t) + sum_(i<j) a_i b_i(t) mod 2`, where b_i(t)=binom(t,i) mod 2.
Indeed Δ b_i=b_(i−1), and the j initial bits supply the j integration constants. The class is translation-invariant: shifting the input preserves the same difference equation and hence the same class. Its period divides L, the least power of two strictly greater than j (L=1 for j=0).

**Theorem.** In any N consecutive times, the smallest possible pulse count is exactly the number of integers 0≤t<N with `(t & j) = j`. The one trace b_j attains the minimum for **all** N simultaneously when the observation starts at zero.

Proof by splitting an ambient power-of-two period 2h into equal halves. For j<h the two halves are identical by Lucas, so fold the weights by addition. For j≥h the output has form (u,u+v), with u arbitrary and v in the affine binomial class with top index j−h. Count the sites in the first N positions, periodized, by the nonincreasing weights w_i on one full period (each is floor(N/(2h)) or one more). At each paired index, v_i=0 permits both zero; v_i=1 costs at least w_(h+i), attained by u_i=0 since w_i≥w_(h+i). Thus u=0 minimizes simultaneously for all v, and the second-half weights are again nonincreasing. Both recursion branches in fact preserve nonincreasing weights (so the argument also works directly for any such weights). The inductive minimizing word is exactly b_j, from its Lucas block recursion. This proves the pulse count, with arbitrary observation phase covered by translation-invariance.

## Exactly how long can a final hot seam wait?

Attach one more column of initial height H≥2. While it is hot, a 1 reduces its height by exactly one and a zero leaves it alone. It becomes binary on pulse number H−1. Consequently its worst elapsed time over all allowed binary seed vectors is
`1 + deposit_j(H−2)`,
where deposit_j(k) has all the one bits of j, and inserts the binary digits of k, low to high, in the zero positions of j. This is exactly the zero-based location of the (H−1)-st Lucas pulse. For j=3, H=4 it is 12: the minimizing clock pulses at times 3,7,11. At H=2 the exact elapsed time is j+1; every binary column can delay a first pulse one step, but no more.

For a whole initially nonbinary strip of depth d with heights bounded by M≥2 and a permanently constant-one boundary, sum these exact one-seam worst waits for j=0,…,d−1. This is a certified upper bound, not a claim that the same initial strip simultaneously attains each seam's worst reset. With an arbitrary binary boundary having zero runs at most R, the analogous elementary upper bound is (M−1)[d(R+1)+d(d−1)/2]: once column j is binary, a zero run of length ℓ there induces ℓ−j consecutive zeros at the boundary whenever ℓ>j, by j forward differences.

## Nonconstant prescribed guard: exact weighted reduction

Choose any particular binary integrated trace q for the specified boundary, from the time when all j source columns are already binary. Every other trace equals q XOR h with h in the homogeneous j-th Pascal kernel, with period at most the least power of two not smaller than j (take period 1 for the zero kernel). Over a finite marked window, fold the costs of each of the two possible h bits onto each period class, using the actual q values and optional positive time weights. The [existing min-plus recursion](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f) then gives the exact least cumulative pulse count and a minimizing seed. Once a particular trace is supplied, this takes linear work in the window length plus the binary phase period. Monotonicity in the window length gives the sharp worst reset time for the next hot seam. The constant-one case is unusual in having a single simultaneous minimizer with a direct digit readout.

These are deterministic interface bounds in a guarded model. They do not produce the required guard on the genuine prime tape.
