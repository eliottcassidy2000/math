# Uniform weighted unit residues after the full three-power clock

The [three-power terminal clock](./euler-collatz-reset-jump-three-power-terminal-clock.md) gives more than unweighted phase-averaged uniformity. Fix k≥1 and any bounded continuous weight f(Y_t) in the terminal height (or a bounded continuous test of its dyadic phase). Then averaging the **full clock of 2·3^(k−1) consecutive late times** gives the same limiting weighted mass to each unit residue modulo 3^k. The within-clock weights need not be equal at each time.

Fix the backward pattern of the last k odd times through the offsets d_i=t−j_i, including d₀=0. The unit
```
V(d)=sum_(i=0)^(k−1) 3^i 2^(−d_i)  mod 3^k
```
depends on those offsets only, and N_t=2^t V(d). As t runs over the full clock, 2^t runs through every unit exactly once. This permutation works for **each** fixed terminal pattern, even if its real-height weight is different from every other pattern.

For a proof with the real height present, use one common two-sided fair-bit model conditioned on the final odd. For each t, take the last t bits of this model to propagate the reset start 1/2. Both Y_t and its stationary counterpart Y use those same bits. Their difference tends to zero in probability by contraction of a small fractional moment; the stationary initial moment is bounded and independent of the new bits. The fixed terminal pattern d is shared by all sufficiently large t for each realization since it reaches only finitely far backward almost surely. Bounded continuity then gives E|f(Y_t)−f(Y)|→0, and replacing each term of a fixed-length clock by the stationary weighted test costs o(1). Pointwise in the common bit history exactly one term per clock lands at each unit, giving the result. The same proof allows finitely many height discontinuities at non-atoms.

This extends uniformity to real-height weights **only after the whole clock is averaged**; it does not imply weighted uniformity at a single time or erase the periodic endpoint term under a height-dependent cutoff. Combined with the existing prime-to-six law it gives the corresponding weighted phase-averaged statement for fixed odd wheels containing any three-power factor. No claim about primes themselves is made.
