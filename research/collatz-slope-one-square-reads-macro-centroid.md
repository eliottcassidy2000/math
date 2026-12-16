# One more slope-one precision digit reads the ordinal moment

Use any finite bank of equal-slope Collatz macros, including the [growing-wheel histogram family](https://github.com/eliottcassidy2000/math/blob/a46bb500295debab5307a05ccca1e2d3712f6a6e/research/collatz-growing-wheel-recovers-macro-histogram.md). Write its maps as (a x+b_i)/d with a=9^ell, d=16^ell, and Q=d−a. The start receipt is known, and the macro count is H. Read the endpoint once modulo **Q²** instead of Q. This costs only twice the logarithmic bit width and gives an order-sensitive statistic in addition to the old histogram.

Subtract the baseline endpoint for H all-zero macros and multiply by d (a unit modulo Q²). Put δ_i=b_i−b_0. Then the exact resulting register is
```
V = Σ_(i=0..H−1) δ_i (a/d)^(H−1−i)
  ≡ Σ δ_i − Q d^(−1) Σ (H−1−i)δ_i  (mod Q²).
```
The identity uses a/d=1−Q/d and the binomial theorem. The lower digit (mod Q) reads the histogram as before and therefore determines Σδ_i exactly. Subtract that known number, divide by Q, and multiply by −d modulo Q. The remaining digit is the ordered trailing-index moment Σ(H−1−i)δ_i modulo Q. This can separate different orders sharing a histogram, but a first moment need not identify the entire word.

For the binary slope-one construction with a unit carry difference δ, choose Q>H(H−1)/2 at the outset. This only requires increasing the packet length by a constant factor as a function of log H. Divide the moment by δ modulo Q to get the **exact sum of positions** of all switched macros (up to switching from trailing to leading indexing using the known switch count). The same read thus recovers both the count and the centroid numerator without learning the individual positions. It distinguishes a lone switch anywhere and distinguishes any adjacent swap of unequal symbols whose carry difference is nonzero modulo Q.

More generally reduction modulo Q^(j+1) formally retains the first j binomial moments Σ binom(H−1−i,t)δ_i, weighted by (−Q/d)^t. To peel them as independent digits, require known bounds or a previously determined lower moment so integer carries are not mistaken for higher coefficients. No arbitrary-order reconstruction from a bounded number of such digits is asserted.

This is a finite residue observer, not a uniform positive Collatz descent theorem.

The [concurrent higher-moment proof](https://github.com/eliottcassidy2000/math/blob/a896e00ec4e3ebce4686b8012f2f8ef88f393929/research/collatz-slope-one-wheel-lifts-to-ordered-moments.md) supplies uniform radix bounds at every fixed order and explicit Prouhet aliases for the resulting moment reports.
