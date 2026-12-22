# A limiting phase law determines the exact Huffman surcharge

The [fixed-stride theorem](./heraclitus-gilbreath-huffman-strided-counts.md) gives a uniform fractional-information law; the [growing-modulus example](./hardy-gilbreath-growing-count-congruence-phase-lock.md) gives a wrapped Gaussian-square law. There is a single exact rounding functional for **both**, including atoms. One does not need a continuity assumption on the phase law.

## Finite dual with a sharp discretization control

For a finite probability vector p on its positive support, write I_i=−log₂ p_i, u_i={I_i}, and let μ=Σ p_i δ_(u_i) on the circle. Denote minimum mean binary prefix length minus entropy by R(p). Then
```
D(μ) ≤ R(p) ≤ D(μ)+max_i p_i,
D(μ) = max_{0≤s≤1} { ∫ g_s(u) dμ(u) − 2^s },
g_s(u) = floor(u+s) − u + 2^(s+u−floor(u+s)).
```
Use the usual convention that a single label can have length zero. The lower bound comes by minimizing each p_i l + λ 2^(−l) separately with λ=2^s and then subtracting λ from the unconstrained minimum. Its minimizing length is floor(I_i+s), except that the two adjacent lengths tie at integer I_i+s. This directly gives the integral formula.

For the upper bound, at λ=1 the minimizing lengths rounded *down*, using the shorter length at any tie, have Kraft sum at least one (for a length-zero boundary just use zero). At λ=2 the longer choices have sum at most one. The Kraft sum decreases in jumps as λ varies. At a first crossing choose the tied lengths one at a time until Kraft is at most one. The final Kraft slack is less than or equal to the last decrement. All chosen lengths still minimize the same Lagrangian, so their mean minus entropy differs from its dual value by λ times the slack. At a tie between lengths l and l+1 the decrement is 2^(−l−1), and λ times that equals p_i. This proves the stated finite bound.

## Weak phase convergence suffices even on an atomic limit

The function g is jointly continuous in (s,u) on [0,1] × circle. At the internal floor jump the linear term changes by one and the exponential drops from two to one. The two periodic endpoints also match. Compactness gives uniform convergence in s of the above integrals when μ_n converges weakly. Hence
```
max_i p_(n,i) → 0, μ_n ⇒ μ   implies   R(p_n) → D(μ).
```
A maximum in a compact one-dimensional interval is the exact surcharge even on the wrapped nonuniform laws; in particular, every subsequential limit of their phase shift yields the value at that shifted law. For the nested palettes the vanishing maximum mass is automatic: no label is heavier than 2^(−m).

Uniform μ gives log₂(1/ln 2)−1/2 as before. For a point mass at u, the derivative between threshold changes has the sign of 2^(u−floor(u+s))−1; the maximum is at s=1−u. This gives 2−2^(1−u)−u, in agreement with the deterministic-count formula. At critical rational resonance, use precisely the mixture of wrapped intervals from the phase limit, not an artificially uniform approximation. This describes finite synthetic phase readout costs, not a distribution theorem for consecutive primes.
