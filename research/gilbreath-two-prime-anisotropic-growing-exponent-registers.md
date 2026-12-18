# Anisotropic growing exponent registers in two-prime shells

The [common-modulus shrinking-shell theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2bb4dd762363360887981d4/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) preserves a growing exponent register. Allow the two exponents to use different moduli m1,m2 and assume `||q α||≥c q^(−τ)` for α=log(p)/log(r), uniformly over positive integer q. In a shell of log-width h bounded above, the expected count in **every** residue pair holds whenever
```
h · (T/(m1 m2))^(1/(τ+1)) / (m1^(τ/(τ+1)) m2) → ∞.
```
Equivalently one may use the sharper transparent condition (h/m2) (T/(m1^(τ+1)m2))^(1/(τ+1))→∞, which is the same expression. One can exchange the two primes and use the better resulting bound if the reversed log ratio has an available estimate. This is a sufficient condition, not a sharp converse when the moduli vary independently. For equal moduli the cited common-modulus theorem is sharper.

To prove it, write each exponent as its least positive residue plus its own modulus times a nonnegative integer. There are N=T/(m1 log p)+O(1+m2/m1) first-coordinate positions before cropping by the second coordinate. In the interior away from the two horizontal ends, existence of the second exponent in the given shell is a rotation interval of length h/(m2 log r), provided that length is <1; if necessary use the integer whole-interval part first. There are O(1+(m2+h)/m1) endpoint positions, since the shift of the second residue and one modulus can change the first coordinate cutoff by at most O(m2+h). If (h) is bounded and the displayed hypothesis holds, this endpoint error is negligible relative to (hT/(m1m2)): the condition implies (hT/(m1m2²)→∞). 

The rotation slope β=(m1/m2)α obeys ||qβ||≥||m1 q α||/m2 ≥ c/(m2 m1^τ q^τ), using ||m2 x||≤m2||x||. The standard Erdős–Turán Fourier bound (convolve the interval indicator with trigonometric majorants and use the geometric sum) gives raw discrepancy
```
O(N/K + m2 m1^τ K^τ).
```
In fact the q-th geometric sum has size O(1/||qβ||), and the approximating coefficients are O(1/q). Optimizing K at (N/(m2 m1^τ))^(1/(τ+1)) gives relative error o(1) under the displayed condition. The bound is uniform over interval placement, hence over the specified residues and the shell endpoints. Thus each residue class has count asymptotic to hT/(m1m2 log p log r), and the total is asymptotically uniform across the m1m2 register classes. This concerns the two-prime logarithmic lattice model, not the size of actual prime runs.
