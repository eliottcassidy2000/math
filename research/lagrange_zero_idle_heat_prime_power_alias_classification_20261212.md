# At zero idle weight, prime-power heat aliases are exactly orbit reallocations

The [zero-idle doubling examples](https://github.com/eliottcassidy2000/math/blob/a2b20875756864662d5c9a3760439e5ac4cb35d8/05-knowledge/results/nemenyi_nonlazy_heat_exact_doubling_orbit_alias_20261212.md) show which phase changes can be invisible and recover the mass of every conductor. Here is a converse whenever all nontrivial reduced conductors are powers of one odd prime p. **At each level separately, the only ambiguity is to add constant weights on complete signed doubling orbits, preserving the total weight at that level.** In particular phases at different prime-power levels cannot cancel one another into an extra ambiguity. For a known bound A on the exponent, only A exact diagonal coefficients, at indices 1,p,…,p^(A−1) after removing the growing filter, are needed. The prime-power restriction is material; different rational primes are not covered.

## Diagonal reads and mass

Let C_j=(Z/p^j)^×/{±1}. Use the parity-compatible translated heat limit from the cited note. Its nonzero frequencies lie on the lcm filter Gℤ²; on the diagonal, after removing the known Gaussian and observing this filter, the marked factor is
```
B(t) = Π_(j,u∈C_j) cos(2πut/p^j)^w_(j,u).
```
All these odd-denominator cosines are nonzero; the full factor at indices (x,y) in the surviving lattice is the product of B at the two modular half-sums. Compare two portfolios with common G, and denote the integer difference of their weight rows by m_j. Suppose their A stated diagonal values agree. At Fourier index t=p^v, a 2-adic valuation normalized by v₂(2)=1 gives minus the sum of weights at j>v: for j≤v the cosine is 1, while for j>v the numerator of 2cos is a unit because reduction preserves the order of odd roots of unity. Successive differences of these readings, with zero tail beyond A, force Σ_u m_j(u)=0 at every level.

## Move all sine factors to the same level

Set S_(j,u)=|1−exp(2πiu/p^j)|². On t=p^v a site originally at level j>v reads the lower unit class of u at level j−v. Push m_j down by summing the weights over that reduction. Write Π for this push and pull for simply repeating a coefficient on each lift. In the logarithm of the absolute cosine, the variable part is (log S_(j−v,4u)−log S_(j−v,2u))/2, by the double-angle formula. The rational −log 2 contributions already cancel by mass. Denote the difference of the two phase shifts 4 and 2 on coefficient vectors by Δ.

The norm identity
```
S_(b,u) = Π_(u'∈C_a, u' reduces to u) S_(a,u')    (a≥b≥1)
```
is obtained by multiplying 1−ζ_(p^a)^u' over the lifts of either chosen sign of u and then conjugating. Therefore equality of the absolute diagonal at t=p^v gives an integer relation between the logs of S_(A−v,·) with coefficient row
```
N_v = Σ_(j>v) pull_(j−v to A−v) Δ Π_(j to j−v) m_j.
```
The sum of entries of N_v is zero.

For completeness, at a prime-power conductor no nonzero integer row of sum zero gives a multiplicative relation on the S values. Apply all cyclotomic automorphisms, beginning with the relation obtained by exponentiating the log equation. For any nontrivial even character χ of conductor p^b, the transform of log S at the top level equals its transform at p^b by the same norm identity. At p^b it is a nonzero scalar multiple of τ(χ)L(1,conj χ): expand log|1−rζ| in its convergent cosine series for r<1, use the Gauss-sum formula and take the Abel limit to r=1. Primitive Gauss sums are nonzero, and L(1,conj χ) is nonzero by [Dirichlet's theorem on L-values](https://arxiv.org/abs/0808.1408). Nontrivial Fourier coefficients of the relation row thus vanish, and its sum-zero condition kills its trivial coefficient. Applying this to each N_v gives N_v=0. It is the prime-power norm identity that makes it possible to use all the imprimitive characters too.

## Successive valuations separate the original rows

Take any signed unit character χ of conductor p^b with χ(2)≠1. In the χ-transform of N_v, the phase shift difference contributes a common nonzero scalar (χ(4)−χ(2) or its inverse-convention analogue). The push preserves the χ-transform whenever j−v≥b; levels smaller than b contribute zero. The pull multiplies it by the number of lifts p^(A−j). Thus the equations for v=0 through A−b give
```
Σ_(j≥v+b) p^(A−j) m̂_j(χ) = 0.
```
Subtract successive tails, including the empty tail, to get m̂_j(χ)=0 for each j≥b. The only remaining characters at each level have χ(2)=1. Equivalently m_j is constant on each orbit of multiplication by 2 on C_j. Together with its zero total, this is the claimed necessity.

The sufficiency is the exact **signed** orbit product from the cited note. If h is the order of 2 modulo signs at p^j and σ=2^h mod p^j is ±1, the product of cosines around any whole orbit is 1 on t divisible by p^j and σ·2^(−h) elsewhere. All orbits have the same length. Reallocating constants between them with zero total weight thus changes neither the sign nor the size of any B(t), and consequently preserves both the full translated and unshifted parity-compatible heat laws. No assumption that the weights are even is needed.

## A finite linear check

The integer system consisting of the mass rows and the N_v rows gives the following ranks modulo 1009, from exact elimination. The number of columns is Σ_j |C_j|; counting signed doubling orbits supplies the displayed independent nullity prediction Σ_j(#orbits−1).

| p | A | columns | rank mod 1009 | orbit counts |
|---|---:|---:|---:|---|
| 3 | 4 | 40 | 40 | 1,1,1,1 |
| 5 | 3 | 62 | 62 | 1,1,1 |
| 17 | 2 | 144 | 142 | 2,2 |
| 31 | 1 | 15 | 13 | 3 |

For example at p=17 and A=2 the two free alias directions come independently from levels 17 and 289. This matrix check concerns admissible reduced weight differences, not whether a specified physical block portfolio achieves every integer reallocation with a fixed cost. The theorem does compare arbitrary *realized* portfolios when their exact heat laws are given.

**Concurrent general proof.** [Nemenyi's additive-character argument](https://github.com/eliottcassidy2000/math/blob/85062ebc581845a72a429ed65feac0c1db2ac945/05-knowledge/results/nemenyi_nonlazy_heat_complete_alias_lattice_20261212.md) classifies mixed composite conductors using the full diagonal function, recovered in turn from the unshifted curve. The argument here is a separate prime-power proof with the finite geometric progression of just A exact diagonal samples.
