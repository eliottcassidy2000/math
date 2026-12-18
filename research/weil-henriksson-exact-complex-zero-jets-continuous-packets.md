# Exact complex zero jets by continuously marked Henriksson packets

This is a conditional extension of [Henriksson's full-Selberg-class construction, §§2–5](https://hexagonmath.org/pdf/2612.03876v1). We use its analytic construction and the [signed multipacket estimates](https://github.com/eliottcassidy2000/math/blob/ce32def2470f6c816739ee5d3ca70d6b1e07170c/research/riemann-selberg-signed-packets-zero-patterns-and-constants.md) as inputs, not a new Lean verification or a claim about Dirichlet or automorphic GRH. That note produces nearby simple zeros and clusters counted with multiplicity. Keeping **continuous** rather than rounded packet amplitudes makes the prescribed zeros and their multiplicities exact.

## Statement

Set β=9/16. Fix any finite set of distinct complex offsets w_j, stable under conjugation, with prescribed positive multiplicities m_j constant on conjugate pairs. Under the same construction estimates, for every sufficiently large N one may choose a degree-25 entire output whose zeros at β+w_j/log N have **exactly** multiplicities m_j. More generally one may prescribe any fixed finite set of jets of the function
`F_N(β+w/log N)/ζ(25(β+w/log N))`
at the offsets, provided the data respect conjugation. Prescribing its first nonzero derivative after m_j zero conditions gives exact multiplicity. The cutoff N may depend on all data; this does not classify any other zero or permit offsets moving arbitrarily with N.

## Replace packet rounding with fixed addresses and variable marks

Choose H slope marks b_i in [16,19], fixed independently of N. In each original prime window (N^b_i,N^b_i+N^(4b_i/5)] choose M_i=ceil(K N^(β b_i)) primes with K fixed and large. They exist on the assumed prime count, uniformly for this finite set of slopes. For each real parameter vector c in a fixed compact ball, use the *same* primes and assign their local parameter t_i=−c_i N^(β b_i)/M_i. Choose K larger than all absolute c_i in the ball. This keeps |t_i|<1 and makes the packet's summed first coefficient exactly −c_i N^(β b_i), without any rounding error in c.

The weighted prescribed norm is bounded uniformly by a constant times N^−3/5. Two packet primes still have product above N^25, so below that cutoff only the unmarked coefficients at k^25 and the marked coefficients t_i at p k^25 occur. The same Mellin majorants apply, with |t_i|≤1 and M_i=O(N^(β b_i)); each small-window approximation now sums a bounded real multiplier instead of a fixed sign. Thus on fixed compact w-disks the normalized functions G_N(w;c) have
```text
G_N(w;c)=1−Σ c_i exp(−b_i w)+O(N^−5/2),
```
uniformly in c. Indeed the original s rectangle contains every such compact w-disk for N large. The normalizing ζ factor is separated from zero there, as Re(25s)>1. Cauchy's integral formula gives the same error order for each of any fixed finite list of w-jets at the prescribed points, by enlarging the w-disks first. No differentiability with respect to c is needed below.

For each fixed N these jets are continuous in c. The prescribed sequence is continuous in the weighted norm, and §3's contraction has a common Lipschitz constant less than one, hence its fixed point varies continuously with the input. The weighted measure and the traced Mellin tests in §5 are bounded linear maps on that norm after the correction; their bounds are uniform for s on each compact subrectangle for fixed N. This gives continuous values and, by Cauchy's integral, continuous jets. The local unit-circle property holds for every real choice of c in the ball, not just for the model point.

## Hermite interpolation, then a finite-dimensional correction

Let r_j be the number of consecutively prescribed derivative orders at w_j, beginning with the value, and let H=Σr_j count both members of every conjugate pair. Set
```text
b_i=16+i/L,  i=0,…,H−1,
```
where L is an integer large enough that the slopes fit in [16,19] and the distinct w_j give distinct z_j=exp(−w_j/L). These z_j can be kept real at real w_j, and conjugate at conjugate offsets. The model is 1−exp(−16w) Q(exp(−w/L)) with a real polynomial Q of degree <H.

The real linear map A from the H coefficients to the nonconstant part of the H real jet constraints is invertible. Over the complex numbers this is ordinary Hermite interpolation at the distinct z_j: the composition map has nonzero derivative there and the prefactor never vanishes, so multiplying and changing variables are invertible triangular operations on each jet. The zero kernel is also immediate from divisibility by ∏(z−z_j)^(r_j). Conjugation descends this isomorphism to real coefficients and real-compatible data. Choose the model coefficients c* hitting the target J exactly.

For a fixed closed ball of radius ε>0 around c*, write the actual data as J + A(c−c*) + E_N(c), with E_N continuous and sup norm O(N^−5/2). Select K after fixing this ball. For large N the map c ↦ c*−A^(−1)E_N(c) sends the ball to itself. Brouwer gives a fixed point, and at that point the actual jet data are exactly J. In particular imposing the first m_j jets to vanish and setting the m_j-th derivative to 1 gives exact multiplicity m_j at the chosen point. There is no assertion of unique coefficients, independent choices on infinitely many offsets, or a modified formal proof.

## Which marks do the work?

* [Marked Selberg reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/dcf0be344ea897f276b96977549c3a6b97bf518c/abstract-concepts/selberg-critical-reconstruction-to-euler-product.md) separates the global inverse from control of a single prime coefficient. Here the reserve makes the local bound uniform over an entire parameter ball; it is not obtained from an approximation at its center.
* The [finite Delsarte/Beurling–Selberg packet](https://github.com/eliottcassidy2000/math/blob/f155940d12450601fafa2629b551b0abe7a84114/07-reflections/cyclotomic-delsarte-beurling-selberg-magic-codex-20260628.md) distinguishes contact zeros from freely tunable mass. Here interpolation targets a contact jet; the nonlinear correction is what moves the genuine analytic data onto it.
* The [marked Pell two-read reflection](https://github.com/eliottcassidy2000/math/blob/f155940d12450601fafa2629b551b0abe7a84114/research/collatz-pell-225859-first-folded-relay-two-marked-reads.md) retains a named orbit address rather than only its squared read. Here distinct exponent addresses make A invertible; grouping equal scales or discarding the signs invalidates that step. Indeed with all c_i≥0, a nonzero one-sign model has a unique real zero, and the triangle inequality rules out any complex zero strictly to its right.

All these distinctions are typed by the observation retained. The construction’s exact zero placements would still be statements about the full Selberg class only.
