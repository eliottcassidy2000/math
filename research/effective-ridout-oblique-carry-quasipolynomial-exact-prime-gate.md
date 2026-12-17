# Oblique Witt cuts have an exact all-prime quasipolynomial gate

This extends the [polynomial tail for separate grid-aligned cuts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a082312e6fd6b499e675de6b297087d7965c07f3/sources/effective-ridout-all-depth-eventual-prime-polynomial-and-exact-gate.md) to any fixed finite set of rational linear cuts, including overlapping and off-grid ones. It is a fixed-(degree, depth, cuts) statement, complementary to the [oblique first-order facet score](https://github.com/eliottcassidy2000/absolute-shtuka/blob/15e083335b58d53041c89c46b1636c60e07b5422/sources/effective-ridout-witt-oblique-facet-primitive-score.md) and [large-degree residue switches](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d74316362343064e19e35df5c6270332ce6c4bc/sources/effective-ridout-oblique-off-grid-prime-switch-and-residue-compiler.md). The global descent step remains outside this lattice model.

## One additional finite carry per cut

Let m slots have weights 1,p,…,p^r and fixed total eL for L=p^r. Let the scaled slot weights be t_i. Clear denominators in each strict rational cut to obtain `sum_i W_i t_i < E L` with fixed **signed** integer W_i and integer E. Write t_i=L u_i+s_i with 0≤s_i<L. In the digit transfer for the residual addresses s_i retain, besides the internal carries and total-weight carry, one signed carry c per cut:
```
c' = floor((c + sum_i W_i a_i)/p),
a_i = output digit in slot i at the present level.
```
Start at zero. The final c is exactly floor((Σ_i W_i s_i)/L); this follows by telescoping the digit recurrence, including for negative weights. The cut becomes `Σ_i W_i u_i + c < E`. The discarded fractional remainder in [0,1) cannot change this strict integer comparison. These extra registers need no constraint of zero low digits; only the total-weight carry has that condition. Each |c|≤1+Σ|W_i| on every level and every p≥2. The coarse-exponent weights at the end of the transfer therefore depend only on a bounded state and the prescribed integer parameters.

Fix incoming and outgoing carries. Use the individual bounded digits, not a distributional approximation: each ranges from 0 to p−1, internal carry equations are affine with constant variable coefficients, and every cut recurrence is the pair of linear inequalities
```
p c' ≤ c + sum_i W_i a_i ≤ p c' + (p−1).
```
So each transition count is a one-parameter Presburger lattice count in p, with p occurring only in affine right-hand sides. By [Woods's counting theorem](https://arxiv.org/abs/1211.0020), with effective polyhedral/generating-function methods as in [Verdoolaege–Woods](https://arxiv.org/abs/math/0504059), it is eventually quasipolynomial. Sum and multiply along the finite digit transfer to get the same conclusion for the full cut count. At stage j there are m j digits and the one total-digit equality, so the transition grows at most as p^(m j−1); every residue constituent of the final count has degree at most m r(r+1)/2−r. This is a degree bound, not a common period bound for unbounded facet coefficients.

## Exact prime decision

Choose a common eventual period M of the counts. For each invertible residue modulo M there are arbitrarily large primes by Dirichlet, so decide the tail sign of the corresponding polynomial difference A−dR (or eventual monotonicity of A/R using its derivative numerator). Check remaining bounded primes and every prime dividing M. In the increasing case use the first prime in the residue tail; in the decreasing case the endpoint is its rational limit. This gives a terminating decision for the strict all-prime gate and an exact infimum/attainment test. It makes no efficient prime-gap bound or claim of a single two-candidate bracket across all residues.

## Smallest-form example of two nonconsecutive minimizing primes

At depth two with two slots, take e=1 and the off-grid strict cut t₁<p/3. At total p a slot weight 0 or p contributes two pairings at those endpoints, and every interior first weight contributes one, so
```
A = p+3,             R = ceil(p/3)+1.
```
For p≡1 mod 3 the ratio is 3−2/(k+2) at p=3k+1; for p≡2 mod 3 it is 3−1/(k+2) at p=3k+2. Both rise within their progression. Their first primes are 7 and 2 respectively and **both give 5/2**; the exceptional p=3 gives 3. Thus the minimizing primes need not be consecutive once a single off-grid cut is allowed. This is an actual two-constituent tail, not a fit to a numerical phase diagram.
