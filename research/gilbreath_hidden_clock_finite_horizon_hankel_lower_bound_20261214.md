# Finite-horizon hidden-state lower bound for the Gilbreath clock

Start from [Hadamard's exact hidden-clock formula](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) and [the reciprocal handoff rank check](https://github.com/eliottcassidy2000/abstract-structures/blob/b37edfc3eee31fe21dfff03eea35f83e0f0cca0c), which distinguishes a visible trace from linear probes of its missing mark. The qualitative obstruction sharpens to a linear finite-horizon bound. A parallel [rational finite forecast proof](https://github.com/eliottcassidy2000/math/commit/0edeb1306bc652f105364fe98d02837c830e51c9) reaches the same witness size; the transcendental/field extension and perturbation certificate below add separate scope.

For the iid cap-two tape, assume the odd mass is 1/2 and write u=1−2q, where q is the conditional mass of height 2 among even inputs. Take rational u in (−1,1) excluding 0 (the same conclusion holds for transcendental u in this interval). Put S=2^R, P=2S. **Any time-homogeneous hidden Markov model agreeing exactly with every prefix law up to length 4S−1 needs at least 2S states.** The observed parity sequence is still iid fair. This is an exact finite probability comparison, not an approximation lower bound, and no HMM assumption is made about prime gaps.

## Every primitive dyadic mode is present

Let f_s(n) be the conditional chance of height 2 at time n+s after n initial zeros. For a dyadic lag s, write n=l or n=l+s modulo 2s with 0≤l<s. Hadamard's formula gives
```
 f_s(l+s)−f_s(l) = B_s (u−1) u^(2^popcount(l)),
 B_s = (1−p)^(s+1)/2,  p=1/2.
```
Indeed the mask count at l has the extra top bit and the count at l+s does not. For a primitive (2s)-th root ζ, a Fourier coefficient of f_s is therefore a nonzero scalar times
```
 A_s(ζ) = ∑_(l=0)^(s−1) u^(2^popcount(l)) ζ^l.
```
For nonzero rational u, this polynomial in ζ has rational coefficients and degree <s. The cyclotomic polynomial z^s+1 has degree s and cannot divide A_s. The same argument applies at any tested order for algebraic u whenever z^s+1 stays irreducible over Q(u); in particular it works at every dyadic order if [Q(u):Q] is odd, since [Q(ζ):Q] is a power of two. For transcendental u, view A_s(ζ) instead as a nonzero polynomial in u over the algebraic numbers: its degree-one coefficient is 1, contributed only by l=0. Thus *all* primitive modes, not just one mode proving least period, are present. More generally the exceptional u are contained in a countable set of algebraic roots, explicitly given by these polynomials; no assertion of failure at those values is made.

## A finite observable rank witness

Form a matrix with 0≤i<P indexing rows and (j,s) indexing columns, where 0≤j<s and s=1,2,4,…,S. Its entry is the probability of the event
```
 the first i+j outputs are zero, and output i+j+s equals 2.
```
These events only use prefixes of length at most P−1+S−1+S+1=4S−1. If a=P(X=0), the entry is a^(i+j) f_s(i+j). Strip the nonzero row and column factors a^i and a^j. At lag s the s columns are consecutive shifts of a word of period 2s, repeated on the P-grid. Projecting onto primitive order-2s modes multiplies a square Vandermonde matrix of the s distinct primitive roots by nonzero modal amplitudes. Thus these s columns span the whole primitive fiber modulo lower orders. Induct upward from the constant column (use the probability of i initial zeros without a terminal height read, which normalizes to the all-ones column). Each previous lag already spans all lower Fourier axes. This supplies all primitive modes of orders 2,4,…,P, together with the constant axis. The rank is exactly P. In an HMM with state dimension d, write Q for the zero-symbol matrix, M for the total transition and R for the height-two matrix: the raw entry factors into row π Q^i and column Q^j M^s R 1. The extra constant column factors with terminal column 1, so d≥P from the finite law alone. The same proof, using the odd-event read, applies when the odd bias 1−2p is rational nonzero or transcendental and the zero mass is positive.

## Explicit tolerance for rational input laws

Let U be a common denominator of the three input atom probabilities and H=4S−1. The exact P×P witness matrix including the constant column has entries in U^(−H) times the integers, since each event is a union of input words of length at most H. Its nonzero determinant therefore has magnitude at least U^(−HP). Each of the other singular values is at most P by the entrywise unit bound, so the smallest singular value is at least U^(−HP)P^(−(P−1)). Consequently even an approximate d-state model with total-variation distance less than U^(−HP)P^(−P) at horizon H must have d≥P: every marginal event entry changes by less than that amount, and the operator norm of the matrix error is less than the smallest singular value. This is deliberately a small finite certificate, not a sharp approximation threshold.

For a finite spot check at u=1/2, all 511 primitive evaluations through s=256 are nonzero even after reducing modulo 65,537; the proof does not depend on this reduction. Matching the parity projection alone still needs only one state. Matching the exact integer-lift probabilities is what incurs the rank cost.
