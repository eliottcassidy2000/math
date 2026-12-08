# A compact 4–5 filter for the prime-area sign

This follows the [5/4 dilation and scaled-prime test](../rh_dilation_half_prime_pythagorean_20261208/README.md) and the [reciprocal quartic](../rh_mobius_quartic_prime_area_20261208/README.md). The new result is a finite-scale averaging filter that preserves every off-line pole, resolves simultaneous clock aliases without an unknown zero spacing, and reduces the resulting sign test to a boundary with only 2N−1 families of prime knots.

## Archive cross-reading

A reproducible pseudo-random selection (index (13i+17) mod the number returned, i=1,...,8) from eight small archive searches on 4 and 5 returned [the golden quintic and augmentation representation](https://github.com/eliottcassidy2000/math/commit/a7b958eda7d8f115836d6ee7ebc85d356eae383d), [the unit pentagon inside the Clebsch graph](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a), [Pisano and golden oscillation code](https://github.com/eliottcassidy2000/math/commit/d021f4aa5f1c31caf3bbd40e6ca150ed0203e2dc), [Hadwiger–Nelson and Lonely Runner Fourier probes](https://github.com/eliottcassidy2000/math/commit/b90753aff689c5dd1924eaf06eb0f4de9f7c0438), [the half-point Collatz escape](https://github.com/eliottcassidy2000/math/commit/9e6e8781adde0aa69a4152368160c2e4f826a818), [doubling-invariant circulant tournaments](https://github.com/eliottcassidy2000/math/commit/e399906e950d179f6a618d2ef2ca902a78aeccf5), [the 3-4-5 square-sum/Leech births](https://github.com/eliottcassidy2000/math/commit/fa3552cfb280e1279fd054cb18419c5f0efccad3), and [two-octave Collatz memory](https://github.com/eliottcassidy2000/math/commit/378a9b6390bce3cf4bde7af989b255e2feeb6f85).

The useful pieces are phase versus entry time (Pisano), polynomial responses of repeated phases (quintic), Fourier multipliers of shift sets (distance graphs), and cancellation of matched interiors while retaining a coarse mean (two-octave memory). The boundary in the square-sum birth work is a useful warning: a pruning boundary is not automatically the boundary of the full graph. Here the cancellation is checked on the full signed coefficient table, not assumed from an analogy.

## 1. Preserve the prime-square bias and remove both clock aliases

For any fixed r>1 write

    P_r(X) = [A(rX)−r² A(X)]/(rX),
    b_r = (2/3)(r−sqrt(r)),
    c_ij = 4^i 5^j,
    U_(r,N)(X) = (1/N²) sum_(0<=i,j<N) c_ij^(-1/2) P_r(c_ij X).

This averages the **normalized** prime reads; the sign in the displayed unnormalized U is the same. Define K_N(z)=(1+z+...+z^(N−1))/N. The Mellin multiplier of this finite fold is

    K_N(4^(s−1/2)) K_N(5^(s−1/2)).

For the transform truncated below X=1 there can also be terms from changing the lower integration limit; those are entire and irrelevant to any pole. On the critical line, each K_N is an average of rotations and has modulus <=1. At height gamma!=0, the two rotations cannot both be the identity, since that would give a rational relation between log 4 and log 5. Thus the multiplier tends to zero at every nonzero critical ordinate. At s=1/2 it equals 1, so it leaves the prime-square bias exactly intact. This is the key distinction from a zero-mean branch contrast.

All roots of K_N are on the unit circle (and 1 is not a root). Consequently the fold has **no zero anywhere to the right of 1/2**. If there is any zeta zero there, the pole of the prime-only Mellin transform cannot be hidden by the averaging, even if it happens to alias in either one clock. The base window has multiplier (r^s−r)/(s(s+1)), also nonzero at such a zero. No regularity along the real axis has been lost.

Under RH, absolute convergence of the integrated explicit formula gives

    P_r(X)/sqrt(X) = b_r − sum_rho M_r(rho) X^(i gamma) + o(1).

Since zeta has no nontrivial real zero, dominated convergence of the coefficient sum proves the following uniform conclusion: for every epsilon>0 there is a finite N_0 so that for every N>=N_0, and all sufficiently large X, the ratio U_(r,N)(X)/sqrt(X) differs from b_r by at most epsilon. The large-X threshold can even be taken common to N after N_0 is chosen: the original o(1) is bounded uniformly on the entire tail of scaled heights c_ij X>=X. This works for **any fixed dilation r>1**, however near 1; it is a folded sign result, not a claim that the original unaveraged window has that sign at every such r.

An elementary rate under RH is O_r(log log N/log N) for the spectral error. For ordinates of magnitude at most T but at least 1, nearest integers m,n to gamma log 4/(2pi), gamma log 5/(2pi) cannot both approximate with errors smaller than a constant times exp(−C T). If either integer is nonzero, use |m log 5−n log 4|>=exp(−C T) by comparing the distinct integers 5^m and 4^n for positive gamma; if both are zero the lower bound gamma>=1 suffices directly. Then one geometric sum is O(exp(C T)/N). The tail of the absolutely summable coefficients beyond T is O_r(log T/T). Take T a sufficiently small multiple of log N. No Baker bound is needed.

Conversely, eventual nonnegativity of U_(r,N) for **any one fixed pair** r>1, N>=1 forces RH by Landau: the Mellin transform has no real singularity to the right of 1/2, but would have the unremoved nonreal pole. Hence RH is equivalent to eventual nonnegativity for all sufficiently large finite N, and also to the existence of one finite filter with eventual sign. If RH is false, both signs occur beyond any finite bound for every fixed filter (the stronger X^theta oscillation argument from the previous note applies). These statements are for all sufficiently large real X, not for one unmarked sample per octave.

## 2. For r=5/4, only the outgoing boundary can bend upward

Multiply the filtered read by the positive factor rXN². It becomes

    sum_(i,j) c_ij^(-3/2) [A(r c_ij X)−r² A(c_ij X)].

The 5/4 move sends the grid address (i,j) to (i−1,j+1). Where its target lies in the original N-by-N grid, the two coefficients of A(cX) combine to

    c^(-3/2) (r^(3/2)−r²) < 0.

Thus a shared knot is **downward**, even though it was upward before the two readings overlapped. The only positive A terms are on the outgoing boundary of the shifted grid: i=−1 or j=N. There are exactly 2N−1 such addresses. All other slope jumps are downward. Between consecutive primes scaled by one of those boundary addresses the filtered read, after multiplication by rXN², is concave. Thus eventual sign is equivalent to checking only those 2N−1 families of prime knots, not N² independently. The replay verifies the exact address pattern and shows explicit single-clock resonances killed by the other clock. This is the physical payoff of the 4/5 ratio; only the spectral suppression worked for arbitrary r.

## 3. Consequence for the quartic defect and what is still missing

A proof of sign at the outgoing knots for just one fixed filter would force every zero on line, hence make the squared reciprocal-quartic defect zero. The fold cannot manufacture vanishing by filtering out an off-line zero: all its spectral zeros lie on the critical line. It separates a genuine off-line radial displacement from a single-clock angular alias. Conversely the argument producing positivity under RH still invokes that placement of the zeros. It does not prove an unconditional estimate for the shared prime average.

The next arithmetic target is specific: prove the sign on the outgoing 2N−1 knot families using a prime inequality for the shared area, not merely better bounds for phase differences that delete the mean. Positive averaging, exact overlap, and archive symmetries alone do not supply this sign.
