# One ramified algebraic probe: exact rank and width boundaries

The [sharp rational read](https://github.com/eliottcassidy2000/math/blob/dffdcc29cfe848ea7634263e1629bb4c9624d31c/research/marked_smith_exact_rational_probe_rank_threshold_20261215.md) uses a rational evaluation base. A base of the form used by a comparison at a named prime, z=p^(r/s), gives independent protection from rank and from exponent width.

Let p be prime, r,s positive coprime integers, A=p^r, z=A^(1/s). Compare rank-n multisets of integer exponents supported on a known interval of integer width W. Then one exact value of Σ z^e distinguishes the multisets **if and only if n≤A or W≤s**. In particular, choosing z=p^(1/W) when W≥1 works at arbitrary rank, while choosing A≥n works without a width bound. These are queried-spectrum statements, not order reconstruction.

## Proof

A common shift places all exponents in [0,W]. For any signed difference polynomial P, equality of the read is equivalent to divisibility by x^s−A. Indeed v_p(z)=r/s, so the denominator of the valuation forces the degree of Q_p(z) to be at least s (ramification index is a multiple of s); the exhibited polynomial gives the reverse bound. Equivalently the one-slope Newton polygon gives the same irreducibility. Equal rank gives P(1)=0, so every nonzero collision has width at least s+1.

For rank, write P=(x^s−A)Q. Since A>1, Q(1)=0, hence Q has both positive and negative coefficients. Order the coefficients separately in each residue class modulo s. The first negative coefficient in any class containing one contributes at least A to the positive coefficient mass of P, since its predecessor is nonnegative. The coefficient one step of length s after the last positive coefficient in any class containing one contributes at least 1. If these two locations coincide the contribution is at least A+1, otherwise the two contributions add. Therefore rank is at least A+1. The polynomial (x^s−A)(x−1) attains both bounds simultaneously. Padding with common exponents yields every larger rank.

## Three refinements

- **What the read stores.** Reduce P modulo x^s−A. The coefficient at i is the base-A evaluation of the subsequence of coefficients with exponents i mod s. These s integers are independently recovered from the exact algebraic read. This is not a folded packet of plain residue counts: it also stores powers of A within each class. The collision is a carry cancellation with total mass zero.
- **If moments are also supplied.** If orders 0 through h−1 are known, divisibility is by (x^s−A)(x−1)^h. The first allowable width is exactly s+h with enough rank. At that width the least collision rank is half the coefficient 1-norm of this product, since all equal-width differences are integer multiples of it. In the separate-bands range s>h this rank is (A+1)·2^(h−1). This is the first-width law, not an unrestricted-rank claim at moment order h.
- **Finite precision.** After the common shift to [0,W], any nonzero difference obeys |P(z)|≥(2n z^W)^(−(s−1)): its nonzero algebraic norm is an integer, and each other conjugate is bounded in magnitude by 2n z^W. This is a sufficient separation for arithmetic interval verification, not an optimal bit bound. It does not supply a bound on the width of Project 11's quotient.

## Structural test

A CRT fold sees the sum in a coordinate class; a ramified evaluation sees a weighted sum within each class. Increase s before evaluating if a width bound is known. If only rank is bounded, increase A instead. Conflating those two lengths loses the exact threshold even though both descriptions use the same Laurent polynomial.
