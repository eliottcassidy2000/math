# Carry parity on alternating rows has an oscillation and a square-base resonance

The [single-row variance calculation](https://github.com/eliottcassidy2000/math/blob/2ebceac55d269dcc356705ae719c64a8f63045a7/research/erdos-gilbreath-prime-base-row-clock-and-largest-variance.md) highlights the odd-base middle digit and the binary alternating digits. Their **parity** laws look different. The repeated odd middle digit has a positive explicit bias. The alternating binary row has bias of alternating sign in a nonperiodic oscillation, with an envelope of order 2^(-k/2) for k digits. Across general bases, alternating complementary digits can also give a genuinely defective transition, for example base 9 with digits 1 and 7, which adds a linear prefactor to parity mixing.

## Borrow transfer at −1

Choose J uniformly from 0,…,M and let V be the number of borrows incurred in M−J. With digits read low to high, the signed matrix for a digit d in base q is

    T_d = [[d+1, −(q−1−d)],
           [d,   −(q−d)  ]].

The rows are incoming borrow, columns outgoing borrow. The first column counts choices of J's digit with outgoing borrow zero and the second counts choices with outgoing borrow one with a minus sign. Start and finish in state 0; this exactly enforces 0≤J≤M. Thus the signed parity bias is the (0,0) entry of the digit product divided by M+1, without discarding the endpoint conditioning. For prime q it is also the parity of v_q binom(M,J), by the carry rule.

For odd q and repeated middle digit d=(q−1)/2, T_d has trace 0 and determinant −q, so T_d²=qI. The numerator is q^(k/2) for even k, and (q+1)/2 times q^((k−1)/2) for odd k. The denominator is (q^k+1)/2. In particular no oscillation occurs for this extremal-variance row.

## Complementary digits and a Jordan case

Now repeat the pair d,e=q−1−d, low digit first, for m pairs (k=2m). Put t=d−e and L=T_d T_e. The parity numerator u_m=(L^m)_(0,0) obeys

    u_0=1,  u_1=(d+1)(e+1)−e²,
    u_(m+2)=(2q−t²)u_(m+1)−q²u_m.

The row denominator is 1+(d+qe)(q^(2m)−1)/(q²−1). This is just Cayley–Hamilton: tr L=2q−t² and det L=q². Its discriminant is t²(t²−4q). Nonzero |t|<2√q gives a complex conjugate pair of magnitude q; |t|>2√q gives two distinct negative real roots. Equality t²=4q gives a **non-scalar** repeated negative root: the upper off-diagonal is −(d+1)t, so the matrix has an actual Jordan term. In base 9, d=1,e=7, the result is exactly

    u_m = (−9)^m (1+8m/3).

This is a composite-base carry resonance, not the valuation of a binomial coefficient at base 9. If q is an odd prime, the equality cannot occur.

## Binary nonperiodic oscillation

For binary d=0,e=1 we have u_0=u_1=1, trace 3, and determinant 4. In exact form,

    u_m = 2^m [cos(mθ) − sin(mθ)/√7],   cos θ=3/4.

The normalized parity bias is u_m/[1+2(4^m−1)/3]. It takes each sign infinitely often. Indeed θ/π is irrational: if e^(iθ) were a root of unity, its sum with its inverse, 3/2, would be a rational algebraic integer and hence an integer. Irrational rotation is dense on the circle, so the trigonometric factor is bounded away from zero along infinitely many visits to each side. Thus the envelope is attained in magnitude along subsequences but is not an asymptotic equivalent with a fixed sign. This differs from the [whole-cone parity bias](https://github.com/eliottcassidy2000/math/blob/da03129b1104db8818598419bb8bb8b976b49a98/research/nemenyi-gilbreath-odd-base-pascal-ledger-carry-parity.md), which averages over rows and does not reveal the oscillation. These are Pascal register laws, not laws for prime-gap magnitudes.
