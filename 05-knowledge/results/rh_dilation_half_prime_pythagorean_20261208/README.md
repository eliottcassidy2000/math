# Half-prime tests and the Pythagorean dilation margin: from 4/3 to 5/4

This extends the [prime-area and reciprocal-quartic note](../rh_mobius_quartic_prime_area_20261208/README.md), the [first-prime lower bound](../grh_first_prime_lower_bound_20261208/README.md), and the [9/4, K6, and signed matrix calculation](../factorization_9_4_hexagon_19_20261208/README.md). The latter distinguished a ratio of counts, the two-odd Collatz multiplier (3/2)^2, and a transfer matrix spectrum from an algorithmic matrix-multiplication exponent. The use here is again exact composition and a two-coordinate norm, not an exponent claim.

Write A(X)=sum_(p<=X)(X-p)log p and D_r(X)=A(rX)−r² A(X), r>1. We prove that **for every fixed r>=5/4, eventual nonnegativity of D_r is equivalent to RH**. On RH the eventual bound can be taken simultaneously for all r>=5/4. This improves the simple 4/3 cutoff using only 24 ordinate enclosures and interval arithmetic. We do not prove the signs unconditionally.

## 1. Only the scaled prime knots are needed

The upward slope jumps of D_r occur at p/r, with jump r log p; the downward ones occur at p, with jump −r² log p. In each open interval between consecutive scaled primes p/r the first term is affine and the second term concave. Thus D_r is at least the chord between the endpoint values, even if there are negative slope jumps inside. Checking D_r(p/r)>=0 for all large primes p is therefore exactly equivalent to checking D_r(X)>=0 for every sufficiently large real X. Coincident knots do not affect the argument.

For r=2, every knot except that from p=2 is a **nonintegral half-integer**; the integral prime knots are the wrong sign and do not need checking. This is an exact two-rail geometry on the half-integers, not an assertion that the half-grid is a ring under multiplication. For r=a/b in lowest terms one can avoid all real height interpolation: the test point is bp/a, and

    b² D_(a/b)(bp/a)
      = sum_(q<=p) b²(p−q)log q
        − sum_(q<=bp/a) a(bp−a q)log q.

Thus the discrete sign is an exact comparison of two products of prime powers with integral exponents. For doubling the shared low-prime coefficient becomes 3q−p. No unproved prime-gap approximation is used in reducing the inequalities to these products.

For every fixed r>1, the sign, if eventually true, forces RH. The window associated with D_r(X)/(rX) has Mellin multiplier (r^s−r)/(s(s+1)); it cancels the pole at 1 and cannot cancel a zero with 1/2<Re(s)<1. As in the previous Landau argument there are no real singularities on that interval. Eventual one-sidedness therefore forces the necessary abscissa.

## 2. The two Pythagorean legs on a zero lane

On RH, a conjugate pair of zeros acts on its two real coordinates by the dilation matrix

    M_gamma(r) = sqrt(r) Rot(gamma log r).
    M_gamma(rs) = M_gamma(r) M_gamma(s).

The centered read subtracts r times the identity. Let z=sqrt(r). After division by z, its norm has two exact squared legs:

    |exp(i gamma log r)−z|²
        = (z−1)² + [2 sqrt(z) sin(gamma log r/2)]².

The first is radial and the second angular. Treating both legs as simultaneously worst case discards the phases of the measured zero pair. The algebra is the same real two-channel structure as the earlier signed 9/4 turn, without identifying the mod-19 phase with a zeta ordinate.

There is a second, physical composition law:

    D_(rs)(X) = D_r(sX)+r² D_s(X).

In particular D_(9/4)(X)=D_(3/2)(3X/2)+(9/4)D_(3/2)(X). The former is two marked steps of 3/2, not a new sign proof. For normalized area the same formula just telescopes, preserving the intermediate height.

## 3. The 5/4 margin, with a replayable interval certificate

Use C=2+gamma_E−log(4pi)=sum_rho |rho|^(−2) on RH. The prime-square correction contributes leading bias (2/3)(r−sqrt(r)) to D_r(X)/(r X^(3/2)). The zero sum subtracts at most

    sum_rho |r^rho−r|/|rho(rho+1)|,

and |rho(rho+1)| >= |rho|². Dividing by z, the crude bound on the zero sum is (1+z)C. This already gives a strictly positive margin for r>=4/3.

For 5/4<=r<=4/3 use the first 24 positive ordinates gamma_j (and their conjugates) with intervals of radius 10^−5 about the recorded decimals. These are small enclosures from the [Odlyzko tables](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1) and the [Platt-computed LMFDB zero data](https://www.lmfdb.org/zeros/zeta/Source); see [Platt's isolation paper](https://research-information.bris.ac.uk/ws/files/78836669/platt_zeta_submitted.pdf). The replay checks what follows from the enclosures; it does not recompute the zeros. For each included pair the phase resolves part of the crude bound. The continuous gap, in units after division by z, is at least

    g(r)=(2/3)(z−1) − (1+z) C
          + sum_(j=1..24) [2/(gamma_j²+1/4)]
                    * [(1+z)−|exp(i gamma_j log r)−z|].

All omitted pairs are bounded by the crude factor and already paid for in C. No tail extrapolation or independence hypothesis is used.

The companion code uses outward-rounded interval arithmetic with denominator 10^18, Taylor enclosures for log and cos, and integer square roots. It lower-bounds g by more than 0.000574 on the grid r=1.2500,1.2501,...,1.3333, using C<0.046192. For the continuous extension, g is 6-Lipschitz here: the derivative bound for each bracket is at most gamma_j/r+1, all ordinates are below 88, and the selected weights sum to at most C<0.047. The remaining derivatives cost less than one. Every r in the desired interval is within 0.00005 of a grid point, leaving a certified positive margin of more than 0.00027. This uses only coarse ordinate enclosures; refined digits are not the source of the margin.

The explicit formula remainder and the prime-square asymptotic are uniform on the compact dilation interval. For all unbounded r>=4/3, uniformity follows directly from the earlier area bounds: the area deficit (X²/2−A(X))/X^(3/2) lies between 2/3−C−o(1) and 2/3+C+o(1), uniformly once its argument is large. Subtracting the two deficits gives D_r(X)>0 for all r>=4/3 once X is large, since sqrt(4/3)(2/3−C)>2/3+C.

The same argument and positive kernel from the preceding note transfer to the unweighted integrated pi−Li version at each fixed r in this range. The half-prime reduction applies to the weighted piecewise linear area, not automatically to that unweighted read with its smooth logarithmic background.

**Remaining direction.** We have a smaller dilation window, a sharp discrete list of where an unconditional proof must act, and a concrete two-leg estimate. Proving the finite-product inequality for all sufficiently large prime knots, or forcing the quartet defect to vanish, still requires an arithmetic input controlling the zeros above any verified height. The phase certificate is an RH implication, not that input.
