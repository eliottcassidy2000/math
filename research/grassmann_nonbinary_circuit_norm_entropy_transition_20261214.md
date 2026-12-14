# Nonbinary circuit norms have an entropy transition before strict alternation

Fix any prime power q≥3. On the length-m Grassmann image circuit compare the original two-plane chart with the complementary chart using the same full norm. At a field-sized precision step p^(fa) with q=p^f, divide the difference of base-p log image sizes (original minus dual) by f and call it L_m(a). Write

    H(t)=−t log t−(1−t)log(1−t),
    H(theta_q)+theta_q log q=log(q−1),  0<theta_q<q/(q+1).

For all sufficiently large m there is a window of width O_q(log m) centered at a≈theta_q m such that:
* after the first nonzero step, the difference is **positive** below that window;
* above the window, through a=m, the sign is **exactly (−1)^(m−a)**;
* after a=m, the difference stays positive.

In particular the number of sign reversals, counting between nonzero comparisons, is **(1−theta_q)m+O_q(log m)**. Thus alternation is unbounded for **every fixed field**, not only F2. For q=3 the fraction tends to 0.8107103751. For q=4 it is exactly 2/3, because H(1/3)+(1/3)log 4=log 3. At primes between field-sized steps the log difference is affine; interpolating cannot add reversals. The first two field-sized steps a=1,2 are respectively tied and negative in our original-minus-dual convention, by the [first-layer theorem](https://github.com/eliottcassidy2000/math/blob/0b7ef6d9c6302d16e2ae183223c601ae97b3ff5b/research/grassmann_circuit_two_plane_prime_power_norm_histogram_20261214.md). This is a finite marked action, not an absolute-shtuka claim.

## A coefficient race, not an extrapolation from q=2

Use the [closed signed orbit polynomial](https://github.com/eliottcassidy2000/abstract-structures/blob/9978f02717e4dc04b9d951d210ef6ff56fe33748/abstract-concepts/grassmann-binary-circuit-sharp-smith-alternation.md). Set Q=q^(m−1), C=(q−1)^(m−1)(Q−1). Its polynomial R(y) has stabilizer dimension as exponent, and L_m(j+1)=[y^j]R(y)/(1−y)^2. With A=(1+qy)^m/(1+y)^2 and B=(1+qy)(1+y)^(m−2), direct substitution gives

    (−1)^(m−1)(q−1) R(−y)/(1+y)^2
       = y A + Q(A−B) + (−1)^(m−1) C y(1+qy)/(1+y)^2.

The last term, when converted back to the original sign convention, contributes C((q−1)j−q)>0 for every j≥2. Its coefficient magnitude is between C and O_q(m C) for 2≤j≤m−2.

For 0≤j≤m−2, expand (1+qy)^m=((1+y)+(q−1)y)^m. All contributing terms are positive. Termwise comparison gives the precise bounds

    ((m−j)(m−j−1)/(m(m−1))) binom(m,j) q^j
        ≤ [y^j] A ≤ binom(m,j) q^j.

Indeed, the coefficient term at r≤j before weighting by (q−1)^r compares binom(m−r−2,j−r) with binom(m−r,j−r). Their ratio is (m−j)(m−j−1)/((m−r)(m−r−1)), ranging between the displayed multiplier and 1. Summing the comparator gives binom(m,j)q^j. Also 0≤[y^j]B≤q binom(m,j). Consequently the absolute coefficient of yA+Q(A−B) is at most Q times a polynomial factor in m times binom(m,j)q^j. For j≥epsilon m it is **positive** and at least Q times binom(m,j)q^j divided by a polynomial factor, because the B term is exponentially smaller than A, and the coefficient of yA is nonnegative.

The standard binomial entropy bounds place binom(m,j)q^j between exp(m F(j/m))/(m+1) and exp(m F(j/m)), with F(t)=H(t)+t log q. The correction has exponential rate Q(q−1)^m, up to polynomial factors. F increases strictly through its unique intersection theta_q with log(q−1), and remains above log(q−1) afterward (its endpoint log q is strictly higher). The intersection has nonzero slope. Therefore for a sufficiently large fixed constant multiplying log m, the correction dominates on one side and the positive transformed main term dominates on the other. Undoing the substitution gives the signs in the theorem. This covers through j=m−2; the final step a=m and all remaining steps are positive by the exact [stabilized difference formula](https://github.com/eliottcassidy2000/math/blob/0b7ef6d9c6302d16e2ae183223c601ae97b3ff5b/research/grassmann_circuit_two_plane_prime_power_norm_histogram_20261214.md). Only O_q(log m) steps can have an exceptional comparison, so the reversal count follows.
