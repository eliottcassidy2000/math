# Conditional Euler coupling of surviving rational Collatz cusp numerator and carry

Independent [weighted survival proof](https://github.com/eliottcassidy2000/math/commit/2fc6fe63d9ef612f4a203491418661902c620bdd) agrees with Shannon/Fermat's 2^(-rL) law. Retain two named registers rather than summing them: positive odd numerator a and reduced lift carry j=k/2^L. Conditional on nonintegral cusp survival to L under initial r-th atom mass (r>1), their joint limiting law as L→∞ is
    Pr(a,j) ∝ a^(−r) j^(−r) c(aj),
    c(M)= (1/2) Π_{q odd}(1+1/[q(q−1)]) × Π_{q odd|M} β_q,
    β_q=(q−1)^2/(q²−q+1).
Indeed for fixed a,j the denominator b>2^L j is odd and coprime to aj; its tail weight is 1/(b^r φ(b)). The mean of b/φ(b) on that restricted set is c(aj) by the divisor expansion b/φ(b)=Σ_{d|b} μ²(d)/φ(d), and a uniform O(X^(-r)) tail bound permits summing by dominated convergence. Thus the scaled tail at fixed a,j is c(aj)/(r j^r), times a^(-r) and the common normalization.

This is an exact Euler product law on valuations. At odd prime q set t=q^(−r). For exponents (u,v)=(v_q(a),v_q(j)), the local weights are 1 at (0,0), β_q t^(u+v) elsewhere, independently across q. Local normalizer Z_q=1+β_q[(1−t)^(-2)−1]. At q=2 the numerator has exponent zero and the carry exponent is geometric with tail 2^(-rt); independent of all odd-prime pairs. So Fermat's excess barrier lifetime fits as the dyadic coordinate of this same marked distribution.

**Strict attractive coupling:** the two inclusion indicators I=1_{u>0}, J=1_{v>0} have covariance
    Cov(I,J)= β_q(1−β_q)t² / [ Z_q²(1−t)² ] >0.
Because beta is less than one, a prime dividing the numerator makes it genuinely more likely to divide the remaining carry; the two registers are not independently sampled Euler products. This is exactly a shared prime-factor occupancy effect: paying the local coprimality cost once makes the second exposure cheaper. Their marginal exponents conditioned on positive inclusion are geometric with ratio t.

The normalized seed height K/b=(2^L j)/b is independent of this entire countable marked pair in the limit: height <=s changes the denominator tail start to 2^L j/s, multiplying each fixed a,j limiting mass by s^r; uniform domination gives the same result jointly. Thus height is Beta(r,1), independent of all limiting numerator/carry valuations; this extends Fermat's height/excess result to every odd-prime address.

All limits are successive residue-average then L→∞; initial atom weighting, not final actual trajectory brightness. No Collatz descent implication.

Connections: [Terras boundary census](https://github.com/eliottcassidy2000/math/commit/3016c04746ef2ebbc4f31815056ae9e7b8d99247), [Ferrers doubling-sandwich](https://github.com/eliottcassidy2000/math/commit/6196ebf52347bead751a116e470f25c0e304eb73), [signed Collatz anti-hedgehog](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37). A shared divisor cost generates exact interdependence even when primes are averaged over residue classes.
