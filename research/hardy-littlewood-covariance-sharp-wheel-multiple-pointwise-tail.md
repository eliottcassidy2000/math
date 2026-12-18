# Sharp wheel-multiple decay for the pointwise covariance sum

For the quadratic digit and parallel-twin CRT sieve forecasts, the one-lag case of [the mixed-box pointwise bound](https://github.com/eliottcassidy2000/math/blob/f7c9f68b8b373ce30872050ea3b3730d72dd3668/research/littlewood-sieve-lag-box-pointwise-wiener-coboundary.md) has the sharp uniform order **1/(Y² log Y)**, rather than the broader O(Y^(−1+ε)) valid for all moment orders. Let W_Y be the product of the allowed primes at most Y. Form the centered order-two sieve moment K. For an integer step s≥1 remove its invariant projection P_s K. Then

    sup_{x, s≥1, H≥1 : W_Y | H} | Σ_{h=0}^{H−1} (I−P_s)K(x+sh) |
          ≍ 1/(Y² log Y).

The lower bound already holds at s=1 and for integer starting points. The result is a deterministic sieve calibration, not a bound on actual prime-pair covariance.

## Upper bound: a prime costs a full period's absolute mass

Expand K as the sum over nonempty finite sets of primes J of the products of local covariance coefficients c_p(x_p). The local profile is the inverse Fourier transform of a_p(k)^2 over nonzero k, where a_p(k)=(2+2cos(2πkd/p))/(p−2)^2 with d nonzero modulo p. On completing the grid including k=0, the inverse transform of the squared numerator is p times a five-point packet, of weights 1,4,6,4,1 on −2d,−d,0,d,2d. The k=0 term that must be removed is the constant 16. Therefore

    Σ_{x mod p} |c_p(x)| ≤ 32p/(p−2)^4 =: U_p.

This estimate also bounds each frozen value when p divides the step. For a term indexed by J, call primes not dividing s active. If none are active, the mixed projection discards the term. Otherwise its orbit period is precisely the product of the active primes (a declared period suffices), and the sum over that period is zero: each active coordinate is swept independently and c_p has mean zero. For H a multiple of W_Y, the term vanishes if all its active primes are at most Y. Every remaining contribution is bounded by the absolute mass over one period, at most Π_{p∈J} U_p by CRT. Consequently the full sum is bounded by

    [Π_{p allowed}(1+U_p)] · Σ_{p allowed, p>Y} U_p
    = O(1/(Y² log Y)).

The product converges. The final bound only needs the ordinary prime upper bound; the sharp lower proof uses the [prime number theorem in arithmetic progressions](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf).

## Lower bound: align a dyadic prime band

Let J_0 consist of all allowed primes in (Y,2Y]. Use s=1. Choose a positive H that is zero modulo W_Y and one modulo every p∈J_0. Average the box sum over all starting coordinates outside J_0, fixing x_p=0 in J_0. Every product term involving a prime outside J_0 averages to zero. For each nonempty subset J of J_0 its orbit period divides the product of its primes, so H leaves exactly its initial term after whole periods cancel. The resulting average is

    Σ_{∅≠J⊆J_0} Π_{p∈J} c_p(0) ≥ Σ_{p∈J_0} c_p(0).

All local values at zero equal (6p−16)/(p−2)^4 for the allowed odd primes here, and are positive. The prime number theorem for the allowed band (all sufficiently large primes or the class 1 modulo 4) makes the sum ≫1/(Y² log Y). Thus some starting phase gives at least this bound. For each H the box sum is continuous, since the covariance series is absolutely and uniformly convergent. The integer starting points are dense in the product by CRT, giving the same supremum on integers.

The stronger decay here comes from the local finite signed packet, not from treating the small divisors as independent. An extension to higher lag dimension would have to preserve cancellation at the joint local support before taking absolute values.
