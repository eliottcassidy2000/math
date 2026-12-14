# The real cutoff already asks for RH of the Bring quotient

[Hadamard's rank-zero Abel calculation](https://github.com/eliottcassidy2000/math/blob/4385212b30b9a864cd44cb051e417a72addc934e/research/hadamard_gilbreath_quintic_wheel_rank_zero_abel_exponent_20261214.md) gives a continued damped wheel U(s)~C s^(−5/121). Here are two precise distinctions from a sharp cutoff. First, damping the *actual local logs* has the same exponent but a definite constant correction. Second, even a very weak two-sided polynomial bound for the undamped wheel would force RH for the Bring elliptic curve.

Let c_p=(a_p+d_p)/(11p), let U_p=1+c_p at p>5, and put

    D(s)=Σ_p p^(−s) log U_p,
    U(s)=∏_p (1+c_p p^(−s)),
    S(X)=Σ_(p≤X) log U_p.

Use real logs of the positive U_p. Initially the series and product converge absolutely for Re(s)>1/2. Here E is the conductor-50 elliptic quotient, with arithmetic central point at 1.

## Cutoff → zero-free region

For Re(s)>1/2 one has

    11 D(s) = log L_good(E,1+s)+H(s),

where H is holomorphic on Re(s)>0. Indeed 11 log U_p−a_p/p=O(1/p); after multiplication by p^(−s), this first-prime error sums absolutely in that half-plane. The elliptic logarithm's prime-power terms of exponent r≥2 sum absolutely there as well, since |α_p|=|β_p|=√p and their quadratic terms are O(p^(−1−2 Re(s))). These estimates hold uniformly on compact subsets, giving H without needing a nonvanishing assertion at the central point.

If S(X)=O(X^θ) for any θ≥0, partial summation continues D(s) holomorphically to Re(s)>θ (the integral is s∫ S(t)t^(−s−1)dt). Exponentiating the identity gives a nonvanishing analytic expression for L_good(E,1+s) there; equality follows from the common right half-plane and analytic continuation. The finitely omitted elliptic local factors have no zero or pole in Re(1+s)>1. Thus the cutoff bound prohibits any elliptic zero in Re(w)>1+θ. In particular, if the positive undamped product is eventually between X^(−A) and X^A for some A, then S(X)=O(log X), which implies zero-freeness throughout Re(w)>1 and hence RH for E by its functional equation. Any proposed power-of-log asymptotic implies that much. An off-line zero of real part 1+η would force S(X) not to be O(X^(η−ε)) for every 0<ε<η. This is an implication, not a proof of elliptic RH or a converse.

## The exact constant between two Abel normalizations

For Re(s)>1/2, expand the logs and subtract:

    D(s)−log U(s)
      = −(1/2) Σ_p c_p² (p^(−s)−p^(−2s)) + J(s),

where the cubic-and-higher remainder is holomorphic near zero and J(0)=0 by absolute summability. Finitely many small good primes may be removed from the expansion and included analytically near zero, also with difference zero there. Moreover

    c_p² = (1/121)(1/p + trace(Sym² E at p)/p²) + O(p^(−3/2)).

The absolutely convergent error again has a difference tending to zero as s↓0. On the positive real axis the two symmetric-square prime sums are the logs of L_good(Sym² E,2+s) and L_good(Sym² E,2+2s), minus power terms that are absolutely convergent across zero. Their difference tends to zero: the symmetric-square L-value at arithmetic 2 is finite and nonzero, by the Rankin–Selberg pole calculation used in the Abel proof. Finally the difference of prime sums Σ(p^(−1−s)−p^(−1−2s)) tends to log 2 by the zeta pole and absolutely convergent higher powers. Thus

    D(s)−log U(s) → −log(2)/242,
    exp(D(s)) ~ 2^(−1/242) C s^(−5/121).

These limits concern the continued germs on the positive real axis. They neither establish that the original series for D converges on all positive real s nor give the asymptotic of the sharp cutoff. The factor 2 comes from having a single damping exponent on an already formed quadratic local correction rather than damping before multiplying.
