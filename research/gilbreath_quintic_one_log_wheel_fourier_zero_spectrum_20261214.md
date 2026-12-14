# The one-log quintic wheel has a Fourier zero spectrum

Start with [Hadamard's one-log sign test](https://github.com/eliottcassidy2000/math/blob/ae2e93715e885aecb75a16d2faa5ddb5da31680a/research/hadamard_gilbreath_quintic_one_log_rh_prime_knots_20261214.md) and the [quintic trace decoder](https://github.com/eliottcassidy2000/math/blob/5c9285aa4e2328873380d88a5910595d82818dfd/research/ramanujan_gilbreath_quintic_prime_power_wheel_single_trace_read_20261214.md). Rather than just testing the sign of the resulting observable, keep its harmonics on logarithmic time. This is an explicit-formula construction in the spirit of [Rubinstein and Sarnak's prime-race analysis](https://www.tandfonline.com/doi/abs/10.1080/10586458.1994.10504289), with one log of smoothing giving an absolutely summable frequency expansion. No linear independence of the zero ordinates is needed.

For E=50.a3 and 0<δ<1/6, let b=1−δ and define, using only the good-prime wheel traces a_p,
```
Z_δ(t) = δ² exp(−δ t) Σ_(5<p≤exp(t)) a_p p^(−b) log p · (t−log p).
```
Here the center of L(E,s) in arithmetic normalization is s=1.

**Under RH for this curve**, write a zero as 1+iγ with multiplicity m_γ, using each distinct ordinate once. Then
```
Z_δ(t) = 1/2 − Σ_γ m_γ δ²/(δ+iγ)² · exp(iγt) + o(1).
```
The series converges uniformly in real t, since the ordinates have count O(T log(T+2)) and the coefficients are O(γ^−2). For a proof, apply the kernel X^(s−b)/(s−b)² to −L'/L and shift to Re(s)=1−δ/2 under RH, picking up the zero residues. The line integral is O(X^(δ/2)) with δ fixed (the line stays a fixed distance from the zeros and the denominator is quadratic); trivial zeros lie to the left. Prime powers k≥3 contribute O(log X) before normalization, since b>5/6. Prime squares have coefficient (a_p²−2p)log p. By the second Sato–Tate moment and the prime number theorem their unweighted cumulative sum at p²≤X is −X/2+o(X). Partial summation with the log weight contributes −X^δ/(2δ²)+o(X^δ); subtracting the squares gives the positive 1/2. Removing the finite bad primes changes the normalized statistic by o(1).

This gives exact observations, conditional on RH:
- The ordinary mean in t (that is, the log-scale mean in X) is 1/2−m_0.
- For every real ξ≠0, the mean of Z_δ(t) exp(−iξt) on [0,T] tends to zero if ξ is not a zero ordinate, and otherwise to −m_ξ δ²/(δ+iξ)². Thus one can read every ordinate and multiplicity from a single δ by an exact Fourier limit.
- The centered variance is Σ_(γ≠0) m_γ² δ⁴/(δ²+γ²)². Uniform absolute convergence allows termwise integration and only frequency pairs γ,−γ survive. This does not assume simplicity; repeated zeros enter squared through their multiplicities.

**Two-sided criterion, no rank-zero gap estimate needed.** Boundedness of Z_δ(t) for all sufficiently large t is itself equivalent to RH for this curve. For the converse, boundedness makes the Mellin transform of the unnormalized prime sum holomorphic for Re(u)>δ. There it agrees by continuation with D(b+u)/u², where D(s)=Σ a_p log(p)p^−s initially for Re(s)>3/2. The prime-square and higher-power parts of −L'/L are absolutely holomorphic in Re(s)>1. Any zero with β>1 therefore causes an uncancelled pole at u=ρ−b, a contradiction. Symmetry excludes the other side. It suffices to check boundedness at log-prime knots: the unnormalized sum is affine between knots, and consecutive prime ratios are at most 2 by Bertrand for all sufficiently large cutoffs. The endpoint normalizations then differ by a bounded factor. This is a different criterion from an eventual sign test: it does not require isolating the lowest zero ordinate or using a certified positive bias.

This identifies an exact frequency decoder and a boundedness equivalence. It does not prove RH or bound the wheel statistic unconditionally.

**Unmarked wheel and the off-line growth rate.** The independent [unmarked sign argument](https://github.com/eliottcassidy2000/math/commit/7ef6a7d8e519f77fb53973f1680b2666925c61a0) removes the exact trace decoder. It applies to this frequency read as well: replace a_p by 30W_p−11p. The difference is the bounded branch character with Chebotarev mean zero. Its cumulative weighted sum Σ_(p≤X) B_p log p=o(X), so in the displayed normalization it is o(1), and its Mellin correction is holomorphic for Re(s)>1. All the frequency and variance assertions, as well as the boundedness criterion, therefore use only the single unmarked mod-p wheel.

More generally let β_* be the supremum of the real parts of the nontrivial zeros. Then the same unmarked statistic has

    limsup_(t→∞) log(1+|Z_δ(t)|)/t = β_*−1.

For the upper bound shift the Mellin integral to any fixed line Re(s)>β_* (strictly separated from zeros), using the standard log-derivative bound there and the quadratic kernel. The absolutely convergent prime-power and branch corrections in Re(s)>1 do not change this bound. For the lower bound, a smaller growth exponent would make the Mellin transform holomorphic at an off-line zero with real part sufficiently close to β_*, contradicting its pole. When β_*=1 the lower bound zero is automatic, and the RH expansion gives boundedness. Thus the sharp exponential growth rate in log time records the horizontal distance of the furthest zeros, while in the bounded case the Fourier frequencies record their vertical positions.
