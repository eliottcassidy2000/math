# Uniformity for marked multiline phases is a torus eigenline test

[Hadamard's rank-two phase Bézout test](hadamard_absolute_shtuka_rank_two_phase_bezout_uniformity_20261211.md) has an all-rank version, including comparison banks with infinitely many integral transports. For a fixed rational frame and the rank-one residue phase, admissible levels are unbounded **exactly when** the transports have a common geometric eigenline meeting every marked coordinate. The eigenline may be genuinely irrational, and integer specializations can still construct the corresponding marked lattices.

Let A range over any family of n-by-n integral matrices. For d≥1 and u=(u_1,...,u_(n−1),1) with every u_i a unit mod d, put

    L_(d,u) = {x∈Z^n : x mod d lies in (Z/d)u}.

This lattice has index d^(n−1). Stability under A is equivalent to the n−1 homogeneous eigenline tests

    (Au)_i − u_i (Au)_n ≡ 0 mod d.

If A is unimodular, stability is preservation by the index equality; if not, this is an inclusion statement only. This is the finite torus phase model, not an arbitrary higher-rank local modification.

## Exact bounded/unbounded dichotomy

Form the ideal I of all displayed tests in Z[u_1^±1,...,u_(n−1)^±1]. This Laurent ring is Noetherian, so a finite subbank of the polynomial tests generates I, even if the supplied family grows without bound.

* If the tests have no common zero on the torus over Qbar, the Nullstellensatz over Q implies that I contains a nonzero integer M. Indeed a relation giving 1 over Q descends from the algebraic closure by faithful scalar extension, and one clears denominators. Evaluating at admissible unit phases proves d|M. The valid d are closed under divisors and under coprime products by CRT. Hence they are **exactly all divisors of one finite largest admissible d**, computed by testing the bounded powers one prime at a time.
* Conversely let a geometric torus point be defined over Q(θ), with θ an algebraic integer of monic minimal polynomial H. Choose integral polynomials v_i so their values at θ give a common homogeneous vector, with every value nonzero. For each A, every polynomial (Av)_i v_n−(Av)_n v_i is integrally divisible by H: it vanishes at θ and monic division is integral. Let S collect the prime divisors of the nonzero resultants Res(H,v_i). Choose t in a fixed arithmetic progression that holds v_p(H(t)) constant for p∈S (start from any t_0 with H(t_0)≠0). Then d_t=|H(t)| stripped of its S-primary parts is unbounded. Every v_i(t) is a unit mod d_t by the resultant identities, and u_i=v_i(t)/v_n(t) mod d_t gives the required simultaneous phase. Stripping the finitely many bad prime powers is important: a monic H may vanish at every residue mod a small prime, so one cannot simply demand a point where all those valuations are zero.

## The companion family pays its actual real scale

For an explicit non-rational eigenline take the companion transport for H(T)=T^n+ lower terms with constant term ±1, in the orientation whose common marked vector is (1,T,...,T^(n−1)). For large positive t, d=|H(t)| is coprime to t, so this entire integer vector has unit coordinates modulo d and no stripping is needed. In the fixed Euclidean frame, its length is ≍t^(n−1). Conversely, any nonzero x in the comparison lattice with max_i |x_i|<t^(n−1)/3 would have all integer differences x_(i+1)−t x_i divisible by d and of absolute value <d for sufficiently large t. They would therefore vanish. Then either x=0 or |x_n|≥t^(n−1), a contradiction. Thus the shortest scale is exactly of order t^(n−1)≍d^((n−1)/n), the natural real scale from the index d^(n−1). This example separates genuinely unbounded finite depth from an artificial small-height promise, and keeps the actual marked residue vector through the construction.

The criterion is useful precisely before attempting a global norm or height inequality: boundedness depends on a common torus eigenline, not on equality of spectra or on separately available line choices. It does not supply the Frobenius transports for an absolute shtuka or a net Stepánov gain.
