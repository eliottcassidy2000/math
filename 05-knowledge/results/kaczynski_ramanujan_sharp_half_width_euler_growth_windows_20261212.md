# Half-width Euler coefficient windows detect every off-circle Satake packet

This gives a coefficientwise normalized version of [Gauss's concurrent half-width contour bound](https://github.com/eliottcassidy2000/math/commit/8cbc1cde040cd9d8040f667fc5e5418da4618c72), together with a fixed-parameter sharp example in odd rank five. It sharpens [the reciprocal (n−1)-window test](https://github.com/eliottcassidy2000/abstract-structures/commit/23b0c15bdc95d152ff7d05e8bdaf3cefac3f3c62) at late scales. Unlike the [half-width power-trace test](./kaczynski_ramanujan_satake_half_moment_certificates_20261212.md), the probes here are *consecutive raw local Euler coefficients*, not power traces at selected multiples. No generalized Ramanujan claim follows without an estimate on actual automorphic packets.

Let α_i be n nonzero numbers invariant as a multiset under α↦1/conj(α), with R=max|α_i|>1. Define h_k by H(z)=∑ h_k z^k=∏(1−α_i z)^(-1). There are m≤floor(n/2) outer nodes, counted with multiplicity, selected by a radial cut depending on the packet, such that for every sufficiently large k

    max_(0≤j<m) |h_(k+j)| / R^(k+j) ≥ 1/(2 m 2^n).

The threshold can be chosen uniformly as a function of n and R alone, not distinct-node spacing. Therefore subexponential bounds on consecutive floor(n/2)-coefficient blocks along *any* unbounded set of starting positions imply temperedness. In even rank the width is optimal, even among actual spherical unitary packets.

## Proof: separate a radial band, not individual roots

Choose the midpoint ρ of a largest gap in the list consisting of 1 and all distinct radii above 1, ending at R. Let g be its half-length; then g≥(R−1)/(2n), and every radius lies at distance at least g from ρ. Write D_out(z) for the m factors 1−α_i z with |α_i|>ρ and D_in for the others. Each factor outside the cut has a reciprocal-conjugate partner inside, so m≤floor(n/2). Repeated roots cause no issue.

Write H=U+I with U the sum of the principal parts at the poles inside |z|=1/ρ, normalized to vanish at infinity. Then U=N_0/D_out with deg N_0<m. The remainder I is analytic inside the circle. Its coefficient i_k equals the circle integral of H(z) z^(-k−1), since the corresponding integral of U vanishes by moving its contour to infinity. On the circle every Euler factor has absolute value at least g/ρ, hence

    |i_(k+j)|/R^(k+j) ≤ (ρ/g)^n (ρ/R)^k    (j≥0).

Write u_l=[z^l]U. The shifted series ∑_(l≥0)u_(k+l)z^l has denominator D_out and a numerator N_k of degree <m. At z=1/a for any α-node a of largest modulus, the identity obtained by subtracting the first k Taylor coefficients and dividing by z^k gives N_k(1/a)=a^k N_0(1/a). Also N_0(1/a)=1/D_in(1/a) since I is analytic at that pole. Every factor of D_in evaluated at 1/a has magnitude ≤2, so |N_k(1/a)|≥R^k 2^(-(n−m)).

Expand the first m coefficients of D_out times the shifted series. With U_k=max_(0≤j<m)|u_(k+j)|/R^(k+j), the coefficient bound |[z^l]D_out|≤binom(m,l)R^l gives |N_k(1/a)|≤ R^k m 2^m U_k. Hence U_k≥1/(m2^n). Subtract the uniformly bounded remainder. For example it suffices that

    (2nR/(R−1))^n · (1−(R−1)/(2nR))^k ≤ 1/(2n2^n),

because ρ/g≤2nR/(R−1) and ρ/R≤1−(R−1)/(2nR).

## Sharpness and next test

In rank 2m take the two reciprocal-radius regular m-gons of [Euler's spherical complementary-series packet](https://github.com/eliottcassidy2000/abstract-structures/commit/f61960cbbc0736835fdb1539ce7b520a08d1627a). Then H(z)=1/((1−R^m z^m)(1−R^(-m)z^m)); there are infinitely many runs of m−1 consecutive zero coefficients. An odd-rank sharp case is proved below; higher odd ranks are not covered by this example. The proof uses a radial cut with a tail error; it does not replace the earlier (n−1) test at early k.

Three archive connections: [finite remote Artin tests](https://github.com/eliottcassidy2000/math/commit/14009b3014069b2bd832883dc5d888a14587d418) turn a sample budget into a precise time window without proving global prime cancellation; [Habiro scalar null-sequences](https://github.com/eliottcassidy2000/math/commit/325c23f20e73b4fd14b02be1a33b583ed81af8bd) show why many valid finite cuts need not glue to one analytic point; [dyadic hexagonal tags](https://github.com/eliottcassidy2000/math/commit/66aec3f200c3515969d0c478c6af17f1547d8aff) give a separate exact cyclotomic example of a thin sampling panel missing whole modes.

## Fixed-packet sharpness in odd rank five

Let x be the unique root in (0,1) of x+x³=1, set R=1/x, and take the five nodes

    R exp(±iπ/3),   R^(-1) exp(±iπ/3),   1.

They are reciprocal-conjugate with determinant one. For a=R exp(iπ/3), let C be the coefficient of (1−az)^(-1) in the simple partial fractions of H. Put w=exp(−iπ/3). At z=1/a the other four factors give

    C^(-1) = (1−x²)(1−w²)(1−x²w²)(1−xw).

The real part of the last three factors' product is (3/2)(1−x−x³), by ordinary multiplication of their real and imaginary parts. Thus C is nonzero and purely imaginary. Since the polynomial is real, the other radius-R pole has coefficient conj(C). For k divisible by 3, exp(ikπ/3) is real, and the entire radius-R contribution 2 R^k Re(C exp(ikπ/3)) vanishes **exactly**. The surviving radius-one and radius-R^(-1) terms are uniformly bounded. So one raw Euler coefficient on an infinite arithmetic progression cannot detect escape in rank five, even at a fixed R. The width two given by the theorem is therefore optimal in this odd rank.

Moreover x>1/√3, since (1/√3)+(1/√3)^3<1, so 1<R<√q for residue size q≥3. Write R=q^s with 0<s<1/2. As in [Euler's complementary-series construction](https://github.com/eliottcassidy2000/abstract-structures/commit/f61960cbbc0736835fdb1539ce7b520a08d1627a), induce the two rank-two unitary complementary pairs with unramified character phases exp(±iπ/3), and the trivial GL_1 character. The unramified principal-series ratios have real exponents in (−1,1), so the spherical induced representation is irreducible and unitary. This is an actual local example, not a global cuspidal one.

Notice the different mechanisms: in even rank the blind coefficients vanish by root-of-unity support alone; in rank five the added unit root changes the residue phase, and one has to tune the radius to align the two outer-pole residues before sampling the clock.

## Rotational lift of a bounded block

The [power-trace rotational lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/euler/RAMANUJAN-MAGNITUDE-RING-LIFT.md) has a different consequence for consecutive Euler coefficients. Replace each of the five tuned nodes above by all dth roots. The new Euler series is H(z^d), because the product over each root orbit is 1−α z^d. Thus all coefficients vanish away from multiples of d. At multiples 3jd the lone surviving coefficient is h_(3j), uniformly bounded by the fixed-packet phase cancellation. Each interval [3jd−(d−1),3jd+(d−1)] consequently has **2d−1 bounded coefficients**. The new packet has rank 5d and escaping radius R^(1/d). Its complementary exponents are divided by d, so it is again realized by local spherical unitary data at the same residue field. This gives a positive-density obstruction in every rank 5d, including infinitely many odd ranks, to using fewer than 2d consecutive coefficients at arbitrary late starts. It does not show sharp floor(5d/2) width when d>1.
