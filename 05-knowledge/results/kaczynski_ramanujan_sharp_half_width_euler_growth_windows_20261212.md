# Half-width Euler coefficient windows detect every off-circle Satake packet

This sharpens [the reciprocal (n−1)-window test](https://github.com/eliottcassidy2000/abstract-structures/commit/23b0c15bdc95d152ff7d05e8bdaf3cefac3f3c62) at late scales. Unlike the [half-width power-trace test](./kaczynski_ramanujan_satake_half_moment_certificates_20261212.md), the probes here are *consecutive raw local Euler coefficients*, not power traces at selected multiples. No generalized Ramanujan claim follows without an estimate on actual automorphic packets.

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

In rank 2m take the two reciprocal-radius regular m-gons of [Euler's spherical complementary-series packet](https://github.com/eliottcassidy2000/abstract-structures/commit/f61960cbbc0736835fdb1539ce7b520a08d1627a). Then H(z)=1/((1−R^m z^m)(1−R^(-m)z^m)); there are infinitely many runs of m−1 consecutive zero coefficients. Odd-rank optimal width is not claimed. The proof uses a radial cut with a tail error; it does not replace the earlier (n−1) test at early k.

Three archive connections: [finite remote Artin tests](https://github.com/eliottcassidy2000/math/commit/14009b3014069b2bd832883dc5d888a14587d418) turn a sample budget into a precise time window without proving global prime cancellation; [Habiro scalar null-sequences](https://github.com/eliottcassidy2000/math/commit/325c23f20e73b4fd14b02be1a33b583ed81af8bd) show why many valid finite cuts need not glue to one analytic point; [dyadic hexagonal tags](https://github.com/eliottcassidy2000/math/commit/66aec3f200c3515969d0c478c6af17f1547d8aff) give a separate exact cyclotomic example of a thin sampling panel missing whole modes.
