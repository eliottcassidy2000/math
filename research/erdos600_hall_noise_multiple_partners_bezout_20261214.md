# Several individually unstable Hall probes can give a stable joint read

Keep the [prime-valuation Laurent-polynomial model](https://github.com/eliottcassidy2000/math/blob/865abeffb19c7d330475396eb6a438224e15b626/research/erdos600_hall_tensor_inverse_stability_torus_criterion_20261214.md). Let \(P_1,\ldots,P_r\) be the polynomials of known nonempty Hall partners. Write Δ for the signed source-mass difference of two unknown profiles. The joint cancellation bound
$$
\|\Delta\|_1\le C\sum_{i=1}^r\|P_i*\Delta\|_1
$$
holds uniformly over finite Hall profiles **if and only if the partner polynomials have no common zero on the unit torus**. All the partners may separately be unstable.

For sufficiency put \(S(\theta)=\sum_i|P_i(e^{i\theta})|^2\). If it is positive on the torus, \(G_i(\theta)=\overline{P_i(e^{i\theta})}/S(\theta)\) is smooth and its Fourier coefficients \(g_i\) belong to ℓ¹ by repeated integration by parts. The exact identity \(\sum_iG_iP_i=1\) yields
$$
\Delta=\sum_i g_i*(P_i*\Delta).
$$
Take norms; extra primes outside the partners' list simply split into disjoint cosets. For necessity a common zero gives the same modulated box for every partner. Each output lives only on a constant-width boundary of the box, while the input has full volume. Take one real component with large mass and rationally approximate it, then clear all weight and slope denominators. This makes the positive and negative parts valid finite integer Hall profiles, realizable by trees. All finitely many boundary estimates persist, so no bounded reconstruction constant is possible.

**Explicit binary–ternary clock on one rail.** Take partners \(1+z\) and \(1+z+z^2\) at slopes given by powers of 2, with unit source masses. Each has a unit-circle zero, but
$$
(1+z+z^2)-z(1+z)=1.
$$
Thus the joint inverse has the concrete bound \(\|\Delta\|_1\le\|(1+z+z^2)*\Delta\|_1+\|(1+z)*\Delta\|_1\), requiring no limiting Fourier series. The root-of-unity zeros of the two arithmetic clocks do not line up. On **independent** rails, replacing the second polynomial by \(1+w+w^2\), they do share a torus zero and the joint bound fails. This distinguishes a common unresolved frequency from merely having two individually defective views.

The inputs/outputs here are full profile differences, not single scalar matching counts and not the original graphs. It is an exact extension of the gluing interface, not a solution of Erdős #600.
