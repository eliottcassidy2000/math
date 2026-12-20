# All weak orders of the Ferrers jump layer

The [cubic weak jump law](https://github.com/eliottcassidy2000/math/blob/4bf928cd861845676c806e4c4b8822b83d660248/research/littlewood-ferrers-jump-layer-weak-cubic-measure.md) is the first member of an all-order sequence. This is an interior-phase result for the synthetic transport model, not the prime boundary. Compactly supported tests deliberately exclude the wrap boundary.

Let t=3^(-n), h=(3/8)^n, q(v)=Q(v)/8, r(v)=1/a=2(1+2tv) (from s=tv=epsilon/(2a) and a=1/2-epsilon), and U_n(v)=8^(2n)R(tv). Let D denote the distributional derivative in phase. For any nonnegative integer m, in tests phi in C_c^(m+1)((1/3,1)) one has

    U_n = sum_{j=0}^m [4 (3h)^j/((j+2)!)] r^(j+1) D^j(q^(j+2))
          + O_phi(h^(m+1)).

Products by r are taken AFTER the indicated distributional derivative. For example,

    U_n = 2 r q^2 + 2h r^2 D(q^3) + (3/2)h^2 r^3 D^2(q^4)
           + O_phi(h^3).

After subtracting the two exact lower terms and dividing by h^2, the new limit is (3/1024) D^2(Q^4), the derivative of an atomic jump measure. It pairs with slope rather than height of the test at each jump. The cubic limit is recovered from the j=1 term as r tends to 2. Replacing exact r by 2 in the terms being subtracted is not justified at arbitrary order.

Proof. In the exact integral rescale y=8^(-n)w and set z=a(v)w. Uniform confinement on a compact neighborhood of the test support gives a common upper bound for z, and

    U_n(v)=4r(v) integral [q(v+3hzr(v))-z]_+ dz.

Write H_z(v)=[q(v)-z]_+, and transfer the map v -> v+u r(v) to the test phi(v)r(v), at u=3hz. The transferred smooth density has j-th Taylor coefficient (-1)^j (phi r^(j+1))^(j)/j!. To see this, pair first against a smooth g and differentiate g(v+u r(v)) j times at u=0, then integrate by parts j times. It also holds against bounded H_z: the map is affine in v, its inverse and Jacobian are explicit smooth functions of u near zero, and ordinary Taylor on the transferred density is uniform in bounded z with a common compact support. Hence no derivative of q is used in the error estimate. Integrate the j-th term in z, using

    integral_0^infinity z^j [q-z]_+ dz = q^(j+2)/((j+1)(j+2)).

This yields the stated factorial and remainder. At every j>=1, D^j(Q^(j+2)) is a derivative of a pure jump measure: the bounded monotone Q has null range closure by the three-interval/eighth-scale covering, as does its integer power, so the gap lengths exhaust the variation. The pointwise microphase oscillation and the weak moment expansion address different questions; the latter does not require separating arbitrarily close jumps.
