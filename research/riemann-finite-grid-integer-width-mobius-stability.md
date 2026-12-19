# Read the integer widths: a dimension-optimal stable grid decoder

The [three-point kink decoder](https://github.com/eliottcassidy2000/math/blob/52a2c5ed0db1863caaa9e087dc5c13e6fe374911/research/absolute-shtuka-finite-grid-integer-kink-mobius-stability.md) separates coincident kinks from outside kinks. There is no need to locate individual kinks on the full integer alphabet: read the **integer widths** first and invert the sum over multiples, then difference in the code index. The two operations run in that order.

Assume the existing nonnegative difference law has mass p_d at each integer d=0,...,N and known total mass 1. With shared random grid phase let R(j)=E[rounded difference squared]/j. Define M=E[D] and T(j)=E[(D-j)_+]. At width N, R(N)=M. Set F(j)=(R(j)-R(N))/2 for 1≤j≤N. The shared-phase identity gives

    F(j)=sum_(k≥1) T(kj),
    T(j)=sum_(k≤N/j) μ(k) F(kj)   for j≥1,
    T(0)=M,  T(N)=T(N+1)=0.
    p_j=T(j-1)-2T(j)+T(j+1)       for 1≤j≤N,
    p_0=1-M+T(1).

The second equality follows by grouping multiples: the coefficient on T(ℓj) is sum_{k|ℓ} μ(k). The last differences act on integer code positions, so each tent has curvature exactly one at its code and zero at other indices. This makes the inversion linear, not recursive, and needs only the **N reads at 1,2,...,N**.

If each normalized read errs by at most η, each F errs by at most η. Hence |ΔT(j)|≤η floor(N/j) for 1≤j<N, and ∑_{j=1}^{N-1}|ΔT(j)|≤η N H_N. The boundary T(0) errs by at most η and T(N),T(N+1) are set to zero. The full absolute mass error is at most 2η+5η N H_N (a direct triangle inequality), so **O(N log(N+1) η)**. The same bound up to a factor of two survives L1 projection to the probability simplex. This assumes uniform error in the normalized energy; for raw uniform errors at integer widths ≥1, normalization only lowers the error.

The count N is sharp when only total mass is known: the probability simplex has dimension N. Even along an adaptive transcript from an interior point, fewer than N fixed values of the queried linear functionals leave a nontrivial direction through that point. A small perturbation along that direction gives exactly the same queries and answers. Known marginals can lower the dimension; this proof does not assert marginal-optimal stability, and decoding an existing law is not constructing compatible higher-order gluing.

The exact identities were replayed on integer mass tables at each N=1,...,100. The dictionary is: shared staggered grid → sum on multiples → Möbius inversion; integer-tail curvature → one named cell. No Fourier shifts or prime distribution estimates enter.

[Littlewood's translated-grid decoder](https://github.com/eliottcassidy2000/math/blob/d26347ed8ad05730111fbc42d7f09c9d80c41eb1/research/littlewood-absolute-shtuka-translated-grid-linear-stability.md) improves the amplification to O(Nη) when the experiment can translate the code before reading it. One additional translated coarse read supplies the unknown mean if needed (subtract the known translation), so translation gives O(Nη) with N reads also when only normalization is known. The integer-width Möbius scheme above needs no change of origin.

[Hadamard's sharpness proof](https://github.com/eliottcassidy2000/math/blob/453ef1612d14c7f7f4ca8aab2e8a6847b60a34ae/research/absolute-shtuka-integer-grid-optimal-bank-sharp-noise.md) attains the N log N order for this exact, unshifted integer bank. Completely multiplicative sign errors at odd widths add on odd integrated tails rather than cancelling in their second differences. This makes the translation advantage a proven separation for the two constructions, not a lower bound on every unshifted width choice.
