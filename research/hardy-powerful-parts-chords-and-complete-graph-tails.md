# Powerful-part cycles with chords: when an odd cycle does not remove the logarithm

The [even-cycle tail](https://github.com/eliottcassidy2000/math/blob/da1722db46e95eb73d7a2c3fcde89b381ce91a41/research/hardy-powerful-parts-even-cycle-alternating-tail.md) has conditional log shares (U,1−U,U,1−U,...) with U uniform on [0,1]. Label the two parity classes by their limiting shares U and 1−U. Add any fixed collection of within-parity edge tests. On U's parity, let β be the greatest exponent of the required threshold T^β, defaulting to 0 if there is no chord. Let γ be the corresponding maximum on the other parity. These are fixed nonnegative exponents.

If β+γ<2, then the joint density is asymptotic to the original even-cycle density times

    1 − (β+γ)/2.

In particular **one same-parity chord of threshold T halves the leading constant and keeps the logarithm**, even though it introduces an odd cycle. The alternating minimizing segment is cut in half, not pinned. At β+γ=2 the ratio to the even-cycle main term tends to zero. No residual asymptotic is claimed from this conditional argument alone.

Indeed the chord tests converge to U>=β/2 and 1−U>=γ/2. The joint share vector converges in distribution, and the two endpoint boundaries have zero limiting probability, so taking the limiting uniform interval length is exact. The other model variables and local factors are unchanged.

## Both diagonals of a square: exact removal of the logarithm

Impose both diagonals at threshold T on a square, giving K4. More generally, for the complete graph K_m on fixed offsets, m>=3, the density in natural density is

    (2(m−1)/(m−2)) H(1/2,...,1/2) T^(−m/4).

Here H is the joint square-carrier Euler factor for the same sites. For a square with both diagonals the coefficient is 3H and the log is absent. These three cases on four fixed sites therefore give:

| Edge tests | Leading tail |
|---|---|
| Square only | H T^(-1) log T |
| Square plus either one diagonal | (H/2) T^(-1) log T |
| All six pairs | 3H T^(-1) |

To verify the complete graph, carry over the monotone-cell and signed-convolution argument from the [odd-cycle theorem](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md), with y_i=log(b_i√u_i/T^(1/4)). The continuum domain imposes y_i+y_j>=0 for every pair. Sort the y's. Only the two smallest matter, say t<=w with w>=|t|. Integrating the ordered remaining m−2 variables gives exp[−(m−2)w]/(m−2)!. Thus after including the m! orders the integral is

    (m!/(m−2)!) ∫_(t real) ∫_(w>=|t|) exp[−t−(m−1)w] dw dt
      = m ∫_(t real) exp[−t−(m−1)|t|] dt
      = 1 + m/(m−2).

The finite integral provides the same uniform domination for the signed correction as before. The result describes fixed-offset density and allocation. It does not imply a pointwise maximum bound for Erdős #367/#935.
