# Every Paley first-moment direction has polynomially large support

[Gauss's parabolic ceiling](gauss_paley_observer_parabolic_collision_ceiling_20261211.md) gives an obstruction at distance O(q^(-1/2)) from half-error correction for every doubly regular parent. For the actual Paley family, a different argument supplies an **all-direction positive result**: every nonconstant ternary direction d has |supp(Ad)|≫q^(1/4), and every fixed adversarial fraction θ<1/2 is achievable with Θ_θ(q/log q) fixed distinct sign observers and one anchored attachment bit. This is uniform over attachments, not restricted to one- or two-bit changes. It is not a matching bound at the q^(-1/2) scale.

Let A_xy=χ(y−x) for x,y∈F_q, q≡3 mod 4, with χ(0)=0. Then Aᵀ=−A, A1=0, and A²=J−qI by the elementary quadratic two-point sum. Let d∈{−1,0,1}^q, z=Ad, k=|supp d| and s=|supp z|. The anchor makes d nonconstant for distinct attachments. The only kernel of A is the constant line.

## The two parities need different degrees

If k is even, mod 2 gives z_i≡d_i, so s≥k. Also

    ||z||₂²=qk−(Σ_i d_i)²≥k(q−k),   and   |z_i|≤k.

Thus s≥(q−k)/k. For nonzero even k this already gives s≥√q−1.

If k is odd, mod 2 instead gives z_i≡1−d_i, so *every zero of d belongs to S=supp z*. Outside S we therefore know d_i²=1 exactly, although d was a ternary vector globally. Put c=(Σ_i d_i)/q. From A²=J−qI we recover, for x outside S,

    d_x = c − q^(-1) Σ_(a∈S) z_a χ(a−x).

The identity d_x²=1 is a degree-two multilinear polynomial in the s signs χ(a−x), after substituting each sign-square as 1. No degree-three interpolation is needed.

## A four-point Gram matrix forces the Boolean identity

On x outside S, consider the functions indexed by T⊆S, |T|≤2,

    f_T(x)=∏_(a∈T) χ(a−x).

Their Gram matrix has diagonal q−s. Off the diagonal, on these rows the product equals the character product on the nonempty symmetric difference, of size at most four. The [quadratic character sum bound](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.13057) in its complete distinct-root form bounds the corresponding full field sum by 3√q (equivalently use the point count of y² equal to the squarefree product). Discarding S changes it by at most s. With 1+s+binom(s,2) columns, the Gram matrix is strictly diagonally dominant for s≤q^(1/4)/4 at all sufficiently large q, and is consequently invertible.

Therefore the degree-two Boolean polynomial above is identically zero as a polynomial on the full cube: the linear form takes only the values ±1 on every possible sign input. If s≥2, change the signs of its nonzero coefficients monotonically, starting from the jointly minimizing input: this gives at least s+1 distinct values and is impossible. The case s=1 contradicts Σ z_i=0. Thus a nonzero image necessarily has s>q^(1/4)/4. The odd-parity mark is what reduces the required Gram size from cubic to quadratic.

## Error correction

A fair sign observer w has P(wᵀz=0)≪s^(-1/2)≪q^(-1/8) by the fair antichain bound. For m independent observers, a fixed direction's chance to have at least m−2⌊θm⌋ collisions is bounded by the binomial tail with that parameter. Union over at most 3^q directions, take m=C_θ q/log q, and discard repeated sign observers (the duplication probability is negligible). The distance then corrects the stated corruption fraction, with one known attachment bit to exclude the constant difference.

In fact for θ_q=1/2−ε_q with ε_q≥q^(-1/8+δ) for fixed δ>0, the binomial bound (e m P/r)^r at r=⌈2ε_q m⌉ gives m=O_δ(q/(ε_q log q)). Puncturing 2⌊θ_q m⌋ coordinates of the report code gives the matching lower order in that regime, since each scalar report takes only O(q²) values. The remaining exponent gap is between the constructive q^(-1/8+δ) and the necessary q^(-1/2) deficit, and no claim is made for arbitrary non-Paley doubly regular parents.
