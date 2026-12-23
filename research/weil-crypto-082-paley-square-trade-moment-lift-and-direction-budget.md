# Paley-square rank-two trades: exact mixed moment lift and stronger support bound
Session 082. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000082-key-agreement-vs-small-memory/README.md) only; independent finite-field and incidence mathematics. Extends [rank-two conference deck distance](https://github.com/eliottcassidy2000/math/commit/3bcbb8b8ed4765271facf301175c3b2e34a54106) and the peers' Seidel support invariant.

**Theorem.** Any rank-two nonzero conference trade starting from Paley(p²), p≥5 prime, touches t≥(sqrt(35/2)−2)p≈2.1833p vertices. More precisely, with signed rectangle shores a≤b and n=p²=h²+ab, either the first finite-field centroid vanishes, implying t≥3p, or
ab/2 ≤ 2p(t−2p)+(t−2p)²/4.
This is a necessary support bound, not full prime-power transposition rigidity.

## 1. Exact named mixed moment lift in any finite field
Let q=p^r≡1 mod4, write h0=(p−1)/2. For x a signed balanced vector on one rank-two shore, modulo p the function Sx(w)=Σ_u x_u χ(w−u) is polynomial in the r base-field coordinates. Over F_q,
χ(w−u)=∏_(i=0)^(r−1) (L_i(w)−L_i(u))^h0, L_i(w)=w^(p^i).
The L_i are independent linear forms over F_q in a fixed F_p basis (Moore invertibility). For every multiindex 0≤j_i≤h0, the coefficient of ∏L_i(w)^(h0−j_i) is exactly
(−1)^Σj_i · ∏ binom(h0,j_i) · Σ_u x_u∏ L_i(u)^j_i.
All binomials here nonzero modp. Thus the coordinate degree drop is EXACTLY the least total degree δ of a nonzero named mixed moment in this rectangular multiindex bank, unless the polynomial vanishes identically. Balance gives δ≥1. Its degree is r h0−δ. The generalized Reed–Muller bound for degree A(p−1)+B,0≤B<p−1, gives support ≥(p−B)p^(r−A−1). For even r=2d and 1≤δ≤p−1 this is (δ+1)p^d. For odd r=2d+1 and 1≤δ≤h0 it is ((p+1)/2+δ)p^d. At r1, δ1 this reproduces the prime-order (p+3)/2 threshold from the peers without Fourier uncertainty. This applies to the nonzero mod-p support of Sx, possibly a proper subset if p divides one of the rectangle coefficients.

Furthermore Sx=h x−a y. For any polynomial test g of total degree <r h0+δ, summing g·Sx over F_p^r gives zero modp: the product total degree is <r(p−1), so in every monomial at least one coordinate has exponent less than p−1, whose field sum vanishes. Therefore
h Σ_U x_u g(u) = a Σ_V y_v g(v) (mod p).
This is an exact high-order two-shore moment identity, a modular tensor read retained well beyond the centroid. No claim that arbitrary matching moments construct a conference trade.

## 2. Square field: directional two-point pairs
Now r=2, a even≤p−1, and h odd nonzero< a. Thus Sx modp is nonzero exactly on T=U∪V. δ≥2 gives t≥3p by the preceding Reed–Muller bound. Suppose δ=1, equivalently the centroid Σ x_u u≠0. Since χ is a nonsplit quadratic norm raised to h0, its first surviving homogeneous leading part in the translated sum is Norm(w)^(h0−1) times a nonzero linear form, from the derivative of the norm against the centroid. The norm is nonzero on every nonzero direction. Thus precisely p of the p+1 affine plane directions have nonzero leading coefficient. On EACH of their p parallel lines the restriction has exact degree p−2 and hence at least two nonzero positions. Its sum over that line is0 modp.

Write E=t−2p≥0. In any of these p directions, at least p−E of the lines have exactly two support points (if p−E≤0 the desired bound is trivial). Those two values must be opposite modp. The possible nonzero values are ±h on U and ±a on V. They cannot overlap as residue sign classes: equality h≡±a modp would give |h|+a=p (since |h|<a<p), hence b=p+|h| and t=2p, already ruled out for p≥5 by [081's parallel-line saturation proof](https://github.com/eliottcassidy2000/math/commit/3bcbb8b8ed4765271facf301175c3b2e34a54106). Consequently every two-point line uses a pair from the SAME shore with opposite signs. Distinct directions count disjoint unordered pairs of points. Balanced signs give only a²/4+b²/4 available such pairs. Hence
p(p−E)≤(a²+b²)/4=(2p+E)²/4−ab/2,
which is the claimed exact inequality.

Finally n=p²=h²+ab≤(a−1)²+ab implies a≥(p²−1)/(t−2)≥p²/t, since t≤p². With a≤t/2, ab=a(t−a)≥p²−p⁴/t²≥3p²/4 from t≥2p. Substitute to get E²+8pE≥(3/2)p², so E≥(sqrt(35/2)−4)p. This proves the headline lower bound; using the actual a,b yields a stronger instance-specific obstruction. All uses of the code minimum weight are covered by [Delsarte–Goethals–MacWilliams](https://doi.org/10.1016/S0019-9958(70)90214-7).

Roots: [Frobenius mark-loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md), [all-prime frame dual cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-prime-projective-frame-dual-cube-sharp-one-erasure.md), [rank-two exact distance](https://github.com/eliottcassidy2000/math/commit/3bcbb8b8ed4765271facf301175c3b2e34a54106). The peers' prime uncertainty, Seidel rectangle and quadratic deck distance are all retained here. This is a concrete Frobenius mixed-moment/lattice support bridge to the absolute-shtuka theme; if both rectangle sizes divisible by p the mod-p function may vanish and a higher Witt carry would be required. That remains a separate open route.
