# 49 and 443: the half-lattice, angular rails, and a one-arc obstruction

The corrected targets are \(49\) and \(443\). They are **realized** tournament heights, not the permanently forbidden 7 and 21. Their adjacent addresses are \((24,25)\) and \((221,222)\). The second target differs from \(21^2\) by **2**, not 4.

## 1. Halves as geometric lengths

Use lengths in \(\tfrac12\mathbb Z\), not arbitrary dyadic fractions. Say a triangle is lattice-primitive when twice its three lengths form a primitive integer triple. If both legs are strict half-integers, their squared lengths add to \(1/2\bmod1\), which cannot be the square of a half-lattice length. If exactly one leg is a strict half-integer, the hypotenuse is also a strict half-integer. If the legs are ordinary integers (one odd and the other even), there is no strict half-integer hypotenuse. In the lattice-primitive case the integer leg is even: twice that leg is the even leg of a primitive integer triple, hence divisible by four.

More precisely, every positive lattice-primitive triangle, with the strict half-integer leg written first, is
\[
 (a,b,c)=\left(\frac{uv}{2},\frac{v^2-u^2}{4},\frac{v^2+u^2}{4}\right),
 \qquad v>u>0,\quad u,v\ {\rm odd},\quad \gcd(u,v)=1.
\]
Indeed choose coprime Euclid parameters \(m>n\) of opposite parity and let \(u=m-n,\ v=m+n\). The converse uses \(m=(v+u)/2,\ n=(v-u)/2\). In the coordinates \(c\pm b\), the constraints are \(c-b=u^2/2,\ c+b=v^2/2\). In particular, the hypotenuse minus the even leg must be an **odd square divided by two**. The smallest gap \(1/2\) occurs exactly at \(u=1\), the adjacent-parameter family. This makes halves part of a natural normalization rather than a new independent class of integer hypotheses.

For the angle \(\theta\) opposite the strict half-integer leg,
\[
 \tan(\theta/2)=u/v,\qquad
 \sin\theta=\frac{2uv}{v^2+u^2},\qquad
 \cos\theta=\frac{v^2-u^2}{v^2+u^2}.
\]
This is the rational unit circle in half-angle coordinates; see [Conrad's derivation](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/pythagtriple.pdf). The multiplicative relation \(a^2=(c+b)(c-b)\) uses the two null directions of the split quadratic form, while \(\cos\theta+i\sin\theta\) is the ordinary complex-unit-circle picture.

## 2. The two angular rails explain 49 and 443 without a fudge factor

Put \(v=t,\ u=1\). In integer coordinates twice the triangle is
\[
 (t,E(t),C(t)),\quad E(t)=\frac{t^2-1}{2},\quad C(t)=\frac{t^2+1}{2}.
\]
The original odd addresses \(((t-1)/2,(t+1)/2)\) are the adjacent Euclid parameters. After squaring, the two addresses of \(t^2\) are \((E(t),C(t))\), while those of \(t^2+2\) are \((C(t),C(t)+1)\). These two rails are \(2C(t)-1,2C(t)+1\), equidistant from the doubled integer hypotenuse.

| starting odd \(t\) | adjacent Euclid parameters | half-lattice triangle | two rails |
|---:|---|---|---|
| 7 | (3,4) | (3.5,12,12.5) | **49**, 51 |
| 21 | (10,11) | (10.5,110,110.5) | 441, **443** |

Thus \(49\) is the lower rail, and \(443\) the upper. The half-lattice hypotenuses are **12.5 and 110.5**, not 24.5 and 221.5. Neither 49 nor 443 is itself a primitive hypotenuse, including as a numerator in the half-lattice model: 49 is divisible by \(7\equiv3\bmod4\) and 443 is prime and \(3\bmod4\). In fact no nondegenerate integer right triangle has either hypotenuse, by the usual descent for primes \(3\bmod4\). More generally every upper-rail value \(t^2+2\) is \(3\bmod8\), so is not even a sum of two squares.

For this smallest-gap family,
\[
 C=\frac{1}{1-\cos\theta},\qquad
 E=\frac{\cos\theta}{1-\cos\theta},\qquad
 t=\frac{\sin\theta}{1-\cos\theta}.
\]
The \(7\to21\) operation divides the half-angle tangent by 3. On the circle, writing \(z(t)=(t+i)/(t-i)\), it is the exact fractional-linear map \(z(3t)=(2z(t)+1)/(z(t)+2)\), not angle tripling. The integer rails move by \(9t^2\) and \(9t^2+2\); \(E(3t)=9E(t)+4,\ C(3t)=9C(t)-4\). In particular \(443=9\cdot49+2\). These identities explain the placement on the rails, but geometry alone does not select which side to take.

The neighboring hypotenuses show a second angle mechanism. \(25=5^2\) has one primitive positive triple, obtained from \((2+i)^4=-7+24i\). \(221=13\cdot17\) allows two inequivalent sign choices:
\[
 (3+2i)(4+i)=10+11i,\qquad
 (3+2i)(4-i)=14+5i.
\]
Squaring gives the two triangles \((21,220,221)\) and \((171,140,221)\), up to signs and axis choice. These are genuine angle-sum/difference alternatives from the \(5,12,13\) and \(8,15,17\) triangles; the latter connects to the repo's [earlier triple work](https://github.com/eliottcassidy2000/math/commit/e4b3ddeb6b56425b54a98a6764e2afe886f6107c). The number of phases depends on the factorization of the **hypotenuse**, not on whether the lifted scalar is a tournament gap.

## 3. The upper rail is a physical arc flip, but not a factorwise one

The [audit](audit.js) gives an eight-vertex strong tournament with outgoing masks
\[
 (210,140,233,33,174,195,26,72)\quad (H=441).
\]
Reversing \(6\to3\), in zero-based labels, changes the fourth and seventh masks to 97 and 18 and gives \(H=443\). This is minimum order: the exact all-tournaments maximum at order seven is 189, obtained by scanning all Hamiltonian-spine boards; monotonicity under insertion covers smaller orders. In the [Grinberg–Stanley odd-cycle pack formula](https://arxiv.org/abs/2307.05569), the move takes \((C_3,C_5,C_7,P_2)\) from \((16,50,62,46)\) to \((16,48,63,47)\). With no triple pack at order eight, the gain is exactly \(-2+4=2\). At order seven the replay also gives a \(49\to51\) one-arc switch; its gain has the different decomposition \(-6+8=2\).

**Cross-component +2 obstruction.** If an arc between distinct strong components is reversed and the ordinary Hamiltonian-path gain is \(+2\), the original total must be \(1\) or \(3\).

Proof. Cut between ordered components so that \(X\) dominates \(Y\), and reverse \(a\to b\), \(a\in X,\ b\in Y\). Let \(F_X\) count paths in \(X\) that end at \(a\). Let \(G_X\) count two ordered paths covering \(X\), with the second starting at \(a\); the first is allowed to be empty. Use the converse definitions for \(Y\), so \(F_Y\) counts paths starting at \(b\). Lost paths are exactly \(F_XF_Y\). Gained paths decompose uniquely as \(X_1Y_1 b a X_2Y_2\), yielding \(G_XG_Y\). In particular \(G_X\ge H(X-a)\ge F_X\). The difference \(G_X-F_X=2k_X\) is even by applying Rédei to the same flip with a singleton on the other side. It is zero exactly when \(a\) is a sink: the contribution with second path \((a)\) is then all of \(G_X\), while any outgoing neighbor contributes an additional path split. In the zero case \(F_X=H(X)\). The analogous statements hold for \(Y\).

Now the gain is \(2k_X F_Y+2k_Y F_X+4k_Xk_Y\). To get \(+2\), exactly one side is active with \(k=1\), and the other has \(k=0,H=1\). On the active \(X\)-side, \(a\) can have only one outneighbor \(w\): two neighbors would give two second paths of length two and at least one of length three. The term with second path \((a,w)\) now forces \(H(X-\{a,w\})=1\); otherwise it alone contributes at least three to the defect. So the remainder is a transitive list \(r_1,\ldots,r_m\). The defect is
\[
1+\sum_{w\to r_j}2^{m-j}+
 \mathbf{1}_{m=0\ \mathrm{or}\ r_m\to w}.
\]
The last term counts paths of \(X-a\) ending at \(w\). This expression equals two only when \(w\) beats none of the list or beats its very last vertex alone. The corresponding \(X\) is respectively transitive, or a transitive prefix followed by a directed triangle. Hence \(H(X)=1\) or \(3\). Converse handles the other active side.

For example, \(441=49\cdot9\) is available by ordered join, but **no +2 flip on that joined witness can give 443**. A flip across components is excluded by the theorem, and a flip inside any component is multiplied by the remaining component counts, which cannot turn an even change into \(2\) unless every other component has count 1. Any \(441\to443\) switch must therefore act within a single nontrivial 441-path strong core, up to transitive padding. The eight-vertex witness above does exactly that.

## 4. Squared gap 49 and the degree-57 comparison

Because 7 is forbidden, a path-count factorization of \(49\) cannot be \(7\cdot7\). Every \(49\)-path tournament has a single nontrivial strong component, with count 49. The first possible order is seven. On seven vertices there are exactly **seven** strong classes, all rigid, giving **343 = \(7^3\)** fixed-spine presentations. A bounded strong-deletion census finds one further core at order eight and none at order nine; larger cores cannot occur. The census uses [Moon's strong-deletion theorem](https://doi.org/10.4153/CMB-1966-038-7), monotonicity under insertion, and canonically comparing the codes of all actual path framings. Thus the seven-vertex coincidence is exact, but there are eight cores in all. This refines the previous [multiplicative-monoid view of 49](https://github.com/eliottcassidy2000/math/commit/a76d055e2538c940255f37db00345339a6b92d5b).

In the Moore spectral family from the [preceding pairing discussion](../chanpak_dyadic_moore_minimum_words_20261203/), \(t^2=4d-3\), so the same two rails are \(4d-3,4d-1\). For \(t=7,21\) the candidate degrees are 13 and 111, which fail trace divisibility \(t\mid15\). For \(t=15\), the corresponding half triangle is \((7.5,56,56.5)\), with rails 225, 227. Here trace divisibility passes; this is exactly where the circle/rail model stops deciding anything about existence. The genuine structural bridge remains the neighborhood code and disjointness, not the numerical rail choice.
