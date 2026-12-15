# One and two carry marks at a nonroot Roth slope: exact local normal forms

**Proved for the completed symbolic slope chart.** This prices an explicitly supplied second mark. The released argument has one form F; no second admissible carry, terminal witness, or cross-prime comparison is inferred.

[Shannon's first graph carry](https://github.com/eliottcassidy2000/math/blob/ec8c4d652c2c4fc1090858aae2e91c238cdb8c05/research/absolute_shtuka_roth_first_witt_carry_projective_slope_exact_locus_20261215.md) gives the normalized intercept H(t)=(f(t^p)−f(t)^p)/p reduced mod p, with the numerator formed using the integral lift first. The [local Smith profile](https://github.com/eliottcassidy2000/math/blob/fa8c6f38ebae1fa998264a2f5d9cd42cf5e3692a/research/absolute_shtuka_roth_first_carry_rational_centers_local_smith_20261215.md) and [conductor](https://github.com/eliottcassidy2000/math/blob/e690b50f874438728e30f333f849cef455676dc7/research/roth-first-witt-carry-exact-conductor.md) price one marked carry. Here we identify the whole order in a suitable formal parameter, and give the exact improvement from adding a second mark.

The released [Roth selector condition](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L51-L63) excludes p dividing xyD, so a unit slope a=x/y mod p is the relevant case. It does not force F(x,y) to be zero mod p. We study a nonroot slope, where the generic carry chart can degenerate.

## A tame normal form inside the inseparable chart

Let k be a field of characteristic p, B=k[[u]], A=k[[u^p]]. Subtract the base series (terms of exponents divisible by p) from a single generator H∈B. Suppose the resulting first exponent e is prime to p, so the remainder is G=cu^e(1+u U(u)), c∈k^×. There is a unique formal e-th root of 1+u U(u) with constant term 1: recursively each next coefficient has multiplier e. Take
```
w=u (1+u U(u))^(1/e).
```
Then B=k[[w]], A=k[[w^p]] (raise the invertible parameter change to the p-th power), and **A[H]=k[[w^p,w^e]]**. The leading coefficient c needs no e-th root: it is a base unit. This is an actual equality of orders in a changed parameter, not just equality of their value semigroups. In this parameter the minimum base clearing power for a specified read is read from its coefficient lanes modulo p, not from the determinant's aggregate length.

## Exact second-mark effect when e=2

Assume p is odd and the first exponent is 2. In the parameter above, write the second candidate H_2 as its even part plus its odd part. Its even part already belongs to k[[w²]]. Let j be the least odd exponent with nonzero coefficient in its odd part, or infinity if none. Then
```
A[H,H_2] = k[[w²,w^m]],      m=min(p,j).
```
Indeed if j<p the odd part is w^j times a unit in k[[w²]], and this unit is invertible in the old order. If j>=p the entire odd part is already allowed. Thus the exact conductor in B is w^(m−1)B: even powers all survive, and an odd exponent appears iff it is at least m. The cokernel dimension over k is (m−1)/2; the missing powers are precisely 1,3,…,m−2. Since m<=p, all these directions cost one base digit, and all others are unit directions. A nonzero cubic after subtracting a multiple of the first mark therefore leaves only the single missing direction w; it still does not make the new order equal to B. A change of integral lift of the **same** F by pG adds a base polynomial and does not improve this order.

## Explicit two-mark gain on every common unit nonroot of two binomials

Take p>=5, 2<=d<p and f_b(t)=t^d+b with b≠0. Fix a∈F_p^× with f_b(a)≠0. Then the first exponent of the carry minus its value is exactly 2. In fact with R=t f'_b/f_b one has
```
H_b' = f'_b f_b^(p−1)(R^(p−1)−1),
R' = d² b t^(d−1)/f_b².
```
At a the factors f_b,f'_b,R,R' are nonzero, so H'_b has a simple zero. The ratio of its cubic to quadratic coefficient in the original parameter u=t−a is
```
H_b'''(a)/(3 H_b''(a)) = [(d−3)/a − 2 f'_b(a)/f_b(a)]/3 .
```
For the identity, take the second-to-first derivative ratio of H_b' at its simple zero. With A_0=f'_b f_b^(p−1), it is 2A_0'/A_0 + R''/R' − 2 R'/R. Substitute f'_b=d t^(d−1), R'/R=d/t−f'_b/f_b, and R''/R'=(d−1)/t−2 f'_b/f_b.

For two distinct b's with common unit nonroot a, these ratios differ (the numerators f'_b(a) are the same nonzero value and the denominators differ). Subtract a scalar multiple of one centered carry from the other to cancel the quadratic term: the cubic survives. Equivalently, in the straightened parameter of the first carry the second has j=3. The conductor drops from **u^(p−1)** to **u²**, and the base Smith losses from **(p−1)/2** copies of one to **one**. The order gains all jet directions except the linear one. This example uses two *different* binomial forms; it is a control for the cost of genuine extra marks, not a construction of such a mark from the single released graph.

**Boundary.** The [axis torsion result](https://github.com/eliottcassidy2000/math/blob/605c974487b1d9083f288b23bc402831c6ab1dd9/research/roth_first_higher_witt_graph_exact_vertical_torsion_20261215.md) is a different filtration defect; a better transverse chart does not itself give a nonzero output in M56484. The source test is now explicit: does a permitted higher-coordinate row contribute a different odd jet after normalizing the first graph carry, or is it just another base-lift representative? The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) retains the individual lane rather than replacing it by the least common clearing scalar. The [moving Smith translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md) reminds us that a formal parameter change must move the reads too; this parameter is not assumed to preserve the original global weight caps.

**Replay.** For p=5,7,11,13,17,19,23, integers 2<=d<min(p,10), nonzero a,b modulo p with a^d+b nonzero, expand the integral polynomial (F_b(T^p)−F_b(T)^p)/p with the binomial theorem and shift T=a+u through order three. The linear coefficient is zero, the quadratic is nonzero, and the displayed ratio holds at all 10,026 sites; the ratios differ at all 78,480 unordered paired b choices. At p=5,d=3,a=1, the carries for b=1 and b=2 start respectively 4+4u²+u³ and 2+2u²+2u³. Subtracting twice the second from the first leaves cubic coefficient 2. This is the one-missing-lane model above, rather than a unit linear mark. [Neményi's derivative repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/27552a01b1a5386fdbd6dd8230fa5b622de49f5b/sources/project11-roth-first-carry-critical-at-prime-field-inputs.md) concerns a different extra read; a derivative can supply a linear mark if admitted at its index weight.
