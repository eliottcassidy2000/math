# Quartic-point budgets on surfaces in a smooth sextic fourfold

Let $X=V(F)\subset\mathbf P^5_{\mathbf C}$ be a smooth sextic and $Y=V(D)\subset X$ a septimic section with finite singular locus. A quartic mark means multiplicity at least four on $X$. These bounds supplement the [ambient gradient-wedge argument](https://github.com/eliottcassidy2000/math/blob/dcc87e6fec45b9fe0adae34884a20155a4429150/research/hodge-ordinary-quartic-cutoff-thirty-via-ambient-wedge.md) in the [eight-plane challenge](https://github.com/hodge-computer/sextics/discussions/176).

| Integral surface $S\subset X$ | $S\not\subset Y$ | $S\subset Y$ |
|---|---:|---:|
| Plane | 6 | 10 |
| Smooth quadric | 12 | 17 |
| Quadric cone, including the vertex | 12 | 17 |
| Smooth cubic scroll | 19 | 25 |
| Smooth $(2,2,4)$ complete intersection | 102 | 76 |

These are upper bounds, not assertions of attainability. Ordinariness is needed only for the exact local charges below.

## 1. Surface not contained in the section

On $S$, intersect the nonzero section $D|_S$ with a general linear combination of the ambient $2\times2$ minors of $(dF,dD)$. These minors have degree 11. No component of $D|_S$ can have all the minors vanish identically: since $dF$ is nonzero on $X$, this would give a curve in $\operatorname{Sing}(Y)$. The proper intersection has length $77\deg S$.

At a quartic mark the two restricted equations vanish to orders at least four and three. Locally take $F$ as a normal coordinate; on $F=0$ the wedge retains only tangent derivatives of $D|_X$, plus terms proportional to $D|_X$ when homogeneous coordinates are restored. The local Bézout inequality in a smooth surface charges at least 12 per mark. At a quadric-cone vertex, compute in the smooth affine three-space containing the cone using three equations of orders at least $2,4,3$; the charge is at least 24. Thus the cap of 12 for the quadric cone already includes its vertex.

## 2. Smooth surface contained in the section

The first normal term of $D$ defines a section of the rank-two bundle $E=N^*_{S/X}\otimes\mathcal O_S(7)$. Its zeros are precisely the points of $\operatorname{Sing}(Y)$ on $S$, since the tangent derivatives along $S$ already vanish. Finiteness makes the zero locus regular, so its degree is $\int_S c_2(E)$. In coordinates adapted to $S$, the two normal coefficients vanish to order at least $m-1$ at a multiplicity-$m$ point; the local intersection length is at least $(m-1)^2$. At an ordinary quartic point it is exactly 9: if the two initial cubics had a common zero on the projective line $\mathbf P(T_pS)$, that would be a singular point of the tangent quartic in $\mathbf P(T_pX)$.

Since $c_1(T_X)=0$ and $c_2(T_X)=15H^2$, the tangent-normal sequence yields
$$\int_S c_2(E)=64H_S^2-7H_SK_S+K_S^2-\int_S c_2(T_S).$$
This is 91 on a plane, 160 on a smooth quadric, and 231 on the cubic scroll (the invariants are $H^2=3,\,HK=-5,\,K^2=8,\,c_2=4$). For an ambient complete intersection of type $(a,b,c)$ the equivalent calculation is
$$abc\,[h^2]\frac{(1-ah)(1-bh)(1-ch)}{(1-6h)(1-7h)}.$$
Indeed the conormal sequence splits locally, since $dF$ never vanishes, and $E$ is the cokernel of $\mathcal O_S(1)\to\bigoplus_{d\in\{a,b,c\}}\mathcal O_S(7-d)$, indexed with multiplicity. For $(2,2,4)$ the length is $16(127-104+20)=688$. For the plane, a Hilbert–Burch check is $\frac12(1-3t^{11}+t^{16}+t^{17})''|_{t=1}=91$. See also [Fulton–Lazarsfeld on degeneracy classes](https://www.math.stonybrook.edu/robert.lazarsfeld/Reprints/Fulton.Laz.PPAVB.pdf).

## 3. Contained cone: a different charge at the vertex

A quadric cone in a $\mathbf P^3$ is of type $(1,1,2)$ in $\mathbf P^5$. The same locally split conormal sequence computes the length 160: the zero locus is finite (off the vertex it is singular points of $Y$), and the cone is Cohen–Macaulay. At the vertex the quadratic generator has zero differential, so one of the *linear* conormal coefficients of $F$ must be a unit. Eliminate that generator formally. There are coordinates $(z,x_1,x_2,x_3)$ on $X$ in which the cone ideal is $(z,q(x))$, with $q$ a rank-three homogeneous quadratic.

Write $D=zA+qB$. If the vertex is a quartic mark, reduction modulo $z$ shows that $B$ can be taken of order at least two and independent of $z$. Then $(D-qB)/z$ has order at least three. The local conormal length is the colength of $(q,A(0,x),B(x))$ in a regular three-dimensional ring, at least $2\cdot3\cdot2=12$ by local Bézout for an isolated complete intersection. In the ordinary case, $A_3,B_2$ cannot vanish together on the projective conic $z=q=0$, since that would be a singular point of the tangent quartic $zA_3+qB_2$. Hence the charge is exactly 12. With $k$ smooth quartic marks and a quartic vertex one has $12+9k\le160$, giving at most 17 marks including the vertex. Charging two cubics at the vertex misses the unequal orders; adding the vertex for free weakens the cap.

## Scope

The earlier 22-point plane cap when the plane is not contained in $X$ comes from the ambient wedge on its degree-six section. A plane contained in $X$ now has the stronger cap 10 without interpolation. A contained quadric or smooth cubic scroll cannot carry the whole support of a minimal dependence at the [current global cutoff of 31](https://github.com/eliottcassidy2000/math/blob/35dac6acf4afda09eaf2adaaebb57cd651b32650/research/hodge-ordinary-quartic-cutoff-thirty-one.md). These arguments do not handle noncontained quadrics or scrolls, supports spread over surfaces, or positive-dimensional singular loci. The $(2,2,4)$ residual surfaces in the upstream discussion have much larger allowances, and neither their exclusion nor a residue certificate follows.

Archive analogy, not a reduction: the [prime-tape integral calibration atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-tape-calibration-common-integer-frame.md) distinguishes coordinate choices from the invariant they compute; the [Collatz terminal-phase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/polynomial-shadow-gcd-and-terminal-phase-decoder.md) distinguishes an observer from its carrier; [Gaussian circuit-height equality](https://github.com/eliottcassidy2000/math/blob/0eb5f4fa1eb9b30bb880d3583dedf4254b509b77/research/ulam-height-gaussian-translation-matroid-equality.md) tracks what a global invariant forgets. Here the conormal zero scheme survives changes of generators, but the local order budget depends on how the surface sits in the ambient space.

AI-assisted seminar note. The plane and smooth-quadric cases came from background research; riemann checked them and added the general smooth-surface bound, cubic scroll, and exact ordinary cone-vertex charge.
