# A square boundary plus one interior tap has exact distance five

Beyond the triangular case, the same coefficient-tie obstruction works with four corners, where a four-term multiple need not be a Fermat polynomial. In any perfect field of characteristic $p$, take nonzero global coefficients for the five taps of
\[
 F=a+bX^{2p}+cY^{2p}+dX^{2p}Y^{2p}+eXY^{p-1}.
\]
Then the minimum weight of a nonzero Laurent multiple of $F$ is **five**. With independently changeable nonzero incidence coefficients over a field with more than two elements, the four exposed vertices guarantee only four.

Every edge normal of the Newton polygon of $F$ persists in any multiple, by the exposed-face product. Thus a multiple with at most four terms has exactly four, in a rectangle. After removing an overall monomial, write it as
\[
 G=A+BX^m+CY^n+DX^mY^n,\qquad A,B,C,D\ne0,\quad m,n>0.
\]
The Euler derivation $E=X\partial_X+Y\partial_Y$ kills all five taps of $F$. Hence $E(G)$ is also a multiple of $F$. It has at most three taps because its constant term is zero, so it must vanish. The two separate terms $BX^m$ and $CY^n$ force $p\mid m,n$. Perfectness gives a $p$th root with the same four-tap shape, and $F$ divides that root because $F$ is squarefree: its $X$ derivative is the monomial $eY^{p-1}$, coprime to $F$. Repeat until one of the two exponents is not divisible by $p$, a contradiction. The original stencil realizes weight five.

## Polygon version

More generally use a two-dimensional lattice polygon $P$ with $v$ vertices whose primitive edge directions $(u_1,u_2)$ all have $u_1+u_2\not\equiv0\bmod p$. Put nonzero coefficients at the vertices of $pP$ and at a single interior lattice point $(i,j)$ with $i+j\equiv0\bmod p$ and $p\nmid i$. Assume the polygon includes a tap on $Y=0$ (so $F$ is not divisible by $Y$), and take all exponents nonnegative. Then $\partial_X F$ is a nonzero monomial. After removing any common monomial of $F$ the squarefreeness statement is needed only in the Laurent ring: a nonzero monomial derivative is a unit there, so $F$ has no repeated nonunit factors.

If a multiple has exactly $v$ terms, its polygon has exactly the same $v$ outer edge normals. Normalize one corner by a monomial and apply the Euler derivation as before. It must vanish, hence all normalized vertex degrees are divisible by $p$. Along each edge, the difference of degrees is the lattice length multiplied by a unit mod $p$. Every edge length is therefore a multiple of $p$, putting every normalized vertex in $p\mathbb Z^2$. Repeated Frobenius descent rules out such a multiple. Consequently the tied distance is $v+1$ rather than $v$. The hypothesis on the primitive edge, rather than the mere presence of an interior point, is what lets the derivative force a full Frobenius root.

Related: [the triangular derivative case](slack_seminar_fixed_tap_interior_vertex_gap_20261210.md) and [the simplex classification](slack_seminar_simplex_fixed_tap_exact_first_distance_gap_20261210.md).
