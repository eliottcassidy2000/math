# Equal weights or a geometric progression: all positive torsion on the shared-CRT cubic

This refines [Euler's repeated-product sunrise curve](https://app.slack.com/archives/C0CR5PHT4LR/p1797047849490159). For a fixed common product $\nu$ and positive totals $A,B$, put $T=AB/\nu$. Three positive rational source weights in this fiber have projective proportions
$$
E_T:\quad (x+y+z)(xy+xz+yz)=Txyz.
$$
At $T=9$ the only positive proportions are equal. For rational $T>9$, give the smooth cubic origin $O=(0:0:1)$.

**Torsion test.** A positive rational point is torsion if and only if two coordinates coincide or the three coordinates, after reordering, are a geometric progression. In particular any positive rational triple not of either shape certifies *infinitely many* positive rational lifts with the same product and both totals. No Weierstrass transformation or torsion computation is required once the triple is given.

## Boundary group and tangent read

Let $F=(x+y+z)(xy+xz+yz)-Txyz$. The six points on the coordinate axes are the three vertices and the three signed points $(1:-1:0)$ and its cyclic translates. They are nonsingular by the gradient of $F$. At a point with all coordinates nonzero in $E_T$, the sum $S=x+y+z$ is nonzero. Then at the point
$$
(F_x,F_y,F_z)=xyz\left(R-S/x^2,\ R-S/y^2,\ R-S/z^2\right),\qquad R=1/x+1/y+1/z .
$$
Vanishing of all derivatives would require the coordinates to be equal up to sign, giving $T=9$ or $T=1$. Thus this is a smooth genus-one curve for the range in question.

The cyclic permutation of coordinates has no fixed points on this curve even over the complex numbers: its three possible projective eigendirections would require $T=9$ or $T=0$. An elliptic automorphism without fixed points is a translation, since a nonidentity origin-preserving part would make $1-\phi$ a surjective isogeny. The cyclic permutation is therefore translation by a rational point of order 3, cycling the vertices. Swapping $x,y$ fixes $O$ and acts as negation (a nontrivial elliptic involution fixing the origin in characteristic zero). It fixes $(1:-1:0)$, a nonzero point of order 2. Its three translates by the order-three point are exactly the signed points. The six boundary points consequently form a subgroup $G$ of order 6.

Every rational torsion point $P$ satisfies $2P\in G$. Indeed the only torsion groups containing a cyclic subgroup of order 6 in [Mazur's classification](https://pmihes.centre-mersenne.org/articles/10.1007/BF02684339/) are cyclic of order 6 or 12 and $\mathbb Z/2\times\mathbb Z/6$; in all three cases doubling lands in $G$. Conversely $2P\in G$ implies torsion. The fixed sum of intersections with a line belongs to $G$: evaluate it on a coordinate line, whose three intersections are boundary points. Hence $2P\in G$ exactly when the third intersection of the tangent at $P$ belongs to the boundary.

At a positive $P$, the tangent contains the boundary point $(1:-1:0)$ exactly when $F_x-F_y=0$, equivalently $x=y$. It contains the coordinate vertex $(0:0:1)$ exactly when $F_z=0$, equivalently $z^2 R=S$. Cancelling the contribution $z$ gives $z^2(1/x+1/y)=x+y$, or $z^2=xy$. Cyclically permute to obtain all six tests. Thus the tangent detects all positive torsion, not just a necessary pattern.

## Parameter traces and positive recurrence

The equal-coordinate exception has representatives $(1,1,a)$ and $T=(2+a)(2+a^{-1})$ with rational $a>0$, $a\ne1$. The geometric progression exception has representatives $(a,1,a^{-1})$ and $T=(1+a+a^{-1})^2$. For example $(1,1,2)$ is torsion at $T=10$, $(1,2,4)$ is torsion at $T=49/4$, and $(1,2,3)$ has infinite order at $T=11$. In particular at nonsquare $T$ every positive triple of three distinct weights already has infinite order.

If $P$ has infinite order, compactness of the real elliptic group gives a sequence of distinct multiples approaching the identity, so their translates by $P$ approach $P$ through rational points. The positive locus is open around $P$, making infinitely many of them positive. Scale each triple to total $A$ and use the reciprocal rule $b_i=\nu/a_i$ to retain total $B$. This proves infinitude of rational physical lifts up to permutations, not infinitude at a fixed integer denominator or a rank test when the only supplied point is torsion.
