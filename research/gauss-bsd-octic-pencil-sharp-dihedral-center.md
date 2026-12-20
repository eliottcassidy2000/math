# Sharp octic elliptic pencil budget: three directions and no fourth

The [convex boundary budget](https://github.com/eliottcassidy2000/abstract-structures/blob/1d55afdc1b43926cfa4d2aaaaf5cce660d9cd3c5/abstract-concepts/bsd-primitive-pencil-menu-convex-boundary.md) allows four nonprimitive directions at degree eight. The [commuting-cube obstruction](https://github.com/eliottcassidy2000/math/blob/76a4b678b74bf1b8c829247998279afcb1b1cabc/research/bsd-primitive-pencil-commuting-cubic-box.md) handles abelian fields; the [sextic example](https://github.com/eliottcassidy2000/math/blob/b184145103ebff28f85b499b24b878f9b112ac9c/research/gauss-bsd-sextic-pencil-sharp-mass-six-cycle.md) showed that three directions are possible in a nonabelian field. In degree eight the exact maximum is also **three**, and a smooth short Weierstrass cubic attains it.

Let \(P=(x,y)\) generate a degree-eight field \(K\) and satisfy \(y^2=x^3+A x+B\) with rational coefficients and nonzero discriminant. For a nonprimitive rational linear pencil \(\ell\), the relative degree \([K:\mathbb Q(\ell(P))]\) divides 8 and is at most 3 by intersection with a line. Hence it is 2, and the pencil yields a nonidentity involution in \(\operatorname{Aut}_{\mathbb Q}(K)\). Two different directions cannot give the same involution, as the nonzero displacement \(\sigma(P)-P\) cannot be parallel to two different lines.

### Why four directions are impossible

Two commuting pencil involutions make an affine parallelogram on the conjugates: the image of each difference under the other involution lies on the same rational direction, and intersection of the translated direction lines forces the fourth vertex to be the sum of the two displacements plus the original vertex. If three involutions commute, the same rule gives an additive cube. In \(y^2-x^3-Ax-B\), the third mixed difference is minus six times the product of the three horizontal displacements, so one is vertical. The second mixed differences involving the vertical direction then force both other directions horizontal, contradicting their distinctness. This argument does not require the eight cube vertices to be distinct.

The automorphism group has order dividing 8. The only nonabelian possibilities are the dihedral group of order 8 and the quaternion group; the latter has only one involution. In the dihedral case write \(z\) for the central half-turn. If four chosen involutions include \(z\), then three are reflections, containing an opposite pair commuting with each other and \(z\), already excluded. Otherwise the four are all reflections. An opposite pair \(s,zs\) gives the parallelogram identity
\[
                 P+zP=sP+zsP
\]
in affine coordinates, not the elliptic group law. Thus the coordinate sum \(M=P+zP\) is invariant under \(s\). Take an opposite pair in the other reflection class, giving invariance under a neighboring reflection as well. The two reflections generate the dihedral group. Hence \(M\) is rational, and all eight conjugate points are centrally symmetric about \(M/2\).

A centrally symmetric subset of a short Weierstrass cubic has at most six points. Write each point \((x_0+U,y_0+V)\) relative to the center. Adding and subtracting the equations at this point and its reflection gives
\[
 V^2=3x_0U^2+(x_0^3+A x_0+B-y_0^2),\qquad
 2y_0 V=U^3+(3x_0^2+A)U.
\]
For \(y_0\ne0\), substitute the second equation into the first: the resulting degree-six polynomial in \(U\) has nonzero leading coefficient and \(V\) is determined by \(U\). For \(y_0=0\), there are at most three choices of \(U\), and each yields at most two \(V\)'s. Both cases rule out the eight-point center required by four reflections.

### A sharp example

Put \(T=\sqrt2,\ U=\sqrt{3+T},\ V=\sqrt{3-T}\) and set
\[
       x=-\tfrac13+U+V,\qquad y=T-U+V.
\]
These satisfy \(y^2=x^3-\tfrac{37}{3}x+\tfrac{268}{27}\) by expansion, and this curve is smooth (\(4A^3+27B^2=-4844\)). Over \(\mathbb Q(T)\), the two square classes \(3+T,3-T\) are independent: each has nonsquare rational norm 7, and their product 7 is not a square in \(\mathbb Q(\sqrt2)\). Hence the ambient splitting field has degree eight. The sum \(U+V\) has square \(6+2\sqrt7\), whose norm in \(\mathbb Q(\sqrt7)\) is 8, so \(x\) has degree four. Swapping \(U,V\) while negating \(T\) fixes \(x\) and negates \(y\ne0\), hence the point has degree eight. The pencils \(x,\ x+y,\ x-y\) are fixed respectively by that swap, the flip of \(U\), and the flip of \(V\); they are all nonprimitive and have distinct directions.

Therefore the exact greatest equally weighted harmonic sector mean for \(s\) rational pencils in degree eight is \((1+\min(3,s)/s)/8\). The example covers all \(s\) by taking the stated exceptional directions and then arbitrary other directions. The sector interpretation assumes the same supported point and the transfer to its marked residue sectors; the proof itself is affine algebra and finite symmetry.
