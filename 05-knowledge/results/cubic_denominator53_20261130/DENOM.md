# The denominator cusp of the split cubic has rank exactly three

**PROVED with an exact Frobenius calculation.** Let \(E:y^2=x^3-36x\), \(C:w^2=D(t)=t^{12}-33t^8-33t^4+1\), and let \(H_z\) be the [split non-Galois cubic](../cubic_ogg_cycle_ports_20261130/SPLIT.md). For every rational \(z\) with \(v_{53}(z)<0\), the smooth pullback \(X:w^2=D(H_z(u))\) has exactly the original three rational \(E\)-factors. Together with the [integral-parameter theorem](../cubic_ogg_cycle_ports_20261130/NODES.md), this gives exactly three for every nonzero rational \(z\) in this split family. An actual degree-20 map on its limiting curve is independent of the old maps. All six specified marks survive. The obstruction to smoothing concerns the parity and pole order of a function on the genus-eleven component.

## The two components and the six marks

Put \(A=1121/96,\ B=1189/144,\ e=z^{-2}\). In the two-component model of the parameter line, the coordinates \(u\) and \(v=eu\) satisfy \(xv=e\) at the junction, where \(x=1/u\). The exact formula there is
\[
 H_z+1=\frac{v^2+6e^2-A+2Bx}{3ev+2e^2x+B-Ax}.
\]
The denominator is a unit at the junction. The reduced maps on the components are
\[
 t_M=-1+\frac{-Au+2B}{Bu-A},\qquad
 t_T=r+v^2/B,\qquad r=-1-A/B.
\]
The residues of \(A,B,r,A^2-2B^2\) are \(31,2,10,-1\) modulo 53. The degrees on the two components are one and two, exhausting the generic degree. All twelve seed values have one and two unramified preimages respectively in the smooth loci. Consequently the hyperelliptic model has special normalization \(M=C\) and \(T:w^2=D(r+v^2/B)\) of genera 5 and 11. Above the junction there are two geometric nodes since \(D(r)=51\bmod53\) is nonzero. They are conjugate over the residue field and exchanged by the hyperelliptic involution. After the unramified quadratic extension each has thickness \(h=v_{53}(e)>0\), since the cover is étale there. All branch sections separate on the smooth loci after unramified extension. The resulting semistable model has smooth generic genus \(5+11+1=17\).

For the marked seed value \(d-1\), \(d^2=2\), the central point \(u=d\) lies on \(M\). The two outer points have \(v=\pm6/C_d\) on \(T\), \(C_d=2952d-4176\). Taking the conjugate gives the other triple. All six sections specialize distinctly. The quadratic involution \(v\mapsto-v\) exchanges the two outer points in each triple.

## A degree-20 map passes the level-88 pairing test

Use the seed maps \(g_1,g_2,g_3\) with orthogonal degrees \(8,8,4\) from the [pairing calculation](../cubic_ogg_cycle_ports_20261130/PAIRING.md), taking the sign of \(g_2\) used in the replay. For \(P=(10,\sqrt{51})\) and its hyperelliptic conjugate \(\iota P\), each \(g_i(P)\) has order 34, and
\[
 g_2(P)+2g_3(P)=(-6,0)=g_2(\iota P)+2g_3(\iota P).
\]
Thus the maps \(g_2+g_3\) on \(M\) and \(-g_3\circ\pi_T+(-6,0)\) on \(T\), with \(\pi_T:T\to C\), agree at both nodes. The resulting morphism on the nodal curve is defined over \(\mathbb F_{53}\). Its degree is \(12+2\cdot4=20\), its pairing with the old triple is \((0,8,-4)\), and its squared orthogonal residual is
\[
 20-\frac{8^2}{24}-\frac{(-4)^2}{12}=16.
\]
The source retains all six marked points. Their images on \(E\) obey a stronger restriction. The \(E\)-isotypic part over \(\mathbb F_{53}\) of \(J_T\) is exhausted by pullback from \(C\), by the computation below. Thus a multiple of any component map induced by a rational homomorphism factors through \(\pi_T\), up to translation. Its difference under \(v\mapsto-v\) takes values in a finite group and is constant. Evaluation at a fixed point above \(v=0\) gives zero. The two outer points therefore have the same image. Differences between Weierstrass points map into \(E[2]\), where reduction at 53 is injective.

## Removing the old maps on the quadratic component

The Frobenius polynomial of \(T\) contains the full polynomial of \(C\). Its degree-twelve quotient has zero multiplicity of \(X^2-14X+53\), the polynomial of \(E\). Hence \(\pi_T^*J_C\) exhausts the rational \(E\)-isotypic part of \(J_T\) over \(\mathbb F_{53}\). This test is made before extending the residue field to label the nodes. [Exact replay](denom.gp)

Suppose a fourth rational smooth map exists. For the cubic projection \(\pi:X\to C\), the trace-zero projection \(f=3a-(a\pi^*)\pi_*\) of any independent rational homomorphism \(a\) is nonzero and satisfies \(f\pi^*=0\). We may choose an integral rational trace-zero map whose reduction is surjective on tangent spaces. Indeed take its connected-kernel elliptic quotient and compose with a prime-to-53 rational isogeny to \(E\). The former is smooth on Néron identity components over the unramified base by Bosch–Lütkebohmert–Raynaud §7.5, Theorem 4(ii). The latter exists because the polynomial \(X^2+19\) at Frobenius 19 is irreducible modulo 53. This excludes a rational line in \(E[53]\). [Connected-quotient and isogeny argument, §2](../rational_branch_collision_20261130/QUADRATIC.md)

The special torus maps trivially to \(E\). Write \(f_M,f_T\) for the restrictions on its abelian quotient \(J_M\times J_T\). Under the identification \(M=C\), trace zero gives \(f_M+f_T\pi_T^*=0\). Put \(b=f_T\pi_T^*:J_C\to E\). Then \(f_M=-b\) and
\[
                    2f_T=b\pi_{T,*}.
\]
The latter equality holds as a homomorphism, since \(1-\pi_T^*\pi_{T,*}/2\) projects onto the quadratic Prym up to isogeny, where the residue-field target multiplicity is zero. The differential of \(b\) is nonzero. Otherwise both restrictions would have zero differential, contradicting surjectivity on tangent spaces for the smooth semiabelian special fiber.

Every integral special homomorphism \(J_C\to E\) lifts over a finite unramified extension at 53. This uses the seed's 2-power splitting, its supersingular complementary factor, the lift of the Gaussian endomorphisms of the ordinary target, and division by the 2-power on finite étale torsion. [Integral lifting for this seed, §3](../rational_branch_collision_20261130/QUADRATIC.md). The local map \(2f-\widetilde b\pi_*\) therefore specializes to zero on \(J_T\) and to \(-3b\) on \(J_M\), which is separable. Evaluate it on \([P-\iota P]\) to obtain an anti-invariant curve map, introducing an additional factor two that preserves separability. Its constant value on \(T\) is 2-torsion. Translate by the unique lift of this torsion point to send the constant to the origin. Call the resulting nonconstant special map on \(M\) by \(m\).

## The odd pole-order obstruction

The two attaching points have the same ramification index \(j\) for \(m\) since \(m\iota=-m\). Riemann–Hurwitz for this separable map from a genus-five curve to an elliptic curve bounds the sum of the different exponents by 8. Both exponents are at least \(j-1\), so \(j\le5\). The local generic map extends to the stable model. It first extends on a regular resolution because a rational exceptional curve maps constantly to an elliptic curve, and it then descends over the contracted rational chains as in the [previous two-node argument](../cubic_ogg_cycle_ports_20261130/NODES.md).

Choose an odd target parameter at the origin, for instance \(-X_E/Y_E\). Its pullback \(s\) is an odd formal function along the smooth punctured component \(T^\circ=T\setminus\{P_+,P_-\}\), reducing identically to zero. At either node the completed equation is \(xy=\pi_0^h\), where \(\pi_0\) is a uniformizer, \(x\) runs along \(T\), and \(y\) along \(M\). Expand \(s\) into pure \(x\)-powers and pure \(y\)-powers with integral coefficients via this equation. On the punctured \(T\) chart the term \(c_i y^i\) contributes \(c_i\pi_0^{ih}x^{-i}\). The coefficient \(c_j\) is a unit because the restriction on \(M\) has vanishing order exactly \(j\).

For \(1\le n\le jh\), assume \(s\) vanishes modulo \(\pi_0^n\) on \(T^\circ\). The reduction of \(s/\pi_0^n\) there is an odd rational function on \(T\) with poles only at \(P_\pm\), each of order at most \(\lfloor n/h\rfloor\le5\). Any such function vanishes. Indeed the nodes are the whole hyperelliptic fiber \(v=0\). Taking \(q=1/v\) and \(Y=w/v^{12}\), their complement has affine ring
\[
        k[q,Y]/(Y^2-q^{24}D(r+q^{-2}/B))
\]
over the splitting residue field \(k\). Every odd regular function there is \(Y\) times a polynomial in \(q\). A nonzero one has pole order at least **12** at both nodes. Induction starting at \(n=1\) forces successive vanishing. But at \(n=jh\) the coefficient of \(x^{-j}\) is the nonzero residue of \(c_j\). This contradiction excludes every fourth rational map on the smooth member, regardless of degree.

The same mechanism applies to another degree-one plus degree-two degeneration when its components satisfy these hypotheses, including exhaustion of the target on the quadratic component and two unramified attaching points forming one hyperelliptic fiber. Here the obstruction is the inequality between a ramification bound on the nonconstant component and the first possible pole order of an odd function on the constant component. The two attaching points in the earlier compact-type calculation were distinct Weierstrass points.

Run the command in the first line of [denom.gp](denom.gp) to verify the two normalizations, the Frobenius division, the marked-fiber identity, and the degree and pairing.

## Varying the quadratic branch pair at 53

**PROVED for this reduction type.** Suppose a rational cubic has a semistable model at 53 in which the source parameter line degenerates into two smooth rational components over \(\mathbb F_{53}\), meeting at one rational point with positive thickness. Suppose its morphism to the fixed target line has degrees one and two on them. If the two critical values of the quadratic component avoid the twelve seed roots, the preceding proof rules out a fourth rational copy for **every** choice of those critical values. The junction can also vary. Its image is rational and the seed has no \(\mathbb F_{53}\)-rational zero, so the junction always lifts to an unramified hyperelliptic pair. With the critical values disjoint from the seed the double cover has the same two smooth normalizations of genera five and eleven, and the same odd pole bound.

For the required calculation let \(q\) be the squareclass of the parameter-line quadratic extension over the target. It is represented by a binary quadratic form whose zeros are the two critical values. The pullback of \(w^2=D(t)\) to this component is a biquadratic cover over the target line. Its two positive-genus sign factors up to isogeny are \(J_C\) and the Jacobian of \(s^2=q(t)D(t)\); the third sign factor is a genus-zero double cover of the line. Over \(\mathbb F_{53}\) the latter genus-six Jacobian has zero multiplicity of \(E\) for all 1,431 split branch divisors and 1,372 conjugate branch divisors disjoint from the seed, in both scalar squareclasses. This is the [complete quadratic census at 53](../rational_branch_collision_20261130/QUADRATIC.md), with its [original exact replay](../rational_branch_collision_20261130/prime53.gp). It supplies precisely the residue-field hypothesis used above. The statement does not assume that the six labels are already globally split.

The six remaining conjugate pairs in the quadratic census are pairs of seed roots; they too are covered in this two-component reduction when one takes the **normalization** of the generic pullback. Each of the two common values now contributes a double, rather than two simple, roots of the special branch polynomial on the quadratic component. These disks are disjoint from the \(M,T\) junction, whose image is rational. In a transverse coordinate at one double root, separate the other simple factors and take a square root of the local unit over an unramified extension. Weierstrass preparation and completing the square reduce the formal local hyperelliptic equation to \(w^2=s^2-c\) with \(c\) in the maximal ideal. If \(c=0\), generic normalization separates its two branches. Otherwise this is a self-node of thickness \(v_{53}(c)\), with a rational chain in its regular resolution. The normalization of \(T\) now has 20 odd branch points and genus 9; its two original junction points still form one unramified hyperelliptic fiber. On the abelian part the quadratic Prym is the genus-four Jacobian with branch polynomial given by \(D/q\) up to a scalar squareclass, which also has zero \(E\)-multiplicity in the cited complete census. The additional tori map trivially to \(E\).

At a self-node no new pole enters the odd-function argument. The target parameter \(s\) is regular near that point because the entire quadratic component is constant at the origin. Whenever \(s/\pi_0^n\) is integral on the punctured component, it has no horizontal pole and no vertical pole at the generic point of that component. The self-node lies on no other vertical component. Its normal local surface ring therefore contains \(s/\pi_0^n\) by the height-one valuation criterion. Its pullback to the normalization is regular on both branches. The only possible poles in the induction are still the two \(M,T\) junctions. The minimum nonzero odd pole order along such a hyperelliptic fiber is now 10, still larger than 5. This covers all 2,809 separated branch divisors for the quadratic component in this two-component degeneration.
