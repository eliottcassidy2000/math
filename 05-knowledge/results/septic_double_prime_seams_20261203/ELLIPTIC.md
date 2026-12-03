# Both golden septics are division fibers on one smooth elliptic curve over Q

**PROVED.** There is a rational dual seven-isogeny \(\psi:B\to A\) and an infinite-order point \(R\in A(\mathbf Q)\) with the following properties. Its seven preimages have the Galois action of the roots of \(D_7(X)=3\). Those of \(2R\) have the action of the roots of \(D_7(Y)=7\). Under the identifications below **elliptic doubling itself** takes the address \(x\) to \(x^2-2\). The [previous construction](../golden_septic_paley_pollock_20261203/README.md) identified the linear action on a different elliptic kernel. The translation part is decisive here.

## The point and its seventh-power calculation

Let \(K=\mathbf Q(\sqrt5)\), \(\phi=(1+\sqrt5)/2\), and \(u=\phi+1\). Take the Tate normal form
\[
 E_t:\quad y^2+(1-c)xy-by=x^3-bx^2,\qquad c=t(t-1),\quad b=tc.
\]
For a nonsingular member, \(P=(0,0)\) has order seven. The chord law gives \(2P=(b,bc)\), \(3P=(c,b-c)\), and the line from \(P\) to \(3P\) is tangent there, so \(7P=O\). Let \(\pi:E_t\to E_t/\langle P\rangle\) be the quotient and twist its dual and both curves by 5 to obtain \(\psi:B\to A\), where \(A=E_t^{(5)}\).

Set \(t=6/5\). On \(E_t(K)\) take
\[
 R_K=\left(-\frac15,\frac{19\phi+18}{125}\right).
\]
Its conjugate is \(-R_K\), so it represents a rational point \(R\) on the twist. In the twist coordinates \(X=x,\ Y=(2y+(1-c)x-b)/\sqrt5\), its two rational coordinates are **\((-1/5,19/125)\)**.

A rational function with divisor \(7[P]-7[O]\) is
\[
 f(X,Y)=\left(\frac{Y(Y-cX)}{(X-b)(X-c)}\right)^2 (Y-(t-1)X)
\]
in the original coordinates on \(E_t\). Indeed the tangent at \(P\) is \(Y=0\), and the chord through \(P,2P\) is \(Y=cX\). Their product divided by the vertical lines at \(2P,3P\) has divisor \(3[P]-[3P]-2[O]\). Squaring this and multiplying by the tangent through \(3P,3P,P\) gives the displayed divisor. Direct substitution gives the certificate
\[
           f(R_K)=\frac{76\phi+47}{625}
                  =\left(\frac{\phi+2}{5}\right)^7u .
\]

Here is why this evaluates the entire division fiber. Before twisting, pull \([P]-[O]\) back under the dual isogeny. The resulting divisor is principal, since the induced pullback on \(\operatorname{Pic}^0\) is \(\pi\) and \(\pi(P)=O\). Choose a rational function \(g\) with this divisor. Its seventh power is \(f\circ\widehat\pi\) after scaling: at the identity the leading coefficient of \(f\) in the parameter \(-X/Y\) is \(-1\), and the isogeny's linear parameter coefficient is rational and nonzero, so the needed constant is a rational seventh power. Translation by a kernel element acts on \(g\) by a seventh root of unity. The character is faithful, since otherwise \(g\) would descend and \([P]-[O]\) would be principal. Thus evaluation at a preimage of \(R_K\) identifies the seven points with the seventh roots of \(f(R_K)\). Dividing by the displayed seventh-power factor yields the torsor of seventh roots of \(u\). [General descent by functions with prescribed divisors](https://arxiv.org/abs/1507.08325)

Over \(\mathbf Q\), both kernels are \(M=\mu_7\otimes\chi_5\), where the torus on the other side is the norm-one torus of \(K\). The norm-one element \(u\) is a rational point on it. Restriction of \(H^1(\mathbf Q,M)\) to \(K\) is injective because restriction followed by corestriction multiplies by two and the group is killed by seven. Thus equality of the classes over \(K\) gives equality over \(\mathbf Q\). Choose the resulting equivariant bijection of seven-element fibers. Multiplication by two is invertible on their kernels and transports that bijection to the fibers over \(2R,u^2\). Writing \(z^7=u\), the individual toric addresses are \(x=z+z^{-1}\) and \(y=z^2+z^{-2}=x^2-2\). The trace is injective on each fiber since \(u\ne u^{-1}\) and \(u^2\ne u^{-2}\). This proves the paired assertion over \(\mathbf Q\).

There is a second, exact polynomial check independent of the descent-function calculation. Change the Tate model to the integral curve \(y^2-29xy+150y=x^3+150x^2\), on which the same point over \(K\) is \((-275,2375\phi-5250)\). Its rational twist point has ordinate 2375 in the completed-square model. Compute the dual isogeny over \(\mathbf Q\) and solve its degree-seven x-coordinate equations at this point and its double inside the respective Dickson fields. Each equation is irreducible and has a unique root in the indicated septic field. For example, on the short source model used in the verifier, the first x-coordinate is
\[
710x^6-1004x^5-3100x^4+4015x^3+2311x^2-1520x-21443/12.
\]
In the quotient ring of the *first* Dickson polynomial, elliptic doubling of that coordinate agrees exactly with the second coordinate evaluated at \(x^2-2\). The y-sign is fixed by the prescribed target point. All operations are over exact fields. [PARI semantics of isogenies and their duals](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html)

## What the maps p, 2p and 7p actually do

**PROVED.** For every integer \(n\) prime to seven, multiplication by \(n\) identifies the fiber above \(R\) with that above \(nR\). In particular for every prime \(p\ne7\), the fibers over \(pR\) and \(2pR\) retain the same splitting field of degree 42, and doubling pairs their seven actual points. In contrast, the fiber above \(7pR\) has a distinguished rational point \(\pi^{(5)}(pR)\). Applying 7 to *every* preimage of \(pR\) gives that same point since the kernel has exponent seven. The six other points form one orbit. Its splitting field is the sextic multiplier field. For \(p=7\) the first fiber has already entered this latter case. These statements concern one fixed degree-seven isogeny as the target point varies. The distinct question where the *degree* varies through \(p,2p,7p\) is treated in [the division-field tower](SEPTIC.md).

**FINITE-EXACT and its consequence.** The untwisted curve has rational torsion \(C_7\). The twist has trivial rational torsion: good reductions at 11 and 37 have orders 14 and 41. In particular \(R\) is nontorsion. The exact rational 2-descent in the verifier returns rank bounds \([1,1]\). Its 2-division cubic field has discriminant −41880 and its class group and unit data are certified. Using this rank computation, the subgroup \(\psi B(\mathbf Q)\) is exactly \(7A(\mathbf Q)\): it contains \(7A(\mathbf Q)\), the index of that subgroup is seven, and \(R\) has nonzero descent class. **Every rational fiber on this curve** therefore has either the sextic multiplier field or the same degree-42 splitting field. The rational parameter of the seven-isogeny, the rational torsion of its twist and the affine action on a division fiber are three different measurements.

## A local obstruction excludes a density-one set of parameters

**PROVED.** Among nonsingular integral Tate parameters \(t\) ordered by \(|t|\), those for which this fixed 5-twisted dual isogeny admits a rational point with the golden septic as its division fiber have natural density zero. The same holds over rational parameters ordered by \(\max(|a|,b)\) in reduced form \(t=a/b,\ b>0\). The positive example above shows the exceptional set is nonempty; its integral presentation also occurs at \(t=-5\), with a change of generator of the rational cyclic kernel. This is a density on the stated parameter line.

Indeed put \(h(t)=t^3-8t^2+5t+1\). The discriminant of the Tate model is \(t^7(t-1)^7h(t)\) and \(\operatorname{Res}(h,c_4)=49\). The splitting field of \(h\) is the real cyclotomic cubic of conductor seven: if \(s=\zeta_7+\zeta_7^{-1}\), then \(s^2+3s+2\) is a root, generates the cubic, and the polynomial discriminant is \(7^4\).

Take an unramified prime \(q>7\) acting by a nonzero translation on the golden septics. Such primes have density \(6/42=1/7\) by Chebotarev. Their multiplier is one, so \(q\equiv\epsilon=(q/5)\pmod7\). Hence \(h\) has three distinct roots modulo \(q\). Suppose the parameter reduces to one of them. It is integral there, different from 0 and 1, and the curve has multiplicative reduction because \(c_4\) is a unit. The marked section is smooth in the reduced cubic, since its y-derivative at \(P\) is the unit \(-b\). Its reduction retains order seven as \(q\ne7\). If the reduction torus has sign \(\tau=+1\) for split and \(-1\) for nonsplit, then \(7\mid(q-\tau)\). Thus \(\tau=\epsilon\). Twisting by 5 gives **split** multiplicative reduction. The cyclic kernel of the forward isogeny lies in the identity component and is its \(\mu_7\). On Tate uniformizations the forward map sends \(z\) to \(z^7\) from period \(q_E\) to period \(q_E^7\). The dual is the quotient
\[
 \mathbf Q_q^*/(q_E^7)^{\mathbf Z}\longrightarrow\mathbf Q_q^*/q_E^{\mathbf Z}
\]
and is surjective. All rational division fibers have a local point. The golden septic has none at this prime because its Frobenius is a seven-cycle. This excludes all three residue classes. [Tate uniformization](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf)

For any finite set of such primes, CRT gives a surviving fraction \(\prod_q(1-3/q)\) of integer parameters. Their reciprocal prime sum diverges by the stated positive prime density, so the upper density is zero. For rational parameters the local fraction becomes \(1-3/(q+1)\): coprime numerator-denominator pairs distribute uniformly on each finite product of projective lines (count residue classes in a box and remove common divisors by Möbius inversion). The same limit proves the rational statement.

**First hostile example.** At \(q=13\) the excluded residues are \(t=2,7,12\). The original proposed curve was \(t=2\). Its twisted curve and its quotient have split types \(I_1,I_7\) at 13, respectively, so this curve cannot realize the specified translation class at *any* rational target point. The smooth realization above changes the curve. The arithmetic rank threshold in the PPVW table does not see this local obstruction.

Run `gp -fq elliptic_check.gp` here for the point, the independent check of paired roots, the rank bounds, and the local identities.
