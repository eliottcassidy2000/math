# Moving the branch pair for the congruent-number curve

**PROVED.** For the fixed target \(E:y^2=x^3-36x\), one rational quadratic pullback increases the number of compatible elliptic factors from two to three. Changing the branch pair produces an elliptic factor with a different field of definition for its identification with \(E\). A finite calculation classifies all such increases at the coefficient height specified below, including after arbitrary algebraic extension of constants. The [subsequent 53-adic rigidity proof](../rational_branch_collision_20261130/QUADRATIC.md) excludes a fourth rational copy on every quadratic parameter change of the three-copy example. Higher-degree changes remain open in general.

### The predecessor and the exact new summand

Let
\[
 P(u)=(u^2+1)(u^2-6u+1)(u^2+6u+1)
     =u^6-33u^4-33u^2+1,\qquad D(t)=P(t^2).
\]
The inherited [rank-three curve and failure of its next square pullback](../compatible_elliptic_copies_odd_socket_20261130/README.md) starts at \(y^2=D(t)\). The published rank over \(\mathbf Q(t)\) is three. Paulhus also studied this *specific* genus-five curve and obtained an elliptic splitting of geometric multiplicity types 2 and 3. Her different genus-five example with multiplicity 5 uses a different branch polynomial. [Halbeisen, Hungerbühler and Shamsi Zargar](https://doi.org/10.2989/16073606.2022.2058435) · [Paulhus, §4.3 and Theorem 2](https://mathweb.ucsd.edu/~kedlaya/ants10/paulhus/paper.pdf)

The genus-two predecessor \(v^2=P(u)\) has two quotient maps
\[
 (u,v)\longmapsto(u^2,v),\qquad (u,v)\longmapsto(u^{-2},v/u^3)
\]
to \(A:Y^2=V^3-33V^2-33V+1\). Pullbacks of \(dV/Y\) are \(2u\,du/v\) and \(-2\,du/v\), which span the differentials. Thus its Jacobian is \(\mathbf Q\)-isogenous to \(A^2\). Replacing \(V\) by \(X-1\) gives \(Y^2=X(X^2-36X+36)\). Quotient by \((0,0)\) to obtain \(Y^2=X(X+24)(X+48)\). Centering at \(-24\) yields \(E_{24}\), isomorphic to \(E_6\) by a rational square scaling. The predecessor therefore has exactly two compatible copies over \(\mathbf Q\).

For a separable linear or quadratic \(q(u)\), consider the double cover of the parameter line \(w^2=q(u)\). After normalization, the part of the pulled-back Jacobian anti-invariant for the hyperelliptic deck involution of \(v^2=P(u)\) is isogenous to
\[
 \operatorname{Jac}(v^2=P)\ \times\
 \operatorname{Jac}(z^2=Pq/\gcd(P,q)^2).
\]
Indeed the characters odd on \(v\) have coordinates \(v\) and \(vw\), divided by the common polynomial factor in the latter model. The third character gives the Jacobian of \(w^2=q\), of genus zero here. This character decomposition also applies geometrically to a conic without a rational point. A rational point on that conic gives a rational parameter. This tests the part where a *new* map to \(E\) could occur.

For \(q=u\) the new curve \(V^2=uP(u)\) has genus three. Reciprocity \((u,V)\mapsto(1/u,V/u^4)\) gives two quotients, using
\[
 s=u+u^{-1},\qquad U=V/u^2,\qquad W=(u-u^{-1})U.
\]
Their equations are
\[
 U^2=s(s^2-36),\qquad
 G:\quad W^2=s(s^2-4)(s^2-36).
\]
The quotient dimensions are one and two, and the corresponding differentials have opposite reciprocity signs, so the factorization is an isogeny. Consequently
\[
       \operatorname{Jac}(y^2=D(t))\ \sim_{\mathbf Q}\ E_6^3\times\operatorname{Jac}(G).
\]
At the common good prime 5 the Frobenius polynomial of \(G\) is \((X^2-5)^2\). All four slopes are \(1/2\). The elliptic target has trace \(-2\) and is ordinary. Good reduction after any finite extension preserves this distinction. Thus three is the *geometric multiplicity* as well as the rational multiplicity. Counting independent homomorphisms after changing constants is a different operation: over a field containing \(i\), composing with complex multiplication provides two independent homomorphisms per compatible copy.

For \(q=c u\) with arbitrary \(c\in\mathbf Q^*\), the only possible extra elliptic factor is the \(c\)-twist of \(E\), because the twist of \(G\) still has no geometric factor isogenous to \(E\). Such a twist is \(\mathbf Q\)-isogenous to \(E\) exactly for squareclasses \(1,-1\). Indeed \(\operatorname{End}^0_{\overline{\mathbf Q}}(E)=\mathbf Q(i)\); its two rational Galois characters on the basis \(1,i\) are trivial and the character of \(\mathbf Q(i)\). Rational homomorphisms to the twist are the corresponding character subspace of this endomorphism algebra. This classifies *every* scalar for this successful pair.

### A different pair becomes compatible over a larger field

Choose \(q=u^2-1\), with branch values \(-1,1\). The conic is rational, for instance \(u=(t+t^{-1})/2\). On the new genus-three curve \(v^2=(u^2-1)P(u)\), taking \(z=u^2\) gives the elliptic quotient
\[
 v^2=(z-1)(z^3-33z^2-33z+1).
\]
Writing \(a=1/(z-1)\), \(Y=va^2\), \(X=-4a-2\) gives \(H:Y^2=X^3-\tfrac92 X\). This quotient becomes isomorphic to \(E\) over \(\mathbf Q(\sqrt[4]2)\), because the ratio of its linear coefficient to that of \(E\) is \(1/8=(\sqrt[4]2/2)^4\). The screen below bounds the geometric multiplicity of \(E\) in this complementary Jacobian by one. Thus this is exactly the extra geometric copy.

For every rational scalar \(c\ne0\), the gain over \(\mathbf Q\) for \(q=c(u^2-1)\) is zero. The only candidate is \(H^{(c)}\). At 5 the absolute traces of \(H\) and \(E\) are 4 and 2. An unramified quadratic twist preserves the absolute trace. If the twisting character ramifies at 5, the twist is ramified on its prime-to-5 Tate module, whereas \(E\) has good reduction. Neither possibility gives a rational isogeny. The pairs \(\{0,\infty\}\) and \(\{-1,1\}\) thus have the same geometric increment and different rational increments.

### A screen valid over every algebraic extension of constants

Normalize the branch equation, up to nonzero rational scalar and \(u\mapsto-u\), as \(q=a u^2+b u+c\) with coprime integer coefficients. Require \(1\le a\le20\), \(0\le b\le20\), \(|c|\le20\), and \(b^2-4ac\ne0\). For the linear case require \(a=0\), \(1\le b\le20\), \(0\le c\le20\). Both \(P\) and \(D\) are even. This gives exactly 14,502 representatives. The height cutoff applies to the primitive coefficient triple after scaling; the class contains both split and nonsplit pairs of branch values.

For each base \(F=P,D\), form the squarefree part \(f=qF/\gcd(q,F)^2\). At any tested prime \(p\equiv1\pmod4\) where its degree is retained and reduction is squarefree, let \(L(X)\) be the Frobenius characteristic polynomial for \(y^2=f\). The target is ordinary with polynomial \(e(Y)=Y^2-a_pY+p\). Form
\[
                 R(Z)=\operatorname{Res}_Y(e(Y),L(ZY)).
\]
Its roots are all ratios \(\beta/\alpha\) of a source eigenvalue and a target eigenvalue. A geometric \(E^k\) factor descends over some finite extension and specializes at good reduction. Hence two matching eigenvalues per copy have equal powers over a finite residue-field extension. The corresponding ratios are roots of unity. The degree, *with multiplicity*, of the cyclotomic factors of \(R\), divided by two, bounds \(k\) above. This tests all powers of Frobenius at once. Scaling the curve changes eigenvalues by at most sign over the finite field and never affects the geometric answer.

For the genus-two predecessor only \(q=u\) and \(q=u^2-1\) survive, each with upper bound one, attained as above. For the genus-five curve **no representative supplies even one new geometric copy**. The surviving original three still pull back. In particular no choice of rational scalar, conic parametrization, or extension of constants repairs a branch pair in this genus-five box. The finite bound does not cover branch pairs of arbitrary coefficient height. Reproduce the census, positive controls, quotient identities and the modular tests with `gp -fq branch_screen.gp` in this directory. The calculation uses PARI's exact [hyperelliptic Frobenius routine](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#hyperellcharpoly).

**A density bound without a height cutoff.** Count branch divisors by primitive coefficient triples in expanding boxes with the same sign conventions. At a prime \(p\), the reduction of such a triple is asymptotically uniform in \(\mathbf P^2(\mathbf F_p)\). For any fixed finite set of primes these reductions are asymptotically independent. This follows by counting lattice points in residue classes with the Chinese remainder theorem and imposing primitivity by Möbius inversion; the conditions at primes outside the fixed set contribute the same density factor to each class. The sign and size boundaries do not affect these proportions. Keep all classes with vanishing leading coefficient or bad reduction. Among the remaining monic quadratic classes, discard a class precisely when the cyclotomic degree is zero on the good reduction of \(Dq\). Only this zero test is used, so it also works at the supersingular primes of the elliptic curve. The surviving counts, including every untouched class, are

| \(p\) | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Survive in \(\mathbf P^2(\mathbf F_p)\) | 21/31 | 41/57 | 29/133 | 79/183 | 225/307 | 57/381 | 151/553 | 65/871 |

Multiplication gives an **upper density** of \(67{,}327{,}125/656{,}991{,}981{,}289<0.000103\) for branch divisors that can add a fourth geometric copy to the genus-five curve. Equations sharing an original root may be retained conservatively throughout. This bound concerns geometric copies, allows arbitrary rational scaling, and includes conjugate branch pairs. For a separate rational-target obstruction on *split* pairs with primitive representatives \(a/b,c/d\), the [companion Prym-slice argument](../hopf_branch_prym_torsion_tiers_20261130/README.md) proves that \(265\) divides \(ad-bc\). The two statements concern different universes and different fields of definition.

There is also a density statement conditional on **rational split branch pairs**. Order two distinct points of \(\mathbf P^1(\mathbf Q)\) and impose height at most \(H\) on each before letting \(H\) grow. Their reductions at each \(p\) are independent uniform points of \(\mathbf P^1(\mathbf F_p)\), again by primitive lattice counts. Keep collisions and all pairs involving infinity conservatively. Each ruled-out monic quadratic with distinct finite rational roots removes two ordered residue pairs. The eight retained counts in prime order are \(16/36,64/64,34/144,84/196,304/324,74/400,244/576,88/900\). Their product \(8{,}019{,}121/24{,}800{,}580{,}000<0.000324\) bounds the upper density for a fourth **geometric** copy in this split-pair ordering. For a fourth **rational** copy, the companion collision condition replaces the 5-factor by \(1/6\) and adds \(1/54\) at 53. The combined upper density is therefore at most \(8{,}019{,}121/3{,}571{,}283{,}520{,}000<0.00000225\). Forgetting the order of a distinct pair gives the same proportions.

### The two sums as modular levels

Independently of their torsion-table meaning, the integers 88 and 59 make a useful controlled comparison as levels of actual modular curves. \(X_0(11)\) is elliptic. On \(X_0(11\cdot2^m)\) the \(m+1\) degeneracy maps given by \(z\mapsto2^j z\), \(0\le j\le m\), yield \(m+1\) compatible copies of this *same* elliptic target over \(\mathbf Q\). Indeed the pullbacks of its differential have Fourier expansions beginning at the distinct exponents \(q^{2^j}\); their linear independence gives a surjection of the Jacobian to the product. Atkin–Lehner newform decomposition gives precisely this multiplicity. Thus \(X_0(88)\) has genus nine and four such copies. The intervening levels 22, 44 and 88 have multiplicities two, three and four. Of these, only \(X_0(22)\) is hyperelliptic. [Ogg's classification](https://www.numdam.org/article/BSMF_1974__102__449_0.pdf) · [Old and new parts of modular Jacobians](https://www.iiserkol.ac.in/~kaneenika/Newpartsfinal.pdf)

At level 59, \(X_0(59)\) is hyperelliptic of genus five. There are no old weight-two cusp forms since the level is prime. On its five-dimensional cusp space the characteristic polynomial of \(T_2\) is the irreducible polynomial
\[
 X^5-9X^3+2X^2+16X-8.
\]
Hence the eigenforms are one rational Galois orbit. The modular newform decomposition gives one \(\mathbf Q\)-simple five-dimensional Jacobian, with no elliptic quotient over \(\mathbf Q\). This makes no assertion about elliptic factors over arbitrary extensions. At 88 the maps grow by remembering different amounts of cyclic level structure; at 59 the source is hyperelliptic and all five modular differential directions stay in a single rational simple factor. The torsion sums alone specify neither property. [Newform simplicity and the coefficient field](https://wstein.org/papers/vishigher/html/node4.html)
