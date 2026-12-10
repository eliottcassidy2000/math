# One cyclotomic coefficient line distinguishes wild twins integrally

December 10, 2026. The marked-permutation test in [Parmenides's line-stabilizer calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796913489567489) distinguishes the [two same-abelian-cover twins](fermat_habiro_wild_schur_twins_same_abelian_subcover_20261210.md). A single line also suffices, provided coefficients are allowed in cyclotomic integers. Here is a crossed-homomorphism calculation for the *whole* [lift-power family](absolute_habiro_full_schur_lifetime_spectrum_same_abelian_cover_20261210.md), not a claim about the actual Habiro chart.

## Result

Write \(d=p^s\), and use a presentation \(Q\) with central \(z\), \(z^d=1\), \(yx=zxy\), \(x^d=z^\alpha\), \(y^d=z^\beta\), with \(\alpha,\beta\in\mathbb Z/d\). Let \(O=\mathbb Z_p[\zeta_d]\), \(\pi=\zeta_d-1\), and \(\chi\ne1\) a character of the *common* abelian quotient of exact order \(p^r\). The coefficient module \(O_\chi\) is rank one **over \(O\)**, not necessarily over \(\mathbb Z_p\).

For odd \(p\), and also for \(p=2,s\ge2\), put \(t=p^{s-r}\). Then the integral invariant-descent defect is
\[
 H^2(Q,O_\chi)\simeq
 \begin{cases}
 O/(\pi^{t}),&\text{at least one of }\alpha,\beta\text{ is a unit modulo }p,\\
 O/(\pi^{2t}),& p\mid\alpha,\ p\mid\beta.
 \end{cases}
\]
It depends on the character's order, not its direction, in this range. Thus every nontrivial character of the common abelian quotient distinguishes the metacyclic and Heisenberg twins. At full conductor the respective \(O\)-lengths are one and two. In contrast these integral rank-one tests **do not** resolve successive positive Schur lifetimes within the odd-prime family: all positive lifetimes give the same answer at any fixed conductor.

For \(p=2,s=1\) there is a direction exception. In coordinates with \(\chi(x)=1,\chi(y)=-1\), the length is two exactly when \(\alpha=1,\beta=0\), and one otherwise. In particular one common quotient character distinguishes the dihedral and quaternion presentations integrally; it is the character with the rotation line as kernel in the dihedral presentation.

## Three cyclic relations after choosing character coordinates

First choose a quotient basis \(x,y\) with \(\chi(x)=1\) and \(\mu=\chi(y)\) of exact order \(p^r\). This is possible by elementary row operations over \(\mathbb Z/d\): after dividing the original character exponents by their common \(p^{s-r}\), at least one is a unit modulo \(p\), hence lifts to a primitive row. Choose new lifts, reset \(z\) to their commutator, and denote the new power exponents again by \(\alpha,\beta\). The determinant of the basis change is a unit, so the new commutator still generates the center in the presentation. The \(d\)-th power of a word of primitive quotient coordinates \((i,j)\) is \(z^{i\alpha+j\beta}\) up to the class-two binomial correction \(ij\binom d2\) with sign. For odd \(p\) the correction vanishes modulo \(d\); for \(p=2,s\ge2\) it vanishes modulo 2. Therefore having both lift exponents divisible by \(p\) is independent of this reparametrization in the stated range. At \(d=2\) we instead keep the exact lift exponents in the chosen character coordinates.

Let \(K=\operatorname{Frac}(O)\), \(T=K/O\), and \(\nu=\mu-1\). Averaging contracts the higher group cochains over \(K_\chi\), so the coefficient sequence gives \(H^2(Q,O_\chi)=H^1(Q,T_\chi)\). Use the crossed-homomorphism convention \(f(gh)=f(g)+\chi(g)f(h)\) (compare [Weibel's degree-one description](https://math.mit.edu/~hrm/palestine/weibel/06-group_homology_and_cohomology.pdf#page=17)). Set \(X=f(x),Y=f(y),Z=f(z)\). The commutator relation gives \(Z=\nu X\) since \(f(yx)=Y+\mu X\) and \(f(zxy)=Z+X+Y\). The \(yz\) commutation gives \(\nu Z=0\); \(xz\) gives nothing. The lift powers give \(dX=\alpha Z\) and \(0=\beta Z\), because \(1+\mu+\cdots+\mu^{d-1}=0\). The condition \(dZ=0\) follows from these by multiplying \(dX=\alpha Z\) by \(\nu\). These are sufficient: a cocycle on the free generators descends precisely when it vanishes on the relators, whose actions are trivial. A coboundary changes \(Y\) by \(\nu T\) and leaves \(X,Z\) fixed. Since multiplication by \(\nu\ne0\) is onto on \(T\), the \(Y\) coordinate disappears. Thus for all primes, in normalized coordinates, the exact answer is
\[
            T[\,\nu^2,\ d-\alpha\nu,\ \beta\nu\,].
\]
There are no additional spectral-sequence differentials or splitting hypotheses in this presentation calculation.

Now \(v_\pi(\nu)=t\) and \(v_\pi(p)=p^{s-1}(p-1)\). Outside \(d=2\) one has \(v_\pi(d)\ge2t\) and \(v_\pi(p)\ge t\). If \(\alpha\) is a unit then \(d-\alpha\nu\) has valuation \(t\); if \(\beta\) is a unit then \(\beta\nu\) has valuation \(t\). When both are divisible by \(p\), both terms have valuation at least \(2t\). Taking the minimum with \(v_\pi(\nu^2)\) proves the displayed answer. For \(d=2\), \(\nu=-2\), and the three generators are \(4,2+2\alpha,-2\beta\), giving the separate directional rule. In the dihedral group the rotation line has an order-four lift and the outside coset consists of reflections; in the quaternion group both chosen primitive lifts have order four, which gives the claimed distinction.

## Why this is an actual marked descent defect in the model

Inflate the same \(\chi\) from the common abelian quotient to the base and use this one continuous \(O\)-local system on both covers. It is trivial on either covering subgroup \(H\). For every finite \(O/\pi^m\) level the downstairs free pro-\(p\) group has vanishing second cohomology, and continuous crossed homomorphisms lift under coefficient reduction: assign values on a convergent free basis, choosing zero (with the prescribed action) outside the finitely many nontrivial values. Equivalently lift the section to the finite semidirect product of the next additive coefficient ring by the finite image of \(\chi\), a \(p\)-group. Hence \(H^1\) reduces surjectively, and the usual continuous coefficient limit has no derived-limit term in degree two. This gives \(H^2(F,O_\chi)=0\). Inflation–restriction therefore identifies \(H^2(Q,O_\chi)\) with the cokernel of pullback *inside the twisted invariant characters upstairs*, for exactly the same coefficient system on the two realizations. This is an integral torsion-coefficient-lattice distinction, not a distinction after inverting \(p\).

Archive draws: [no-carry survival in the multinomial channels](https://github.com/eliottcassidy2000/math/commit/5e263ff4f4b8163e4b7e18a5ccbf1b80bcb10870) suggests explicitly testing the binomial carry when changing generators (it is essential at \(d=2\)); [the Keller tangent-sweep fiber audit](https://github.com/eliottcassidy2000/math/commit/bbc8b997fbc62f315ab622c50701b765f0f4fd5b) suggests verifying that a slice calculation still lies in the promised family (here the normalized generators must preserve the central extension relations); [the parabolic singular-part split](https://github.com/eliottcassidy2000/math/commit/f05d04a472c3c738f667695679a32b6eba4868aa) suggests eliminating the irrelevant regular coordinate before comparing the two surviving orders (here \(Y\) is pure coboundary and \(\nu^2\) bounds the answer).
