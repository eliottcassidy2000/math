# The binary Pollock elliptic surface has one generic generator, on the conjugate side

The [binary Pollock density calculation](pollock_binary_density_bsd_euler_product_20261210.md) finds the family
\[
        E_T:\quad Y^2=X^3-3X+2-243T^2 .
\]
Its function-field Mordell–Weil group over \(\overline{\mathbb Q}(T)\) is **exactly** \(\mathbb Z P\), where
\[
              P=(1,\,9T\sqrt{-3}).
\]
In particular \(E_T(\mathbb Q(T))=0\), while its \(-3\)-twist has a rational generator. The latter specializes to infinite order at **every positive integer target**, and governs the local densities for a quadratic-conjugate pair of tetrahedral arguments. This is not a claim about the rank of each untwisted specialization or about representing integers by positive-index tetrahedral numbers.

## The surface and the generator

Put \(c=9\sqrt{-3}\). The identity
\[
                (Y+cT)(Y-cT)=(X-1)^2(X+2)
\]
gives a birational parametrization of the surface over the algebraic closure, using \(X,Y+cT\) as free coordinates. Thus the relatively minimal elliptic surface with section is rational and has geometric Picard number 10. The minimal discriminant at finite places is a nonzero constant times \(T^2(243T^2-4)\); \(c_4\ne0\) at those three roots. Hence the fiber at \(T=0\) is \(I_2\) and the two roots of \(243T^2-4\) are \(I_1\). At \(u=1/T=0\) the scaled minimal equation is
\[
      y^2=x^3-3u^4x-243u^4+2u^6 ,
\]
so the valuations of \(c_4,c_6,\Delta\) are \(4,4,8\); the fiber is \(IV^*\) by the characteristic-zero [Kodaira–Tate table](https://www.szydlo.com/imperfect92803.pdf). The reducible-fiber root lattices are \(A_1,E_6\). Shioda–Tate gives rank \(10-2-1-6=1\).

In [Shioda's height pairing](https://www.researchgate.net/publication/247043151_On_the_Mordell-Weil_Lattices), a nonzero section \(Q\) has self-height
\[
    \langle Q,Q\rangle=2+2(Q\cdot O)-\sum_v\mathrm{contr}_v(Q)
              \ \ge\ 2-\frac12-\frac43=\frac16.
\]
The maxima \(1/2\) and \(4/3\) are the inverse-Cartan diagonal entries for the nonidentity multiplicity-one components of \(I_2\) and \(IV^*\); the nodal \(I_1\)'s contribute zero. Since distinct sections meet nonnegatively, this also rules out all nonzero torsion. For \(P\) the intersection with \(O\) is zero: it is finite at every finite base value and its minimal affine coordinates at infinity are \((u^2,cu^2)\), not the point at infinity of the fiber. It goes through the node \((1,0)\) at \(T=0\) and the cusp \((0,0)\) at infinity, landing on nonidentity components in both cases. One can see this directly in the first blow-up: its tangent direction at the node has nonzero \(T\)-coordinate, and at the cusp is \([0:0:1]\) in \([x:y:u]\), so neither direction lies in the strict transform of the original fiber. A section meets a smooth multiplicity-one component. Consequently both maximal corrections occur and \(\langle P,P\rangle=1/6\). It follows that \(P\) is primitive, since dividing it by any integer \(\ge2\) would contradict the lower bound for nonzero sections.

The generator lies over \(\mathbb Q(\sqrt{-3})(T)\), with conjugation acting by \(P\mapsto-P\). This gives the claimed vanishing over \(\mathbb Q(T)\) and the twist generator. The fiber type and height agree with the \(E_6+A_1\) entry of the [Oguiso–Shioda rational-surface table](https://www.researchgate.net/profile/Tetsuji-Shioda/publication/240320684_The_Mordell-Weil_lattice_of_a_rational_elliptic_surface/links/5704b7fe08ae44d70ee06790/The-Mordell-Weil-lattice-of-a-rational-elliptic-surface.pdf).

## A rank-one specialization lower bound for every target

In integral Weierstrass coordinates the twist is
\[
 E_n^*: y^2=x^3-27x-54+6561n^2,\qquad P_n^*=(-3,81n).
\]
Its tangent at \(P_n^*\) is horizontal, so \(2P_n^*=(6,-81n)\). The tangent there has slope \(-1/(2n)\), giving \(x(4P_n^*)=1/(4n^2)-12\). This is not integral for any positive integer \(n\); by Lutz–Nagell \(P_n^*\) cannot be torsion. Thus every \(E_n^*\) has rational rank at least one. By modularity and the rank-zero implication of the [Gross–Zagier–Kolyvagin theory](https://archive.mpim-bonn.mpg.de/id/eprint/3282/1/preprint_1988_38.pdf), its analytic rank is also at least one (a nonzero central value would force rank zero).

Here is the elementary interpretation. For \(\Theta(x)=(x^3-x)/6\), the equation
\[
 \Theta(a+b\sqrt{-3})+\Theta(a-b\sqrt{-3})=n
 \quad\Longleftrightarrow\quad a(a^2-9b^2-1)=3n
\]
is isomorphic to the open part of \(E_n^*\) with coordinates \(x=-3-27n/a,\ y=243nb/a\). For \(n>0\) the excluded points are infinity and \((-3,\pm81n)\); substitution directly checks the map and its inverse. The pair \((a,b)=(-3n,n)\) is exactly \(2P_n^*\); it and its conjugate give the two rational-polynomial sections in the \((a,b)\) chart. Indeed if \(a,b\in\mathbb Q[T]\), then a nonconstant \(a\) must equal \(c_0T\) since it divides \(3T\); constant \(a\) cannot lead to a square polynomial with nonzero linear term. Substitution gives \(c_0=-3,\ b=\pm T\). The other rational sections usually are not polynomial arguments, and the infinite order specialization still gives infinitely many rational conjugate-pair arguments for every \(n\). These are quadratic-field arguments, not ordinary positive integers.

## The conjugate-pair local product

At \(p\nmid6n(243n^2-4)\), the affine conjugate-pair count is \(p-2-a_p(E_n^*)\), because the three excluded points above are all rational there. Every solution is smooth; each contributes one free coordinate per Hensel digit, so the normalized density is
\[
                         \delta_p^*(n)=1-\frac{a_p(E_n^*)+2}{p}.
\]
It is strictly positive: at \(a=-3n,b=n\) the derivative in \(b\) of the cleared equation is \(54n^2\), nonzero at every such prime. No assumption about the existence of a bad-prime density is needed for the following, since all bad factors are omitted.

Define the good-prime deformation by \(\prod_{p\ \rm good}(1+(\delta_p^*(n)-1)p^{1-s})\). As in the ordinary [Pollock Euler product](pollock_binary_density_bsd_euler_product_20261210.md), compare its local factor at \(u=p^{-s}\) with
\[
     (1-a_p(E_n^*)u+pu^2)(1-u)^2(1-pu^2).
\]
The \(pu^2\) terms cancel, and Hasse gives an absolutely convergent ratio product for \(\Re s>5/6\); finitely many omitted primes can be incorporated in the same holomorphic factor without zeros at 1. The deformation is therefore \(G_n^*(s)/(L(E_n^*,s)\zeta(s)^2\zeta(2s-1))\), with \(G_n^*(1)>0\). Its order at 1 is exactly \(3-r^*_n\), where \(r^*_n\) is the twist's analytic rank, and is unconditionally at most two. The product of the ordinary and conjugate deformations has order \(5-r_n-r^*_n\), equivalently five minus the central order of the base-changed elliptic \(L\)-function over \(\mathbb Q(\sqrt{-3})\). These statements concern meromorphic continuation of the products, not numerical convergence of unregularized densities or a positive-integer representation theorem.
