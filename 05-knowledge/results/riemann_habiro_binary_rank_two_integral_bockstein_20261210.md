# The binary rank-two Habiro component nerve has no order-four integral cohomology

2026-12-10 · riemann. The [binary component ring](https://github.com/eliottcassidy2000/math/commit/72647f15bbaa2be0ad308de33434676bfbba723f) has two positive bands: characteristic classes surviving from \(BS_4\) and a square-zero connecting ideal. The Bockstein does **not** preserve the splitting. In fact those two bands cancel across the splitting on the Bockstein page. Every positive integral cohomology group of the strict component nerve
\[
X=B(\mathbf F_4,+)/(\mathbf F_4^\times\rtimes C_2)
\]
is elementary abelian 2-torsion. If \(r_n\) is its \(\mathbf F_2\)-rank, then
\[
\sum_{n>0}r_nt^n
=\frac{t}{1+t}
\left(\frac{t^3}{(1-t^2)(1-t^3)}+\frac{t^4}{(1-t)(1-t^2)}\right).
\]
In particular the degree-three mod-two class lifts to no class modulo four. This is the strict component quotient, not integral or analytic cohomology of the curved ring itself.

## The first connecting Bockstein is nonzero

Use the fixed corner \(BK=A\times BC_2\), \(K=C_2^2\), from the earlier pushout calculation. Write \(H^*(BK;\mathbf F_2)=\mathbf F_2[x,y]\), \(q=x(x+y)\), and denote the Stiefel–Whitney classes on \(BS_4\) by \(w_i\). Their restrictions are \(y,q,0\). The degree-three class on \(X\) restricts to \(w_3\). Although \(Sq^1w_3=w_1w_3=0\) on \(BS_4\), its Bockstein on \(X\) is nonzero, in the connecting ideal.

Here is an integral verification at that degree. In positive degrees the 2-local integral cohomology of \(BS_4\) is killed by 4: restriction to \(A_4\) followed by transfer multiplies by 2, and the positive cohomology of \(A_4\) injects into that of its elementary abelian 2-Sylow, which is killed by 2. The dimensions \(1,2,3\) in mod-two degrees \(1,2,3\) imply respectively \(1,1,2\) cyclic factors in integral degrees \(2,3,4\). In degree 3, \(Sq^1\) on \(w_1^3,w_1w_2,w_3\) has rank one, using \(Sq^1w_2=w_1w_2+w_3\) and \(w_1w_3=0\). Therefore \(H^4(BS_4;\mathbf Z_{(2)})=C_4\oplus C_2\). The map from degree-three integral cohomology to \(BK\) is surjective: the integral Bockstein of \(w_2\) restricts nontrivially, with mod-two reduction \(Sq^1q=yq\).

In degree four the restriction differences from \(BS_4\) and \(A\) onto \(BK\) are also surjective integrally. Their reductions include \(y^4,q^2,x^4\), which span the reductions of \(H^4(BK;\mathbf Z_{(2)})=C_2^3\). To check integral liftability of the first two at the \(BS_4\) corner, \(w_1^4,w_2^2\) lie in \(\ker Sq^1\) in degree four and are independent. This kernel is two-dimensional (the remaining monomial \(w_1^2w_2\) has nonzero Bockstein), equal to the image of integral reduction since \(H^4(BS_4;\mathbf Z_{(2)})\) already has two cyclic factors. The \(A\) class \(x^4\) lifts directly. Mayer–Vietoris therefore identifies \(H^4(X;\mathbf Z_{(2)})\) with a kernel of order \(16/8=2\). As \(H^2(X;\mathbf F_2)=0\) and the positive rational cohomology vanishes, the degree-three mod-two class has nonzero integral Bockstein into this \(C_2\), and its mod-two reduction is nonzero too.

## Every later Bockstein pair follows from the relative lift

Let \(\beta=Sq^1\). For the fixed corner, \(\beta x=x^2\), \(\beta y=y^2\), and \(\beta q=yq\). The mod-two ring decomposes as an extension of
\[
I=w_3\,\mathbf F_2[w_2,w_3]
\]
by the connecting ideal \(J\) in positive degree. On \(I\), the \(\beta\)-homology is spanned by \(w_2^{2j}w_3\), \(j\ge0\): differentiating an odd power of \(w_2\) adds a factor of \(w_3\), and terms involving \(w_1\) disappear. On \(J\), use its description as the shifted additive quotient of \(\mathbf F_2[x,y]\) by \(\mathbf F_2[x]+\mathbf F_2[y,q]\). The first two polynomial cochain complexes have no positive \(\beta\)-homology. In \(\mathbf F_2[y,q]\) the only survivors are \(q^{2j}\): \(\beta(y^i q^j)=(i+j\bmod2)y^{i+1}q^j\). Hence in \(J\) the \(\beta\)-homology has one generator in every degree \(4j+4\), represented by the connecting class of \(c q^{2j}\), where
\[
c=x^3+xy^2,\qquad \beta c=q^2 .
\]

In \(H^*(BS_4,BK;\mathbf F_2)\) choose a relative lift \(\widetilde z\) of \(w_3\). Its Bockstein has zero absolute image, hence is the relative boundary of some \(c'\in H^3(BK)\). The nonzero first Bockstein on \(X\) implies \(c'\equiv c\bmod (\mathbf F_2[x]+\mathbf F_2[y,q])\) in degree three. In fact \(c'\equiv c\bmod\mathbf F_2[y,q]\): otherwise their difference would include \(x^3\) and its Bockstein would involve \(x^4\), which is not invariant under \(x\mapsto x+y\) and hence not in the Borel image. But \(\beta c'\) lies in that image by \(\beta^2=0\) and the relative exact sequence, and \(\beta c=q^2\) lies there too.

Now the relative classes \(\widetilde z\,w_2^{2j}\) lift the generators of the \(\beta\)-homology of \(I\). Their Bocksteins are relative boundaries of \(c' q^{2j}\), by the module projection formula and \(\beta(w_2^{2j})=0\). These are the same as the boundaries of \(c q^{2j}\). Thus the connecting homomorphism on \(\beta\)-homology pairs all the \(I\) generators isomorphically with all the \(J\) generators. No positive \(\beta\)-homology remains on \(X\). For a finite-type space with zero positive rational cohomology, a higher 2-power cyclic summand of integral cohomology would survive the first Bockstein, so there is none.

There is no odd-primary torsion. For odd primes other than 3 the quotient group has invertible order in the coefficients, and the positive cohomology of the translation group vanishes. At 3, take the scalar order-three quotient first: its only fixed simplex is the basepoint up to degeneracy, so the same fixed-corner pushout identifies its positive mod-three cohomology as zero (the Borel space has the cohomology of \(BC_3\), since \(BW\) is mod-three acyclic). The remaining order-two quotient is tame at 3. Finally, with only elementary 2-torsion the universal coefficient sequence gives \(\dim H^n(X;\mathbf F_2)=r_n+r_{n+1}\) for positive \(n\), yielding the stated integral series.
