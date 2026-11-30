# A rational cubic pullback built from the marked three-cycle

The Keller fiber has three distinct first-coordinate labels \(s,0,-s\). On dividing by \(s\) they become \(1,0,-1\). The unique Möbius transformation rotating these labels in this order is
\[
  g(u)=\frac{u-1}{3u+1},\qquad
  H(u)=u+g(u)+g^2(u)=\frac{9u(u^2-1)}{9u^2-1}.
\]
The polynomial clock on these same labels has a different extension away from them. Using the order-three Möbius transformation here makes the rotation an actual symmetry on the whole parameter line. The distinguished orbit is the fiber \(H=0\). The derivative is \(9(3u^2+1)^2/(9u^2-1)^2\). Thus the quotient has branch values \(\pm\sqrt{-3}\), obtained from the two fixed points as \(H=3u\). A degree-three rational function invariant under this order-three group generates its invariant field. [Marked dynamical cycle](DYNAMICS.md)

**PROVED.** For \(t=A+B H(u)\) with rational \(A,B\) and \(B\ne0\), all three old maps pull back to \(y^2=D(A+BH(u))\) over the rational parameter \(u\). Any rational rank increase is even. Indeed the deck group acts on the group of rational sections tensored with \(\mathbb Q\); its fixed part descends to the original twist and has dimension three. The complementary operator satisfies \(g^2+g+1=0\), making the complement a vector space over \(\mathbb Q(\sqrt{-3})\). Concretely a section of trace zero and its translate by \(g\) are independent if the section has infinite order. The first possible gain takes three to five.

The two branch values are \(A\pm B\sqrt{-3}\). They are disjoint from the roots of \(D\), since the roots of \(D\) lie in \(\mathbb Q(\zeta_8)\), which does not contain \(\sqrt{-3}\). The resulting double cover of the \(u\)-line has 36 distinct branch points and genus 17. Its Jacobian contains the old genus-five Jacobian by pullback and trace. The complementary Frobenius polynomial at a common good reduction has degree 24. A rational gain requires the target elliptic polynomial to divide it at least twice by the even-increment argument. This gives a different search on a rational parameter. The determinant obstruction for split quadratic covers has its original scope.

**FINITE-EXACT.** Choose \(0\le A\le24\), \(B=265k\), \(1\le k\le24\), so that the two cubic branch values merge at 5 and 53. All 600 twists have rank exactly three over \(\mathbb Q(u)\). The first exclusions at 7, 11, 13 and 17 occur 49, 438, 106 and 7 times. For \(A=0,B=265\) the complementary polynomial really does contain the target factor twice at 23, but at 11 division by \(X^2+11\) gives the nonzero remainder \(10{,}001{,}127{,}951{,}936\). The two local answers show what one promising reduction can miss.

Reproduce with `gp -s 64M -fq cubic.gp`. The script checks the rational identities, all good reductions, the full old-factor divisibility and the finite census.

## A non-Galois family that can gain one

In the same box take \(t=A+265k(u^3-3u)\). Both finite branch values \(A\pm530k\) are rational and coalesce at 5 and 53. The ramification indices over the two finite critical values and infinity are 2, 2 and 3. This is a non-Galois cubic, and the cyclic parity restriction does not apply. None of the twelve seed roots is a critical value; the genus is again 17. The test therefore divides out the full degree-ten Frobenius polynomial of the old Jacobian and asks for just one copy of the target in the remaining degree 24.

**FINITE-EXACT.** All 600 non-Galois examples have rank three. The primes 7, 11 and 13 first exclude respectively 49, 478 and 73 examples. Together the two cubic searches test 1,200 explicit changes of parameter. The unrestricted higher-degree case remains open.
