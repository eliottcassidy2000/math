# Swapping duad tests: a compound Cauchy mark

[Euler's two-star duad repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796879178421429) chooses an optimal basis for the hidden skew sector of \(K_{r,r}\). A different minimal repair can be compared with it by a **second compound of a Cauchy matrix**. This gives a universal one-switch rule and an arithmetic two-switch obstruction, with an arbitrarily deep example at \(r=4\).

Use two sides of \(r\) pairwise residue-distinct addresses, \((a_i)\) and \((b_j)\), and the critical skew sector with \(v(x)=(1,x,\ldots,x^{r-1})\). All wedges \(v(a_i)\wedge v(a_j)\) form one integral basis and all \(v(b_i)\wedge v(b_j)\) another. Work with the hypotheses of the [critical comparison theorem](https://github.com/eliottcassidy2000/math/commit/1bda924b11062fedf10cce1dc2e5140dbfa067ea). It guarantees that a unit test basis in this sector repairs the entire integral pairwise gluing lattice.

## Unit basis changes and exact two-switch test

Writing \(M_A(X)=\prod_i(X-a_i)\), the \(i,j\) coordinate of the basis change for the single vectors is
\[
\ell_i(b_j)=\frac{M_A(b_j)}{M_A'(a_i)(b_j-a_i)}.
\]
All row and column scalings outside the Cauchy denominator are units. Therefore the coefficient of a right duad \(S=\{x,y\}\) in a left duad \(A=\{a,b\}\) is, up to one separated row unit and column unit,
\[
\frac1{p_A(x)p_A(y)},\qquad p_A(Z)=(Z-a)(Z-b).
\]
This follows by taking the two-by-two Cauchy determinant: its numerator is, up to sign, \((a-b)(x-y)\), also a unit. In particular any *one* left duad can be swapped for any right duad without losing rank.

For two omitted left duads \(A,C\) and two added right duads \(S,T\), remove the unchanged left directions. The remaining two-by-two matrix has all entries units. Its determinant, up to a unit, is
\[
\prod_{x\in S} f(x)-\prod_{x\in T}f(x),
\qquad f(Z)=p_C(Z)/p_A(Z).
\]
Thus a two-switch has exactly one possible nonunit critical order, the valuation of the displayed difference; over \(O/\pi^L\) it leaves a critical kernel of order the minimum of that valuation and \(L\). This is a statement about the whole defect of the **critical comparison matrix**. A unit determinant repairs all gluing layers by the linked criterion; a nonunit determinant is an obstruction to that repair.

If $S,T$ share an address, the test is just whether \(f(y)-f(z)\) is a unit at the other addresses. When \(A,C\) also share an address, \(f\) is Möbius after cancellation, so it is always a unit difference. For disjoint left duads write \(p_A=Z^2-\alpha Z+\beta\), \(p_C=Z^2-\gamma Z+\delta\). The nontrivial mark is then
\[
(\gamma-\alpha)yz+(\beta-\delta)(y+z)+\alpha\delta-\beta\gamma,
\]
because the difference of the fractions is this expression times the unit \(y-z\) divided by unit denominators.

For \(r=4\), take left labels \(\{-2,-1,1,2\}\) and right labels \(\{-3+\pi^h,3,4,5\}\), with residue characteristic at least 11 or zero. Omit \(\{-1,1\},\{-2,2\}\) on the left and add the right duads joining 4 to the two near-opposite labels. The mark is a unit times \(3+(-3+\pi^h)=\pi^h\). The graph and leading labels do not change, but exactly \(\min(h,L)\) digits survive in the critical kernel. At the symmetric address \(h=\infty\) the whole critical slot is missed. This is the duad analogue of the [prism chord mark](https://github.com/eliottcassidy2000/math/commit/4d1c11823888b007e260ac365ef83eaa8107aa76).

## Any number of centers gives a uniform optimal repair

A separate construction avoids the compound minors entirely. Order \(p\le r\) centers, on either side. At the \(j\)-th center choose \(r-j\) other labels on its own side avoiding all earlier centers. This is always possible, since there are at most \(j-1\) labels so excluded on that side. The earlier \(j-1\) centers, the new center, and the chosen \(r-j\) labels together form a unimodular Vandermonde basis. Hence this new star contributes exactly \(r-j\) independent directions after the previous stars. When the \(p\) centers are used, their directions span \(U\wedge V\), with \(U\) the center span. Complete a clique on any \(r-p\) labels from one side avoiding all centers; their images are an integral basis of \(V/U\), so its wedges fill the complement. The number of tests is \(\sum_{j=1}^p(r-j)+\binom{r-p}{2}=\binom r2\), and every pivot is a unit. This generalizes the two-star repair using no generic-position assumption.
