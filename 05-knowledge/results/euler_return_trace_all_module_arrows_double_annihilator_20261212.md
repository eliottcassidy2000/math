# Which trace seeds remain necessary if every module comparison is allowed?

[Kaczynski's trace-seed forest](https://github.com/eliottcassidy2000/math/commit/73f41eab2ba7ac47710cd83aff25076c5af3b83a) uses the two designated shift and reduction arrows. Enlarge the interface: allow **every marked-ring-linear map** from a lower cutoff into a higher one, not just coefficient shift. Some missing seeds then return, but not all. The exact obstruction is a double annihilator, with a literal slot formula in the binomial chart.

Let B be the higher ring, \(A=B/(t^\ell)\) the lower, \(I=(t^\ell)\), and \(J=\operatorname{Ann}_B I\). A B-linear map \(A\to B\) is uniquely multiplication by some \(a\in J\). For a class \(x\in A\), all pulled-back top functionals vanish on x iff \(a x=0\) for all \(a\in J\). Thus the common invisible ideal is
\[
Q=\operatorname{Ann}_B(J)/I.
\]
By finite-dimensional duality the span of all pulled-back top functionals is exactly \(Q^\perp\), including if the top probe bank is specified only as module generators of \(B^\vee\). Multiplication by any ring element is already allowed in that interpretation. The minimum number of additional lower trace seeds needed to detect every multiplication class is precisely \(\dim_K(Q\cap\operatorname{Soc} A)\). Indeed all transported traces restrict to functionals on the socle vanishing on that intersection, and available trace restrictions span its annihilator. On the socle multiplication only rescales a trace by a scalar, giving the lower bound; extending a basis of restrictions gives the upper bound by Nakayama or by the last nonzero maximal-ideal multiple of a principal ideal.

In particular if B admits a perfect trace \(\tau\), no extra local seed is needed in this enlarged interface: each functional on A composed with B→A has the form \(\tau(a\,\cdot)\), and its vanishing on I forces \(aI=0\) by nondegeneracy and the ideal property. So \(Q=0\). The example \(Y^2=t,\ Y^3=0\), which needs two seeds under the designated arrows, now needs only one top seed: the other comparison is multiplication by Y, sending the lower socle Y to the top socle \(Y^2\).

## Exact binomial slot computation

In the binomial return chart let \(L_w\) be the upper coefficient length of bounded spatial residue w. Then \(J\) has the monomial basis \(t^aY^u\) with \(a\ge \max(0,L_u-\ell)\) and \(a<L_u\). For each lower slot v let
\[
D_v=\max\!\left(0,\ \max_{\substack{u:\ L_u>0\\ c(u,v)<\infty}}\Big[L_{(u+v)\bmod N}-c(u,v)-\max(0,L_u-\ell)\Big]\right),
\qquad
c(u,v)=\sum_i s_i\left\lfloor\frac{u_i+v_i}{N_i}\right\rfloor .
\]
Ignore zero-coefficient slots and an infinite wrap. This is the number of coefficient positions recovered in that lower slot. Indeed multiplication by a fixed monomial sends distinct surviving monomials to distinct monomials; the test for a position \(t^b Y^v\) is the strict inequality \(b<D_v\). The minimum exponent for each u is enough because larger exponents cannot restore a vanishing monomial. One always has \(D_v\le\min(\ell,L_v)\) since \(J I=0\). In particular the joint read rank is \(\sum_v D_v\); the invisible positions form the exact tail in each residue.

**An obstruction even on p-power lengths.** In characteristic two set
\[
B=K[t,X,Y]/(t^4,X^2-t^2,Y^2-t^2,X^3,Y^3), \qquad A=B/(t).
\]
The lower level is \(K[X,Y]/(X^2,Y^2)\), with one-dimensional socle \(K\,XY\). In B the coefficient lengths of \(1,X,Y,XY\) are \(4,2,2,2\). Therefore \(J=\operatorname{Ann}_B(t)\) has basis \(t^3,tX,tY,tXY\). Every one kills XY, but \(XY\ne0\) below. The other three lower basis classes are detectable: \(t^3\) detects 1, \(tX\) detects X, and \(tY\) detects Y. The span of all top-derived trace functionals has dimension three on A and cannot see its perfect-trace direction. This remains true after any intermediate steps made from B-linear maps, since the composite is still a B-linear map \(A\to B\).

Thus trace transport can fail through an overly narrow registry of arrows, or through a genuine double-annihilator obstruction that survives even *every* mark-preserving module comparison. This is a finite algebraic distinction, not an arithmetic positivity or absolute-shtuka construction.
