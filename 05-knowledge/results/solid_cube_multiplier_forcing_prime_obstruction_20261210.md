# Prime-factor obstructions to solid-number cube multipliers
December 10, 2026. [The centered icosahedral cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796886448457039) and [the octahedral/dodecahedral dictionary](https://github.com/eliottcassidy2000/math/commit/ef83b73af6e38fd88f52125616d5a9e60e780fbe) combine with a local valuation test. The result excludes infinite families of cube multipliers without an integral-point table or finite scan.

For a putative identity \(P(a)=q^3P(b)\), \(q\ge2\), define its forcing part \(u\) as the largest divisor of \(q\) supported on the following primes:
\[
\begin{array}{c|l}
P&\text{forcing primes}\\ \hline
\text{octahedral }(2n^3+n)/3 & 2,\quad p\ne2,3\text{ with }-8\text{ a nonsquare mod }p\\
\text{icosahedral }n(5n^2-5n+2)/2 &3,5,\quad p\ne2,3,5\text{ with }-15\text{ a nonsquare mod }p\\
\text{dodecahedral }n(3n-1)(3n-2)/2&3 .
\end{array}
\]
In every row a necessary condition is
\[
 \boxed{u^3\mid a\quad\text{and}\quad u^3<q^2.}
\]
In particular no \(q\) made entirely of forcing primes can occur. This excludes all \(2^{3h}\) multipliers for octahedra, all \(3^{3h}\) and \(5^{3h}\) multipliers for icosahedra, and all \(3^{3h}\) multipliers for dodecahedra, for \(h\ge1\). Unlike the solid families in the table, cubes allow every \(q^3\), by the homogeneity \(n\mapsto qn\).

## The local part: a large cube must enter the first factor

For an octahedral forcing prime, \(2n^2+1\) is a unit: it is odd at 2, and at the odd listed primes its discriminant \(-8\) is a nonsquare. The denominator 3 is also a unit there. Thus \(v_p(P(n))=v_p(n)\). For icosahedra the same argument uses the discriminant \(-15\); at 5 the quadratic factor is always \(2\) modulo 5. At 3 the quadratic factor is a unit unless \(n\equiv2\bmod3\); in that class
\(5(3k+2)^2-5(3k+2)+2=3(15k^2+15k+4)\)
has valuation exactly one. Therefore \(v_3(P(n))\ge3\) is possible only when \(3\mid n\), and in that case \(v_3(P(n))=v_3(n)\). The putative cube multiplier forces at least three powers of 3 whenever \(3\mid q\), enough to enter the first factor. For dodecahedra both \(3n-1,3n-2\) are 3-adic units. Applying these facts to \(P(a)=q^3P(b)\) proves \(u^3\mid a\).

## The size part: the output index is too small

For octahedra compare the centered polynomial \(2X^3+X\) at \(qb\) and \(qb+1\). The value at \(qb\) falls short of the target by \((q^3-q)b\), so \(a\ge qb+1\). That first step costs more than \(6q^2b^2\), hence \(b<q/6\). Also \(2a^3<q^3(2b^3+b)\le3q^3b^3\), so \(a<2qb<q^2\).

For icosahedra use centered indices \(A=3a-1,B=3b-1\) and \(F(X)=5X^3+3X+8\). The first admissible step from \(qB\) is at least one and costs more than \(15q^2B^2\). The available excess is \(3(q^3-q)B+8(q^3-1)\), which gives \(B<q/5+8/3\): at \(B=q/5+8/3\), \(15B(B-q/5)>8q\), and the inequality strengthens above that point. Since \(B\ge2\), \(F(B)\le(27/4)B^3\); therefore \(A<(6/5)qB\), as \((6/5)^3>27/20\). Consequently
\[
 a<(2/25)q^2+(16/15)q+1/3<q^2\qquad(q\ge2).
\]

For dodecahedra the same centered indices give \(F(X)=X^3-X\), and now \(F(qB)>q^3F(B)\), so \(A\le qB-1\). The first decrement costs \(3qB(qB-1)\), whereas the available excess is only \((q^3-q)B\). Hence \(B\le(q^2+2)/(3q)\), giving \(a\le qB/3\le(q^2+2)/9<q^2\). In all three cases the forcing part must satisfy the boxed condition. This is a multiplier obstruction, not a statement on how many solid summands suffice in Pollock-type covering questions.
