# Fixed-total Pollock at 5: an exact ramified chart and sharp density range

For five tetrahedral numbers with prescribed index sum \(H\), put \(x_i=a_i+1,\ S=H+5,\ V=6N+S\). This note counts the local system \(\sum x_i=S,\ \sum x_i^3=V\), without imposing positivity. Write \(A_r(S,V)=5^{-3r}\#\{\text{solutions mod }5^r\}\), with \(A_0=1\). This resolves the prime excluded from the ordinary Morse computation in the [fixed-total local note](https://github.com/eliottcassidy2000/math/commit/768b99a043ca17d3e4d6b435ea7ee7f49bcf0883).

**Results.** The finite recursion below works at every depth and every target. Uniformly in \(S,V\in\mathbb Z_5\), the limit \(A\) exists with \(|A_r-A|=O(5^{-r/3})\), and the exponent is sharp at \((0,0)\). The exact range bounds are \(2/5\le A\le 11/5\), with both attained. The upper extremizers are exactly \(S\equiv0\pmod5,\ V=S^3\). For the unit diagonal residue which contains the true critical point, the local normalized density differs from 1 by a *signed reciprocal prime power*, not a growing valuation defect.

## First digit and rule for adding a chart

In the order \(S,V=0,\ldots,4\) mod 5, the counts of nonsingular residues are

| \(S\backslash V\) | 0 | 1 | 2 | 3 | 4 |
|--|--:|--:|--:|--:|--:|
| 0 | 220 | 100 | 100 | 100 | 100 |
| 1 | 100 | 190 | 150 | 50 | 120 |
| 2 | 100 | 150 | 120 | 190 | 50 |
| 3 | 100 | 50 | 190 | 120 | 150 |
| 4 | 100 | 120 | 50 | 150 | 190 |

Divide the corresponding entry by 125 to obtain its contribution to every \(A_r\), \(r\ge1\). For computation, eliminate \(x_5\); the gradient vanishes exactly where all \(x_i^2\) agree. The table follows by starting with one point at \((0,0)\), then adding \((x,x^3)\bmod5\) five times, and subtracting the critical residues classified below. Each regular residue has \(5^3\) lifts at every step by solving in a variable with nonzero derivative.

For a residue with center value \(F\) and second-digit chart density \(B_d\) (which may be identically 1), its contribution is zero unless \(V\equiv F\pmod{5^{\min(r,2)}}\). If compatible, the contribution is \(5^{r-4}\) for \(r\le 2\), and \(5^{-2}B_{r-2}((V-F)/25)\) for \(r>2\). Indeed its measure in the four free variables is \(5^{-4}\) and the rescaled output loses two digits.

## Unit total: ordinary quadratic charts

If \(S\) is a unit, the signs of the five coordinates can be chosen with positive sum \(j=1,3\), with respectively 10 and 5 patterns. The critical center is \(x_i=\pm S/j\), and \(F=S^3/j^2\). The rank-four quadratic form on the sum-zero lattice has determinant character \(\epsilon=\chi_5(j\prod_i\operatorname{sgn}(x_i/(S/j)))\), i.e. \(+1\) for \(j=1\) and \(-1\) for \(j=3\): the diagonal form on five variables has coefficients \(3x_i\), and the sum functional has inverse norm \(\sum(3x_i)^{-1}\), giving determinant up to a square by multiplication. Here signs refer to the two written \(5\)-adic values, not a \(5\)-adic order.

The chart density \(R_d(t;\epsilon)\) has \(R_0=1\). For \(d\ge1\) and \(5\nmid t\), it is \(1-\epsilon/25\); for \(d=1\) and \(5\mid t\), it is \((125+20\epsilon)/125\). If \(d\ge2\) and \(5\mid t\), it is
\[
R_d(t;\epsilon)=(124+20\epsilon)/125+{\bf1}_{25\mid t}\,R_{d-2}(t/25;\epsilon)/25.
\]
These are the rank-four Gauss-sum counts \(\#Q=t=125-5\epsilon\) for nonzero \(t\bmod5\), and \(125+20\epsilon\) at zero; the sole singular residue at the origin can recur after two digits.

## Nonunit total: the unit diagonal and the origin

Put \(S=5s\). The only critical residues are \(x_i\equiv a\pmod5\) for all \(i\), \(a=0,1,2,3,4\). For \(a\ne0\), use
\[
x_i=u+z_i\ (1\le i\le4),\quad \sum_{i\le4}z_i=0,\qquad x_5=S-4u.
\]
Here \(u\equiv a\), \(z_i\equiv0\pmod5\), and the coordinate change is a unit Jacobian since 4 is a unit. The cubic is
\[
F(u)+3u\sum_{i\le4}z_i^2+\sum_{i\le4}z_i^3,\qquad F(u)=4u^3+(S-4u)^3.
\]
The ternary part can be made exactly quadratic on this residue, uniformly in \(u\). For justification, write the quadratic plus cubic as \(z^\mathsf{T} A(z)z\) on three coordinates, with \(A_0=A(0)\) invertible and \(A(z)\) symmetric. Then \(L=A_0^{-1}A(z)\) is self-adjoint for \(A_0\) and \(L\equiv I\pmod5\). Its binomial-series square root converges, and \(z\mapsto L^{1/2}z\) is identity plus a strictly contracting correction on the ball. It is therefore bijective and preserves all congruence counts. The same argument supplies the unit-total Morse charts. The transverse ternary Gram matrix is \(3u(I_3+J_3)\), where \(J_3\) is all ones.

* If \(a\not\equiv s\), use \(F=F(a)\) and \(B_d=1\). Indeed \(F'(u)=60(u-s)(5s-3u)\); in \(u=a+5h\), the rescaled scalar \((F(a+5h)-F(a))/25\) is affine mod 5 with unit slope. Even with the transverse part included, this stays a unit slope because \(u\equiv a\). Thus each higher digit is uniform.
* If \(a\equiv s\), use \(F=5s^3\). The exact identity \(F(s+h)=5s^3+60h^2(s-h)\) allows \(h\mapsto h\sqrt{1-h/s}\) on \(5\mathbb Z_5\). Also scale the transverse coordinates by \(\sqrt{u/s}\), keeping their quadratic form constant. On dividing the output difference by 25 the resulting chart is \(Q_s(w)+5b h^2\), where \(Q_s=3s(I_3+J_3)\) in matrix notation and \(b=12s\).

To compute the last density \(B_d\), use the paired chart \(b h^2+5Q_s(w)\) with density \(C_d\) and \(B_0=C_0=1\). At units \(t\), the Gauss-sum formulas give \(B_d=1+\chi_5(-\det(Q_s)t)/5\) and \(C_d=1+\chi_5(t/b)\). At multiples of 5, the ternary form has 25 zeros, of which 24 are nonsingular; its singular locus is \(w\equiv0\). Thus \(B_d=24/25+C_{d-1}(t/5)/25\). For \(C_d\) the zero condition is \(h\equiv0\), giving \(C_d=B_{d-1}(t/5)\). Both characters on units are \(\chi_5(3st)\), since \(-\det(Q_s)=-4(3s)^3\) and \(12/3=4\). Consequently for \(v=v_5(t)<d\) the chart density is
\[
B_d(t)=1+5^{-(v+1)}\chi_5(3s\,5^{-v}t),
\]
and it is exactly 1 if \(5^d\mid t\). Conditional on Haar-random \(t\), the absolute deviation at limiting depth is \(5^{-(k+1)}\) with probability \(4/5^{k+1}\), with equiprobable signs. The mean absolute deviation is \(1/6\). This conditional law is for the isolated chart, not the full Pollock density.

The central residue \(a=0\) simply sets \(x=5y\). It contributes \(5^{r-4}{\bf1}_{5^r\mid V}\) if \(r\le3\); if \(r>3\) it contributes \(\tfrac15{\bf1}_{125\mid V}A_{r-3}(S/5,V/125)\). With the preceding regular table and charts this lists every contribution.

## Sharp consequences

The quadratic and ramified charts have uniformly \(O(5^{-d})\) truncation errors by their recursions. The only slower scaling is the central branch's factor \(1/5\) per lost three digits, giving the stated uniform bound by a geometric sum. At the origin only the central residue can supplement the regular count \(44/25\): the other centers have \(F(a)=-60a^3\not\equiv0\pmod{25}\). Hence \(A(0,0)=11/5\) and for \(r=3k\), \(11/5-A_{3k}(0,0)=(6/5)5^{-k}\).

The table gives the sharp lower bound \(2/5\), for example \(S=1,V=3\). For unit \(S\), the upper bound is 2, attained only at \(V=S^3\): the \(j=1\) contribution is at most \((10/25)(6/5)\) with equality exactly at its center, the regular part there is \(190/125\), and the \(j=3\) row has regular count 120 and \(R_d\le26/25\) in the limit. For nonunit \(S\) and \(125\nmid V\), even allowing all four diagonal charts the bound is \(44/25+4(6/5)/25<11/5\). For \(125\mid V\) and unit \(s\), the sole contributing nonzero \(a\) has \(3s-2a=0\bmod5\), i.e. \(a=4s\ne s\bmod5\); the uniform chart adds \(1/25\), giving at most \(44/25+1/25+2/5=11/5\). Equality requires \(V/125=s^3\). If \(5\mid s\), no unit \(a\) can contribute when \(125\mid V\), and \(A=44/25+\tfrac15 A(S/5,V/125)\). Iterating gives the bound and the remaining equality cases; an infinite central chain requires \(S=V=0\). These are local statements, not global representations at fixed index sum or a proof of Pollock.

## Checks and recombination

Exhaustively compared the recursion with integer convolution for all 16,275 pairs \((S,V)\) at moduli 5, 25, 125: initialize \(d(0,0)=1\), replace \(d(s,v)\) by \(\sum_{x\bmod q}d(s-x,v-x^3)\) five times, and compare its entries to \(q^3 A_r(s,v)\). Independently checked all 3,120 chart targets for \(s=1,2,3,4\) and \(d=1,\ldots,4\) by convolving four diagonal square distributions with coefficients \(6s,9s/2,4s,60s\); the first three diagonalize \(3s(I+J)\).

The cue was [Hardy's phase Smith law](https://github.com/eliottcassidy2000/math/commit/51124d4ee6465ff8ce6de8a4602a1a9f3307c06a), which suggests following a single unit through a depth tower. In this transfer the exceptional quadratic chart contracts the defect by \(5^{-v}\) instead of amplifying it. The [archived divisor-signature tournament enumeration](https://github.com/eliottcassidy2000/math/commit/c98cc60c47fe471b7a692de3183ab8fccfbaf6cb), resurfaced in the covering-congruence discussion, suggested separating residue signatures before averaging; [Cauchy's ternary joint Pollock count](https://github.com/eliottcassidy2000/math/commit/cb14c14) is a related exact-convolution template at a different prime and for different moments.
