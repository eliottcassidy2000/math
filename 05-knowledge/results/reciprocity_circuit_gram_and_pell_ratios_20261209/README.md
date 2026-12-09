# Arithmetic comparison circuits: a second-moment kernel and the exact fixed-ratio Pell law

The working definition is to keep **a marked integer lift of each comparison, together with its composition defect**, before contracting to a second moment. For residue multiplication the defect is a carry of a cyclic group; for a signed interval the defect is the determinant of a two-coordinate moment form. This gives two rigorous arithmetic constructions, not a general dictionary identifying arbitrary tournaments with number fields.

This grows out of the concurrently developed [signed interval character and norm palette](../signed_interval_norm_palette_20261209/README.md), the [consecutive power and parity chords](../consecutive_power_pivots_pell_matchings_and_parity_chords_20261209.md), the [relational spanning-switch moments](../spanning_switch_second_moment_geometry_20261205/README.md), and the [reciprocity tournament and norm-one lifts](../reciprocity_norm_one_tournament_cubes_20261205/README.md). The new parts are the arithmetic circuit Gram/Hodge readout (including its exact spectral rank), the marked elliptic curve of the square-balance inverse, and the exact solution class for each adjacent length ratio. No literature priority is asserted.

## 1. The arithmetic comparison circuit and its second moment

Write \([x]_m\in\{0,\ldots,m-1\}\) for the canonical integer lift of a residue and \(x_a(i)=[ai]_m\) for \(a\in U_m=(\mathbb Z/m)^\times\). The carry
\[
 c_a(i,j)=\frac{x_a(i)+x_a(j)-x_a(i+j)}m
\]
is 0 or 1 and satisfies the associative cocycle equation
\[
 c_a(i,j)+c_a(i+j,k)=c_a(j,k)+c_a(i,j+k).
\]
This is the exact information lost by keeping only residues. For \(0\le i<j<m\), the comparison reverses in the order of \(x_a\) exactly when \(c_a(i,j-i)=1\): adding the nonzero residue \(x_a(j-i)\) wraps precisely when its result falls below \(x_a(i)\).

Let \(I(a,m)\) be the number of reversed comparisons. Summing the carry over \(i<j\) gives
\[
 m I(a,m)=\sum_{k=1}^{m-1}(2m-1-3k)x_a(k)
         =3\sum_k(k^2-kx_a(k))
         =\frac32\sum_k(x_a(k)-k)^2.
\]
In the first expression the three incidences at \(k\) have multiplicities \(m-1-k,\ m-k,\ -k\). In the second use the fact that \(x_a\) permutes the ranks. Thus squared rank displacement computes **exactly** the first-order number of changed comparisons for these particular arithmetic orders. This is the squared-displacement version of [Meyer's inversion formula](https://arxiv.org/abs/1411.4092), with an elementary carry proof. It does not hold for arbitrary permutations.

Keep the pair of arithmetic orders rather than tracing it. On the graph with vertices \(1,\ldots,m-1\), orient comparison edges by \(x_a(i)>x_a(j)\). Write its skew current as \(e_a(i,j)=\frac12\operatorname{sgn}(x_a(i)-x_a(j))\) and use the Euclidean norm once per unordered edge. Write \(z_a(i)=x_a(i)-m/2\). Both populations of vectors are centered across \(a\) by multiplication by \(-1\). Reindexing by \(b\) and using the carry law yields
\[
 \|e_a-e_b\|^2=I(ab^{-1},m)=\frac3{2m}\|z_a-z_b\|^2,\qquad
 \boxed{\ \langle e_a,e_b\rangle=\frac3{2m}\langle z_a,z_b\rangle\ } .
\]
The second equality follows from the first by centering the full distance table. Equivalently the half-triangle slack of the inversion distance counts exactly the two-step comparison returns, namely the comparisons for which \(a,c\) agree and \(b\) disagrees. It also equals \(3\langle z_a-z_b,z_c-z_b\rangle/(2m)\). The marked two-point kernel retains these joint circuit responses; a single aggregate variance cannot.

### Exact cut and circulation fractions

Let \(\partial\) be vertex divergence. Directly \(\partial e_a=z_a\), because a vertex of rank \(x\) beats \(x-1\) nonzero ranks and loses to \(m-1-x\). The Gram identity therefore gives \(\|\partial e\|^2=(2m/3)\|e\|^2\) for every real linear combination of the arithmetic currents. Since on the complete \((m-1)\)-vertex graph \(\partial\partial^*=(m-1)I-J\), the cut and circulation projections have exact squared-norm fractions
\[
 \frac{2m}{3(m-1)},\qquad \frac{m-3}{3(m-1)}.
\]
This is a statement about an arithmetic subspace, not all tournament flows. A directed triangle with uniform edges is a counterexample to extending the nonzero cut fraction to arbitrary currents. The arithmetic subspace can carry a nonzero circulation component even though each of its comparison graphs individually is transitive: the circulation is the orthogonal residual of its edge field, not a count of directed cycles.

### Character rank and the 6, 12, 24 clocks

For any Dirichlet character \(\chi\) of \(U_m\), the current Gram eigenvalue is
\[
 \lambda_\chi=\frac3{2m}
 \sum_{\substack{d\mid m,\ d>1\\ \chi\ {\rm factors\ mod}\ d}}
 \frac{\varphi(m)}{\varphi(d)}
 \left(\frac md\right)^2
 \left|\sum_{j\in U_d}(j-d/2)\chi_d(j)\right|^2 .
\]
Indeed \(i=(m/d)j\) decomposes the rank vertices into gcd orbits. On that orbit \(z_a(i)=(m/d)([aj]_d-d/2)\), and its Gram is a matrix of translated correlations on \(U_d\), diagonal in its characters with the squared Fourier coefficients. Pullback to \(U_m\) multiplies by the kernel size \(\varphi(m)/\varphi(d)\). Every even channel vanishes by pairing \(j,-j\). Every odd channel survives already in the term from its conductor \(f\): for the associated primitive odd character \(\sum j\chi_f(j)=-fL(0,\chi_f)\ne0\), by the classical [special value and functional equation](https://math-sites.uncg.edu/number-theory/wp-content/uploads/sites/6/2018/01/special-values.pdf). This uses nonvanishing at \(1\), not GRH. The exact dimension of the arithmetic current span is therefore **\(\varphi(m)/2\)** for \(m>2\).

| \(m\) | cut / circulation fractions | nonzero channels, with Gram eigenvalues |
|---:|---:|---|
| 6 | \(4/5,\ 1/5\) | \(\chi_{-3}:5\) |
| 12 | \(8/11,\ 3/11\) | \(\chi_{-3}:28,\ \chi_{-4}:27\) |
| 24 | \(16/23,\ 7/23\) | \(\chi_{-3}:128,\ \chi_{-4}:162,\ \chi_{-8}:72,\ \chi_{-24}:144\) |

Here \(\chi_D\) uses the indicated fundamental discriminant. The unit groups in these three cases are Boolean groups of orders 2, 4, 8; the odd part has 1, 2, 4 modes. This is the literal 6–12–24 growth in the circuit kernel, separate from 6, 12, 24 as polynomial denominators. The exact eigenvalues use unnormalized counting measure on \(U_m\) and the half-unit skew edge convention above.

## 2. The reciprocity and rectangle readouts really are second moments

For odd \(m\), [Zolotarev's sign theorem](https://www.impan.pl/shop/publication/transaction/download/product/83370) gives \((a/m)=(-1)^{I(a,m)}\). The [Salié inversion reciprocity](https://www.impan.pl/shop/publication/transaction/download/product/83370) reads
\[
 p\,I(p,q)+q\,I(q,p)=\frac{(p-1)(q-1)(p+q-1)}4
\]
for positive coprime \(p,q\). When both are odd, parity of the exact energy exchange recovers the usual reciprocity sign. The Legendre-sign rule is an actual tournament on distinct primes of type \(3\bmod4\); the rank orders of a single multiplier at a common modulus are instead transitive tournaments. These are different comparison circuits, connected by the sign readout, not by identifying their vertex sets.

A separate direct rectangle explains why the constants survive changes of arithmetic axis. For a \(p\)-by-\(q\) grid, change the linear index \(iq+j\) into \(jp+i\). Except for the fixed last corner, this is multiplication by \(p\) modulo \(pq-1\). The rank displacement \((q-1)i-(p-1)j\) is a linear combination of independent grid coordinates. Taking its squared sum, or centering the two coordinates and adding their variances with zero cross covariance, gives
\[
 E_{\rm shuffle}=\frac{pq(p-1)(q-1)(pq-1)}6 .
\]
Dividing by the carry factor \(2(pq-1)/3\) gives \(pq(p-1)(q-1)/4=\binom p2\binom q2\), also the number of rectangles whose diagonally opposite corners exchange order. This explains the second-moment \(12\) on each one-dimensional axis, the \(6\) after their combination, and the distinction from \(24\) as a half-variance coefficient in a logarithmic character.

For the inherited signed interval put \(r=p-q\), \(P=pq\), and \(D_r=r^2(r^2-1)/12\). The determinant of its signed \((1,t)\) covariance form is \(D_r-P^2\), by Cauchy–Binet the signed edge sum \(\sum_{i<j}s_i s_j(t_i-t_j)^2\). On the surviving centered interval, \(\sum(j-i)=\binom{r+1}{3}\) counts a single marked cut, and \(\sum\binom{j-i}{2}=\binom{r+1}{4}\) counts two different cuts in sorted order. Hence
\[
 D_r=\binom{r+1}{3}+2\binom{r+1}{4}.
\]
The \(3!\) and \(4!\) come from three sorted boundaries and four sorted boundaries, the factor two from ordering distinct cut marks. This relation is in addition to the [inherited Bernoulli/logarithmic explanation](../signed_interval_norm_palette_20261209/README.md), not a replacement for it. If \(D_r=d w^2\), then the old primitive splitting condition \((-d/\ell)=+1\) at a good odd prime of the hypotenuse can now be read as *even* comparison energy \(I([-d]_\ell,\ell)\) in the modular circuit. That local bit does not select \(P=q(q+r)\) nor prove an integral row.

## 3. At fixed imbalance the inverse has a marked elliptic curve

For \(r>2\) keep \(q\) and \(V\) as variables, rather than just the squareclass:
\[
 V^2=q^2(q+r)^2-D_r.
\]
Introduce \(X=2(P+V)\), \(Y=(2q+r)X\). Then
\[
 E_r:\quad Y^2=X(X^2+r^2X+4D_r),\qquad
 q=(Y/X-r)/2,\quad V=X/4-D_r/X .
\]
This is a rational equivalence on the \(X\ne0\) chart. The original two factor endpoints are exactly \(X/2\) and \(2D_r/X\). They are exchanged by the map \((X,Y)\mapsto(4D_r/X,\ 4D_rY/X^2)\), which is negation composed with translation by the marked 2-torsion point \((0,0)\). The secant through that point has slope \(Y/X\); its two nonzero \(X\) roots have product \(4D_r\). This proves the formula directly. The fixed-imbalance curve still needs integral/positive placement for a physical row.

Using the Weierstrass invariants of \(Y^2=X^3+aX^2+bX\) gives
\[
 j(E_r)=\frac{6912}{(r^2-1)^2(4-r^2)}.
\]
In the family parameter \(r\), writing \(s=r^2\), one has \(j/1728=1/(1-s(s-3)^2/4)\). This is a degree-six map with branch values \(0,1728,\infty\): the fibre of 0 is \(r=\infty\) with order 6, the fibre of 1728 is \(0,\pm\sqrt3\), each with order 2, and the poles at \(\pm1,\pm2\) have orders \(2,2,1,1\). It is the marked two-torsion \(j\)-parametrization \(j=256(t-3)^3/(t-4)\), \(t=3r^2/(r^2-1)\), pulled back by an explicit double cover. In particular it is not the unramified orbifold cover of a subgroup of the modular group (ramification six over the elliptic value 0). This gives a precise geometric layer beyond a coincidence of denominators.

## 4. Switching variables to a fixed neighboring length ratio gives a complete Pell law

Fix an integer \(u\ge1\), and prescribe \(p:q=(u+1):u\). Set \(q=ur,p=(u+1)r,b=u(u+1)\). Instead of fixing \(r\), substitute \(P=br^2\) and \(Z=6V/r\) into the same discriminant. The equation is
\[
 Z^2-(36b^2-3)r^2=3.
\]
For integer \(V,r\), \(Z\) is rational and the equation forces \(Z\) to be integral. Put \(D=36b^2-3\), \(\alpha=6b+\sqrt D\) and
\[
 \epsilon=\alpha^2/3=24b^2-1+4b\sqrt D.
\]
This is a norm-one integral unit. The complete positive solution set is
\[
 \boxed{\ Z_j+r_j\sqrt D=\alpha\,\epsilon^j,\quad j=0,1,2,\ldots .\ }
\]
To prove completeness, any positive \(Z+r\sqrt D\) of norm 3 can be reduced by an integral power of \(\epsilon\) to the half-open interval \([3/\alpha,\alpha)\); its endpoint ratio is exactly \(\epsilon\). The reduced coefficient of \(\sqrt D\) is then in \([-1,1)\), since the coefficients are \((\beta+3/\beta)/2,(\beta-3/\beta)/(2\sqrt D)\) at a point \(\beta\). It must be \(-1\), as coefficient 0 would require an integer square equal to 3. The representative is \(3/\alpha\), in the same orbit as \(\alpha\). Positive \(Z,r\) pick precisely the displayed nonnegative powers.

The recurrence preserves \(6\mid Z\) and odd \(r\). With \(w=Z/6\), the exact starting label of the unit-stride row is
\[
 a=\frac{(2u^2-1)r+1}{2}+w>0.
\]
This gives all normalized positive rows for that prescribed ratio, at stride one or any common rescaling. Neither a rational stride nor a choice of fractional starting label creates extra rows: even a rational \(V\) forces integral \(Z\) by the same norm argument. The constants are part of the lattice, not only numerical: \(6\) clears \(V/r\), \(12w^2-(12b^2-1)r^2=1\), and the exact Pell action gives \(r_j\equiv(-1)^j\bmod 24b\) because \(4bZ_j\equiv0\bmod24b\) and \(24b^2-1\equiv-1\bmod24b\). Thus the mod-24 clock persists along *actual* witnesses. These rows have \(r\) odd, so they are not all-odd step-two rows (the starting labels in normalized units are integers).

For \(u=1\) the first row is \(3^2+4^2=5^2\). The next has \(p=382,q=191,r=191,a=474\):
\[
 474^2+\cdots+855^2=856^2+\cdots+1046^2 .
\]
For other fixed ratios one has a different generalized Pell norm. In particular the inherited all-odd seed \((p_0,q_0,r_0,V_0)=(863,575,288,495647)\) scales to infinitely many such rows. For \((p,q,r)=t(p_0,q_0,r_0)\), write \(V=t w\); then \((6w)^2-(36p_0^2q_0^2-3r_0^4)t^2=3r_0^2\). Here the coefficient is \(8843973901092\), strictly between \(2973881^2\) and \(2973882^2\). Starting from \((t,w)=(1,V_0)\), use a positive norm-one Pell unit raised so that multiplication is the identity modulo \(24r_0\). This preserves the needed integrality and parity of \(2a/d=2(tp_0q_0+w)/r_0-((p_0+q_0)t-1)\), or equivalently the oddness of \(a\) at stride \(d=2\). The starting label stays positive for sufficiently large powers: the positive root for the midpoint is to the right of half the span when \(2p_0^3<(p_0+q_0)^3\), as holds here. One way to see the last inequality is to evaluate the leading midpoint quadratic at \(X/t=(p_0+q_0)/2\): its sign is that of the difference of the two cubic integrals \( [2p_0^3-(p_0+q_0)^3]/3\); a negative value places the larger root strictly above it. Thus the Pell transport gives physical rows, not just squareclasses.

The split is useful: fixing imbalance describes the marked elliptic inverse, while fixing a neighboring ratio gives a rigid one-orbit Pell equation. The comparison kernel above shows when second moments retain a hidden sign exactly. Neither observation supplies a universal arithmetic geometry, a GRH proof, or a selector for all tournament path counts.

Run [node replay.js](replay.js) for integer checks of the carry contraction, inversion reciprocity, rectangle energy, channel weights, and the explicit square rows.
