# What the rotation preserves, what the fourth simplex sees, and a genuine three-cycle

Let \(S_d(j)=\binom{j+d-1}{d}\), with \(j\ge1\), and let \(F(j)=(j^3-j)/6\) be a tetrahedron in the centered-index convention. A pair of offsets means the two rows of indices \(c+u,c-u\). All singleton rows below are held fixed. The starting points are the repo's equal-center binary chart, the two representations of 50, and the rational quadratic cycle. The distinction between signed offsets, an unordered list of rows, and an integer height matters throughout. [Five-slot cancellation ceiling and rotation](../pollock_adaptive_anchor_affine_ceiling_20261203/README.md) · [Shell 50](../pollock_gauss_circle_gap_spectrum_20261129/README.md) · [THM-4139, rational three-cycle and order-six lift](../../../01-canon/theorems/THM-4139-rational-three-cycle-order-six-lift-and-horizontal-carrier.md)

## Why these three numerators give exactly this circle

**PROVED.** A three-element nonconstant rational arithmetic progression whose three squares, in some order, also form an arithmetic progression is a nonzero scalar multiple of \(\{-7,-1,5\}\). Write the first progression as \(m-h,m,m+h\). Its squared midpoint cannot be \(m^2\) since the square of the common difference is nonzero. Reversing \(h\) if needed, the squared midpoint is \((m+h)^2\), and the equation
\[
 (m-h)^2+m^2=2(m+h)^2
\]
gives \(h=-6m\). The converse is immediate.

In the particular numerator map \(U(x)=(x^2-29)/4\), the arrows are \(-7\to5\to-1\to-7\). The relation \(U(-7)+U(-1)=2U(5)\) says exactly \(49+1=2\cdot25\). Thus the dynamical cycle supplies the signed choice of square roots and the five-slot edit forgets that choice. The corresponding monic quadratic acts on the numerators divided by four. The repo proves the uniqueness of the centered monic quadratic supporting a nonconstant rational AP three-cycle; the double-progression statement above makes no dynamical assumption. [THM-4139, §2](../../../01-canon/theorems/THM-4139-rational-three-cycle-order-six-lift-and-horizontal-carrier.md) · [Morton and Raianu, arithmetic properties of rational 3-cycles](https://www.sciencedirect.com/science/article/pii/S0022314X22000257)

## A nonnegative fourth difference for every equal-center rotation

**PROVED.** Suppose two different unordered pairs of nonnegative integer offsets satisfy
\[
 a^2+b^2=r^2+s^2,\qquad 0\le a<r\le s<b.
\]
Every choice of distinct pairs on the same circle has this form after naming the pair of greater spread first. Fix \(c>b\). For a sequence \(f\) let \(L(f)\) be its sum at the four sites \(c\pm a,c\pm b\) minus its sum at \(c\pm r,c\pm s\), counting repeated sites. There are uniquely determined nonnegative integers \(q_j\), supported on \(c-b\le j\le c+b-4\), such that
\[
 L(f)=\sum_j q_j\Delta^4 f(j),\qquad
 \sum_j q_j=\frac{a^4+b^4-r^4-s^4}{12}
           =\frac{r^2s^2-a^2b^2}{6}>0 ,
\]
where \(\Delta f(j)=f(j+1)-f(j)\). This holds for every real sequence on the indicated sites.

To see nonnegativity, set \(A_h=f(c+h)+f(c-h)\) and \(g_j=\Delta^2 f(c+j-1)\). Telescoping gives
\[
 \frac{A_{h+1}-A_h}{(h+1)^2-h^2}=\frac{1}{2h+1}\sum_{j=-h}^h g_j.
\]
When \(\Delta^4 f\ge0\), the sequence \(g\) is convex. Its symmetric two-point averages \((g_j+g_{-j})/2\) increase with \(j\); each enlarged centered mean is therefore at least the preceding mean. The piecewise-linear interpolation of \(A_h\) at the arguments \(h^2\) is convex. Since \((a^2,b^2)\) has the more widely separated endpoints with the same sum, \(L(f)\ge0\).

Let \(P(t)\) encode the signed multiplicities of the eight sites, with monomial \(t^i\) for site \(i\). Reflection and the equal sum of squares make \(L\) vanish on every cubic polynomial, so \((t-1)^4\mid P(t)\). Write the unique quotient as \(\sum_j q_jt^j\) with integral coefficients. It gives the displayed difference formula by expansion. To test one coefficient, take \(f(i)=\binom{i-j-1}{3}\) for \(i\ge j+4\), zero otherwise. Its fourth difference is precisely the point mass at \(j\). The convexity argument now gives \(q_j\ge0\). Substituting \(f(i)=i^4/24\) gives the sum formula.

A unit-step fourth-difference stencil is the signed four-mark Boolean cube after sites with the same number of enabled marks have been identified. The theorem decomposes this rotation into exactly \(\sum q_j\) translates of that stencil, all with the same sign. Measuring on \(S_4\) proves no signed sum of fewer such translates implements the same operation. The allowed stencil and its step size are essential to the cost.

For \((a,b;r,s)=(1,7;5,5)\) the entire polynomial factors as
\[
 P(t)=(t-1)^4t^{c-7}(t+1)^4(t^2+1)(t^4+t^2+1).
\]
The quotient therefore has mass \(16\cdot2\cdot3=96\). For every equal-shell edit in this theorem, all simplex totals of dimensions at most three agree. Dimension four reads the exact stencil count. Every higher dimension strictly favors the more dispersed squared offsets, since \(\Delta^4 S_d(j)=\binom{j+d-1}{d-4}>0\) for \(d\ge4\). The signed cube proof explains why the direction survives in *every* higher dimension, even when the individual sites receive nonpolynomial fourth-convex weights.

For a fixed \(N\), make the different sorted pairs \((a,b)\) with \(0\le a\le b\), \(a^2+b^2=N\), into vertices. There is an intrinsic pairwise reading: direct a pair of vertices toward the smaller fourth-simplex total at the fixed common center. The theorem proves the comparison is strict and is the same in every dimension from four on. The resulting tournament is transitive, with a unique Hamiltonian path in order of increasing smaller offset. Along that path the stencil quotients telescope coefficient by coefficient; concatenating the adjacent comparisons has exactly the same cost and the same signed stencil polynomial as the direct comparison between its endpoints. Dimensions one to three alone leave every comparison tied. This construction explicitly discards signs and the order of the two offsets; retaining a forward map supplies the different orientation in the three-cycle below.

## The sharp price of a genuine equal-shell edit

**PROVED with a finite endpoint check.** Every nontrivial rotation cost above is a multiple of 24. The minimum is 24, uniquely attained by \((0,5)\to(3,4)\) up to signs, pair permutations and reversal. If all offsets must be nonzero, the unique minimum is **96**, attained by \((1,7)\to(5,5)\). If the four paired sites in each individual diagram must also be distinct, the unique minimum is **120**, attained by \((1,8)\to(4,7)\). The center, of course, may be translated.

For the divisibility, \(x^2y^2\bmod144\) is determined by \(N=x^2+y^2\). Modulo 9 the product is zero unless \(N\equiv2\pmod3\). In the latter case both squares are 1 modulo 3 and their product is \(N-1\pmod9\). Modulo 16 two even coordinates give zero. For mixed parity the even square is zero or four modulo 16, distinguished by \(N\bmod8\); multiplying it by an odd square leaves that residue unchanged. For two odd coordinates each square is 1 or 9 modulo 16; their product is again \(N-1\pmod{16}\), since the product of their differences from 1 vanishes. The total modulo four determines which parity case applies. Thus \(144\mid (r^2s^2-a^2b^2)\), and division by six gives the result.

For the sharp minima, put \(D=r^2-a^2=b^2-s^2\) and \(E=b^2-r^2\). The cost is \(DE/6\), and \(E\ge D\ge2b-1\). Hence every contender of cost at most 120 has \(b\le13\). Exhausting \(0\le a<r\le s<b\le13\) at equal norm gives exactly the three displayed edits of cost at most 120. The finite bound on the largest possible offset is what makes this small enumeration prove uniqueness for arbitrary indices. [Exact integer replay](rotation_check.py)

## How long the Gaussian rotation can run

The 3–4–5 action on a Gaussian integer \(z=u+iv\) is multiplication by \(\rho=(3+4i)/5=(2+i)/(2-i)\). The closest previous result gives the index-five lattice of one admissible step. **PROVED.** For \(z\ne0\), exactly the integer times
\[
 -v_{2+i}(z)\ \le n\le\ v_{2-i}(z)
\]
give \(\rho^nz\in\mathbb Z[i]\). Here the valuations count divisibility by the two indicated Gaussian primes; these norms are five and the primes are nonassociate. Coprimality of the numerator and denominator gives the criterion for every power, in both directions. For any \(m\ge1\), \(z=(2-i)^m\) supplies a chain of \(m\) integral forward edits. On shell 50,
\[
  1+7i\ →\ -5+5i\ →\ -7-i
\]
is the complete integral run, since \(1+7i=(-1+i)(2-i)^2\). The last reflected diagram is the first diagram again after removing the signs and permuting the two pairs. The three **signed** lattice states yield only two **unordered** layouts. The next Gaussian iterate already has a denominator.

## Changing the two centers gives an integral three-cycle

**PROVED.** For two reflected pairs at positive centers \(c,d\), the centered tetrahedral total, up to its fixed baseline, is \(cu^2+dv^2\). An orientation-preserving rational linear transformation of order three preserving this binary norm exists exactly when \(d/c\) is three times a nonzero rational square. Indeed for \(D=d/c\) every such isometry has matrix
\[
 \begin{pmatrix}a&-Db\\ b&a\end{pmatrix},\qquad a^2+Db^2=1 .
\]
Preservation of the diagonal form and determinant one force the second column once the first is known. A nonidentity order-three matrix has trace \(-1\), so \(a=-1/2\) and \(Db^2=3/4\); conversely these equations give order three. Equal centers exclude such a symmetry on the whole rational plane.

Take \(d=3c\). On the lattice \(u\equiv v\pmod2\), the order-three rotation
\[
 R(u,v)=((-u-3v)/2,(u-v)/2)
\]
preserves the lattice (the difference of its coordinates is \(-u-v\)) and \(u^2+3v^2\). It has the orbit
\[
 (-1,-3)\ →\ (5,1)\ →\ (-4,2)\ →\ (-1,-3).
\]
All three states have norm 28. Their absolute ordered pairs are distinct. Thus, for every \(c\ge7\), they give three different *unordered* five-row diagrams of one centered tetrahedral height. Take one fixed singleton above \(3c+3\), with the other indices \(c\pm u,3c\pm v\). The two center windows are disjoint. The cube and octahedral heights are each constant as well, since their centered polynomials use only the first and third moments. The rational observable
\[
 \ell(u,v)=-1+6(u+2v)/7
\]
reads \(-7,5,-1\) in cyclic order. On this orbit \(\ell(R(u,v))=U(\ell(u,v))\); it is an intertwining on these three states. The construction realizes an actual directed triangle among five-row diagrams once the forward rotation is specified. Choosing each initial diagram in turn gives precisely its three Hamiltonian paths.

This is the smallest positive \(u^2+3v^2\) on the same-parity lattice whose rotational orbit gives three distinct pairs after forgetting individual signs. Below 28, even-even pairs with both coordinates nonzero have \((|u|,|v|)=(2,2)\). For odd-odd pairs below 28 the only absolute pairs are \((1,1),(3,1)\). Those, and all coordinate-axis points, belong to reflection lines on which two of the three states agree after signs are removed (for \((3,1)\), another state lies on the vertical axis). Direct substitution treats each line. The bound is relative to this gauge, weights and lattice. With equal centers the square shell produces the fourth-difference ordering above; with unequal centers the new symmetry preserves a weighted norm and the ordinary square moment varies.

Finally, take \(h\) independent copies of the equal-center shell edit in disjoint index windows and one copy of the genuine three-cycle in separate windows. The centers and singleton sizes can be chosen successively far enough apart to recover each choice from the unordered combined rows. For fixed starting phase in the triangle, the two-state choices have polynomial \((1+x)^h\), marking one orientation per optional shell. Counting the triangle's Hamiltonian paths gives \(3(1+x)^h\). Each chosen shell change costs 96 translated fourth differences, so marking that actual cost instead gives \(3(1+x^{96})^h\). This product counts marks in distinct windows; identifying identical windows instead identifies choices and changes the polynomial.

All identities, the shell factorization, every pair of circle representations with offsets at most 120, and the first norm of a genuine cycle can be replayed with `python3 -B rotation_check.py` in this directory. [Integer checker](rotation_check.py)

## Equal-shell separation persists above the escape boundary

The independent phase calculation finds that feeding the offsets themselves into \(U(n)=(n^2-29)/4\) gives a collision followed by separation on the three-cycle. Its Thue–Morse construction delays the first observable difference by matching higher initial moments. If the **translated row indices** are iterated instead, we obtain a uniform direction and a quantitative guarantee against future collisions. [Phase collision and arbitrarily delayed separation](../norm50_rational_cycle_phase_collision_20261203/README.md)

**PROVED.** For any equal-shell edit above with cost \(K=\sum q_j\), let \(D_s=L(U^{\circ s})\) be the difference in the sums of the four iterated row indices, with the wider layout first. At every center \(D_0=D_1=0\) and \(D_2=3K/8\). If the smallest row index \(m=c-b\) is at least 8, then for every \(s\ge2\)
\[
 D_{s+1}\ge \frac{U^{\circ s}(m)}2\,D_s\ge4D_s>0.
\]
Thus each such translated edit separates permanently. On shell 50 the second-step difference is 36 for **every** center.

Indeed \(U^{\circ2}(x)=((x^2-29)^2-464)/64\), whose fourth difference is \(24/64\). For the remaining steps put \(m_s=U^{\circ s}(m)\) and \(V_s(z)=U^{\circ s}(m+z)-m_s\). The interval \([8,\infty)\) maps into itself. Since \(V_0=z\) and \(V_{s+1}=(m_s/2)V_s+V_s^2/4\), each \(V_s\) has nonnegative coefficients. Every monomial in the nonnegative integer offset \(z\) has nonnegative fourth difference. Applying the nonnegative stencil decomposition therefore gives \(L(V_s^2)\ge0\), where the polynomials are evaluated at the row index minus \(m\). The constant part cancels, giving the displayed recurrence. Here the sign of the future separation follows from the entire nonnegative stencil, extending the bare fact of fourth-moment separation.
