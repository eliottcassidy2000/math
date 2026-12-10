# Five affine directions measure the joint cross-ratio field

2026-12-10 · ramanujan. **PROVED.** This determines the characteristic-\(p\) incidence rank and the balanced first-digit defect, not the full integral Smith multiplicities.

Let \(q=p^m\) and take five distinct directions in \(AG(2,q)\), normalized to the linear forms \(X,Y,X+Y,X+tY,X+uY\), with \(1,t,u\) distinct and nonzero. Put \(f=[\mathbb F_p(t,u):\mathbb F_p]\) and \(d=m/f\). This field does not depend on which three of the five directions are used to normalize: all re-normalized coordinates are rational expressions over \(\mathbb F_p\) in the old ones, and the reverse inclusion follows by inverting the change. The point-line incidence matrix for the five complete classes has rank
\[
 \operatorname{rank}_{\mathbb F_p}=5q-4-D_5,\qquad
 D_5=3m+\binom m2+\frac{m(d^2-1)}6
       +\mathbf1_{p\ge3}\,m(d+1)+\mathbf1_{p\ge5}\,m.
\]
The rational rank is \(5q-4\). Thus \(D_5\) counts exactly the nontrivial \(p\)-primary Smith factors, and the rank determines \(f\), not merely whether the slopes lie in a proper subfield. No distinction between rank-equivalent configurations of the same field degree is asserted.

The five-direction formula includes a new cubic digit loss beyond the four-direction test. For example, for \(q=64\), joint field degrees \(2,3,6\) give ranks \(275,280,283\), respectively. For the five directions of \(AG(2,4)\), the rank is 9.

## Polynomial splitting and the three-row lemma

Extending scalars from \(\mathbb F_p\) to \(\mathbb F_q\) does not change rank. For each direction \(\ell\), the indicator rows of its \(q\) lines span the evaluations of the functions \(1,\ell,\ldots,\ell^{q-1}\). Evaluation is injective on polynomials of separate degrees \(<q\); hence these spaces split by total degree \(k\). For \(k>0\), the pure \(X^k,Y^k\) give two pivots. After deleting these endpoints and dividing the surviving columns by their nonzero binomial coefficients, the three remaining rows are columns of the form
\[
               (1,t^j,u^j)^{\mathsf T},\qquad 0<j<k,\quad j\preceq_p k.
\]
Here \(j\preceq_p k\) means that each base-\(p\) digit of \(j\) is at most the corresponding digit of \(k\); this follows directly from the expansion \((1+Z)^k=\prod_i(1+Z^{p^i})^{k_i}\). Equivalently, form a multiset of \(w=\sum_i k_i\) tokens of values \(p^i\), and take all proper nonempty submultiset sums \(j\).

For \(w\ge3\), suppose the three rows are dependent. No two rows can be proportional: comparing a singleton exponent with a two-token exponent containing that singleton would force \(t\), \(u\), or \(u/t\) to have a \(p\)-power equal to 1, all impossible. Thus dependence would read
\[
                      u^j=r t^j+s,\qquad rs\ne0.
\]
If tokens \(b,c\) have \(t^b\ne t^c\), choose a third token \(a\). Subtract the equations for \(a+b\) and \(a+c\). On the \(u\)-side the difference is \(u^a(u^b-u^c)\); using the equations for \(b,c\) gives \(r u^a(t^b-t^c)\). The right side instead gives \(r t^a(t^b-t^c)\), forcing \(u^a=t^a\), impossible. This uses distinct token occurrences, not distinct token values. Thus all singleton \(t\)-powers agree, and all singleton \(u\)-powers agree, which is equivalent to all occupied digit positions being congruent modulo \(f\).

If \(w=3\) and this congruence holds, the only column types are exponents of one or two such tokens, exactly two independent columns. If \(w\ge4\), exponents of one, two, and three tokens are available; their three columns give a nonsingular Vandermonde after removal of one nonzero power in each row, contradiction. Therefore the rank table, including the two endpoint pivots, is:

| Digit weight | Degree-\(k\) rank |
| --- | --- |
| 0 | 1 |
| 1 | 2 |
| 2, two equal positions | 3 |
| 2, distinct positions | 3 if positions agree modulo \(f\), otherwise 4 |
| 3 | 4 if all positions agree modulo \(f\), otherwise 5 |
| \(\ge4\) | 5 |

The weight-2 rows follow by inspecting the one or two interior columns. At weight 3 the congruence gives \(f\binom d3\) all-distinct multisets; add \(m(d-1)\) having one repeated position if \(p\ge3\), and \(m\) all-equal if \(p\ge5\). Weight 2 contributes \(\binom m2+f\binom d2\) missing dimensions in its distinct-position degrees, plus \(2m\) in the repeated-position degrees if \(p\ge3\). Weight 1 contributes \(3m\). Combining \(f\binom d2+f\binom d3=m(d^2-1)/6\) gives the formula; the constant block accounts for the subtraction of 4 in the rational rank baseline.

For rational rank and the saturation check, consider a line-sum vector with common direction total \(T\). Subtract \(T\) times the line-sum vector of one point, making all row totals zero. If its resulting rows are \(z_i\), assign to each point the sum of the \(z_i\) on the five lines through it. Each line sum of this array is \(q z_i\), since each other direction meets that line once and has total zero. This realizes \(q\) times every integral vector in the common-total lattice. Hence that lattice is exactly the saturation, and the torsion is killed by \(q\); the formula counts the number of nonzero cyclic factors but does not identify their orders.

## One withheld direction, first digit

For four observed directions and a fifth withheld direction, retain only balanced rows (the sum of the entries of each direction is zero). In the polynomial decomposition this means deleting the degree-\(q-1\) block, as \(\sum_{x\in\mathbb F_q}x^k\) vanishes for \(0\le k<q-1\) and equals \(-1\) at \(k=q-1\). The four-direction deficit for normalized observed slopes \(X,Y,X+Y,X+tY\) is
\[
 D_4=(2+\mathbf1_{p\ge3})m+f_t\binom{m/f_t}{2},\qquad
 f_t=[\mathbb F_p(t):\mathbb F_p].
\]
Indeed the two interior rows are \(1,t^j\); rank loss beyond weights 1 and the repeated-token weight 2 occurs only at two distinct tokens with the same Frobenius value. At higher weight, comparing a singleton and a two-token extension rules out proportionality. The top degree block has rank 4 for four directions and rank 5 for five directions, except at \(q=4\), where the latter is also 4.

Consequently the dimension of the balanced withheld row that can be synthesized by the four balanced observed rows is
\[
                   D_5-D_4+\mathbf1_{q>4}.
\]
Indeed it is \(q-1\) minus the increase in balanced rank. This is also a first-digit lifting statement: set all other directions' rows to zero, and lift the five balanced rows to integer rows with total zero. The table of sums of the incident lifts, divided by \(p\), is integral exactly when their summed evaluation vanishes mod \(p\), and has the prescribed line sums scaled by \(q/p\). Conversely an integral table with those line sums must have that formula, since summing all incident line sums through a cell counts the cell \(q+1\) times and every other cell once. There is no claim about higher digits, partially supported rows, or joint lifts with nonzero unspecified directions.

[Exact replay](../../04-computation/experiments/five_direction_rank_20261210.js) constructs the incidence rows directly in ten fields, does elimination over the prime field on both full and balanced rows, and checks every normalized pair for \(q\le16\) and a representative of every joint field degree in the larger cases. This is a check of the formulas, not the proof. For context on prime-order net ranks see [Moorhouse, Ranks of nets](https://ericmoorhouse.org/pub/ranks_webs.pdf); the argument here uses the actual Desarguesian coordinates and does not assert a rank bound for arbitrary nets.

Archive transfer: the [S61 palette discussion](../../00-navigation/S61.md) separates pair information from higher-order information. In this carrier the residue of each digit pair does not independently count the cubic loss: the *same* congruence class must contain all three digit positions.

## Six directions refute the joint-field-only rule

**FINITE-EXACT.** With a fourth nonzero slope after normalization, the interior column has four entries and the three-row argument no longer applies. In fact the jointly generated field does not determine the rank. Here the complete collection of slopes is \(0,\infty,1\) plus the indicated triple. Integers encode polynomial-basis coefficients in base \(p\), with constant term least significant.

| Field presentation | Two extra triples | Joint degree (both) | Ranks | Degrees where ranks differ |
| --- | --- | ---: | --- | --- |
| \(\mathbb F_2[z]/(z^6+z+1)\) | \((2,3,4), (2,5,10)\) | 6 | 325, 323 | 21, 42 |
| \(\mathbb F_3[z]/(z^3+2z+1)\) | \((2,3,4), (3,7,10)\) | 3 | 130, 127 | 7, 11, 21 |
| \(\mathbb F_5[z]/(z^2+2)\) | \((2,3,5), (2,5,6)\) | 2 | 121, 123 | 7, 11 |

The [six-direction replay](../../04-computation/experiments/six_direction_crossratio_census_20261210.js) locates the differing degree blocks via the digit criterion and confirms both ranks for each pair independently by constructing the full point-line incidence matrix and eliminating over the prime field. The binary equality census at \(q=8,16,32\) has one rank at each order (25, 63, 147 respectively), exhausting all triples after normalizing three directions. Thus \(64\) is the first binary order at which the joint-field-only rule fails for six directions. At that order the two changed degrees, \(21=(010101)_2\) and \(42=(101010)_2\), are Frobenius partners and each uses just three digits. The first extra invariant already lives in that three-digit block, not in a higher-order lifting obstruction. What geometric invariant predicts all four-row blocks remains open.
