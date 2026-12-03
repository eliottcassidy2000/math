# How many simplex rows represent a power in every dimension?

**PROVED.** Fix dimension \(d\ge1\). Let \(A_0,\ldots,A_{d-1}\) be the Eulerian numbers, where \(A_i\) counts permutations of \(d\) letters with \(i\) descents. Write \(s_B(a)\) for the sum of the base-\(B\) digits of \(a\). There is a single identity, valid at every \(n\ge0\), expressing \(n^d\) as a sum of
\[
L_d=\sum_{i=0}^{d-1}s_{2^d}(A_i)
\]
ordinary \(d\)-simplex numbers, with zero values allowed. Each index is an affine function of \(n\) with slope a power of two. This gives \(L_d=O(d\,2^d\log(d+1))\), improving the \(d!\) terms in the direct subdivision of a cube. In dimensions four through nine, explicit packings with unrestricted positive integral slopes give the optimal lengths \(9,27,27,60,125,181\) in the template class defined below.

If \(w(d)\) is the ordinary all-integer Waring number for \(d\)th powers, every target \(N\) therefore has an ordinary positive \(d\)-simplex representation with at most \(w(d)L_d\) terms. Find a power representation by bounded enumeration and apply the same identity to each base. This supplies a constructive upper counterpart to the mixed-radix lower bound \(\limsup g_d/(d\log\log d)\ge1\) for the minimum uniform simplex budget \(g_d\). In particular \(g_d=O(d\,4^d\log(d+1))\), using the classical result that \(w(d)=2^d+\lfloor(3/2)^d\rfloor-2\) for all sufficiently large \(d\). The bound concerns all targets at each fixed dimension. [Prior lower bound](../integer_decomposition_geometry_20261203/BUDGETS.md) · [Waring's all-integer formula, NIST §27.13](https://dlmf.nist.gov/27.13) · [Mahler's finiteness theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-fractional-parts-of-the-powers-of-a-rational-number-ii/151ECDAE3CA50DA5F9CE7EF68477D126)

## Sorting a cube and refining a lattice simplex

Set \(P_i(n)=\binom{n+d-1-i}{d}\) for \(0\le i<d\), with \(\binom ad=0\) for \(0\le a<d\). A positive value is an ordinary simplex number. Sort each word in \(\{1,\ldots,n\}^d\) by its coordinates, breaking ties by their original positions. If the sorting permutation has \(i\) descents, its coordinate list must increase strictly at these \(i\) positions and may increase weakly at the others. Subtract the number of previous strict increases from each entry. The resulting weak lists are counted by \(P_i(n)\). This proves Worpitzky's identity
\[
 n^d=\sum_i A_iP_i(n).
\]
The polynomials \(P_i\) are independent, since their values at \(n=1,\ldots,d\) form a triangular matrix with diagonal one.

For any integer scale \(r\ge2\), a larger simplex has a positive refinement
\[
 P_i(rn)=\sum_j M^{(r)}_{ij}P_j(n),\qquad
 M^{(r)}_{ij}=[z^{r(j+1)-1-i}](1+z+\cdots+z^{r-1})^{d+1}.
\]
Indeed the points counted by \(P_i(rn)\) have \(d+1\) nonnegative barycentric coordinates summing to \(rn-1-i\). Fix the residue of each coordinate modulo \(r\). The quotients then sum to \(n-1-j\) precisely when the residue sum is \(r(j+1)-1-i\). There are \(r^d\) residue choices per row because the first \(d\) residues determine the last. This partitions the lattice points, including points along shared boundaries. It permits replacing several rows of ordinary Ferrers lengths by one dilated simplex row without changing their total area. The geometric primitive is the pointed simplex lattice mesh. [Prior simplex and Ferrers construction](../integer_decomposition_geometry_20261203/FERRERS.md)

With \(A\) a row vector, expanding \((rn)^d\) first at scale \(r\) and then at unit scale shows \(A M^{(r)}=r^d A\). This is the exact balance equation behind the packing.

## Keeping the integer parts at each scale

Put \(B=r^d\), \(M=M^{(r)}\) and \(a^{(\ell)}_i=\lfloor A_i/B^\ell\rfloor\). The coefficient row
\[
 c^{(\ell)}=a^{(\ell)}-a^{(\ell+1)}M
\]
has nonnegative integer entries. In each column \(a^{(\ell+1)}M\) is integral and at most \((A/B^{\ell+1})M=A/B^\ell\). Now telescope the refinement identity to obtain
\[
 n^d=\sum_{\ell\ge0}\sum_{i=0}^{d-1}c^{(\ell)}_i P_i(r^\ell n).
\]
Only finitely many coefficients are nonzero. Since all rows of \(M\) sum to \(B\), the number of terms used at level \(\ell\) is
\(\sum_i(a^{(\ell)}_i-Ba^{(\ell+1)}_i)\). These differences are exactly the base-\(B\) digits of the Eulerian numbers. Taking \(r=2\) gives the claimed \(L_d\). Since \(A_i\le d!\le d^d\), each has at most \(1+\lfloor\log_2 d\rfloor\) digits in base \(2^d\). In particular
\[
L_d\ \le\ d(2^d-1)(1+\lfloor\log_2 d\rfloor).
\]
For \(d=10\) the formula uses 7,380 rows in place of \(10!=3,628,800\). At \(d=20\) it uses 21,859,200 in place of \(20!=2,432,902,008,176,640,000\). These counts apply even when a small \(n\) makes some rows zero.

## How often the lower budget occurs

**PROVED.** For the least uniform simplex budget \(g_d\),
\[
\limsup_{d\to\infty}\big(g_d/d-\log\log d\big)\ \ge\ \gamma ,
\]
where \(\gamma\) is Euler's constant. Along the same sequence of dimensions, a proportion tending to one of the targets in an explicit finite interval require at least \((\tfrac12-o(1))d\log\log d\) simplex terms.

Take \(d=\operatorname{lcm}(1,\ldots,m)\) and \(S_m=\binom{d+m}{m}\). The mixed-radix theorem gives \(g_d\ge dH_m\) at \(S_m-1\). The prime number theorem gives \(\log d=\sum_{p^a\le m}\log p\sim m\), while \(H_m=\log m+\gamma+o(1)\). These estimates give the claimed second-order bound. [Mixed-radix theorem](../integer_decomposition_geometry_20261203/BUDGETS.md) · [Prime number theorem](https://dlmf.nist.gov/27.12)

For uniform \(N\) in \(0\le N<S_m\), the minimum height \(\ell_d(N)\) is a sum of independent uniform digits on \(\{0,\ldots,d/j\}\), \(1\le j\le m\). Thus
\[
\mathbb E\,\ell_d=\tfrac d2 H_m,\qquad
\operatorname{Var}(\ell_d)=\tfrac{d^2}{12}\sum_{j=1}^m j^{-2}+\tfrac d6 H_m.
\]
Chebyshev's inequality shows that a proportion tending to one lie within \(d\sqrt{H_m}\) of this mean. The fluctuations on the finer scale \(d\) also have an explicit law. For independent uniform \(U_j\) on \([0,1]\), the centered height divided by \(d\) converges in distribution to \(\sum_{j\ge1}(U_j-1/2)/j\), which has variance \(\pi^2/72\). Indeed the \(j\)th digit can be coupled as \(\lfloor(d/j+1)U_j\rfloor\) almost surely. After division by \(d\) it differs from \(U_j/j\) by at most \(1/d\). The total discrepancy is at most \(m/d\to0\), and the limit series converges in mean square because \(\sum j^{-2}<\infty\).

## The optimal affine templates through dimension nine

Allow a fixed multiset of terms \(P_i(rn)\) with \(r\ge1\) an integer and \(0\le i<d\), for all \(n\ge0\). Comparing leading coefficients forces the slopes to satisfy \(\sum r^d=d!\). The minimum number of powers adding to \(d!\) gives a lower bound, called the volume bound in the table. To find or verify an identity, select the rows with \(r>1\). Their refinements must fit componentwise into \(A\), and whatever remains gives the unique required unit-slope coefficients. The checker lists the selected scales and shifts of each witness.

| \(d\) | Volume bound | Minimum number of rows in the template |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 2 | 2 |
| 3 | 6 | 6 |
| 4 | 9 | 9 |
| 5 | 27 | 27 |
| 6 | 27 | 27 |
| 7 | 33 | 60 |
| 8 | 125 | 125 |
| 9 | 181 | 181 |

For example the dimension-four identity is
\[
n^4=\binom{2n+1}{4}+\binom{n+3}{4}+6\binom{n+2}{4}+\binom{n+1}{4}.
\]
Using at most 19 fourth powers gives **171 ordinary 4-simplex numbers for every integer**, with a diagram obtained by sorting the resulting rows. This is an upper bound for the additive basis order. The optimality proved for nine rows applies to the polynomial template. [Balasubramanian on the determination of \(w(4)=19\)](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2010.1/ICM2010.1.pdf#page=193)

Dimension seven shows why a count of volumes alone can miss the optimum. The only allowable slopes are 1, 2 and 3. Since \(7!=5040\), the best counts with zero, one or two slope-three rows are respectively 87, 60 or 33 by volume. To use fewer than 60 rows requires exactly two triples and five doubles. Of the 28 multisets of two triple shifts only \((2,4)\) and \((3,3)\) fit the Eulerian row. For each surviving choice all 462 multisets of five double shifts exceed the residual in at least one coordinate. One triple and 22 doubles do fit, and the residual supplies 37 unit rows. This finite obstruction uses the distribution of barycentric residues lost by recording only the leading coefficient.

**FINITE-EXACT** small-dimensional optimality uses the explicit witnesses, the coin recurrence at \(d!\), and the two short seven-dimensional exclusions. Run \(\texttt{python3 -B simplex_check.py}\) here. It also verifies the multiscale polynomial identity at \(d+1\) distinct points for every \(1\le d\le32\). At dimension three the template costs six tetrahedra per cube. The repository's stronger global eight-term tetrahedral theorem and its open five-term target use different arithmetic. [Checker](simplex_check.py) · [Tetrahedral eight-term bridge](../pollock_dual_solids_eight_bridge_20261203/README.md)
