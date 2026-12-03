# The square rail \(49\to441\): where the tournament and Moore tests diverge

The corrected targets are \(49=7^2\) and \(441=21^2\), **both on the lower rail** of the prior [half-angle construction](../chanpak_49_443_half_lattice_angular_rails_20261203/). In adjacent-address notation they are \((24,25)\) and \((220,221)\): the even leg and hypotenuse of the triangles with odd legs 7 and 21. Tripling the odd leg takes the square rail to nine times itself, without the upper-rail correction.

## 1. One family, three distinct tournament readings

For odd \(t\ge3\), put
\[
 E=(t^2-1)/2,\qquad C=(t^2+1)/2,\qquad d=(t^2+3)/4 .
\]
The coordinates are the primitive triple \((t,E,C)\), and \(t^2=E+C=4d-3\). Here \(t,E,C\) are lengths, and using any one as a tournament count is an additional choice. The three coordinates behave differently: \(E\) is even and never an ordinary tournament height by Rédei; \(C\) is odd, and every listed \(C\) is realized; \(t\) is odd, and exactly two of the first ten \(t\)'s are forbidden. The square rail \(t^2\) is yet another reading: all ten small squares have **strong** tournament witnesses.

| \(t\) | \(E\) | \(C\) | proposed Moore \(d\) | square rail \(t^2\) | Moore test |
|---:|---:|---:|---:|---:|---|
| 3 | 4 | 5 | 3 | 9 | Petersen |
| 5 | 12 | 13 | 7 | 25 | Hoffman–Singleton |
| 7 | 24 | 25 | 13 | 49 | rejected |
| 9 | 40 | 41 | 21 | 81 | rejected |
| 11 | 60 | 61 | 31 | 121 | rejected |
| 13 | 84 | 85 | 43 | 169 | rejected |
| 15 | 112 | 113 | 57 | 225 | open |
| 17 | 144 | 145 | 73 | 289 | rejected |
| 19 | 180 | 181 | 91 | 361 | rejected |
| 21 | 220 | 221 | 111 | 441 | rejected |

The exact labels for all those tournament witnesses are in [audit.js](audit.js). In particular, \(441=9\cdot49\) has an ordered-join construction, but its eight-vertex strong witness also rules out the objection that the table only detects trivial factorizations. The preceding session's \(441\to443\) flip remains a bonus, not an offset needed to reach the corrected target.

If Chan–Pak holds, **every positive odd square is attained**: square the count of a witness by ordered join except for 7 and 21, whose squares have direct witnesses. There is a sharper unconditional reduction of the square version: if any positive odd square is missing, the least missing one is \(p^2\) for a prime \(p\ne7\), and \(p\) itself is missing. For a composite base \(ab\), the smaller squares \(a^2,b^2\) would give a product witness. The same reasoning for any \(p\) with a witness gives a contradiction. The square spectrum therefore isolates a prime-square obstruction rather than re-testing all odd heights; its completeness would not, by itself, prove Chan–Pak.

## 2. The exact arithmetic square behind the Moore family

By the [Hoffman–Singleton spectral identity](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf), \(t=\sqrt{4d-3}\) is the gap between the nonprincipal eigenvalues, and their multiplicity difference is \(d(d-2)/t\). Since
\[
 16d(d-2)=(t^2+3)(t^2-5)\equiv-15\pmod t ,
\]
the nondegenerate integral candidates are exactly \(t=3,5,15\). Thus \((15,112,113)\) is the **seventh** nondegenerate triangle, or index **6** starting at zero. The \(t=1\) corner is a degenerate triangle and the \(d=1\) algebraic seed, not a diameter-two Moore graph; \(C_5\) at \(d=2\) has irrational gap \(\sqrt5\) and lies outside this integral branch.

Multiplying \(t\) by an odd \(k\) rescales the rational half-angle tangent by \(1/k\), squares the lower-rail scale by \(k^2\), and acts on the degree by \(d\mapsto k^2d-3(k^2-1)/4\). The 3- and 5-actions commute. On the divisor square of 15, the nontrivial sides are
\[
 (3,4,5)\xrightarrow{\times5\ \text{on }t}(15,112,113),
 \qquad
 (5,12,13)\xrightarrow{\times3\ \text{on }t}(15,112,113).
\]
These are both genuine maps of the spectral parameters: \(3\to57\) in degree via \(25d-18\), and \(7\to57\) via \(9d-6\). In contrast \(7\to21\) on the odd leg maps rejected degrees \(13\to111\). Thus the angles show precisely why the degree-57 candidate is adjacent to both known nontrivial examples; they do not construct its edges.

## 3. What the two angular scalings allow in an actual graph quotient

A hypothetical degree-57 graph has 3250 vertices. An equitable equal-fibre partition with \(m\) cells of size \(s=3250/m\) has a nonnegative integral symmetric neighbor matrix \(Q\) satisfying
\[
 Q1=57\,1,\qquad Q^2+Q=56I+sJ.
\]
Indeed the cell-indicator span is invariant, and \(J\) acts there by \(sJ\) in cell coordinates. For a quotiented copy of a smaller graph with adjacency \(B\), ask whether all neighbor counts depend only on equality, adjacency, or nonadjacency in \(B\). Then \(Q=bJ+\gamma B+\eta I\). If the two nonprincipal eigenspaces of \(B\) remain distinct, their slopes must be \(\gamma=\pm t_{\rm new}/t_{\rm old}\) and \(\eta=(\gamma-1)/2\). The principal degree fixes \(b\).

* **Ten cells of 325, Petersen:** \(\gamma=5,\eta=2,b=4\) gives the integer candidate \(Q_P=4J+5B+2I\), with contact numbers 6 on the diagonal, 9 on Petersen edges and 4 off them. The reversed assignment gives fractional \(b=15/2\).
* **Fifty cells of 65, Hoffman–Singleton:** \(\gamma=3,\eta=1,b=7/10\) gives the real matrix \(Q_*=I+3B+0.7J\), which is not integral. Reversing the spectral assignment gives \(\gamma=-3,\eta=-2,b=8/5\), which even has negative entries. If the eigenspaces are collapsed, the only integral option in each case uses the eigenvalue 7 on all nonconstant vectors: \(7I+5J\) at ten cells, \(7I+J\) at fifty. The homogeneous fifty-cell matrix coarsens to the homogeneous ten-cell matrix, not to \(Q_P\).

Thus the factor of five really can survive as an integral Petersen quotient candidate, while the factor of three cannot as a three-level Hoffman–Singleton quotient. This says nothing about more irregular fifty-cell constructions or about the existence of a Moore graph.

### A quantitative obstruction to the least possible symmetry breaking

Suppose the 50 cells are labelled by a real Hoffman–Singleton graph \(B\). Write \(Q=I+3B+M\), so the integer row sum of \(M\) is 35. For every exact equitable candidate,
\[
 \|Q-Q_*\|_F^2
  =525+\sum_{i,j}M_{ij}(M_{ij}-1).
\]
Thus 525 is a universal lower bound, attained only if every entry has been rounded either down or up, \(M_{ij}\in\{0,1\}\). The diagonal Moore equations then force \(M_{ii}=1\) and exactly three of the seven Hoffman–Singleton edges incident to each \(i\) to be rounded up. To see this, let \(u\) be the number of raised neighbor entries. The row square sum plus the diagonal of \(Q\) is \(100+6u+3M_{ii}\), and it must be \(56+65=121\). In this case the positive eigenspace of \(Q\) in \(1^\perp\) has dimension 29, from \(\operatorname{tr}Q=100\). The positive one of \(B\) in \(1^\perp\) has dimension 28. If their orthogonal projectors are \(R,P\), the forced neighbor totals give \(\operatorname{tr}(QB)=50\cdot24=1200\), hence
\[
 \operatorname{tr}(PR)=82/3,\qquad
 \sum_{j=1}^{28}\sin^2\theta_j=2/3
\]
for their principal angles. This is a literal angular misalignment, not an analogy. In particular the nearest-integer chart, if it has a realization, cannot commute with \(B\).

If the fifty-cell candidate must also coarsen into the **weighted** Petersen \(Q_P\), the cost is at least **625**, not 525. For a coarse cell \(S\) of five addresses, there are three Petersen-neighbor cells, with 15 addresses in total. Each of those addresses must have \(Q\)-row sum 9 into \(S\). In the actual Hoffman–Singleton graph at most 10 addresses can have two or more neighbors in \(S\): each consumes a distinct pair of \(S\), since there are no four-cycles. So at least five addresses have at most one such neighbor. Even rounding all five entries up gives total at most \(3+5=8\) for each of them, hence some \(M_{ij}\ge2\). Over the ten coarse cells this forces at least 50 directed entries past the rounding band, paying at least two each in the squared-error identity. No geometric site lift is assumed. This excludes simultaneous nesting **within the nearest-integer band**, not all nestings.

The independent replay checks the first ten triangle rows, the strong tournament witnesses, and the two signed spectral transformations on both small Moore graphs.
