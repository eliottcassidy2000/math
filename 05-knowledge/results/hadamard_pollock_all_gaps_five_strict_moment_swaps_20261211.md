# Every tetrahedral gap in five strict slots

For every integer \(G>0\) there are two five-element sets of positive indices, each internally distinct, with **equal first and second moments** and tetrahedral totals differing by exactly \(G\). Every even \(G>0\) already has a pair of *disjoint* four-element sets. The construction below uses at most five changed indices, and can be put arbitrarily high by a common translation. This is a gap theorem, not an absolute-height selector: the two totals need not start at a prescribed \(N\).

Take \(T(x)=(x^3-x)/6\); the shift by one relative to the conventional tetrahedral indexing does not affect the conclusion. Matching the first two moments makes the difference of \(T\)-sums invariant under translation, since its third-moment difference changes by three times the shift times the second difference plus three times its square times the first difference. When there are four changed indices, add one common index outside both sets to get five distinct summands on each side. Negative displayed indices are likewise translated to be positive.

## Even \(G\): the cube with six normalized edges

For positive \(a,b,t\), the two parity halves of the three incremental choices are
\[
 A=(0,a+b,t+a,t+b),\qquad B=(a,b,t,t+a+b).
\]
They match the first two moments and the difference \(T(B)-T(A)\) is \(abt\), by the third mixed finite difference, where \(T\) of a tuple means the sum. Setting \(a=1,b=2,t=G/2\) gives disjoint four-slot witnesses for all even \(G\ge8\). The small even gaps \(2,4,6\) use the table below. The specialization is also the cancellation of consecutive signed diagonal three-slot swaps: two overlaps remove exactly two degrees of freedom, leaving four indexed moves.

## Odd \(G\): a three-contact seam, with the seed chosen by \(G\bmod6\)

Now choose \(a=1,b=3\), so the anchor pairs on \(A,B\) are respectively \((0,4)\), \((1,3)\). Add a signed fixed four-slot seed with coefficient \(c\). Match its positive vertices against the negative anchors and its negative vertices against the positive anchors, then cancel the overlapping indices. The following lanes are the resulting positive and negative lists (signed gaps \(T(\text{positive})-T(\text{negative})\)):
\[
\begin{array}{c|l|l|l}
 G\bmod 6 & \text{positive} & \text{negative} &G\\ \hline
 1&(-4,2,8,t,t+4)&(-3,0,9,t+1,t+3)&3t-35\\
 3&(-4,-2,t,t+4)&(-5,-1,t+1,t+3)&3t+15\\
 5&(-4,2,8,t,t+4)&(-5,4,7,t+1,t+3)&3t+35 .
\end{array}
\]
The corresponding seed pairs before cancellation are respectively
\[
 (2,4,8,-4)\ /\ (9,-3,1,3),\qquad
 (4,-4,-2,0)\ /\ (-1,1,3,-5),\qquad
 (8,-4,0,2)\ /\ (1,3,7,-5).
\]
Each has equal first and second moments, and signed gaps \(-35,15,35\). The first and last seeds cancel three contacts; the middle one cancels all four anchors. This leaves disjoint sets for \(t\ge12,\ t\ge0,\ t\ge10\), respectively. These ranges cover every odd target in the first residue, all \(G\ge15\) in the second and all \(G\ge65\) in the third. All other targets use the table. This choice changes the physical seed, not just the suffix length, to hit an exact integer. It also explains how 35, a realizable Chan–Pak count in a different problem, functions here specifically as a signed correction to a multiple of six.

## Finite small-gap reads

Every row is a normalized disjoint pair with absolute tetrahedral gap \(G\). The sign of a row can be exchanged at will.

| \(G\) | First set | Second set |
|---:|---|---|
| 2 | 0, 24, 27, 45 | 1, 18, 34, 43 |
| 3 | 0, 56, 84, 154 | 15, 25, 107, 147 |
| 4 | 0, 9, 23, 30 | 1, 7, 26, 28 |
| 5 | 0, 4, 6, 12, 18 | 1, 3, 5, 14, 17 |
| 6 | 0, 4, 8, 13 | 1, 2, 10, 12 |
| 9 | 0, 14, 36, 60 | 3, 9, 39, 59 |
| 11 | 0, 4, 16, 25, 34 | 1, 3, 15, 27, 33 |
| 17 | 0, 4, 14, 23, 32 | 1, 3, 13, 25, 31 |
| 23 | 0, 4, 12, 21, 30 | 1, 3, 11, 23, 29 |
| 29 | 0, 4, 10, 19, 28 | 1, 3, 9, 21, 27 |
| 35 | 1, 5, 7, 13 | 0, 6, 8, 12 |
| 41 | 0, 4, 6, 15, 24 | 1, 3, 5, 17, 23 |
| 47 | 0, 4, 22, 34, 46 | 1, 3, 21, 36, 45 |
| 53 | 0, 4, 20, 32, 44 | 1, 3, 19, 34, 43 |
| 59 | 0, 4, 18, 30, 42 | 1, 3, 17, 32, 41 |

The exhaustive 0-based scan through diameter 45 verifies that the least diameters for **four disjoint strict slots** at gaps 2, 4 and 6 are respectively 45, 30 and 13. The normalization is lossless because one side contains the smallest vertex and the two sides have no common index. Neither gap 2 nor gap 4 can have only three changed indices: the two degree-three monic root polynomials with the same first and second moments differ by a constant, so they have no common root. Their common derivative orders the six roots in the form \(a_1<b_1<b_2<a_2<a_3<b_3\) up to interchange; the five positive gaps \(u,v,w,x,y\) satisfy \(w=u+y\). Evaluating the product difference at \(a_1\) gives \(u(u+v)(2u+v+2y+x)\ge12\), hence tetrahedral gap at least 6. Two changed indices cannot give a nonzero gap since the first two moments already name an unordered pair. So the four-slot part is sharp at gaps 2 and 4. No claim is made that the five-slot odd lanes are optimal, nor about minimizing the diameter for general \(G\).

The companion exact-integer replay checks all \(1\le G\le20{,}000\), plus the finite diameter claims. The unbounded statements follow from the explicit formulas and the residue coverage.
