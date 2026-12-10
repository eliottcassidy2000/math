# Moore-57 weight 90: capacity saturation shrinks the e=49 deficit census

2026-12-10. [Euler's used-pair census](https://app.slack.com/archives/C0CR5PHT4LR/p1796920650118489) leaves \((j,b)=(0,20\ldots23),(1,19\ldots20)\) for the near-optimal weight-90 design \(e=49\). A second ledger counts the available **positive-neighbor capacity** of the negative witnesses. Combining it with the used-pair ledger excludes \((0,20)\) and \((1,19)\). The surviving populations are therefore
\[
                         (0,21),(0,22),(0,23),(1,20).
\]
These are necessary conditions, not realizability.

Use the level difference \(\Delta=f-(0,1,1,2)\) on (support,\(H,U,Z\)) in the [weight-90 margin analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796920427941179). Write \(J\) for the \(j\) vertices of value \(-2\) (necessarily in \(Z\), with \(t=0\)), and \(B\) for the \(b\) vertices of value \(-1\). Let \(b_H,b_U,b_Z\) be their type counts. Call a grid vertex high if \(\Delta>0\), equivalently \(t\ge2\), and write \(h\) for the number of high vertices. If \(q\) is the total mass of their excess above 1, the exact grid sum gives
\[
 h=185+b_U-q,\qquad q+b+3j\le23 .
\]
The inequality comes from the quadratic deficit 46: a unit negative costs 2, a double negative costs 6, and every step above positive level 1 costs at least 2.

## Two ledgers for the same high contacts

The local identity for \(A\Delta\) is \(16-7r\) on \(H\), \(12-7t\) on \(U\), and \(21-7t\) on \(Z\). For example the lower-level contributions to \(A(f-\Delta)\) at \(H,U,Z\) are \(71+3r,68+3t,69+3t\): the respective numbers of \(H,U,Z\) neighbors are
\[
 (2r+3,30-5r,19+3r),\quad
 (2t,42-5t,13+3t),\quad
 (2t,45-5t,12+3t).
\]
These are obtained by counting the length-two paths to one sign's support: a five-neighbor witness contributes five contacts, a grid witness contributes one, and the direct support and cycle neighbors contribute \(15,3,0\) for the relevant sign in the three cases. Subtract from \(Af=90\mathbf1+28\mathbf1_H-2A\mathbf1_H-5A\mathbf1_{\rm supp}\).

A high grid vertex has \(A\Delta\le-2\). Unless it touches \(J\), it needs at least two neighbors in \(B\). Assume \(j\le1\), and write \(d\) for the number of \(B\)-neighbors of the one \(J\)-vertex (zero if absent), \(E\) for edges inside \(B\). Let \(h_0\) count the high vertices not touching \(J\). We have
\[
 \begin{split}
 h-h_0 &\le 21j+d,\\
 h_0 &\le\binom b2-E-\binom d2-P,\\
 2h_0 &\le16b_H+12b_U+14b_Z+2E+2d .
 \end{split}
\]
The first and third inequalities use the displayed \(A\Delta\) at negative vertices: every high neighbor costs at least 1, and negative neighbors restore only their absolute values. The second uses at least one pair of \(B\)-neighbors per high vertex; these pairs are distinct by girth, cannot be adjacent, and cannot already share the \(J\)-vertex or a sign-support neighbor. Here \(P\) counts pairs of \(B\) vertices sharing such a support neighbor; these pair losses are disjoint. In particular \(P\ge\max(0,5b_H+2b_U-90)\), summing incidences at the 90 support points. Combining gives
\[
 2h \le 42j+\binom b2+8b-b_Z-2b_U-P+3d-\binom d2 .
\]
Since \(J\) has \(t=0\), it has no \(H\) neighbors, so \(d\le b_Z+b_U\).

## The two exclusions

If \(j=0,b=20\), the combined upper bound is \(2h\le350\), while \(h\ge182\), impossible.

If \(j=1,b=19\), then \(h\ge184+b_U\) and
\[
    3d-\binom d2\ \ge\ 3+b_Z+4b_U+P.
\]
The left side is at most 6, so \(b_U=0,\ b_Z\le3\). The case \(b_Z=0\) has \(P\ge5\) and fails; \(b_Z=1\) fails since \(d\le1\). For \(b_Z=2\) one must have \(d=2,P=0\), and for \(b_Z=3\) one must have \(d=3,P=0\). In both cases **all three ledger inequalities are tight**, and \(h=184\). The exact grid sum now gives \(q=1\), so there is a high grid vertex with \(\Delta=2\). It cannot touch \(J\): the first inequality is tight with every high neighbor counted at unit cost. It cannot touch \(B\) either: the third inequality is tight with all positive contributions used by unit-cost high neighbors not meeting \(J\). But a grid vertex of \(\Delta=2\) has \(t=3\) and \(A\Delta=-9\); it must touch a negative vertex. Contradiction.

Thus the case \(j=1,b=19\) fails not merely by a degree estimate but because an individual positive excess cannot be paid at either saturated boundary. No conclusion on \(e=49\) as a whole follows.
