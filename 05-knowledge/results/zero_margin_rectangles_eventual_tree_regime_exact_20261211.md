# The tree boundary of rectangular zero-margin recovery: two optimal shapes, one exact formula

Continue [Euler's universal redundancy plateaus](https://app.slack.com/archives/C0CR5PHT4LR/p1797025676604819) at the remaining boundary, when the unread edges are a spanning tree of \(K_{a,b}\). Fix \(a\ge3\) and let \(b\to\infty\). With exactly \((a-1)(b-1)\) labeled pins and no extra observations, the minimum squared Euclidean reconstruction norm on the unreplicated tile is eventually
\[
 \frac{S+\sqrt{S^2-4ab}}2,\qquad
 S=\begin{cases}2b+a-1,&b\equiv1\pmod a,\\2b+a,&b\not\equiv1\pmod a.\end{cases}
\]
There are exactly two types of potentially optimal tree:
* a star with center on the \(b\)-side and the other \(b-1\) vertices belonging as leaves to the \(a\) vertices, spread as evenly as possible;
* a center on the \(a\)-side, with the other \(a-1\) vertices on that side connected to the center by paths of length two using distinct bridge vertices, and all remaining \(b-a+1\) leaves attached to the center.

With \(r=(b-1)\bmod a\), the first type wins alone at \(r=0\); both tie at \(r=a-1\), and also at \(a=3,r=1\); the second wins alone otherwise. "Eventually" allows a threshold depending on \(a\).

## Reduce to the two core shapes

As in the [finite Singer optimization](binary_singer_kernel_exact_operator_norm_optimum_20261211.md), the squared reconstruction norm is the top eigenvalue of \(M=I+CC^\top\), where columns of \(C\) are oriented tree paths for edges not in the tree. Remove all leaves on the \(b\)-side to obtain the core tree. It contains all \(a\)-side vertices and at most \(a-1\) other vertices by degree excess. There are finitely many possible core shapes at fixed \(a\).

Let \(u_i\) be the oriented core path from a fixed base vertex on the \(a\)-side to vertex \(i\); their differences span a space of dimension \(a-1\). This follows by taking path boundaries, which give the independent differences of \(a\)-side vertex labels. If a leaf is attached at group \(j\), compressing \(CC^\top\) to this core space contributes
\[
 B_j=\sum_i(u_i-u_j)(u_i-u_j)^\top .
\]
Its trace is the sum of the distances from vertex \(j\) to the other \(a\)-side vertices, at least \(2(a-1)\). Thus any mixture \(\sum w_jB_j\) has norm at least 2. Equality requires trace equality for every supporting \(j\), and this mixture must be \(2I\) on the path-difference space.

Trace equality at \(j\) means all the other \(a\)-side vertices are distance two from it. If two distinct \(a\)-side vertices have this property, all of them are adjacent to the same center on the \(b\)-side: any other branch would force distance four to the second such vertex in a tree. This is the star shape. There \(B_j\) yields the matrix \(I+aP\operatorname{diag}(w)P\) on the mean-zero part of the core, with \(P=I-J/a\), so equality forces \(w\) uniform. Indeed test the differences \(e_i-e_j\) against the diagonal deviation, and use \(a\ge3\). If only one vertex has trace equality it supports all the mass. Its path vectors of length two must be orthogonal to give \(2I\). This is possible precisely when they use distinct bridge vertices, giving the subdivided star. Compactness of the finite union of simplices of leaf allocations now shows a positive gap above 2 for every other core shape. At most \(a-1\) vertices on the \(b\)-side are in the core, so these other shapes cannot be optimal for all sufficiently large \(b\).

## Exact eigenvalue for the star

Let its leaf counts be \(L_i\), with total \(b-1\), and write \(D=\operatorname{diag}(L_i)\). On the core mean-zero space the block of \(M\) is \(bI+aPDP\), the leaf block is \(aI\), and the product of the coupling with its transpose is \(a^2PDP\). This is the direct sum of the path contributions \(e_i-e_j+f\) over leaves \(f\) at \(j\) and \(i\ne j\). The core constant has eigenvalue 1. If \(\mu\) is the largest eigenvalue of \(PDP\) on the mean-zero space, the largest root is therefore that of
\[
 X^2-(b+a+a\mu)X+ab=0.
\]
The formula also follows by Schur complement if some leaf groups are empty. For a fixed \(X>a\), the inequality constraining the top eigenvalue is convex and symmetric in the counts. Integer averaging of two counts differing by at least two (on the segment between that vector and its permutation) shows that most-even counts minimize it.

Put \(L=\lfloor(b-1)/a\rfloor\). For the most-even counts the eigenvalue is \(L\) for \(r=0\), \(L+(a-1)/a\) for \(r=1\), and \(L+1\) for \(r\ge2\). Thus its trace coefficient is \(2b+a-1+\theta_r\), where
\[
 \theta_0=0,\qquad\theta_1=a-2,\qquad\theta_r=a-r\quad(2\le r<a).
\]
The best counts are unique up to permutation in the cases where the star can win. At \(r=0\), equality with uniform counts forces the trace-zero compression of the deviations to vanish, which forces every deviation to vanish. At \(r=1\) an optimum below \(L+1\) cannot contain two counts \(\ge L+1\). At \(r=a-1\), if all counts are at most \(L+1\) then the total of all shortfalls from \(L+1\) is exactly one. To exclude larger maximum counts in both cases, use the mean-zero vector with coordinate \(a-1\) at a largest group and \(-1\) elsewhere. Its Rayleigh value is \(\frac{a-2}{a-1}\max_i L_i+\frac{b-1}{a(a-1)}\), strictly above \(L+1\) if \(r>0\) and some count is \(\ge L+2\).

## Exact eigenvalue for the subdivided star

Let \(h=a-1\). Call the edges on branch \(j\) \(e_j,f_j\), both oriented from the \(a\)-side, and put \(d_j=(e_j-f_j)/\sqrt2\), \(s_j=(e_j+f_j)/\sqrt2\). With all \(b-h\) extra leaves at the center, the missing edges to those leaves contribute the vectors \(-\sqrt2 d_j+g\). Each missing edge between peripheral \(a\)-vertex \(j\) and bridge \(i\ne j\) contributes \(-\sqrt2 d_j+(d_i+s_i)/\sqrt2\). On groupwise mean-zero \(d\) and \(s\) directions this gives the block
\[
 \begin{pmatrix}2b+a/2&a/2\\a/2&a/2\end{pmatrix}.
\]
Its trace is \(2b+a\) and determinant is \(ab\). Leaf contrasts have value \(a\). In the constant block, the \(d\)-diagonal is \(2(b-h)+(h+1)/2\); it couples to the constant leaf direction by magnitude \(\sqrt{2h(b-h)}\), and all other entries outside that diagonal and coupling stay bounded. Its largest eigenvalue is \(2(b-h)+(h+1)/2+h+O_a(1/b)=2b+(1-h)/2+O_a(1/b)\) by Schur complement. This is strictly below the mean-zero top eigenvalue for large \(b\).

Moving even one extra leaf to a peripheral group cannot give another optimum in this shape. Compress to the mean-zero \(d\) space. The attachment shift from the center adds a nonzero positive rank-one form there: using \(u_0=0\) at the center, the mean \(a^{-1}\sum u_i\) vanishes on this mean-zero test space, and the change in \(B_j\) is \(a u_j u_j^\top\) on it. Its norm is bounded below by a positive constant depending only on \(a\). The all-center diagonal on that space is exactly \(2b+a/2\), while its full norm exceeds this by only \(O_a(1/b)\). This proves uniqueness of the centered leaf allocation for large \(b\).

Comparing the two quadratic trace coefficients (the determinants are both \(ab\)) gives the asserted answer and tie cases. This solves the long-rectangle limit of the tree regime, not the finite threshold in \(b\) or the regime with both side sizes growing.
