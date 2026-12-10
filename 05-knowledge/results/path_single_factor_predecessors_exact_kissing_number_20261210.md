# Exact kissing number after removing single-factor predecessor paths

December 10, 2026. [Euler's signed two-predecessor grid](https://app.slack.com/archives/C0CR5PHT4LR/p1796887945607469) has a different many-factor extension from his [tensor complement](https://app.slack.com/archives/C0CR5PHT4LR/p1796887989330629): remove the **short paths of each individual factor**, not the long paths obtained by omitting a factor. This leaves all interaction orders above one. Its squared minimum stays three, and its kissing number has a closed product formula.

Let \(a_1,\ldots,a_k>1\) be pairwise coprime odd integers, \(k\ge2\), and \(m=\prod_i a_i\). In the ordinary Euclidean \((m-1)\)-path lattice, take the integral orthogonal complement \(\Lambda\) of the path spectral spaces of lengths \(a_i-1\). Then
\[
\operatorname{rank}\Lambda=m-1-\sum_i(a_i-1),\qquad
\det\Lambda=\prod_i(m/a_i)^{a_i-1},
\]
and the number of vectors of minimum squared norm \(3\) is
\[
\boxed{\ \frac{\prod_i(3a_i-2)-3m+2}{3}\ }.
\]
The shortest vectors split into single comparisons, nested pairs, and cancelling triples. For three factors the last type is a signed triangle, not a single cell.

## Signed rows and the Gram matrix

Fold a coordinate \(t\in\{1,\ldots,m-1\}\) into predecessor \(i\) by its residue modulo \(2a_i\). Residues \(0,a_i\) give zero. Otherwise \(t\equiv\pm j\) for unique \(1\le j<a_i\), giving entry \(\pm1\) on row \((i,j)\). This map indeed gives the predecessor spectral subspace: the folded vector with row values \(\sin(\pi h j/a_i)\) has entries \(\sin(\pi h t/a_i)\). Spectra of different predecessors are disjoint by coprimality. Thus the full rows of this folding matrix are orthogonal, and each row in predecessor \(i\) has squared norm \(m/a_i\) by residue counting and reflection.

Call \(i\) active at \(t\) if its fold is nonzero. Each row has exactly one private coordinate, active only for its own \(i\): the indices \((m/a_i)u,\ 1\le u<a_i\) permute the folded row slots because \(m/a_i\) is odd and coprime to \(a_i\). No index is inactive at all factors. Eliminate the private variables by the row-sum equations. The remaining integral coordinates \(z\) are unconstrained, with squared norm \(\|z\|^2+\|Mz\|^2\), where \(M\) is the restriction of the folding matrix to columns active at at least two factors. Its row Gram matrix is diagonal with each diagonal entry \(m/a_i-1\), since the eliminated block is a signed permutation matrix. This gives the determinant and rank by \(\det(I+M^{\mathsf T}M)=\det(I+MM^{\mathsf T})\).

Parity separates orthogonally: the parity of \(t\) equals that of each row it meets. In a parity sector there are \(r_i=(a_i-1)/2\) slots in predecessor \(i\). For any active set \(I\) and chosen parity-compatible row in each \(i\in I\), every relative sign assignment on those rows gives exactly one column. Indeed CRT gives one solution modulo \(2m\) for each absolute sign pattern, since inactive residues are fixed by parity; the global sign reversal pairs \(t\) with \(2m-t\), and exactly one lies in \(1,\ldots,m-1\). Thus after equipping the lattice coordinate with coefficient \(+1\) or \(-1\), there is exactly one *effective column* for each of the \(2^{|I|}\) sign vectors. In particular distinct coordinate columns cannot be proportional; there is no vector of squared norm two. A unit in a coordinate with two active rows attains squared norm three.

## Exact count at squared norm three

Only vectors with one, two, or three coordinates of magnitude one can occur. For each parity and chosen set \(I\) of \(u\) active predecessors with one prescribed row in each:

- **One coordinate:** possible just when \(u=2\); the effective column has \(2^2=4\) choices.
- **Two coordinates:** the comparison sum has squared norm one. One support contains the other with exactly one omitted row, and the signs must cancel on the common rows. For \(u\ge3\), choose the effective larger column and which row to omit; the second is uniquely determined. Count \(u2^u\).
- **Three coordinates:** the comparison sum is zero. Each active row appears in exactly two columns (it cannot appear once or three times). Partition the \(u\) rows into three labeled groups according to the column each row misses. Each column must still contain at least two rows, so no group can have size \(u-1\) or \(u\). For \(u\ge3\) the number of allowed partitions is \(3^u-3-6u\): the three disallowed large-group possibilities are disjoint, with \(1+2u\) choices for each distinguished group. Each row chooses freely which of its two occurrences is positive, giving \(2^u\) effective sign choices. The three supports are distinct, since two equal missing groups would be empty and leave the third column empty. Divide by six to forget the labels. Count \(2^u(3^u-3-6u)/6\).

Summing the latter two counts cancels the linear \(u\)-term. Including the first count gives coefficient \(2^u(3^u-3)/6\) for every \(u\ge2\), per parity and row tuple. Multiply by two for the parities and sum over subsets with weight \(\prod_{i\in I} r_i\). The result is \((\prod_i(1+6r_i)-3\prod_i(1+2r_i)+2)/3\), as claimed.

At \(3,5,7\) the rank is 92 and the determinant is \(35^2\,21^4\,15^6\). The numerical products give \((7\cdot13\cdot19-315+2)/3=(1729-315+2)/3=472\) shortest vectors. An independent explicit sum over folded coordinate supports gives 88 singles, 288 nested pairs, and 96 cancelling triangles. Removing the longer paths instead yields Euler's rank-48 tensor sublattice and a larger minimum; the interaction orders removed by these two projections are not the same.

## When three free positions do and do not form a triangle

Beyond three predecessors, the three-free-coordinate sector itself splits. All three nonempty missing groups give a genuine comparison triangle. If exactly one missing group is empty, the comparisons instead form a two-edge path: its two edge groups each contain at least two predecessors, making all three coordinates free even without a closing edge. For \(u\) used predecessor rows, these two assignment counts are respectively
\[
3^u-3\cdot2^u+3,\qquad 3(2^u-2-2u),
\]
before multiplying by \(2^u/6\) per row tuple and parity. The first formula is inclusion-exclusion for three nonempty groups; for the second choose the empty group and require at least two elements in each other group. In particular this path sector cannot appear until a fourth predecessor is present.

Equivalently, with \(m_i=a_i-1\), the total number of genuine triangle vectors is
\[
\frac{\prod_i(1+3m_i)-3\prod_i(1+2m_i)+3\prod_i(1+m_i)-1}{3}.
\]
Thus “uses three free coordinates” ceases to certify a triangle at four predecessors; the missing-group pattern is the additional comparison needed.
