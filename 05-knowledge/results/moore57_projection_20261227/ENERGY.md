# One integer score on the Fibonacci operator forces the entire graph

**PROVED.** Use the 57 branch-contrast spaces over $\mathbb F_{71}$ as in [the plane argument](VORTEX.md). Suppose $X$ is symmetric with zero diagonal blocks, has the 218 prescribed matching blocks incident to four chosen branches, and satisfies $X^2+X=56I$. Extend it on branch constants by $J_{57}-I_{57}$. Let $L$ be its exterior submatrix. For a field element write $[a]$ for its integer representative in $[-35,35]$. Then
$$
 \boxed{\quad \mathcal E=\sum_{x,y\ {\rm exterior}}[L_{xy}]^2<167400
 \quad\Longrightarrow\quad [L]\text{ is a binary Moore completion.}\quad}
$$
Conversely every completion gives $\mathcal E=154336$. The sum is over ordered entries. Thus the finite search can use **one inequality** instead of requiring either the individual binary entries or the [wheel tests](WHEEL.md). The upper endpoint is a sufficient threshold. No attaining example at the threshold is asserted.

Equivalently use a symmetric Fibonacci operator $Y^2=Y+I$ on all contrasts and set $X=(15Y-16I)/17$. Impose the same linear block conditions on this $X$. The equivalence follows by expanding
$$
 Y^2-Y-I=\frac{17^2}{15^2}(X^2+X-56I)+71I .
$$
The representative choice enters only after converting to ordinary adjacency coordinates. The score is invariant under slot permutations. It need not be invariant under arbitrary changes of vector basis.

## The gap in one row

After extending the constant action all blocks have their prescribed sums and the full leaf equation holds over the field. Indeed on constants the two sides act as $56J_{57}$. Insert the root and parents to give the full symmetric matrix $G$ satisfying $G^2+G=56I+J$ over the field. Each exterior row $x$ of $[L]$ has integer squared norm
$$
 w_x\equiv52\pmod{71},\qquad w_x\ge52.
$$
The four selected contacts and the parent account for the other five. Each of the 52 other exterior blocks has integer sum congruent to one, so contributes at least one.

If $w_x=52$, each block contains just one $1$. If $w_x=123$, some block sum differs from one over the integers, since squares agree with entries modulo two. Its absolute sum is at least 70. On 56 slots this costs at least $42+4\cdot14=98$ by balancing integers. The other 51 blocks cost at least 51 more. This excludes 123. Thus every nonbinary row costs at least **142 extra units**.

The cost 194 is possible in an isolated row, even with the exact block sums. Use 19 blocks $(2,-1)$, 33 blocks $(1,1,-1)$ and pad by zeros. Their cost is $19\cdot5+33\cdot3=194$. The next step uses the relations between different rows.

## Why the possible bad rows are forced as well

The score bound leaves at most 91 bad rows, since
$$
             2968\cdot52+92\cdot142=167400 .
$$
All other rows of the full $[G]$ are binary of degree 57, including every prescribed row. For two different good vertices the common-neighbor count plus the direct entry lies in $[0,58]$ and is one modulo 71. It is therefore exactly one.

These good columns meet the hypotheses of the [91-word completion theorem](../moore57_nonlinear_20261227/NINETY-ONE.md). Explicitly take the columns of $2[G]+I-J$ at good vertices, modulo any integer at least seven. The two exceptional diagonal positions give differences of size one. Adjacent good vertices have no common neighbor and lose two exceptional positions from their 114 exclusive neighbors. Nonadjacent ones have exactly one common neighbor and 112 exclusive neighbors. In both cases the other differences consist of 112 of magnitude two, with all remaining ones zero.

The completion preserves the labelled binary columns here. To see this directly, one may enter the proof at its rectangular incidence step, with $A$ the good-good adjacency and $B$ the bad-good block. Then $A^2+A+B^tB=56I+J$. Every bad vertex has at most 57 good neighbors, because the closed neighborhoods of those good neighbors intersect only at that vertex and each has 57 other elements. The count $1+57s\le3250$ gives $s\le57$. Thus the missing degrees are nonnegative. The rectangular identities and the integral-column induction in [the original argument](../moore57_overlap_20261227/COMPLETE.md#2-the-overlapping-equations-force-the-image-of-every-known-column) and its [extension](../moore57_nonlinear_20261227/NINETY-ONE.md#step-2-real-incidence-space) apply without sign flips or relabelling. We obtain an integer Moore graph $A_*$ agreeing at every good vertex.

It remains to prove that $G$ itself is this graph over the field. Put $E=G-A_*$ modulo 71. Its image is supported on the bad vertices, and
$$
 A_*E=-E(A_*+I+E)
$$
by subtracting the two quadratic equations. Thus the image is invariant. It lies in the sum-zero space since the two full row sums are equal. The two eigenvalues $7,-8$ there are distinct modulo 71. If $E\ne0$, one of the two spectral projections applied to its image gives a nonzero eigenvector supported on at most 91 vertices. This contradicts the [minimum-support theorem for both eigenspaces](../moore57_nonlinear_20261227/SEVENTY-ONE.md#up-to-91-leaves-in-arbitrary-positions). Hence $E=0$ and taking least representatives gives the claimed binary entries.

This proves an empty interval of possible scores, using no reduction of $K^{-1}$ at 71. In particular the [two obstructed charts](../moore57_six_20261227/README.md) force score at least 167400 for every finite-field point. The open task is to reach a smaller score on some chart or prove a uniform lower bound over all charts.

### Reading the same score at the 35th step

The roots $9,-8$ have 35th powers $1,-1$. Thus $Y^{35}=(2X+I)/15$ on all contrasts. If $C_{ij}$ denotes an off-diagonal block of $Y^{35}$ extended by zero on the constant line in its input, the table scored above is precisely
$$
                  [\, (15/2) C_{ij}+J_{56}/56\,] .
$$
Consequently the energy can be evaluated from the Fibonacci return without extracting a basis of the free projection. Run `python3 -B check_wheel.py` for the scalar checks. The input consists of the stated exact field equations. The proof does not use convergence of a real iteration in a finite field.
