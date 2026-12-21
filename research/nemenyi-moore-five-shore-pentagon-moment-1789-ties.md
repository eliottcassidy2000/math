# Complementary pentagon moment: 1,789 depth-six Moore ties

Conditional on a degree-57 Moore graph, the farther endpoint has a certificate with **at most 1,789 positive-distance comparisons at dyadic depth six**, 59 above the 1,730 lower bound. This sharpens [the 1,826-tie construction](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md) without changing its matching or its cut proof.

## Transfer the pin budget to the complementary shores

The 3,192 leaves of the breadth-first root have 57 shores of size 56. The induced leaf adjacency has a shore-constant sector with eigenvalues 56 and $-1^{56}$. The orthogonal sector $H$ (sum zero separately on each shore) is invariant even for the ambient adjacency: its root and center coordinates stay zero, and the perfect matchings between shores preserve zero sums. On $H$ the eigenvalues are 7 and $-8$. Since $\dim H=3135$ and both the full leaf adjacency and shore-constant sector have trace zero, the multiplicities are 1,672 and 1,463 respectively.

Split the shores into 39 pruned shores $T$ and 18 untouched shores $U$. For the ambient $-8$ projector $P$, any vector supported on $T$ in $\ker P$ first has total sum zero by the root equation, and then has sum zero in each shore by its center equation. Thus the required number of pins is the nullity of $P$ on $H_T$, the 2,145-dimensional shore-contrast space in $T$. The orthogonal complement of $P(H_T)$ in its full 1,463-dimensional image is precisely the $-8$ space supported on $U$. So the pin count is exactly
\[
2145-1463+m_{-8}(A_U)=682+m_{-8}(A_U).
\]
Here the multiplicity is on the contrast sector; equality with the supported ambient eigenspace follows by positive semidefiniteness of $A+8I$ (extend a null vector of the principal submatrix by zero).

## Use pentagons to choose the 18 untouched shores

Every 5-cycle in the leaves visits five distinct shores. Adjacent leaves cannot belong to one shore, and two leaves in one shore already have their center as unique common neighbor, so they cannot share a leaf as a common neighbor. Any pair on a pentagon is at distance at most two along it. Also every length-five closed walk in the leaves is a pentagon with an orientation and origin, because a repeated vertex would force a shorter odd closed walk.

Therefore the mean fifth trace of $A_U$ over the 18-shore choices is the full leaf fifth trace multiplied by $(18)_5/(57)_5$, where $(a)_5=a(a-1)(a-2)(a-3)(a-4)$. The full trace is exactly
\[
56^5-56+1672\cdot7^5+1463\cdot(-8)^5=530893440.
\]
The other moments through four are fixed: on 1,008 vertices of degree 17 and girth at least five they are $1008(1,0,17,0,2\cdot17^2-17)$. Subtract $17^i+17(-1)^i$ from each moment of degree $i$ to restrict to the shore contrasts.

Use the nonnegative polynomial $(7-x)(33x^2+20x-392)^2$ on the contrast spectrum in $[-8,7]$. Its value at $-8$ is $15\cdot1560^2=36504000$. From those moments its mean trace is $1558872683+331808400/502452720$, strictly below $43\cdot36504000$. Some choice of $U$ therefore has multiplicity at most 42. This uses the mean to choose a shore bank, not a claim that each bank has the same fifth trace.

## Reuse the rank and cut certificate

Keep at most $682+42=724$ pins. Reserve one of the 18 untouched branches. The same spectral matching test as in the 1,826 proof applies (it works through 837 pins). The matched child repairs the cut at each pin; the reserved branch checks center cuts exactly as before. The resulting edge number is at most $3249-2184+724=1789$.

This uses the Moore graph's actual girth-five pentagons (not pentagons of the closest-coclique comparison graph). It does not prove the existence of the ambient graph or reach the 1,730-tie target.
