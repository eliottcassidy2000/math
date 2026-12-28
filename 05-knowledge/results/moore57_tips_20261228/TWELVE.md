# Twelve sets of positive support tests

**PROVED.** Use the same exterior and $W_{xy}$ as in [the spectral test](SPECTRUM.md). Require $R=4I+M$ to be positive semidefinite with every nonzero eigenvalue at least 44. Require $\lambda\le57$ on edges and $\mu\le12$ on nonedges. These conditions are necessary by [uncolored recovery](../moore57_lines_20261228/COLOR.md).

Fix an anchor branch $A$ and choose any twelve other branches. It suffices to test the $56\cdot4\cdot12=2688$ edges from $A$ to those branches for the presence of a **nonzero nonnegative** vector in $\operatorname{im} R$ supported in $W_{xy}$. A completed graph supplies the indicator of the line through each edge. This exchanges the sign-free condition on 11,648 edges for linear feasibility on fewer supports.

## A pointwise residual

Normalize each witness $v$ to have sum one in each branch, as in [the spectral argument](SPECTRUM.md). Its squared norm is at most 53 by positivity. At least 47 branches have only one occupied position because $|W_{xy}|\le59$. All these positions have value one and include $x,y$.

Write $P$ for the orthogonal projection onto the image of $R$ perpendicular to constants. Then $\|P e_z\|^2\le4/44$ by the diagonal of $R$. On this image the eigenvalues of $R$ are in $[44,225/4]$ by completing the square in $L$. Take the midpoint $m=401/8$ and radius $49/8$. At every position $z$,
$$
      |(Rv)_z-mv_z-(212-m)/56|
        \ \le\ (49/8)\sqrt{(4/44)\cdot53}<14 .
$$
Indeed apply the centered operator to the centered vector, pairing with $Pe_z$. Thus a unit position $z$ has $(Mv)_z>35$. Nonadjacent unit positions would have sum of their two readings at most $53+12=65$ by the $\mu$ bound, since every coefficient is at most one. The unit positions therefore form a clique.

## Combining the readings

Fix $x\in A$. Distinct witness vectors through $x$ have no second common unit position. Otherwise their two unit cliques would lie in a common $W_{xz}$, hence intersect in at least $2\cdot47-59=35$ positions. Their difference would have support at most $118-2\cdot35=48$, contradicting the [minimum support bound](SPECTRUM.md). There can be at most four distinct vectors through $x$ because each uses at least 46 unit positions in its 208 neighbors, disjoint from those of the others. Each tested branch already requires four distinct vectors. Thus every one of the four vectors is represented in all twelve branches.

Take any occupied position that is not a unit. It is adjacent to the thirteen unit positions supplied by $x$ and the twelve tests for this vector, since the vector is supported in every corresponding $W_{xy}$. It cannot miss any unit position by $\mu\le12$. Two such occupied positions also cannot be nonadjacent by this same count. The entire support is a clique with one point per branch, so all positions are units.

These four lines at $x$ meet only there. As in the spectral proof, lines at different anchor points cannot share two positions by the common-neighbor and difference-support bounds. The 224 lines force completion.

If the nonedge condition is replaced with exclusion of a complete graph on 15 vertices missing one edge, the argument from thirteen shared unit positions still works. The pointwise residual step still uses the count bound on all common neighbors.
