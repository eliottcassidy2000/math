# A cube-shadow obstruction to multiple moved glue directions

**PROVED** in the plus parity lattice with the standard block coarse module. This is an equivariant embedding obstruction, not a cap across all lattices or all rational models.

## Subspaces have at least the shadow of their pivot vertices

Use the parity detector of [the half-cube and one-moved-direction construction](harmonic_absolute_shtuka_plus_detector_half_cube_invariants_20261210.md). Over $\mathbf F_2$, write $O,E$ for the spans of the odd and even vertices of the $n$-cube, respectively. Generator differences vanish on $E$. The two differences on coordinate $i$ act on $O$ by
$$
A_i e_S = [i\notin S] e_{S\cup\{i\}},
\qquad
B_i e_S = [i\in S] e_{S\setminus\{i\}} .
$$
For $L\le O$, put $\partial L=\sum_i(A_iL+B_iL)\le E$. For an odd vertex set $P$, let $N(P)$ be its union of even neighbors.

**Compression lemma.** Among all $k$-dimensional $L\le O$, the minimum of $\dim\partial L$ equals $\min_{|P|=k}|N(P)|$. In particular, arbitrary linear combinations of moved vertices cannot beat the smallest coordinate shadow.

Order the bases by the common binary weight $w(S)=\sum_{i\in S}2^{i-1}$. Row-reduce $L$ with the largest weight first and take its $k$ pivot vertices $P$. If $e_S$ is the leading term of a basis vector and one of $A_i,B_i$ does not kill $e_S$, that operator sends it to the leading term of its image: nonzero terms change weight by the same signed $2^{i-1}$ and their output labels are distinct. Each neighbor of $P$ therefore occurs as a leading term in $\partial L$. Choosing one such image per distinct leading term gives independent vectors. This proves $\dim\partial L\ge |N(P)|$. Coordinate spans attain equality for their own shadows, proving the minimum formula. Keeping the two half-operators separate matters; an arbitrary linear combination of axes need not preserve the leading-term argument.

## The coarse anchor budget gives a numerical cap

Let $V\le O\oplus E$ be a stable detector submodule admitting an equivariant injection into the standard rank-$2n$-quotient block module modulo 2. In that coarse model all generator differences land in the span of its $2n$ trivial block coordinates, regardless of how many protected character directions are available. Project $V$ to $O$, obtaining $L$. The span of all differences applied to $V$ is $\partial L$ since differences kill the even part. Injectivity and equivariance thus force $\dim\partial L\le 2n$.

For three distinct odd vertices, two neighbor sets meet in exactly two vertices when the inputs have distance two, and otherwise they are disjoint. If not all three pairs have distance two, the union has at least $3n-4$ vertices. If all pairs have distance two, translate the first input to the empty set. The others are distinct two-sets meeting in one coordinate; the triple intersection of the neighbor sets is exactly the singleton vertex at that coordinate. The union then has $3n-5$ vertices. These bounds are exact for the indicated cases; for $n\ge3$ the latter is attained, for instance by odd inputs $\{1\},\{2\},\{3\}$.

Thus for $n\ge6$, three moved directions would force at least $3n-5>2n$ coarse action directions, which is impossible. The dimension of an equivariantly embedded detector submodule in this chart is at most
$$
\dim(V\cap E)+2\ \le\ 2^{n-1}+2 .
$$
For the same standard block coarse module, two moved directions must have a pivot pair at distance two whenever the available action-image budget is strictly below $2n$: a pair farther apart already has shadow $2n$. This is a necessary test only. It does not construct the two-direction injection or verify that the diagonal fixed-frame equations survive.

## Why the pivot shadow is the useful carrier

The [axis reconstruction note](riemann_dyadic_axis_kernel_puncturing_20261210.md) uses a full profile of named operator kernels because total rank forgets axis incidence. Here the retained data are instead the named leading odd vertices and their directed generator labels. The map to an unlabelled neighborhood is enough for a lower bound on the total space the differences spend; it loses which anchors each generator spends, which is exactly what the fixed-frame test still needs. A cheap next question is therefore the two-input, distance-two chart: its two shared sinks must have consistent coarse labels from both incoming operations. This is more constrained than simply allocating $2n-2$ arbitrary anchors.
