# One surplus Moore mode allows at most two sheet completions

Sharpening [Euler's basis decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797068821633389) and the [minimum-nullity projector](https://github.com/eliottcassidy2000/math/commit/af14065b018a06f19e5aa6d72967ec8ba1b21411): if \(k\) sheets of the degree-57 Moore grid remain and \(\dim\ker(A_R+8I)=k\), there are **at most two unordered completions**. If there are two, they agree on \(k-2\) sheets and exchange a literal four-cell rectangle. The same ambiguity theorem holds for equal-cell partitions in any vector space containing their indicators; the cycle and size statements below use the Moore grid.

## Why any two completions differ on at most \(2r\) sheets

Let \(W=\langle\mathbf1\rangle+\ker(A_R+8I)\) have dimension \(k+r\). For two full partitions \(\mathcal P,\mathcal Q\) into \(k\) equal-size cells, put an edge between a cell of \(\mathcal P\) and a cell of \(\mathcal Q\) iff their intersection is nonempty. If there are \(c\) connected components of this bipartite intersection graph, the spaces spanned by the two indicator banks intersect in dimension \(c\): functions constant on both partitions are exactly the functions constant on the component unions. Hence \(2k-c\le k+r\).

Each component has the same number \(s\) of cells on either side, by equality of cell sizes. Its cost is \(s-1\); the sum of the costs is \(k-c\le r\). Therefore the two partitions differ on at most \(2r\) cells on each side, and if \(t\) components move then each choice of either partition on each component gives one of \(2^t\) distinct legal completions. The hybrid cells retain their old indicators and sizes, so in the Moore case they are automatically valid sheets.

## One extra mode: two or fewer

At \(r=1\), two distinct completions have precisely one changed component, with two cells on each side. Its intersection matrix has equal positive row and column sums. If an entry were zero, its opposite would also vanish, and the component would disconnect. Thus all four entries are positive. The span of the two indicator banks has dimension \(k+1\), so equals \(W\). Every shared sheet is therefore constant under all functions in \(W\). A third partition with the prescribed size must preserve each shared sheet.

On the four nonempty intersections of the changed component, every function in \(W\) is constant on each intersection, and its four values satisfy
\[
f_{11}+f_{22}=f_{12}+f_{21}.
\]
For a binary-valued function this permits only the zero table, the one table, the two row indicators, and the two column indicators. Exactly the rows or exactly the columns give the required two-cell partition. This proves the ambiguity limit without needing to know which spectral basis was used.

## What physically changes in the grid

Restrict to the two changed sheets: their union induces a 10-regular graph. Write \(X_{ij}=P_i\cap Q_j\). At a site in \(X_{ij}\), either it has one neighbor in its own atom, no neighbors in the two one-coordinate-flipped atoms, and nine in the opposite atom; or it has zero in its own atom, one in each one-coordinate-flipped atom, and eight in the opposite atom. This follows from induced degree one in each sheet for each of the two partitions.

The second kind of site has degree two in the symmetric difference of the two within-sheet perfect matchings. Those edges change a single atom coordinate, alternating the two coordinates. Every component is therefore an alternating cycle of length divisible by four. The Moore girth excludes length four: every nonzero trade component has length at least eight. Moreover all four atoms contain at least 57 sites: between opposite atoms the minimum bipartite degree is eight, and the eight neighbors of a vertex have disjoint sets of at least seven other neighbors in its original atom by the prohibition of 4-cycles. Opposite atoms have equal sizes, so every atom size lies in \([57,391]\). A changed partition need not change its within-sheet matching, in which case the symmetric difference is empty.

These statements take the putative Moore graph and the residual \(-8\) eigenspace as inputs. They do not prove existence of either a degree-57 graph or a seven-sheet partition.
