# A failed Moore-84 reciprocal cover must carry at least 76 short cycles

**Proved for the conditional boundary chart.** Start with the [84-edge trade boundary and reciprocal exact covers](https://github.com/eliottcassidy2000/math/commit/551ab33f1029cfb023f533997bd85062cd301e4f), without requiring exterior girth. By the [spectral residual identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797068164956349) the residual R satisfies tr(R²)=12C_3+8C_4 for the exterior triangle and square counts. The constraint here is that a nonzero residual cannot be small:

    R≠0 implies at least 38 nonzero rows and tr(R²)≥912.

In particular **3C_3+2C_4≤227 certifies the cover**, and any failed cover has at least 76 short cycles. If its residual has rank two the lower bound rises to 1152. Neither a reciprocal cover nor a Moore-57 graph is constructed.

## Why shared boundary contacts never carry a residual

Write L for the binary block-by-boundary incidence, each exterior block of size 12, and D for the exterior adjacency. Hard retained identities are

    L^T L = 56I+J−T²−T,
    D L = J−L(I+T),
    R L=0,   R=R^T,   diag R=0,

with T the boundary adjacency. The first identity makes the contact hypergraph linear: any two exterior blocks meet in at most one boundary point. If exterior vertices i,j share a contact x, they cannot be adjacent, since at (i,x) the mixed equation gives the nonnegative left read (DL)_(i,x)≤0. They also cannot have a common exterior neighbor w: (DL)_(w,x) would be at least two, although its right side is at most one. Thus off diagonal, whenever blocks i,j share a boundary point, (LL^T)_(i,j)=1 and D_(i,j)=(D²)_(i,j)=0. The residual entry R_(i,j) is zero.

The argument below works more generally for an integer symmetric hollow R annihilating the incidence L of a linear uniform block system of block size ell>1, provided any shared-contact pair has zero R entry.

## Every nonzero row forces degree in two disjoint graphs

Let S be the active exterior vertices, those with a nonzero row. On S let H join two blocks if they share a boundary point, and let G join two vertices when their R entry is nonzero. The two graphs are edge-disjoint.

Take an active row i with R_(i,j)≠0. At each of the ell contacts of block j, the equation R L=0 demands a block k of opposite sign in row i covering that contact. The ell choices k are distinct, since each block shares at most one point with j. In particular every active row has both signs, at least ell of each, and d_G(i)≥2ell. Also every active block j appears as a nonzero entry of another row by symmetry, so the same argument gives d_H(j)≥ell. Thus |S|≥3ell+1.

If |S|=3ell+1, all those bounds are equalities. In a row i its ell positive and ell negative blocks must be completely interjoined across signs in H: each sign has just ell distinct options for the ell contacts of the other block. This gives a K_(ell,ell), which is a whole component since d_H=ell. Every active vertex belongs to such a component (use a row where it has nonzero entry). The active size would therefore be divisible by 2ell, impossible for 3ell+1 when ell>1. Hence |S|≥3ell+2. Because every nonzero integer entry has square at least one,

    tr(R²) = sum_i,j R_(i,j)² ≥ 2ell(3ell+2).

Taking ell=12 gives the numerical assertions.

There is a concrete edge case for local search: if a row has exactly twelve positive and twelve negative entries, their blocks are disjoint **within** each sign and partition the same 144 boundary contacts. Indeed each positive block must meet each negative one, once. For a fixed negative block its twelve points must be covered by twelve distinct positives, so the intersection points are distinct on that block. A boundary point shared by two positive blocks would then, by R L=0, lie on a negative block and contradict distinctness there. Symmetry gives disjointness of the negatives as well. The two partitions therefore have a full 12×12 one-per-cell intersection table. In this case the row also has unit entries in the Moore residual: negative entries are always −1 (every common-neighbor count is nonnegative), and R kills the constants, so its twelve positive integers must all be 1.

## Rank two has a stronger gap

A symmetric trace-zero rank-two R is lambda(uu^T−vv^T). A zero diagonal gives v_i=±u_i for every active index. The two nonempty sign classes give a bipartition of S, and R has a nonzero entry for every cross pair and none inside either class. A row from one class is nonzero on every vertex of the other class, so each class has size at least 2ell by the previous sign bound. This gives at least 2(2ell)^2 nonzero entries and the stated 1152 at ell=12. Higher-rank residuals remain possible; the result is a rejection threshold, not a classification.
