# Two integer lists for the rooted Moore chart, without a nesting or rotation assumption

**PROVED conditional on existence;** unlike the [fifteen-copy codec](README.md), this applies to every degree-57 diameter-two Moore graph, with no internal copy or order-13 hypothesis. It neither constructs the graph nor asserts that an arbitrary pair of lists lifts.

Choose a root and number its 57 heads. Every other vertex belongs to one head's branch of 56 leaves. There are no within-branch edges, and each pair of branches has a perfect matching. Let $X$ be the adjacency on the $n=3192$ leaves. Let $P$ be the projector averaging within each branch and $Y=XP=(J_{57}-I_{57})\otimes J_{56}/56$. Both are known before entering any contact lists. On the orthogonal complement of the branch means, the Moore equation gives $X^2+X=56I$: the all-ones term and the two-step contribution through heads vanish there. The dimension is $57\cdot55=3135$. The trace on this space is zero since $X$ and its branch-constant quotient both have zero trace. Thus the multiplicities are 1,672 for $7$ and **1,463** for $-8$.

The projector $E=(7(I-P)-X+Y)/15$ therefore has rank 1,463. Choose a set $S$ of 1,463 leaves whose columns in $E$ are independent, which is always possible for an actual graph. Store:

1. The sorted list of the 1,463 pivot IDs.
2. The single sorted contact list of undirected leaf edges with at least one endpoint in $S$, each encoded once as an unordered pair ID.

Every leaf has 56 contacts. The second list needs at most **66,322** entries, not $1,463\cdot56=81,928$: it stores internal pivot contacts only once. Indeed $\lambda_{\min}(X)=-8$, so for $s=1463$ the induced edge count is at least
$$
 \left\lceil\frac{56s^2/n-8(s-s^2/n)}2\right\rceil
 = 15,606.
$$
This is the Rayleigh bound applied to the centered indicator of $S$, and it holds for any choice of pivot set. These are integer-entry counts, not optimal bit-length claims.

The supplied contacts determine $X_{:,S}$, hence $E_{:,S}$, and
$$
 E=E_{:,S}(E_{S,S})^{-1}E_{S,:},\qquad X=7(I-P)+Y-15E.
$$
The principal block is invertible because $E$ is a positive semidefinite projector and the selected columns are independent. Reject data that fails invertibility, reciprocity, the degree and matching requirements, or the Moore equation after appending the heads and root. This is an exact inverse in rational arithmetic; the pivot addresses do not have to follow a symmetry.

For scale: with a root in Petersen, the same projector argument needs just one leaf contact row (rank one). In Hoffman–Singleton it needs 14 rows on the rooted chart. The five-pentagon orthogonal-array chart in the companion note needs **zero** middle contact rows but assumes a different known boundary. This distinction is what gives a nesting test: the right boundary can make an entire level determined, while an arbitrary root merely lowers the number of required lists.
