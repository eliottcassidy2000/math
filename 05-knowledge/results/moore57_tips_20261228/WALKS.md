# Exterior pentagons, missing triangles and restricted stars

**PROVED with FINITE-EXACT local profiles.** Given a girth-five-or-more 53-branch exterior, let $L$ be its leaf adjacency and $M$ the missing-pair graph. Assume $\lambda(x,y)\le57$ for all $M$-edges. Each condition below is necessary for the absence of a restricted five-tip star. Its failure forces such stars on at least 47 branches, by [the local criterion](../moore57_lines_20261228/STARS.md). No hidden lines or classes are needed to compute the tests.

For each point $x$ compute
$$
 e_x=\tfrac12(L^5)_{xx}-61296,\qquad
 \delta_x=\sum_{y\sim_M x}(57-\lambda(x,y)),\qquad
 q_x=36-2e_x-\delta_x/2.
$$
Here $e_x$ counts the excess over 61,296 of the number of exterior pentagons at $x$. Equivalently $e_x$ counts the excess over 300 of the number of $L$-edges induced by the 208 missing neighbors of $x$. This equality holds on every candidate exterior. The deficit $\delta_x$ is even by double counting edges in the $M$-neighborhood.

The allowed integer ranges are as follows.

| $e_x$ | $q_x$ | Exceptions omitted from the interval |
|---:|---:|---:|
| 0 | 0 through 24 | 23 |
| 1 | 0 through 20 | |
| 2 | 0 through 17 | |
| 3 | 0 through 15 | |
| 4 | 0 through 13 | |
| 5 | 0 through 12 | |
| 6 | 0 through 12 | 11 |
| 7 | 2 through 10 | |
| 8 | 4 through 9 | |
| 9 | 6 through 9 | |

In particular $18\le\delta_x\le72$ for every $x$. There must be an integer $h_6\ge0$ such that
$$
               \sum_x e_x=672,\qquad \sum_x q_x=2016-6h_6 .
$$
It counts hexagons in the recovered cubic graph. At least 2,296 points have $e_x=0$. At least $280+6h_6$ have $e_x=q_x=0$, hence deficit exactly 72. The edge bound alone only gives $\delta_x\ge0$. These conditions are an obstruction test, not an example failing or satisfying the original problem.

## A recurrence computable before recovering any lines

Put $R=R_0=4I+M$. Use the matrices
$$
 \begin{aligned}
 R_1&=4J-(L+I)R,\\
 R_2&=12J+53R-R^2-R_1,\\
 R_{j+1}&=12\cdot 2^{j-1} J-(L+I)R_j-2R_{j-1}\quad(j\ge2).
 \end{aligned}
$$
Necessarily **every entry at every step is nonnegative**. In fact, under both local conditions use the [uncolored completion](../moore57_lines_20261228/COLOR.md) with incidence $N$ and internal cubic graph $D$. Then $R_j=Np_j(D)N^t$ where $p_j$ counts nonbacktracking walks of length $j$ in a cubic graph. The initial polynomials are $1,d,d^2-3$ and the recurrence is $p_{j+1}=d p_j-2p_{j-1}$ from $j=2$ on. It follows by excluding the two possible last steps that create a reversal when appending to a shorter nonempty walk. At length two all three returns are excluded. The identities follow from $LN=J-N-ND$, $R=NN^t$, $N^tN=56I+J-I_4\otimes J_{56}-D-D^2$ and the row sums of $N,p_j(D)$.

On each $M$-edge, $R_1+R_2=57-\lambda$ entrywise. In particular $0\le(R_1)_{xy}=3-(LM)_{xy}\le57-\lambda(x,y)$. Thus $48\le (L^3)_{xy}\le51$ there, since on such an edge $L^2$ vanishes and $L^3+L^2+LR=56L+52J-J+I_{53}\otimes J_{56}$. In the last identity $L(I_{53}\otimes J_{56})=J-I_{53}\otimes J_{56}$ is used. Off the diagonal on a nonedge of $M$, the sum is $12-\mu$.

There is also a spectral consequence solely from the recurrence. Its row sums are 212 at $j=0$ and $212\cdot3\cdot2^{j-1}$ thereafter. On an $L$-contrast of eigenvalue $\theta$, the eigenvalues of $R_j$ are $(56-\theta^2-\theta)p_j(-1-\theta)$. If $|d|>3$ then $|p_j(d)|/2^j$ grows without bound. Indeed for $d>3$ the larger root of $z^2-dz+2=0$ exceeds two while the smaller one is below one, and $p_2(d)>p_1(d)>0$ forces a positive larger-root coefficient. Use parity for negative $d$. Nonnegative matrices have every eigenvalue bounded in absolute value by their maximum row sum. Hence even without assuming a completion, nonnegativity at all lengths confines the contrast spectrum to
$$
                 \{-8,7\}\cup[-4,2].
$$
This implies $R$ is positive semidefinite with nonzero eigenvalues at least 44. The [independent support test](SPECTRUM.md) explains what would still need to be imposed on its image.

## The first two variable diagonal counts

All of the following identities hold already on a candidate exterior. On contrasts substitute $d=-1-L$, $R=56I-d-d^2$ and $R_j=R p_j(d)$. On branch constants of sum zero the $R_j$ vanish. Restoring the overall constant by the row sums gives
$$
\begin{aligned}
 RLR&=-R^2-51R_1+R_2+R_3+3R+812J,\\
 R^3&=2818R-102R_1-104R_2+2R_3+R_4+3072J.
\end{aligned}
$$
The diagonal of $R^2$ is 224 and those of $R_1,R_2$ vanish. The diagonal of $RLR$ equals that of $MLM$ since $M,L$ have disjoint supports. Alternatively direct expansion of $R=56I+J-I_{53}\otimes J_{56}-L^2-L$ gives
$$
 RLR=L^5+2L^4-111L^3-112L^2+3136L+56(I_{53}\otimes J_{56})-126936J.
$$
The diagonal of $L^4$ is $52(2\cdot52-1)=5356$ by girth. Also $(R^3)_{xx}=2560+\sum_{y\sim_M x}\lambda(x,y)$. Comparing gives
$$
 2e_x=(MLM)_{xx}-600=(R_3)_{xx},\qquad
 2q_x=(R_4)_{xx}.
$$

## Global and pointwise restrictions from the cubic side

In a completion the four lines through $x$ give one marked vertex of each class of $D$. Two marks are at distance at least three in $D$. This cubic cover of $K_4$ has girth at least six, since any vertices at distance one or two have different classes, excluding pentagons as well as triangles and squares. Thus $e_x,q_x$ count unoriented three- and four-step paths between these marks.

A nonbacktracking three-step path in $D$ with different endpoint classes uses all four classes. There are six such paths per starting vertex. Their ends are at distance three and share exactly one external point by the Gram identity. Thus $2\sum e_x=224\cdot6$. Among the 24 nonbacktracking four-step paths at each vertex, six return to the starting class. This count follows by choosing the second and third classes in three and two ways and using the fourth distinct class as the penultimate one. Of the remaining 18 paths, the only ones whose ends fail to share an external point are those with ends at distance two. These close uniquely to hexagons, each accounting for twelve directed four-step paths. This proves the two global formulas.

Here is the finite local calculation. Name the marks $b_i$ and the neighbor of $b_i$ in class $j$ by $a_{ij}$. The twelve neighbors are distinct. Two of them may be joined only when their four indices are distinct, by girth, the matching property and separation of the marks. This permits three disjoint copies of $K_{2,2}$ on the twelve neighbors, one per pairing of four indices. A full square is forbidden, so at most nine of these edges occur. Their number is $e_x$. Up to a simultaneous renaming of the four classes there are 177 choices.

Each free incidence at $a_{ij}$ toward a class $k$ outside $\{i,j\}$ must meet a new vertex of class $k$. For each $k$ separately partition these incidences according to that new vertex. In every block the first indices must be distinct to avoid a square through a mark, and the second indices must be distinct by the matching property. Two neighbors joined already cannot share a block, and two with a common neighbor already cannot share a block. No pair may occur together in two blocks. These tests exclude all triangles and squares involving the new vertices because the latter have no edges among themselves in the partial graph. They include every possible radius-two configuration around the marks, ignoring edges not incident to marks or their immediate neighbors.

Every four-step path between marks has its middle vertex either among the twelve neighbors or in a new block. A neighbor with two edges among the twelve contributes one. A block of size $k$ contributes $\binom{k}{2}$. This gives the table by [the enumeration](check_spectrum.py).

In fact each listed pair can be realized in a cubic cover with 56 vertices per class and four separated marks. To extend a surviving partial graph, pad the classes and complete one pair of classes at a time with a matching on the unused vertices of each side. No class has more than ten vertices in the starting partial graph, since it contains a mark, three neighbors and at most six blocks. Thus the two unused sides have equal size at least 46. A vertex has at most four forbidden partners due to existing paths of length two or three, by the two possible intermediate classes or two possible orders of the other classes. All other choices are allowed. The allowed bipartite graph has minimum degree greater than half the side size, so Hall's condition holds by splitting subsets at half size. A triangle or quadrilateral uses distinct classes throughout and cannot contain two newly installed edges of the same class pair. Hence these steps preserve girth at least six, and paths of length at most four between the marks are fixed already. This local attainability makes no claim about a common exterior or the other 2,967 rows.

Run `python3 -B check_spectrum.py | diff -u check_spectrum.out -` for the [exact profiles and scalar checks](check_spectrum.out).
