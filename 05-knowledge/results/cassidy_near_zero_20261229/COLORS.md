# How many Cassidy readings distinguish the possible rows?

**PROVED with FINITE-EXACT arithmetic.** There is a choice of one placement of the ball labels detecting every degree-five change from one fixed completion. Four placements can be chosen even before the completion is specified, detecting **any** changed row in the fixed incidence problem. These are existence statements for measurements. There is no premise that the graph itself privileges such an assignment.

## Data and scope

A placement assigns the 2,968 nonzero points of the three-dimensional integer ball $|z|^2\le80$ bijectively to the exterior vertices. If $n_y$ is the resulting squared norm, one observation of a set $A$ of neighbors is the exact real number
$$
     \sum_{y\in A}\cos(n_y\theta),\qquad
     \theta=\frac{2\pi r}{80C}=\arccos r,\qquad
     r=\frac{49846957}{50000000}.
$$
As in [the original decoder](../cassidy_concentration_20261229/MOORE.md#from-neighbor-sums-to-at-least-102-differences), the denominator of $2r$ in lowest terms exceeds 52. The monic integer polynomials for $2\cos(j\theta)$ in $2r$ and the rational root test imply equality of readings if and only if the entire norm histograms agree. This use of the calibrated angle is exact. No floating-point accuracy guarantee follows.

For an experiment with several placements, choose independent uniform permutations of the lattice points and use the same placements on the alternatives being compared. The following are upper bounds on the probability of **any** failure over the indicated universe. All labels, including the order on the 53 branches and 56 positions, are fixed before sampling.

| Placements | Universe to distinguish | Failure probability below |
|---:|---|---:|
| 1 | Every degree-five change from one fixed completion in one chart | 0.564 |
| 3 | Every change from one fixed completion in all charts at all roots | 0.0363 |
| 4 | All pairs of candidate rows for the same site in one fixed incidence chart | $2.1\cdot10^{-8}$ |
| 4 | The preceding comparison simultaneously on any fixed list of 395,010 charts | 0.0083 |
| 7 | Any two 52-neighbor transversals omitting the same branch | $1.21\cdot10^{-7}$ |
| 8 | Any two 52-subsets of 2,968 sites | 0.093 |

For multiple charts, transport one template per placement to each chart by any bijections chosen in advance. One needs only the marginal distribution on each chart. The same vertex can have different assigned labels in different charts. The three-placement guarantee compares a reference completion to all alternatives sharing that chart's fixed data. The four-placement guarantee permits neither side to be known. These guarantees distinguish rows from their alternatives in the same chart, without comparing rows belonging to different charts.

## Exact collision probability

For disjoint sets of size $d$ let $P_d$ be the probability of matching histograms. With $s_j$ the size of shell $j$, $n=2968$ and $(n)_k$ the falling factorial,
$$
  P_d=\frac{(d!)^2}{(n)_{2d}}
    [z^d]\prod_j\sum_{a\ge0}\binom{s_j}{2a}\binom{2a}{a}z^a .
$$
For every shell choose $2a$ points and split them equally, then order the two lists. This also applies to two rows after removing their common entries, regardless of the common set. Each comparison has collision probability $P_d^s$ for $s$ placements. We will count possible pairs of differences, so common entries never need to be chosen.

## Why one placement can detect every five-by-five square

Fix a completion and one row $x$. Every candidate gained neighbor $z$ is a nonneighbor of $x$ sharing no coordinate with it. The five coordinates are the retained branch and the four incident erased lines, as in [the opposite-end obstruction](LATIN.md). There are at most
$$
                 2968-1-52-(55+4\cdot52)=2652
$$
choices. The subtracted coordinate sets are disjoint by girth five. Within a row, each coordinate value occurs at most once. The coordinate sets of an entire row are fixed by the branch matchings and $LN=J-N(I+D_0)$ with $D_0$ the erased adjacency. Hence a gained $z$ forces five specific old neighbors to be removed, one per coordinate. If any target is missing, $z$ is impossible. They are distinct because two sites can agree in at most one coordinate.

At $d=5$ these five are the entire removed set. Index its members by $1,\ldots,5$. Each gained site is a permutation giving, for each coordinate, the index of the old neighbor it meets there. The five permutations are mutually disjoint as words. If a second set used the same gained $z$, a new word outside the first set would avoid $z$ in every position. It must agree somewhere with one of the other four words at each of five positions. It can agree with each word at most once. This contradiction shows that **a single gained site forces the whole exchange**. Thus at most $\lfloor2652/5\rfloor=530$ candidate exchanges occur at a row. The union bound $2968\cdot530 P_5<0.564$ proves the first assertion.

For $d>5$ the removed set can be chosen in $\binom{52}d$ ways. Matching the branch and the first erased coordinate of the gained sites to this set gives a derangement on $d$ letters, since a branch and a line determine their intersection uniquely. Alternatively prescribe one gained $z$, choose the other $d-5$ lost neighbors and permute the remaining $d-1$ first-coordinate assignments. Dividing by $d$ for the choices of distinguished $z$, we obtain the upper bound
$$
 U_d=\min\left(\binom{52}d\,!d,\quad
      \left\lfloor2652\binom{47}{d-5}(d-1)!/d\right\rfloor\right)
$$
where $!d$ counts derangements. Put $U_5=530$. The bound for three placements is
$3250\binom{57}4 n\sum_{d=5}^{52}U_d P_d^3$.
This allows a different candidate alternative at every comparison.

## Four placements when neither completion is given

The two differences have the same $d$ branches. Choose those in $\binom{53}d$ ways. Each list has distinct values in every coordinate and covers the same values as the other list. Both are subsets of a candidate neighborhood, so $d\ge5$ by the five-coordinate argument. The conditions used next do not need the identity of the observing row.

Write $p_i=\binom i4/\binom{d-1}4$. For the specified branches the number of ordered pairs of disjoint lists is at most
$$
                        \prod_{i=0}^{d-1}
       (57-d+(d-1)p_i)\,(1+(d-2)p_i).                               \tag{1}
$$
For the first list take the uniform distribution over all lists of that type with no coordinate repetitions. Reveal one vertex per branch in independent random branch order. The logarithm of the number of lists is the entropy. For any fixed order it is at most the sum of expected logarithms of the available choices. Indeed factor the probability of each list into successive conditional probabilities, take negative logarithms and expectations, and use that entropy on $m$ outcomes is at most $\log m$ by concavity of the logarithm.

Condition for counting purposes on the full first list and on the current branch with $i$ other branches still unrevealed. Of its 55 wrong choices, let a choice share $k$ of its four erased labels with the other selected vertices. These labels come from $k$ distinct branches by pair uniqueness. Its probability of surviving previously revealed labels is $\binom i k/\binom{d-1}k$. This is at most
$$
                         1-\frac{k}{4}(1-p_i).
$$
To see this take four specified other branches including the $k$, then choose a uniform $k$-subset of the four. If at least one of the four has been revealed there is at least $k/4$ probability to select a revealed branch. By symmetry this gives the desired inequality. Summing $k$ over the 55 wrong choices gives exactly $4(d-1)$ since every label in every other selected branch occurs once on the current branch. Including the true vertex, the expected number of available choices is at most $57-d+(d-1)p_i$. Average over full lists and branch choices, and move the logarithm outside by Jensen. This proves the first product bound.

With any first list fixed, the second list has prescribed sets of erased labels. On each branch there are at most $d-1$ possible entries by the first erased coordinate and exclusion of the old site. In a full second list each of at most $d-2$ wrong choices now meets four different other selected sites. Thus its probability of remaining available in the same argument is $p_i$. This proves the second product bound and (1). Empty families need no entropy estimate.

Multiply (1) by $\binom{53}d P_d^4/2$ and sum over $d=5,\ldots,52$, dividing by two for reversal. This proves the fixed-incidence estimate. The union bound over the stated list of charts follows directly.

## Templates independent of the incidence

For the seven-placement test the differences lie in the same $d$ branches. In each choose two distinct sites. For the eight-placement test simply choose two disjoint $d$-subsets. The respective union bounds are
$$
 \frac12\sum_{d=1}^{52}\binom{53}d(56\cdot55)^d P_d^7,\qquad
 \frac12\sum_{d=1}^{52}\binom nd\binom{n-d}d P_d^8.
$$
These hold without a completion. A separating template can in principle be found by exposing its assignments in order, each time choosing a value that does not increase the conditional expected number of failed comparisons. This uses only finite counting, with no efficiency claim.

**FINITE-EXACT.** The [checker](colors.py) enumerates the three-dimensional lattice ball, computes the coefficients through $d=52$ and compares all bounds as rationals. Run `python3 -B colors.py | diff -u colors.out -` for the [output](colors.out). No random sample is used to certify existence.
