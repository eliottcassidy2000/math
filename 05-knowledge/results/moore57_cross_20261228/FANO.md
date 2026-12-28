# Three rounds of seven quartets recover every matching

**PROVED.** Fix three named branches $A,B,C$. Identify the slots of $A,C$ with those of $B$ by the direct matchings. Keep all other branch and slot names fixed. From any other 28 branches make the schedule below. For each scheduled chart use 55 signed comparisons modulo 71 with the **same** center branch $B$, comparing the two short-arm placements $A,C$ of $E_7$.

**Every labeled degree-57 completion is determined by these $21\cdot55=1155$ vector comparisons.** Each vector is read at the exterior points outside $A,C$. A deterministic polynomial-time test returns the 1,596 matching tables or a rejection. In particular a consistent set of these readings determines the ordered data and the walk counts of **all 395,010 four-branch charts**. This improves [the 28-chart construction](QUARTETS.md). The input vectors have many entries. This is a count of comparisons, not a bit bound or an assertion that compatible readings exist.

The set $\{0,1,2,4\}$ has two separate roles. In [the exceptional quotient case](../moore57_tips_20261228/SHIFTS.md) it is *forced* by an extra assumption about constant shifts. Here we *choose* it for the schedule. We do not assume any additive structure on the slots.

## The schedule and the signed field readings

Let $T=\{0,1,2,4\}\subset\mathbb F_7$. This is the complement of the difference set $\{3,5,6\}$, so any two distinct translates of $T$ intersect twice. Label the selected branches by $(i,t)\in\mathbb F_7\times T$. In round $r=0,1,2$, erase the seven separate quartets
$$
                Q_{r,j}=\{(i,t):i+rt=j\}\qquad(j\in\mathbb F_7).
$$
A branch occurs in three charts, once per round. Two branches occur together at most once. Between any two rounds the incidence of chart intersections is given by $j'-j\in(r'-r)T$. Thus up to relabeling it is the same Fano complement each time. Its $7$ by $7$ matrix $K$ has $KK^t=2I+2J$, nonsingular even modulo 71.

At an exterior row $y$ outside $A,C$, let $d_Q(y,t)=M_Q(y,A_t)-M_Q(y,C_t)$ for slot indices $0\le t<56$, where $M_Q$ is the missing-pair graph of this chart. The [paired exchange identity](../moore57_tips_20261228/PROBE.md) gives $d_Q(y,t)-d_Q(y,0)$ using one comparison per $1\le t<56$. It uses
$$
           (54L_Q+62I-14I)(54L_Q+62I-56I)=-5(4I+M_Q)
$$
on branch contrasts over $\mathbb F_{71}$. Here $L_Q$ is the retained adjacency. Recover the omitted baseline by zero coordinate sum since 56 is a unit. All entries must lift to $0,1,-1$.

For selected branch $d$ different from the branch of $y$, define $F_d(y)$ and $G_d(y)$ as the two destinations in $A,C$ via $d$. The [signed-data formula](QUARTETS.md#signed-data) is
$$
          d_Q(y,\cdot)=\sum_{d\in Q}(e_{F_d(y)}-e_{G_d(y)}).
$$
Each list separately has distinct entries, and $F_d(y)\ne G_d(y)$ by the unique route through $B$ between equal labels.

## Decoding even when three charts are missing

For a fixed row omit all charts deleting its branch. This removes either nothing or one chart per round. Drop that branch's column if selected. Each surviving incidence column $c_d$ has size two or three. Include an extra zero column $c_*$ for absence. Down the remaining charts the observation at one slot is either zero or a difference $c_d-c_f$ where the two names specify which destinations use that slot.

All ordered differences for distinct columns are nonzero and distinct. A disjoint positive and negative pair of supports is immediately specified by the signs if no alternative is possible. More generally a collision would be an equality of two sums of two columns. After canceling common terms the sides use disjoint names. Repeated columns on a side cannot occur since the entries are binary and the columns distinct. Every nonzero column must be covered by its two opponents, each of which meets it at most once. Thus all four columns must have size two, with no absent column. Their supports form a quadrilateral in the graph of shortened columns.

Such a quadrilateral cannot occur. Shortened columns are edges between two of the three rounds, coming from branches incident with the omitted chart of the third round. Between each pair of rounds these edges form a matching by the at-most-one common chart rule. A four-cycle on three parts repeats a part at opposite vertices, violating that matching rule. This proves unique decoding. The argument uses just the three parallel partitions with pairwise intersections of size at most one, so the Fano choice is a concrete realization and generalizes.

## Recovering the direct tables from two-step data

For **any two or more selected branches** this step is independent of the schedule. All $F_d,G_d$ are now known at every eligible row, including the rows in $B$. Let $\alpha_d:d\to A$ be its unknown direct labeling and let $\sigma_d:A\to C$ be the transport via $d$. Then
$$
                   \sigma_d=(G_d|_B)(F_d|_B)^{-1}.
$$
For any two selected branches $d,e$, use the provisional slot labels $\alpha_d,\alpha_e$ on those branches. In those labels the two-step transport $d\to Y\to e$ is
$$
 \begin{cases}
     (F_e|_Y)(F_d|_Y)^{-1}, &Y\notin\{A,C,d,e\},\\
     I,&Y=A,\\
     \sigma_e^{-1}\sigma_d,&Y=C .
 \end{cases}
$$
This follows by reversing the route from $Y$ to $d$ and composing. All 55 transports are known **without finding either direct labeling**. In each column their distinct destinations leave a single unused value, the direct matching $P_{de}$ in these provisional labels. Return to the given slot names by
$$
                  \alpha_d=P_{de}^{-1}(F_e|_d).
$$
Every table incident to $d$ follows. The map $Y\to d$ is $\alpha_d^{-1}F_d|_Y$ for $Y\ne A,C,d$, and the maps out of $d$ to $A,C$ are $\alpha_d,\sigma_d\alpha_d$. This directly resolves the possible inverse ambiguity in matching labels.

## From 28 full stars to every chart

Apply the [28-star uniqueness result](../moore_branch_star_uniqueness_20261129/README.md) and its [short-path implementation](../moore57_local_20261227/REQUESTS.md). Here is the direct counting reason for the last step. If two slots $x,z$ in different unselected branches are nonadjacent, consider the 28 known neighbors of $z$ in selected branches. Each has a direct or two-step route from $x$. If one such route is known, appending its edge to $z$ rules out $xz$ by the girth test. If all are unknown, their midpoints are neighbors of $x$ in unselected branches other than those of $x,z$. The branch of $z$ cannot furnish a midpoint since its slot and $z$ would have the same partner in a selected branch. Each midpoint serves at most once by absence of squares through $z$. This requires 28 midpoints in just 27 branches, impossible.

Check all resulting permutations, all short routes and the original readings. Any failure rules out these input data. Success gives an actual graph and hence every other comparison by direct evaluation. If other data are supplied one must compare them with the regenerated data, not simply accept them from the selected charts.

There is an adaptive variant. Choose a sufficiently informative set of 15 stars as in [the earlier propagation theorem](../moore57_exact_20261227/STARS.md), extend it to 16 branches and choose $A,B,C$ outside. Use three partitions of a $4$ by $4$ array by row, column and sum modulo four. This takes **12 quartets**. The same signed decoder applies, then the 15-star procedure with a successful choice. The choices can depend on the graph, unlike the fixed 21-chart theorem.

## Reproduction

[The decoder](fano.py) takes the actual signed comparisons in the above gauge. [The checks](check_fano.py) enumerate all signed differences in every possible omission on the 21- and 12-chart schedules, test the last phase on every fully labeled root chart of the Hoffman–Singleton control with every three-branch selection in a fixed anchor gauge, and test rejection of inconsistent inputs. The 56-slot control tests the signed stage separately. No 57-branch positive example is available.

Run `python3 -B check_fano.py | diff -u check_fano.out -` in this directory.
