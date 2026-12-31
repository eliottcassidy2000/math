# Detecting both ends of the 46 repairs

**PROVED conditional on a reference Moore graph, with FINITE-EXACT probabilities.** Fix a labeled degree-57 Moore graph and all $3250\binom{57}4=1,283,782,500$ charts, with arbitrary bijections of the 2,968 exterior sites to one common template fixed before placing the points. Use the same fixed data as in [the repair inequalities](FORTYSIX.md).

One placement of the nonzero integer points of the ball $|z|^2\le80$ works in every chart for every distinct alternative completion losing **at most six contacts per site**. It guarantees the following.

* At least **2,667 of the 2,968 readings change**. The previous simultaneous lower bound was [2,364](../cassidy_six_20261229/READINGS.md).
* At a site losing five contacts, at most **four** of its 47 common neighbors keep their readings. At a site losing six, at most **five moved** common neighbors keep theirs.
* For each forced [matching of 46](../cassidy_six_20261229/SIX.md#setup-and-a-forced-matching) arising from a changed edge between sites losing five and six, **at least 37 of the matched pairs change readings at both ends**, in either direction of change.

This same placement also permits the earlier two-test reconstruction for arbitrary degrees of change and detects all individual changes of sizes five through eight in one chart designated in advance. It can depend on the reference graph. These are exact real readings. The proof gives no noise tolerance or construction of the graph.

## Reading a common star from the reference

Write $C_*$ for Cassidy's constant, $r=49846957/50000000$, and $\theta=2\pi r/(80C_*)=\arccos r$. The reading at $x$ is the sum of $\cos(|z|^2\theta)$ over the positions at its exterior neighbors. By the [rational root argument](../cassidy_concentration_20261229/RECOVERY.md) a moved site is missed precisely when the lists of lost and gained sites have identical squared-radius histograms. We count joint misses, allowing **arbitrary overlaps** between supports.

Use $L=C+B$ for the reference, $L'=C+R$ for the alternative and $d_v=|B(v)|$. At a center $v$ of degree of change $c=5$ or $6$, guess the reference-to-alternative change at $v$. By [the gain packing](../cassidy_six_20261229/PACKING.md) there are at most $N_5=530$ or $N_6=1768$ possibilities. This specifies the star $C(v)$ with $52-c$ leaves.

Run [the repair argument](FORTYSIX.md#which-endpoint-repairs-each-loss) **backwards**. For each $p\in R(v)$ and $z\in C(v)$ the new path $p,v,z$ needs an old repair. Call the incidence good if the old repair is the edge $zp$ or a path $z,t,p$ with $zt$ lost and $tp$ common. Otherwise call it a fault. The first edge out of $p$ in a faulty repair must be lost. In particular the number of faults for a fixed $p$ is at most $c_{pv}$ of the reversed comparison, hence at most one. At $c=5$ there are none since $d_p=6$ and $o_{pv}=1$ in that comparison.

Each good incidence prescribes a **known loss at $z$**. Take $p$ if adjacent to $z$ in $L$, otherwise the unique old common neighbor of $z,p$. This uses just the reference and the guess at $v$. For fixed $z$ these losses are distinct by the triangle and quadrilateral argument of the repair inequality. Moreover none can be a gain of another leaf $z'\in C(v)$. Indeed a prescribed loss is either $p$ or a common neighbor of $p$ in the sense of an unchanged edge to $p$. In the new graph it is already at distance one or two from $v$ through $p$, precluding another route through $z'$.

Write $f_v$ for the total faults. In the notation of [the global inequalities](FORTYSIX.md#two-global-inequalities),
$$
                         \sum_{v\in Y} f_v\le6y-D.                \tag{1}
$$
Indeed the sum of all reversed capacities is at most $6y-D$. Every untouched leaf consumes one fault for every $p$, so a center with such a leaf lies in $Y$, has exactly one such leaf and has no faults left on the moved leaves.

## How many choices remain at one leaf?

Given $g$ distinct prescribed losses, use the bounds below for the number $N(d,g)$ of local exchanges. Set the count to zero for $g>d$.

| $d$ | $g=0$ | $g=1$ | $2\le g\le d$ |
|---|---:|---:|---:|
| 5 | 530 | 52 | 4 |
| 6 | 1768 | 210 | 20 |

Each gain meeting a prescribed loss shares one of five coordinates with it. There are at most $55+4\cdot52=263$ possibilities by the [branch and erased fiber sizes](../cassidy_near_zero_20261229/COLORS.md#why-one-placement-can-detect-every-five-by-five-square). Each gain occurs in at most one size-five exchange or four size-six exchanges, and each loss needs five gains. This gives the middle column after rounding down. Given two losses there are at most $5\cdot4=20$ ways to meet both, since a pair of different coordinate values determines at most one site. The gains meeting both number five at $d=5$ and four at $d=6$, giving the final column.

## Collision probabilities when sites repeat

Fix $k$ leaves and their changes. The lost sets are pairwise disjoint, since two leaves already share $v$ in the reference. The gained sets are pairwise disjoint for the same reason in the alternative. A site used twice must therefore be a gain and an unprescribed loss. Write $d_i$ and $g_i$ for the change size and good count at the selected leaves. With $D_0=\sum_i d_i$ and $s$ sites used twice,
$$
                  s\le\sum_i(d_i-g_i).
$$
We reject choices failing these necessary conditions before estimating probabilities.

Let $n=2968$, $\pi_j$ be shell proportions and $\lambda=\sum_j\pi_j^2=5707/275282$. First assign lattice points independently with replacement at distinct positions. For the histograms to match there must be a bijection pairing losses to gains by equal shell at each leaf. Fix these bijections and draw their equality edges on the distinct positions. Every component has at least two vertices because a row never loses and gains the same site. For a component with $a$ vertices the coincidence probability is $\sum_j\pi_j^a\le\lambda^{a/2}$. There are $2D_0-s$ vertices altogether, even if some edges repeat. Summing over bijections costs $\prod_i d_i!$.

Conditioning on distinct lattice points gives the law for a uniform placement and costs at most $n^{12k}/(n)_{12k}$, with falling factorial notation. Thus after summing over choices at the leaves we may use a factor per leaf of
$$
             A(g)=\sum_{d\in\{5,6\},\ d\ge g}
                    N(d,g)d!\lambda^d(6.946)^{d-g},
$$
since $6.946>\lambda^{-1/2}$. This is where the 46-contact structure helps. Without prescribed losses the possible repeated sites would use up most of the saving.

## Simultaneous exclusions

For $k$ missed moved leaves with altogether at most $b$ faults, put $T_0(0)=1$, $T_0(j)=0$ for $j>0$, and
$$
 T_i(j)=\sum_{l=0}^j\binom jl A(c-l)T_{i-1}(j-l).
$$
The $j$ columns contributing faults are labeled by different $p\in R(v)$. Choose the $l$ whose fault occurs at the next leaf. A union bound over all charts, centers, guesses and subsets of leaves is
$$
  3250\binom{57}4 n N_c \binom{52-c}k
       \frac{n^{12k}}{(n)_{12k}}\sum_{j=0}^b\binom cj T_k(j).
$$

| Center $c$ | Missed moved leaves $k$ | At most $b$ faults on those leaves | Failure upper bound |
|---|---:|---:|---:|
| 5 | 5 | 0 | 0.000506 |
| 6 | 4 | 0 | 0.002752 |
| 6 | 5 | 3 | 0.046973 |
| 6 | 6 | 6 | 0.004794 |

Even adding the [designated chart and reconstruction bounds](../cassidy_six_20261229/marks.out), the total is below 0.975. Hence one placement avoids every event. The [checker](overlap.py) uses rational arithmetic. Run `python3 -B overlap.py | diff -u overlap.out -` for the [output](overlap.out).

The matched pairs consist entirely of moved leaves since the repair edges are themselves changes. At least $46-4-5=37$ pairs are consequently visible at both ends. This applies to additions as well as losses because all the common stars have been treated from the fixed reference.

## Summing the missed readings

Write $m_v$ for the number of missed moved leaves at center $v$. For $v\in X$ we have $m_v\le4$. At $v\in Y$ the table gives
$$
                    3m_v+8u_v\le11+f_v.
$$
Indeed four misses require one fault and five require four. When $u_v=1$ all six faults occur at the untouched leaf, leaving at most three misses among moved leaves.

Let $M$ count all missed moved rows and $b$ count moved sites adjacent to untouched ones. All $b$ are in $Y$ with a single untouched neighbor. Every missed moved row is counted at least 46 times among all common stars before removing untouched centers, which costs at most $b$ incidences. Thus by (1)
$$
             3(46M-b)+8b\le12x+11y+6y-D.
$$
The [degree-six bound](FORTYSIX.md#two-global-inequalities) gives $x+6u\le210$ and $D=3(n-u)-x/2$. In particular $u\le35$ and the [boundary inequality](FORTYSIX.md#controlling-the-boundary-and-the-penalty) gives $b\ge30u$. Consequently
$$
             138(M+u)\le14n+124u-9x/2-5b\le14n .
$$
At most 301 readings are unchanged. The measurements are chosen using the reference and the chart identifications. This conclusion does not constrain the existence of an unmeasured graph on its own.
