# Sharp moment orders for mixtures of tournament observations

**PROVED** for the labelled polynomial in [the recovery note](OBSERVER.md). [Session 58, §§2, 5–6](../session58_hourglass_complement_geometry_20261025/observer-profile-algebra/THEOREM.md) found two different laws on six-vertex converse classes with identical uniform graph-pair profiles. Two additional correlated readings repair that particular observer at six. Here we retain order labels in a reduced TASEP polynomial and ask how many factors from the same draw are necessary and sufficient at every size.

## The experiment and the exact answer

Fix $N\ge2$, $M=\binom N2$. For a labelled tournament $T$ let $y_\pi(T)$ be the square of the difference between forward and backward edge counts in order $\pi$, and put
$$
 Z_T(x)=\sum_{\pi\in S_N}y_\pi(T) F_{1\pi}(q).
$$
As in [the recovery note](OBSERVER.md), $1$ is an external marker and the vertices carry labels $2,\dots,N+1$. We may specialize $q,u$, for instance to $1,0$. For a random $T$ observe the coefficient arrays of
$$
 \mathbb E\big[ Z_T(x^{(1)})\cdots Z_T(x^{(j)})\big],
 \qquad 0\le j\le k,
$$
using **distinct alphabets** in different factors. Triangularity in each alphabet identifies these data with all mixed moments of the $y_\pi$ through degree $k$. Repeated indices are allowed. Using only diagonal polynomial powers in one shared alphabet is a different experiment.

**Theorem.** The least $k$ for which the data identify every probability law on the stated classes is

| Classes sampled | Treatment of labels | Least order |
|---|---|---|
| Labelled tournaments up to global converse | Fixed labels | $\lfloor M/2\rfloor$ |
| Unlabelled tournaments up to global converse | Uniformly label each draw once, then share those labels across factors | $\lfloor (N-1)^2/4\rfloor$ |

At $N=6$ the thresholds are seven and six. These thresholds belong to the present experiment. The original graph-pair observer uses a different statistic and shares different information across factors.

## Walsh characters and lower bounds

In the increasing label order write $t_e=\pm1$ for the orientation of pair $e$. Set $\chi_X=\prod_{e\in X}t_e$ for an edge subset $X$. Under independent fair orientations these characters are orthonormal and their number equals the size of the cube. The converse-invariant functions are precisely the span of the even-cardinality characters. Every $y_\pi$ is quadratic in the $t_e$, so moments through order $k$ see only Walsh degrees at most $2k$. For labelled laws, any character on $2\lfloor M/2\rfloor$ edges proves the lower bound.

For unlabelled laws, also average each character over vertex permutations. These averages span the invariant subspace. If $X$ has two universal vertices, swapping them fixes $X$ and negates its character. One can put the two vertices first in the reference order to see this, since a different reference changes the character by a fixed sign. Thus a nonzero average requires the complement of $X$ to cover at least $N-1$ vertices, giving
$$
 |X|\le M-\lfloor N/2\rfloor=2\lfloor (N-1)^2/4\rfloor.
$$
Equality occurs for $X$ obtained by removing a maximum matching from the complete graph. Order the matched pairs as contiguous blocks, followed by a possible singleton. Every automorphism permutes blocks of size two and swaps vertices inside them. The singleton, when present, is fixed. Intra-block swaps reverse no edges and interchanging adjacent blocks reverses four. Therefore every stabilizer sign is positive and the coefficient of $\chi_X$ in its orbit average is nonzero. This is the signed-orbit test of [Session 58, §2](../session58_hourglass_complement_geometry_20261025/observer-profile-algebra/THEOREM.md).

For either positive threshold let $f$ be the indicated character or its orbit average. The distinct densities $1\pm f/2$ relative to the uniform cube are positive, have mean one, and descend to the requested classes. Their expectations agree on every earlier moment by orthogonality. At threshold zero there is only one class.

## Pairing edges to attain the bounds

For disjoint $e,f$, place their endpoints as two consecutive blocks of size two, each in increasing order. Compare the four orders obtained by independently reversing the blocks. The mixed difference of the four squares, with signs $+,-,-,+$, is $8t_et_f$. Hence such a pair costs just one factor of $y$. For $N\ge5$, two intersecting edges have a common disjoint auxiliary edge $g$, so $t_et_f=(t_et_g)(t_gt_f)$ costs at most two.

**Pairing lemma.** Let $X$ have $h$ edges, $h$ even, and maximum degree $\Delta$. On $N\ge5$ vertices the character $\chi_X$ is a polynomial in the squares of degree at most
$$
 \max\{h/2,\Delta,3\}.
$$

Choose as many pairs of vertex-disjoint edges of $X$ as possible, with each edge used at most once. Write $p$ for the number of pairs and $r=h-2p$ for the unused edge count. The unused edges pairwise intersect. Pairing these arbitrarily with the auxiliary construction gives cost $p+r$.

* If $r=0$, the cost is $h/2$.
* If $r\ge4$, the unused edges form a star, since three pairwise intersecting edges without a common vertex form a triangle that no fourth distinct edge meets on all three sides. Every chosen pair has a member incident to the star centre. Otherwise both members avoid the centre, each misses at least two unused edges, and we can match them to distinct unused edges to increase $p$. Thus $p+r\le\Delta$.
* If $r=2$, write the unused edges as $va,vb$. Each chosen pair avoiding $v$ must contain $ab$. Indeed, without $ab$ each member misses at least one of $va,vb$, and they cannot both meet the same one because they are disjoint and avoid $v$. Thus $\deg_X(v)\ge p+1=h/2$. If every pair meets $v$ then $\deg_X(v)\ge p+2$, as needed. Otherwise a chosen pair is $ab,cd$ with $cd$ avoiding $v,a,b$. Pair $cd$ with $va$ instead, leaving $vb,ab$ unused. The same argument gives $\deg_X(b)\ge h/2$, and using $vb$ instead gives $\deg_X(a)\ge h/2$. These three degrees sum to at most $h+2$, since $cd$ contributes nothing and only three edges can count twice. Hence $h\le4$ and $p+r\le3$.

For $N\ge5$ both claimed thresholds are at least $N-1\ge\Delta$. The corresponding support bounds on $h$ therefore prove both upper bounds. In the unlabelled case average the resulting polynomials over labels, keeping only the nonzero orbit averages.

## Small sizes

$N=2$ is immediate. In any consecutive triple orient its three reference edges cyclically and call their signs $A,B,C$. Averaging the readings for a triple order and its reverse gives a common outside square plus one of
$$
 3+2(AB-AC-BC),\quad 3+2(AC-AB-BC),\quad 3+2(BC-AB-AC).
$$
At $N=3$ there is no outside contribution, and these determine all three products linearly. For $N=4$ subtracting readings gives every difference between two of $AB,AC,BC$ up to a known scale. For example $(AB-AC)^2=2-2BC$, so every adjacent pair product costs at most two. A four-edge support is a four-cycle or a triangle with a pendant edge. The cycle splits into disjoint pairs. For the triangle with pendant sign $D$, name the opposite triangle edge $C$ so that $C,D$ are disjoint. Then
$$
 ABCD=(AB-AC)CD+AD
$$
also costs at most two. The full six-edge support splits into three disjoint pairs. This gives both thresholds, since only supports of size at most four contribute to the unlabelled invariant space at $N=4$.

## A smaller fixed family for labelled laws

For $N\ge7$, at most $2M$ selected order squares suffice at the same sharp labelled threshold. In the alternating reversal of [the recovery note](OBSERVER.md), exchange the last two swaps in the final layer. That layer has at least three swaps, so consecutive swaps remain disjoint. The first pair has initial positions $1,2$ and the last now has initial positions $4,5$, as seen from the final reversed list. Thus every neighboring pair in the cyclic list of $M$ edges is disjoint.

Use the $M$ chain readings and the $M-1$ commuting alternatives. For the wraparound, follow the reversed order by the mirror image of the first swap, obtaining the reverse of the first intermediate order with the same square. One further commuting alternative suffices. These mixed differences yield all cyclically neighboring sign products, with a known minus sign on wraparound because the first edge now crosses in reverse.

Any even subset of vertices of a cycle is the odd-degree boundary of either of two complementary edge selections. Propagate membership around the cycle, toggling at the selected vertices. Choose the shorter selection. On the cycle whose vertices are the $M$ tournament pairs, multiplying the selected neighboring products gives the desired Walsh character in at most $\lfloor M/2\rfloor$ factors. This last reduction concerns labelled laws only. No claim of minimum family size is made.
## A sharp result on the actual Session 58 obstruction

[Session 58, §§3 and 5](../session58_hourglass_complement_geometry_20261025/observer-profile-algebra/THEOREM.md) has the connected graph $F_r$ with edges
$$
 ab,\quad a z_i,\ b z_i\ (1\le i\le r),\quad aw,
$$
for odd $r\ge3$. Here $F_r$ denotes the earlier graph, distinct from a TASEP weight. Fix the order $a,b,z_1,\ldots,z_r,w$ and allow any extra isolated vertices. The earlier signed orbit sum $S_{F_r}$ belongs to the linear kernel of the uniformly averaged graph-pair observation. Take its positive and negative parts on the labelled cube and normalize each to mass one. This gives precisely the pair of laws in §5 when $r=3$ and there are no isolates. Their difference is proportional to the signed orbit sum, so it has pure Walsh degree $2r+2$.

**PROVED.** The first moment order telling these two laws apart in the present experiment is **exactly $r+1$**. The degree argument already rules out lower orders. For the upper bound take cyclic subscripts on the $z_i$ and use the disjoint-edge contrast above to obtain each $t_{az_i}t_{bz_{i+1}}$ from one linear combination of squares. Let their product be $P$. Compare the orders beginning with
$$
 (b,w,a),\quad (a,w,b),\quad (w,a,b),\quad (b,a,w)
$$
with identical suffixes, using signs $+,+,-,-$ and dividing the result by eight. The first two are reversals inside the triple, as are the last two. The exterior terms cancel. Expanding the two internal squares gives $t_{ab}t_{aw}-t_{bw}t_{aw}$. Multiplication by $P$ produces
$$
 \chi_{F_r}-\chi_{K_{2,r+1}},
$$
where the second support exchanges $ab$ for $bw$. Its degree pattern differs from that of $F_r$, so it is orthogonal to the entire signed orbit sum. The first character pairs nontrivially since its coefficient in the orbit sum is one. This construction uses exactly $r+1$ factors from one draw. It works unchanged with the isolates in the common suffix.

For the six-vertex laws, the signed expectation gap is $2^{15}/122880=4/15$ using the normalization in Session 58 §5. This is a distinction between two specific laws at order four. Identification of **all** unlabelled laws at six requires order six by the theorem above. The two extra columns used for the earlier graph-pair experiment in §6 are different statistics.

**FINITE-EXACT.** [check_history.py](check_history.py) enumerates all 720 shared labellings of each of the two explicit six-vertex laws, finds only degree eight in their nonzero even Walsh difference and recovers $4/15$ a second way directly from order squares. It also checks the smaller order families of [OBSERVER](OBSERVER.md) on every tournament modulo converse at $N=3,\ldots,6$ and the cyclic disjoint-swap schedule at every $N=7,\ldots,64$. See [output](check_history.out).
