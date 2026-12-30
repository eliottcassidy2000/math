# One Cassidy placement suffices for all rows of a reference completion

**PROVED, conditional on existence, with FINITE-EXACT arithmetic.** Fix one labeled degree-57 Moore graph. Take **all** $3250\binom{57}{4}=1,283,782,500$ choices of root and four erased branches. For each, prescribe in advance any bijection of its $53\cdot56=2968$ exterior sites to the positions of a common template. Comparisons in a chart keep the tree, erased branches, erased internal edges and incidence to the exterior fixed as in [the edge bound](SIX.md).

There exists **one** placement of the nonzero integer points of the three-dimensional ball $|z|^2\le80$ on the template with these properties.

* In every chart the vector of exact readings singles out the reference exterior among **all** completions of that chart. Given these readings, the placement and the fixed data, each row can be recovered independently by two linear tests on the candidate row.
* In every chart an alternative losing at most six neighbors at every site changes **at least 2,364** readings.
* In any one chart designated in advance every possible exchange of five, six, seven or eight neighbors from a reference row changes the reading at that row. In particular an alternative losing at most six neighbors per site changes **at least 2,903** readings there.

The placement can depend on the reference graph. This does not give a template separating every pair of unknown reference graphs. Labels are transported separately by the given chart bijections. No geometric embedding, exact matching of edges to angles, or finite precision guarantee is assumed.

## One vector gives two tests

Write $n=2968$, let $n_y$ be the squared norm placed at $y$, and let $H$ have entries $H_{yj}=[n_y=j]$. For reference adjacency $L$ the readings are
$$
 B(x)=\sum_{y\sim_L x}\cos(n_y\theta),\qquad
 \theta=\frac{2\pi r}{80C}=\arccos r,\quad r=49846957/50000000 .
$$
Here $C$ is Cassidy’s constant. The [rational root argument](../cassidy_concentration_20261229/RECOVERY.md) recovers $W=LH$ exactly from $B$. Write $P$ for retained branch incidence and $N$ for exterior-to-erased incidence. The [erasure identity](../cassidy_same_shells_20261229/TRADES.md#a-bound-using-the-variance-of-the-number-of-touched-neighbors) gives
$$
        L^2+L=K,\qquad K=56I+J-PP^t-NN^t.
$$
Thus a candidate row $v$ for site $x$ in any completion with these readings must pass
$$
 \boxed{\qquad vH=W_x,\qquad vW=(KH-W)_x .\qquad}                  \tag{1}
$$
The right sides are known. In particular the second equality needs no second measurement. A candidate is a binary transversal on the 52 other branches, with the prescribed sets of four erased labels determined by $LN=J-N(I+D_0)$ for erased adjacency $D_0$. We may require the neighbors share no outside coordinate with $x$. Each coordinate is the branch or one of the four labels.

For a false row let $A$ be its losses relative to the true row and $F$ its gains, each of size $d$. Put $u=1_A-1_F$. The two tests both pass only if
$$
                          u^tH=0,\qquad (Lu)^tH=0.                  \tag{2}
$$
At least five neighbors must be exchanged by [the five-coordinate argument](../cassidy_same_shells_20261229/TRADES.md#five-coordinates-for-one-move). The extra restriction in (2) will handle even very large $d$.

## Exposing the first test

Place the points uniformly by a random permutation. Let $s_j$ be the size of shell $j$. The [exact probability](../cassidy_near_zero_20261229/COLORS.md#exact-collision-probability) of passing the first test for two fixed disjoint lists of size $d$ is
$$
 P_d=\frac{(d!)^2}{(n)_{2d}}
       [z^d]\prod_j\sum_{i\ge0}\binom{s_j}{2i}\binom{2i}{i}z^i ,
$$
where $(n)_k$ denotes a falling factorial. An upper bound on the number of candidate differences at a site, with the reference known, is
$$
             U_d=\binom{52}d
                    \prod_{i=0}^{d-1}\left(1+(d-2)
                                \frac{\binom i4}{\binom{d-1}4}\right).
$$
Choose the losses and apply the second product of the [random-reveal entropy bound](../cassidy_near_zero_20261229/COLORS.md#four-placements-when-neither-completion-is-given). In detail, after fixing the losses, each branch has at most $d-1$ gain options by the first erased label. In a uniform full gain list a wrong option would conflict with four different other branches, one per erased label. Revealing the branches in random order leaves those four branches unrevealed with probability $\binom i4/\binom{d-1}4$ when $i$ others remain. The entropy of each conditional choice is at most the log of its available count. Sum, average over orders and apply concavity of the logarithm.

The crude sum $n\sum U_d P_d$ exceeds $10^{14}$. Using only this estimate for individual readings would fail badly.

## The second test after arbitrary first exposures

Condition on every label in $A\cup F\cup\{x\}$, leaving $m=n-2d-1$ unexposed sites. Their entries of $Lu$ are either $+1$ or nonpositive. In fact the $d$ reference neighbors in $A$ have $51d$ distinct exterior neighbors other than $x$ counted without repeats by girth. None lie in $A$. For each $a\in A$, exactly five members of $F$ already share an outside coordinate with $a$. They cannot be adjacent or share an exterior neighbor with it. Of the remaining $d(d-5)$ cross pairs, let $e$ be adjacent. At most $d(d-5)-e$ of the $51d$ positions can be hit by neighbors of $F$, since each nonadjacent pair has at most one common neighbor. At most $e$ more are in $F$ itself. Thus the number $p$ of residual $+1$ sites satisfies
$$
              d(56-d)\le p\le51d,\qquad
              \min(p,m-p)\ge0.072m\quad(5\le d\le52).              \tag{3}
$$

Let $t_j$ be the remaining shell capacities and take the remaining positions in shell order. The locations of the $p$ positive entries are a uniform $p$-subset. Independently order all the nonpositive entries at random and use them in that order in the other positions. **With this order fixed the required shell totals prescribe at most one vector of positive counts.** In the first shell, increasing the positive count by one replaces the last nonpositive entry by $+1$, strictly increasing the sum. Once the count is fixed, the unused tail of the ordering is known. Continue inductively. This works even with repeated or zero entries and arbitrary required totals.

Consequently the conditional probability of passing is at most
$$
       \max_{\sum p_j=p}\frac{\prod_j\binom{t_j}{p_j}}{\binom mp}
       \le (m+1)\prod_j b(t_j),\quad
 b(t)=\max_{\substack{0.072\le u\le1/2\\0\le i\le t}}
                \binom ti u^i(1-u)^{t-i}.
$$
For the last bound multiply by the binomial probabilities with parameter $p/m$ and use symmetry. The denominator is the modal probability, at least $1/(m+1)$. The maximum in $b(t)$ occurs by clipping $i/t$ to the stated interval, with $b(0)=1$. The [checker](marks.py) rounds each $b(t)$ **up** to a multiple of $10^{-9}$, then maximizes the product over deletion of at most 105 labels by dynamic programming. For the next shell of size $s$ and budget $j$, maximize the previous product at budget $j-i$ times the rounded $b(s-i)$ over $0\le i\le\min(j,s)$. The result including $m+1\le n$ is below $1.094\cdot10^{-33}$.

Multiply this by $n\sum U_dP_d$ and by all 1,283,782,500 charts. The failure probability for the first assertion is below $1.12\cdot10^{-9}$. Only the marginal uniformity on each chart was used. In particular the same placement works throughout.

## Small exchanges and simultaneous distance

For [the local packing](PACKING.md), the probability of any missed exchange through size eight in one designated chart is below $0.92$. At sizes five and six alone the sum of collision probabilities for individual comparisons is at most
$$
                          u=n(530P_5+1768P_6)<0.775 .
$$
For an actual alternative of maximum changed degree six, the [cut inequality](SIX.md#consequences-for-the-cuts) gives $x+6u_0\le395$ with $x$ degree-five sites and $u_0$ untouched sites. So at least 2,903 sites move, including at least 2,573 degree-six sites. The local packing proves the designated-chart assertion.

To obtain a guarantee in every chart, suppose at least 540 moved rows of one such alternative pass the first test. Each changed support has size at most 12 and each site belongs to at most 12 supports by symmetry of the two edge sets. Selecting a row therefore rules out at most $1+12\cdot11=133$ of these rows, including itself, when requiring disjoint supports. There must be at least $\prod_{i=0}^3(540-133i)$ ordered quadruples of missed comparisons with disjoint supports.

Count such quadruples among **all** local possibilities without assuming they extend to one graph. For given disjoint supports the joint probability is at most the product of the four individual probabilities times $(n)_{12}^4/(n)_{48}$. Indeed sampling four independent lists of distinct lattice points, conditioning on no cross-list repeats gives the correct law. The inverse probability of that condition increases with each list length, at most 12. The expected number of passing quadruples per chart is thus at most $u^4(n)_{12}^4/(n)_{48}$. Divide by the required multiplicity and sum over all charts. The probability is less than $0.074$. Off this event at least $2903-539=2364$ readings differ in every such comparison. This conclusion uses a single placement, even though its proof counts four rows at a time.

The sum of the three failure bounds is below one. This proves simultaneous existence. The checker computes upper bounds, without constructing a Moore graph or enumerating placements. Run `python3 -B marks.py | diff -u marks.out -` for the [exact output](marks.out).
