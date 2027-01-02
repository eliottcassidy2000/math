# The 46-contact matchings and all 53 branches

**PROVED conditional on a reference degree-57 Moore graph, with FINITE-EXACT bounds.** In the [same labeled erasure problem](../cassidy_peaks_20261230/OVERLAP.md), fix a reference graph and the exterior identifications with one template, before placing the lattice points. There exists a single placement of the 2,968 points with $0<|z|^2\le80$ for all $3250\binom{57}4$ charts. Against every distinct alternative with the same fixed data and at most six losses per site, this placement guarantees

* at least **39** of the 46 pairs changing readings at both ends, in every forced matching at a changed edge between sites losing five and six,
* at least **2,735** changed readings overall,
* at least **12** changed readings on **each** of the 53 branches.

The earlier guarantees of two-test recovery and detecting every local exchange of sizes five to eight in one designated chart also hold. These conclusions concern exact readings at angle $2\pi r/(80C_*)$ with $C_*$ Cassidy's constant and $r=49846957/50000000$. The [histogram decoder](../cassidy_concentration_20261229/RECOVERY.md) identifies a missed moved site exactly with equality of its loss and gain shell histograms. No embedding or graph existence follows.

The key changes are to count candidate exchanges with **all six losses prescribed**, keep the true joint law of histogram coincidences at sites used twice, and charge a small number of exceptional stars globally. Throughout, $n=2968$, $L=C+B$ is the reference adjacency and $L'=C+R$ the alternative. Write $X,Y,U$ for sites with five, six and zero losses respectively and $x,y,u$ for their sizes. Put $D=|E(B)|$.

## Completing a six-set of losses

Fix a row with six specified losses. Label them $0,\ldots,5$. Each gain meets five different losses, one in each outside coordinate. Record its five labels in that order, prefixing the single missing label. Each gain gives a permutation of six symbols. A gain set is a Latin square in which the rows are sorted by the first column. Different possible gain sites cannot agree in two of the last five columns by uniqueness of the outside coordinates. Identical words denote the same site. No restriction is charged for agreeing in the first column.

**FINITE-EXACT.** At most four gain sets are possible for those losses. To reproduce this bound, choose any one square, permute its last five columns and relabel its symbols so a chosen row becomes $(0,1,2,3,4,5)$, then sort the rows. The [checker](witnesses.py) enumerates all 9,408 reduced squares by adding disjoint permutations in order of first symbol. The indicated operations give 40 orbits. For one square per orbit, retain all words compatible with each of its rows under the two-agreement test. Generate every square on the retained words, this time without fixing its initial row. Join two if all cross pairs of words are compatible. Every possible family containing the chosen square is a clique. The maximum clique sizes one through four occur for 2,340, 6,380, 528 and 160 of the reduced starting squares respectively, counting orbit sizes. This calculation bounds a relaxation. No realizability of an extremal family is needed.

For $g$ prescribed distinct losses let $i,j$ count the possible exchanges of sizes five and six. Use the [earlier caps](../cassidy_peaks_20261230/OVERLAP.md#how-many-choices-remain-at-one-leaf), now with $i=0,j\le4$ at $g=6$. We can also impose
$$
 \begin{aligned}
 5\binom g2 i+\frac g4\binom{g-1}2j &\le20\binom g2 &&(g=3,4),\\
                  50i+21j &\le200 &&(g=5).
 \end{aligned}
$$
Indeed the pool of pairs of known losses and assigned distinct coordinates has size $20\binom g2$. Each position determines the gain using it. Five-loss exchanges are disjoint in gains and use five gains each meeting all known losses. At size six, $g$ gains miss one of the known losses. They cannot be any of those first gains and each occurs in at most four exchanges by [gain packing](../cassidy_six_20261229/PACKING.md). This gives the first inequality. At $g=5$, group the size-six exchanges by their sixth loss. Each group has size $k\le4$ by the Latin bound. Its $5k$ gains counted with multiplicity that miss one known loss include at least $5k-\binom k2$ distinct gains, since two shared gains force the exchange. These gains also identify the extra loss by meeting it, so cannot be shared between groups. Each uses six pool positions and $6(5k-\binom k2)\ge21k$. This proves the second inequality.

## A second moment for the common sites

In a common star the losses of distinct leaves are disjoint, and so are their gains, by girth. Both statements hold also for a collection of rows in one branch by the matching property. Thus every changed support site occurs at most twice, once as a loss and once as a gain if repeated.

First draw lattice points independently with replacement at distinct support sites. For a row of size $d$ let $a,b$ be its counts of repeated losses and gains. Let $P_d(a,b)$ be the square root of the probability that **two copies** of that histogram comparison succeed when the copies share exactly those $a+b$ labels and use independent draws elsewhere. This is the $L^2$ norm of its success probability conditional on those labels.

For any collection of the indicated type the joint success probability is at most
$$
                          \prod_i P_{d_i}(a_i,b_i).
$$
Integrate the private labels first. In the remaining product each variable occurs in two factors. Integrate it by Cauchy–Schwarz on those two factors, replacing each by its root mean square in that variable. Repetition leaves exactly the product of norms. Returning to sampling without replacement costs at most $n^{12k}/(n)_{12k}$ for $k$ rows by conditioning on all points distinct, using the falling factorial.

The six counts for the two copies are shared losses and gains, then private losses and gains for each copy. An admissible total is
$$
            v=(a,b,u,a+u-b,w,a+w-b)
$$
with nonnegative entries and $a+u,a+w\le6$. Start with count one at the zero vector. For a shell of size $s$ update the count at $v$ by summing over admissible $z\le v$ the previous count at $v-z$ times $s^{\sum z_i}\prod_i\binom{v_i}{z_i}$. Each shell must balance separately in both copies, which is exactly the displayed form of $z$. At $u=w=d-a$, divide the final count by $n^{\sum v_i}$ for $P_d(a,b)^2$. The checker uses 532 states and 16,710 transitions.

## Star counts

Use the [reverse repair classification](../cassidy_peaks_20261230/OVERLAP.md#reading-a-common-star-from-the-reference). At a center $v$ guess one of the $N_c$ exchanges at $c=d_v$, with $N_5=530$ and $N_6=1768$ as upper bounds. Each good column at a leaf gives a prescribed loss which cannot be a gain of another leaf, so $a\le d-g$ if there are $g$ good columns. Since $\sum a_i=\sum b_i$, put
$$
 J_d(g)=\max_{0\le a\le d-g,\ 0\le b\le d}(3/2)^{a-b} P_d(a,b),\qquad
 A(g)=\max_{i,j}\big(iJ_5(g)+jJ_6(g)\big).
$$
Omit impossible sizes. Use all caps and inequalities above. The first maximum charges the imbalance between repeated losses and repeated gains. These charges cancel exactly in the product.

Write $E(c,k,h)$ for the upper bound on the expected count across **all** charts of certificates of $k$ missed moved leaves at a center with $c$ changes and at most $h$ faults on the selected leaves. Count the chart, center, guessed change, selected leaves, faults and leaf changes. Reject violations of the support restrictions before using the probability estimate. Each column contributes at most one fault. As in [the earlier recurrence](../cassidy_peaks_20261230/OVERLAP.md#simultaneous-exclusions), use
$$
 \begin{aligned}
 T_0(j)&=[j=0],\\
 T_r(j)&=\sum_{l=0}^j\binom jl T_{r-1}(j-l)A(c-l),\\
 E(c,k,h)&=3250\binom{57}4 n N_c\binom{52-c}k
 \frac{n^{12k}}{(n)_{12k}}\sum_{j=0}^h\binom cj T_k(j).
 \end{aligned}
$$
No independence between charts is required.

Exclude the events counted at $(5,4,0)$ and $(6,5,6)$. At a center in $X$ there are no faults, so at most three missed leaves. At a center in $Y$ at most four moved leaves are missed. This proves the stated $46-3-4=39$ conclusion, since every matched leaf is moved. The source and destination branches of those 39 edges each form sets of size 39, and all avoid the two center branches since the centers are adjacent in one of the two graphs and the matched contacts are common. Thus at least $78-51=27$ branches occur on both sides of each such visible submatching.

## The bound in every branch

First we bound the missed **moved** rows. The checker verifies for all $a,b\le d$ that
$$
 P_d(a,b)\le p_d w_d^{(a+b)/(2d)},\qquad
 (p_5,p_6)=(387/10^9,4417/10^{11}),\quad (w_5,w_6)=(1609,4760).
$$
Suppose $m=18$ moved rows in one branch are missed. Select $k=7$ of them. Give each such certificate, including its changes, the weight
$$
               \prod_i w_{d_i}^{(k-1)/(m-1)-(a_i+b_i)/(2d_i)} .
$$
Here repeats are counted within the selection. The mean of this weight over the $\binom mk$ choices is at least one. Indeed conditional on selecting row $i$, each of its $2d_i$ sites can be used by at most one other row and that row is selected with probability $(k-1)/(m-1)$. Thus the mean logarithm is nonnegative. This argument applies to every actual set of 18 misses.

For the expected weighted count over all local choices the repeat exponents cancel those in the probability bound. Put $q_d=p_d w_d^{(k-1)/(m-1)}$. The resulting sum of costs per chosen row is at most
$$
              V=2652\max(q_5/5+3q_6/6,\,4q_6/6).
$$
In fact at a fixed gain the [companion inequality](../cassidy_six_20261229/PACKING.md#counting-companions-of-z) gives at most four six-exchanges. When a five-exchange is available it consumes at least four overlap-five companions, leaving at most $(130-40)/6=15$ overlap-four companions, hence at most three six-exchanges. Divide each count by its number of marked gains. Summing and dividing by the required multiplicity shows that the probability of 18 missed moved rows in any branch is at most
$$
             3250\binom{57}4\cdot53\,
        \frac{\binom{56}7}{\binom{18}7}\frac{n^{84}}{(n)_{84}}V^7
               \le0.024056.
$$

Next let $T$ be the moved sites touching $U$. All lie in $Y$ and each has exactly one untouched contact by [the repair bound](../cassidy_peaks_20261230/FORTYSIX.md#which-endpoint-repairs-each-loss). For $y\in T$ and $p\in B(y)$ the capacity $c_{py}$ there is at least one, so $o_{py}=0$. Two ends of a removed edge cannot both have this property, hence $T$ is independent in $B$, and by reversal also in $R$.

Fix one branch with $a$ untouched sites and write $s=u-a$. By [the degree-six cut](../cassidy_peaks_20261230/FORTYSIX.md#two-global-inequalities), $u\le35$. Those $a$ sites have $52a$ distinct contacts outside the branch, at least $52a-s$ of them in $T$. These latter sites have their branch contact unchanged and all six removed neighbors outside the branch. The number of incidences of removed edges internal to the complement of the branch is at most $6(2912-s)-5(56-a)$. Indeed one must deduct all removals across the cut. Since the selected part of $T$ is independent, we obtain
$$
                12(52a-s)\le6(2912-s)-5(56-a).
$$
This fails for $a\ge28$ and $s\le7$. At most 27 untouched and 17 missed moved sites leave at least 12 visible sites in each branch.

## Summing exceptional stars

Write $f_v$ for the total fault count at $v\in Y$, $u_v$ for its number of untouched contacts, and $m_v$ for the number of missed moved leaves. The inherited [global bound](../cassidy_peaks_20261230/OVERLAP.md#reading-a-common-star-from-the-reference) gives $\sum_{Y} f_v\le6y-D$. When $u_v=1$, all six faults occur on the untouched leaf. For the other cases use the allowance $3+f_v/5$. We control the excess by a nonnegative random variable $Z$ counting across all charts the certificates for $(6,3,0)$ with weight one and for $(6,4,i)$, $0\le i\le4$, with weight $1/5$ each.

Off the two excluded star events, in any chart
$$
        \sum_{v\in Y} m_v\le 3y+(6y-D)/5-(11/5)|T|+Z .
$$
Indeed for $u_v=0$ an excess requires four misses and $f_v<5$. Its size is covered by the certificates with $i=f_v,\ldots,4$. For $u_v=1$ the adjusted allowance is two. Three or four misses give at least one or four triples of misses with no faults, enough to cover the excess.

The [checker](witnesses.py) gives $\mathbb E Z\le3.339893$. The failure bounds for the two excluded stars, the branch event and the [prior reconstruction and designated-chart events](../cassidy_six_20261229/marks.out) sum to at most $0.950273$. Adding $\Pr(Z\ge68)\le\mathbb E Z/68$ still gives less than one. Choose a placement avoiding all failures.

Let $M$ count missed moved sites. Each is counted at least 46 times among all common stars, before removing untouched centers at a cost of at most $|T|$ incidences. Thus
$$
 46M-|T|\le3x+3y+(6y-D)/5-(11/5)|T|+68.
$$
For $u>0$ the induced graph on $U$ has average degree $d$ with $d(d-1)\le u-1$ by counting two-step paths and using the absence of quadrilaterals. Since $u\le35$, this implies $|T|=u(52-d)\ge45u$. Substituting $D=3(n-u)-x/2$ gives
$$
        46(M+u)\le18n/5+68<46\cdot234 .
$$
There are at most 233 unchanged readings.

**Reproduction.** Run `python3 -B witnesses.py | diff -u witnesses.out -` in this folder. The [output](witnesses.out) reports the finite universes and upper bounds. Square roots and fractional powers are rounded upwards by integer comparisons. The proof gives no finite-precision guarantee, and the placement may depend on the reference graph.

## Pairing the visible changes across the two directions

**PROVED under the same hypotheses.** Fix one site $p$ losing five contacts. Its five losses and five gains are all at degree-six sites. Keep the five matchings of 46 coming from each direction. A visible edge in one direction is a gain $zt$, and in the opposite direction a loss $zw$, where $z\in C(p)$. All of $z,t,w$ change their readings.

For each outside coordinate separately, there are at least **126 triples** $(z,w,t)$ of this form in which the loss and gain agree in that coordinate. In particular, at least 126 occur **on the same target branch**. Across the five coordinates there are at least **630 distinct triples** per center $p$.

Indeed use [simultaneous bijectivity](../cassidy_peaks_20261230/FORTYSIX.md#five-simultaneous-bijections) in each direction. At a visible $z$ let $r_z,b_z$ count the visible gains and losses from these ten matchings. Each count is at most five, and within one direction all endpoints at that leaf are distinct. If $m\le47$ is the number of visible $z$, in each direction the missing incidences among these leaves number at most $5(1+4)=25$. There is one omitted contact per matching and at most four missed partners in the opposite star. Moreover $m\ge44$. Hence
$$
                   \sum_z(r_z+b_z)\ge10m-50.
$$
The coordinates used by **all** gains at $z$ are the same as those used by all losses, with no repeats and $d_z\le6$ possibilities for each coordinate. For the visible lists, inclusion-exclusion therefore gives at least $r_z+b_z-6$ matched pairs in the specified coordinate. The total is at least $4m-50\ge126$. The same pair cannot agree in two coordinates, by girth.

The overlap is spread across the leaves. At most 25 of the visible leaves can have $r_z+b_z\le8$, so at least **19** leaves have at least three matches in each coordinate. On any such leaf at least three target branches see both a removed and an added visible edge. This conclusion uses the two directions at once. It is vacuous if the alternative has no degree-five site.
