# Visible alternating cycles across the 53 branches

**PROVED under the graph hypotheses below, with FINITE-EXACT bounds.** Fix a labeled degree-57 Moore graph and the exterior identifications of [WITNESSES](../cassidy_bias_20261231/WITNESSES.md). There exists one placement of the 2,968 nonzero lattice points of squared radius at most 80 working on all $3250\binom{57}4$ charts against every distinct completion fixing the erased data and losing at most six contacts per site. Retain all the conclusions of WITNESSES, including 39 of 46 matched pairs changing at both ends. The following hold simultaneously.

* At least **2,805** exact Cassidy readings change.
* There are at least **19,376** fully visible alternating cycles of lengths 4, 6 or 8 in the local comparisons, including at least **9,688** using only erased coordinates. The previous bounds were [9,296 and 4,648](../cassidy_bias_20261231/LOOPS.md).
* At least **2,422** visible six-loss centers have at most one invisible site among their twelve changed neighbors. Call these centers favorable. They occur on at least **44 of the 53 branches** and use at least 46 labels in each of the four erased coordinates. At each favorable center, three of the five coordinate matchings can be chosen so every pair among the three has a fully visible cycle.
* Join favorable centers if they share a branch or one of the four erased labels. After deleting **any five or fewer retained branches**, all but at most two surviving favorable centers lie in one connected component of this relation.

The last assertion uses the full five addresses of each center. It does not require the selected triples to be identical at both ends of an edge. The alternating cycles compare removed and added neighbors by coordinate equality. They are not Moore graph cycles. This is a test on distinct completions, including the case with no five-loss site. It gives no existence or nonexistence conclusion for degree 57.

## Why count the same hidden site twice?

Use the [fixed-reference comparison](../cassidy_peaks_20261230/FORTYSIX.md), with $B(v)$ lost neighbors, $R(v)$ gained neighbors and $d_v=|B(v)|=|R(v)|$. Set $n=2968$ and let $x,u$ count five-loss and untouched sites. All other sites lose six. By the degree-six cut, $x+6u\le210$. Use the [calibrated angle](../cassidy_peaks_20261230/OVERLAP.md#reading-a-common-star-from-the-reference) $\theta=2\pi r/(80C_*)$ with $r=49846957/50000000$ and $C_*$ Cassidy's constant. A moved site is missed precisely when its lost and gained squared-radius histograms coincide.

Let $S$ be a set of missed moved sites. Write
$$
 m=|S|,\quad a=\#\{z\in S:d_z=5\},\quad
 r_v=|S\cap(B(v)\cup R(v))|,\quad h=\sum_v(r_v-2)_+ .
$$
Then $\sum_v r_v=12m-2a$ by symmetry. We will force
$$
                           14m-4a-h\le672.                         \tag{1}
$$
The mechanism is a tradeoff. Spread-out supports of missed sites make a simultaneous histogram collision very unlikely. Highly concentrated supports are cheaper probabilistically, but the third and later hits at a center cost no further cycles in the parity argument.

Take $S$ to be all missed moved sites. For any visible six-loss center the five disjoint bijections $B(v)\to R(v)$ agree in permutation sign on at least four unordered pairs, including at least two pairs among the four erased coordinates. Indeed the minimum sign splits are $3+2$ and $2+2$. The relative permutation of a same-sign pair is an even derangement on six letters of type $(2,4)$ or $(3,3)$. Thus each such pair supplies two disjoint alternating cycles before deleting invisible sites, and at least $(2-r_v)_+$ after. This is the [parity mechanism](../cassidy_bias_20261231/LOOPS.md#the-parity-comparison).

Summing just on visible six-loss centers gives
$$
 \begin{aligned}
 \sum (2-r_v)_+
 &\ge 2(n-x-u-m+a)-\sum_{\text{all }v}\min(2,r_v)\\
 &=2(n-x-u)-(14m-4a-h)\ \ge\ 4844 .
 \end{aligned}
$$
This gives both cycle counts and at least 2,422 favorable centers. A majority sign supplies the triple. Branches have 56 sites and erased-label classes have 53, giving the stated projection sizes.

## Local probability and packing inputs

Choose a random placement by a uniform permutation. First estimate probabilities with replacement at distinct sites. A calculation using at most $s$ distinct sites costs an extra factor $n^s/(n)_s$ upon conditioning on sampling without replacement, where $(n)_s$ denotes the falling factorial.

Let $P_i$ be the collision probability of two independent histograms of $i$ draws each. The checker starts with $c=(1,0,\ldots,0)$ and for each shell of size $w$ sets $c'_i=\sum_{j=0}^i\binom ij^2w^{2j}c_{i-j}$. Divide by $n^{2i}$ at the end. For two independent histograms of sizes $p,q$, the probability of any prescribed difference is at most
$$
 H(p,q)=P_{\min(p,q)}\frac{\max(p,q)!}{\min(p,q)!}
                    (120/n)^{|p-q|}.                              \tag{2}
$$
For equal sizes apply Cauchy–Schwarz to the two translated probability vectors. Otherwise the larger sample must contain a prescribed multiset of at least $|p-q|$ draws from the positive part of its required excess. Assign that many prescribed values to distinct positions by a union bound, using 120 as the largest shell size. Apply the equal-size argument on the remainder. In particular $P_d$ need not bound a comparison after some of its labels have already been exposed.

For nonnegative costs write $F(s,t)=\max(s+3t,4t)$. At a fixed row and prescribed gain the sum of costs $s$ per five-exchange and $t$ per six-exchange is bounded by $F(s,t)$. Indeed at most one five-exchange and at most four six-exchanges are possible. If a five-exchange occurs, at most three six-exchanges remain by [companion packing](../cassidy_six_20261229/PACKING.md#counting-companions-of-z). Every gain meets five losses, one in each coordinate, and vice versa. Sites sharing an outside coordinate cannot be adjacent or have a common exterior neighbor in either graph. Two distinct sites share at most one coordinate.

## No center gains four missed contacts

First exclude any center $v$ with four missed members of $R(v)$. Guess its exchange and select four of its gains as leaves. Each leaf $z$ has the prescribed gain $v$. Its remaining gains are disjoint from the remaining gains of the other leaves by new girth. Two leaves have at most one common loss by old girth.

If a loss $t$ of one leaf is also gained by another, then $t$ has no common coordinate with $v$ since the latter leaf gains both. At the first leaf this is the unique possible loss missing $v$ in all five coordinates. Such a loss is possible only at size six. Moreover $t$ cannot be lost by two leaves while gained by a third. At $t$ that third leaf would miss both lost leaves in all five coordinates, since all leaves are new neighbors of $v$. This exceeds the one available position at $t$.

Condition on the shell at $v$ and on sites lost by at least three leaves. At a leaf of size $d$ let $g$ count these conditioned losses, $i$ its remaining shared losses, and $j$ its remaining shared gains. Here sharing means occurrence in another selected leaf. We have
$$
 g\le1,\qquad i\le 3-2g+d-5,\qquad
                  \sum j\le\sum (d-5).
$$
Each conditioned loss accounts for at least two of the three possible pairwise loss intersections. Each mixed repeat consumes an exceptional position as proved above.

Integrate the private labels at each leaf. Every remaining random variable occurs in two factors, so repeated Cauchy–Schwarz bounds the joint probability by the product of the conditional $L^2$ norms, as in [the repeated-site argument](../cassidy_bias_20261231/WITNESSES.md#a-second-moment-for-the-common-sites). The squared norm of a leaf factor is bounded by its mean times its supremum. By (2) these cost at most $H(d-g,d-1)$ and $H(d-g-i,d-1-j)$. Thus use
$$
 J_d=\max_{g,i,j}
 \left(\frac{12}5\right)^{d-5-j}
          \sqrt{H(d-g,d-1)H(d-g-i,d-1-j)}
$$
over the indicated row bounds and $0\le j\le d-1$. The product of the introduced powers is at least one. The probability of this obstruction in any chart is at most
$$
    3250\binom{57}4\ n(530+1768)\binom64
            \frac{n^{48}}{(n)_{48}} F(J_5,J_6)^4
                         \le 0.003606 .                            \tag{3}
$$
Only the four leaf comparisons need random labels. The guessed center has at most 530 and 1,768 choices at the two sizes by the same packing argument. Outside this event $r_v\le9$ for **any** set $S$ of misses, since at most six are losses and at most three are gains.

## Ten ordered misses with a charge for repeated sites

Set $k=10$, $A=12/5$. Count ordered selections of $k$ distinct centers and one local exchange of size five or six at each, in every chart, requiring all selected sites to be missed. Give a selection weight
$$
                     4^{-a'}A^{-b'},
$$
where $a'$ counts selected five-loss centers and $b'$ counts all occurrences of support sites **after the first occurrence of each**. Let $Z$ be the total weighted count. We do not require the selections counted in the upper bound to extend to a completion.

Suppose $i$ previous exchanges have exposed a union of at most $l=12i$ sites. In the next exchange of size $d$ suppose $p$ losses and $q$ gains have been exposed already. Condition on their actual labels. By Cauchy–Schwarz on the remaining independent histograms, the success probability is at most $\sqrt{P_{d-p}P_{d-q}}$. Taking account of the weight, bound it by
$$
   \lambda_d P_d\frac{K_d(p)+K_d(q)}2,\qquad
 K_d(j)=\frac{P_{d-j}}{P_d A^{2j}},\quad
 \lambda_5=1/4,\quad \lambda_6=1 .
$$
This uses arithmetic-geometric mean. Choose the nonnegative linear and quadratic coefficients
$$
  L_d=(K_d(1)-1)_+,\qquad
  Q_d=\max_{2\le j\le d}\frac{(K_d(j)-1-jL_d)_+}{\binom j2},
$$
so $K_d(j)\le 1+jL_d+\binom j2 Q_d$ throughout. Write
$$
  (x_d,y_d,z_d)=\lambda_dP_d(1,L_d,Q_d).
$$

The sum of next-step costs, uniform in all previous choices, is at most $c_0+lc_1+\binom l2 c_2$, where
$$
\begin{aligned}
 c_0 &=n\cdot2652\, F(x_5/5,x_6/6),\\
 2c_1 &=52\cdot263\,F(y_5/5,y_6/5)+2652\,F(y_5,y_6),\\
 2c_2 &=20\,F(z_5/5,z_6/4)+130\,\max(z_5/10,z_6/6).
\end{aligned}                                                     \tag{4}
$$
The following counts explain each coefficient.

* Without any prescribed sites, mark a gain in the row. There are at most 2,652 candidates per row, and each exchange is counted $d$ times.
* A prescribed loss gives 52 candidate rows through old adjacency. At each, mark a gain meeting it. The pool has at most $55+4\cdot52=263$ sites by coordinate sizes, with five marks per exchange. A prescribed gain instead has at most 2,652 candidate rows, since it is a nonneighbor sharing no outside coordinate.
* Two prescribed losses determine at most one row by old girth. Mark a gain meeting both, drawn from at most $5\cdot4=20$ coordinate assignments. There are five such gains at size five and four at size six.
* Two prescribed gains have respectively five or four common losses at a proposed row. Mark an unordered pair of these losses. For the first gained site, choose the two coordinates in which its labels are used, in $\binom52$ ways. For the other gained site the corresponding coordinates must each differ from the first site's assigned coordinate and must differ from one another. This leaves $4^2-3=13$ choices. Each assignment determines both losses and hence the row. At that row the two gains determine the exchange by [the common-part lemma](../cassidy_six_20261229/PACKING.md#the-common-part-of-two-exchanges). Even the size is determined, since the two five-sets they meet among old neighbors overlap in exactly five or four positions. Thus the same 130 marks pay for both sizes, with ten or six marks per exchange.

The factors of two in (4) arise from averaging the separate loss and gain costs. Iterate the conditional expectation and then return to sampling without replacement. This gives
$$
   \mathbb E Z\le W=3250\binom{57}4
        \frac{n^{12k}}{(n)_{12k}}
        \prod_{i=0}^{k-1}\left(c_0+12i c_1+\binom{12i}2c_2\right)
                 < 3\,218\,727 .                                    \tag{5}
$$

## How much a dispersed set contributes

For any actual $m\ge k$ misses, choose an ordered sample of $k$ of them uniformly without replacement. At a site of multiplicity $r$ the expected repeat count is
$$
 G_m(r)=kr/m-1+\binom{m-r}k/\binom mk.
$$
Indeed it counts expected occurrences minus the probability of at least one. With $0\le r\le9$, convexity gives
$$
 G_m(r)\le Lr+J(r-2)_+,\qquad L=G_m(2)/2,\quad
                      J=(G_m(9)-9L)/7 .
$$
The second differences are nonnegative by Pascal's rule. This interpolates on the two intervals divided at **two**, where the parity witness count stops decreasing. Consequently $\mathbb E b'\le L(12m-2a)+Jh$, and $\mathbb E a'=ka/m$. Jensen applied to the weights gives the deterministic lower bound
$$
 Z\ \ge\ (m)_k\, A^{-\{L(12m-2a)+Jh+(198/125)ka/m\}},
                                                                  \tag{6}
$$
since $A^{198}\ge4^{125}$. Every sample used here is counted for the same placement.

The [checker](branchcheck.py) verifies that each of the following cases makes the right side of (6) exceed $W/0.044$.

1. There are at least 155 moved misses. Choose any 155. Use $h\le7(12m-2a)/9$ from $r_v\le9$.
2. There are at least 164 unchanged readings in total and $m\le154$ moved misses. Take all moved misses. Then $129\le m\le154$ since $u\le35$, and $a\le x\le210-6(164-m)$. Use the same bound on $h$.
3. Inequality (1) fails for a set of $m\le154$ moved misses. Thus $49\le m\le154$, $4a\le14m-673$ and $h\le14m-4a-673$.

After substituting the relevant upper bound on $h$, the exponent is affine in $a$ so the two integer endpoints suffice for each $m$. The upper bound on $A^t$ uses the chord between adjacent sixteenths with $A^{1/16}\le1.056241441$, checked by integer powers.

There is a **single** bad event $Z>W/0.044$ for all three cases, with probability at most $0.044$ by Markov. Add (3) and the hard-event upper bound $0.950273$ in [the previous certificate](../cassidy_bias_20261231/witnesses.out). We retain its star, branch, reconstruction and designated-chart exclusions. Its separate Markov estimate for exceptional stars is unnecessary here, since (6) gives the stronger global count directly. The total is below one. This proves existence of the promised placement, with at most 154 moved misses and at most 163 unchanged readings. As before, 39 visible matched pairs use only the hard star exclusions, and every branch has at least twelve visible sites by the hard branch exclusion and the deterministic untouched cut.

## Connectivity after arbitrary branch deletions

Delete $b\le5$ retained branches, and let $W'$ be the surviving favorable centers, of size at least $2422-56b$. There are still at most $2968-2422=546$ nonfavorable sites in the surviving population. Suppose a union $A'$ of components has $3\le s=|A'|\le |W'|/2$. Let $r_i$ be the numbers of classes used by $A'$ in the five coordinates, $r=\sum_i r_i$, and let $r_0$ count used branch classes. For three distinct sites each pair agrees in at most one coordinate, so $r\ge15-3=12$. At $r=12$ we need $r_0\ge2$, since three in one branch have distinct labels in every other coordinate.

Every projection of sites onto two coordinates is injective. Thus the complementary part $W'\setminus A'$ uses at least $5\sqrt{|W'|/2}$ coordinate classes in total by multiplying the ten pair bounds and applying arithmetic-geometric mean. Its classes are disjoint from those of $A'$. Consequently
$$
   (277-b-r)^2\ \ge\ 25\left\lfloor(2422-56b)/2\right\rfloor .
$$

Among surviving sites the branch classes have size 56 and the other classes have size $53-b$, since each other class meets each retained branch exactly once. Count the union of the chosen classes **outside** $A'$. It consists of nonfavorable sites. Sum class sizes after subtracting the $5s$ incidences on $A'$. Subtract pair intersections, summing at most $\sum_{i<j} r_i r_j-10s$ outside $A'$ by the same injectivity. Since $\sum_{i<j} r_i r_j\le2r^2/5$ and $5s\ge\max(15,r)$, the resulting lower bound is
$$
             (53-b)r+(3+b)r_0-\lfloor 2r^2/5\rfloor+\max(15,r).
$$
Its minimum over the displayed budgets is 550, exceeding 546. This excludes the proposed union of components. If the largest component omitted at least three surviving centers, one could choose such a union, grouping components of size one or two if necessary. Thus one component contains all but at most two, even after the branch deletions.

**Reproduction.** Run `python3 -B branchcheck.py | diff -u branchcheck.out -` in this directory. The [output](branchcheck.out) records the exact probability bounds, integer endpoint tests and 567 cut comparisons. The argument concerns the fixed labeled erasure problem. The placement can depend on the reference graph and the readings are exact real numbers.
