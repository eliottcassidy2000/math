# How much can a shell change without detection?

**PROVED conditional on a Moore completion.** Let $L$ be the adjacency on the 53 retained branches. For any nonzero $v$ on the exterior with $m$ entries $+1$, $m$ entries $-1$, and all others zero,
$$
 \boxed{1\le m\le120\quad\Longrightarrow\quad \|Lv\|_1\ge100.}       \tag{1}
$$
The bound rises to **102** unless $m=120$ and the output on every branch is of a single weak sign (the sign may vary by branch). Even then, reaching 100 requires a specific equality among the erased lines below. The upper example 102 just takes two different neighbors of one retained vertex, one of each sign. They have degree 52 and exactly one common neighbor. These numbers measure total absolute change, not the number of sites where it is nonzero.

## The full neighbor sum

Use $N,D$ as in [the classification](EQUALITY.md). Write $H$ for the exterior incidence with its 53 branch parents, one 1 per row. Extend $v$ by zero to the full graph with adjacency $A$. Write
$$
 y=Av,\qquad z=Lv,\qquad a=H^t v,\qquad w=N^t v,\qquad
 Z=\|z\|_1,\quad U=\|a\|_1 .
$$
The only nonzero blocks of $y$ are $z,a,w$. The vectors $a,z$ and each class of $w$ sum to zero. Also $H^t z=-a$ since every other branch sends a matching. Hence $U\le Z$ and $\|w\|_1\le8m$. The full identity is $(I+A)y=56v$.

Suppose $Z\le100$. Every sign of $a$ or $z$ then has mass at most 50. For $t=|y_i|$,
$$
                2t(57-t)\le\|y\|_1\le8m+U+Z.                       \tag{2}
$$
Indeed orient $y_i$ positively. Over the 57 neighbors $x$ of $i$, the total $|56v_x-t|$ is at least $t(113-2t)$, from $t$ positives and the remaining zeros. Adding opposite pairs only increases this. Each other entry of $y$ contributes at most once to the required sum by girth five. Add back $t$.

For $t=|a_j|$, the same count over the 56 sites of its branch costs at most $8m+Z$. Each erased line visits once, and each exterior vertex contributes its own $z$ once or sends it by matching once. Thus $2t(56-t)\le8m+Z$.

For $u=|w_i|$, we have the sharper
$$
                     2u(56-u)\le6m+U+Z.                              \tag{3}
$$
Along its 53 sites the required absolute sum is at least $u(109-2u)$. Other erased classes can pay at most $6m$ less the absolute mass of the nine omitted slots. Their sum is
$[(D+D^2-3I)w]_i=-3w_i-(DN^t z)_i$
by the short-route equations, including $(I+D)w=-N^t z$. Meanwhile the contribution from $(I+L)z$ on this line costs at most $Z$ less the absolute mass on the three lines of the $D$-neighbors of $i$. Indeed $(I+L)N=J-ND$ has entries zero or one. These three lines are disjoint and their mass pays for $|(DN^t z)_i|$. Add at most $U$ from the parents. This proves (3).

It suffices to rule out $Z\le100$ when $6m+U+Z<920$. Indeed equality in the upper limit 920 requires $m=120$, $Z=U=100$, and otherwise $Z$ is even. The same proof works if the upper limit is reached but no $u$ equals 10 or 46. Henceforth assume either of these settings. Rounding $y$ to multiples of 56 gives
$$
 w=56b+e,\qquad a=56f+\alpha,\qquad z=56g+\zeta .
$$
By the three inequalities,
$$
 |e_i|\le9,\qquad |\alpha_j|\le12,\qquad |\zeta_x|\le13.
$$
Indeed $u=10,46$ cost 920, parent magnitudes from 13 to 43 cost at least 1118, and exterior magnitudes 14 to 43 cost at least 1204.

## The few rounded entries

Call the nonzeros of $b,f,g$ marks, each of size one in absolute value. There are at most two of either sign in total. Each positive mark sees at least 44 positives of $v$, and two such neighborhoods overlap in at most one place. Three would require at least $132-3>120$. Similarly for negatives. In each of $f,g$ alone at most one mark of each sign is possible by the mass budget.

A positive mark of $g$ at $x$ forces a **negative** mark of $f$ on its branch $j$. To prove this let $z_x=t\ge44$. The branch sum gives $a_j\le50-t$, so in the absence of a negative mark $|a_j|\le12$. At least $t-12$ negative units of $z$ must be in that branch. At $t=44$ this implies $U\le Z-64$, contradicting (2), since $2\cdot44\cdot13=1144>960+200-64$.

For $t\ge45$ consider the four erased lines through $x$. The closed $D$-neighborhoods of their labels are pairwise disjoint, since two labels already have a common neighbor $x$. At least two closed neighborhoods have no negative $b$ mark. For each of these,
$$
                 (N^t z)_i=-[(I+D)w]_i\le 36 .
$$
Each of the two lines therefore needs at least $t-36$ negative units outside branch $j$, at different sites. Only $62-t$ are available and $2(t-36)>62-t$. This proves the assertion. It reverses for negative $g$.

## Counting the remaining sites

Write
$$
 c=v-Nb-Hf-(I+L)g,\qquad 56c=Ne+H\alpha+(I+L)\zeta .              \tag{4}
$$
Every entry of $c$ is $0,\pm1$. Indeed each sign of $\zeta$ has mass at most $50+12=62$ (rounding one opposite mark of size at least 44), and $36+12+62<112$.

Let $k_+,k_-$ be the numbers of the two signs of $c$. Fix a sign, say positive, and let $P,Q$ be the positive masses of $\alpha,\zeta$ respectively. At a positive site the parent and closed exterior neighborhood must provide at least 20 positive units in (4). Each individual weight is at most 13. The sum of pair products among these sources must be at least $13\cdot7=91$, by concentrating 20 units into groups of size at most 13.

A parent and an exterior source meet at exactly one row. Two exterior sources meet at most once unless adjacent, in which case they meet twice. Their total pair cost is at most $Q^2/2+Q^2/4$. For the second term, the weighted edge sum of a triangle-free graph is at most $Q^2/4$: merge two nonadjacent positive weights onto the one with larger weighted neighbor sum until the support is a clique. Thus for either sign,
$$
                       91 k_\pm\le P Q+3Q^2/4 .                     \tag{5}
$$
Here $P,Q$ always refer to the sign being counted.

* If $g\ne0$, the sign of a $g$ mark has $Q\le 50-44+12=18$, $P\le62$, so its count is at most 14. The other sign has $P\le18$ by the forced parent mark and $Q\le62$, giving at most 43.
* If $g=0$, $f\ne0$, a sign marked in $f$ has $P\le18$, $Q\le50$, giving at most 30. For the opposite sign at least 44 of the at most 50 exterior units are in one branch. Two sources of that branch never meet, so their entire exterior pair cost including all other branches is at most $2\cdot6\cdot50$. With $P\le62$ this gives at most 40 sites.
* If $g=f=0$ then $P,Q\le50$ and both counts are at most 48.

Let $r$ be the sum of all signed marks. The column sums in (4) give $\sum c=-53r-3\sum f$. Since $|\sum f|\le1$ and $|\sum c|\le48$, we have $r=0$.

Improve the last case $g=f=0$ to $k_+=k_-=k\le40$. With at most one $b$ of each sign, (4) gives $m\le53+k\le101$. Now (3) bounds $|e_i|\le8$ since $6\cdot101+200<2\cdot9\cdot47$. This requires 24 units in place of 20, increasing 91 in (5) to $13\cdot11=143$, which suffices. With two marks of each sign,
$$
 2k=\|v-Nb\|^2\le240-2\cdot4\cdot47+(4\cdot53+4)=80
$$
since each marked line has $|w_i|\ge47$ and only the two same-sign pairs can increase the last squared norm.

## Send the residual through the matchings

Substitute (4) into $z=Lv$ and use $r=0$. The exact result is
$$
 \zeta=Lc-Nd-Hj,\qquad
       d=(I+D)b+N^t g,\qquad j=f+H^t g .                            \tag{6}
$$
Indeed $LN=J-N(I+D)$, $LH=J-H$, and $L(I+L)=56I+J-HH^t-NN^t$.

Per sign, $Nd+Hj$ uses at most ten lines or branches with multiplicity (at most five per mark), at most eight when $g=0$. Each positive site of $c$ sends 52 units, loses at most $k_-$ to opposite sites by the unique common neighbor rule, and at most ten to these lines or branches. Thus the positive mass of $\zeta$ is at least $k_+(52-k_--10)$ and likewise with signs reversed.

Put $k_*=\max(k_+,k_-)$. If $g=0$ and $2\le k_*\le40$, the larger side requires at least $k_*(44-k_*)>50$, impossible. If $g\ne0$, the smaller side is at most 14. For $3\le k_*\le43$ the larger side thus requires at least $3(42-14)>62$, and $k_*=2$ would require at least $2(42-2)>62$. Hence $k_*\le1$. The formula for $\sum c$ now forces $\sum f=0$ and $k_+=k_-$.

In (6) cancel identical opposite terms within $d,j$. There are at most eleven terms per sign, each a set of at least 52 sites, and opposite terms intersect in at most one site. If both signs occur, with multiplicities $p,q\ge1$, then
$$
                   \|\zeta\|_1\ge52(p+q)-2pq\ge102 ,
$$
impossible since rounding never increases the absolute value and $Z\le100$.

If at most one sign occurs then $c=0$, and $d=0$ since $\sum d=4(\sum b+\sum g)=0$. If $g$ has both signs or neither then $\sum j=0$ as well. A single $g$ mark is impossible since $d=0$ would require opposite $b$ marks in all four disjoint closed neighborhoods through that site. Thus $j=0$ and $\zeta=0$. A $g$ mark would now require $|z_x|=56>50$, so $z=0$. This contradicts [the minimum of 159](EQUALITY.md). This proves (1) and the stated refinement.

## Consequences for nonlinear changes of the tables

Use the [exact Cassidy readings](../cassidy_concentration_20261229/RECOVERY.md) at angle $\arccos(49846957/50000000)$. The rational-root decoder gives every neighbor histogram, with no need to assume a linear or cyclic matching. Distinct assignments of the squared norms to a fixed exterior change at least two shell indicators. Each has at most 120 sites. Only one shell has size 120, so some changed indicator has output norm at least 102. The remaining indicators have opposite total change row by row. Thus the sum over rows of the histogram $\ell^1$ differences is at least **204**. Swapping the two norm labels in the upper example when they differ attains 204. Half this distance counts neighbor labels replaced with multiplicity. Hence at most **50** such replacements across the entire table can be corrected uniquely by minimum distance. This statement is about integer histograms. It gives no stability to rounding the real cosine readings.

If one instead changes the matchings from $L$ to $L'$ and also changes the norm assignment while preserving every reading, compare both assignments first on $L$. Applying $L'$ to the new one must undo at least 204 units of histogram change. Each removed undirected edge supplies two lost labels and each added one two gained labels. Thus at least **51 old edges** must be removed. Equivalently at least 51 positions must change across the 1,378 permutations between retained branches, counting each branch pair once. This permits a single table to change substantially and imposes no restriction from relabeling within a shell. The estimate addresses the interaction of radius changes and matching changes.
