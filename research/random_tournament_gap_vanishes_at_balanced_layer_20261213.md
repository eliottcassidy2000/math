# In random tournaments the two balancing distances usually coincide

The [sharp worst-case additive gap](https://github.com/eliottcassidy2000/math/blob/5e0927dd1c3152698f01895a0d9e671b4ab1baa6/research/erdos_sharp_additive_gap_two_tournament_metagraphs_20261213.md) between one-arc and physical blue/black distance to the maximum-cyclicity layer is quadratic. In a **uniform labeled tournament**, for both parities, the opposite holds: the distances are equal with probability $1-O(e^{-c\sqrt n})$. In fact with that probability **every prescribed balanced score vector** can be reached using exactly half its score-vector $\ell^1$ discrepancy, using only arcs from surplus to deficit vertices. No extra transfer through an intermediate vertex is needed. The conclusion concerns score targets, not an arbitrary specified regular tournament with those scores.

Writing $L$ and $D$ for the physical and single-arc distances, respectively,
$
\frac{L}{n^{3/2}},\frac{D}{n^{3/2}}\longrightarrow\frac{1}{2\sqrt{2\pi}}
\quad\text{in probability.}
$

## The deterministic reduction: a capacitated rectangle test

Let $d_v$ be the original scores, and $s_v$ any balanced integer target vector with their sum. Its entries are all $(n-1)/2$ when $n$ is odd, and half $n/2$, half $n/2-1$ when $n$ is even. Write $P,Q$ for surplus and deficit vertices and $\alpha_x=d_x-s_x>0,\ \beta_y=s_y-d_y>0$ for their masses. Put $B=\sum_P\alpha=\sum_Q\beta$. Any arc reversal contributes at most one unit toward this balanced target discrepancy. A set of exactly $B$ direct reversals exists iff for every $X\subseteq P,Y\subseteq Q$,
$
e(X,Y)\ge\alpha(X)+\beta(Y)-B ,
$
where $e(X,Y)$ counts original arcs from $X$ to $Y$. This is max-flow/min-cut in the bipartite network with unit internal arc capacities. Using only nonempty neighbor sets would not suffice: each original arc can be reversed only once. If the rectangle test holds, reverse the selected arcs in any order; a donor never goes below target, a receiver never above target, and cyclic triangles never decrease.

Take the balanced vector minimizing $B$. The [physical score-transfer distance](https://github.com/eliottcassidy2000/math/blob/0dee06b84c470a709851f456c88864135502143a/research/heraclitus_blue_black_metagraph_exact_geodesic_to_balanced_peak_20261213.md) says $L=\min B$ (at even order this is $\max\{\sum(d_v-n/2)_+,\sum(n/2-1-d_v)_+\}$). Thus success of the direct network yields $D=L$. The random estimates below are uniform in $s$.

## Why every rectangle passes in the random model

Put $\mu=(n-1)/2$. There are absolute constants $c_0,c_1>0$ such that with failure probability $O(e^{-c_1 n})$, a positive fraction of vertices satisfy $d_v\ge\mu+\sqrt n/10$, a positive fraction satisfy $d_v\le\mu-\sqrt n/10$, and every vertex sends edges to at least $c_0 n$ of the latter and receives edges from at least $c_0 n$ of the former.

For details, choose a $[0,1]$-valued 1-Lipschitz ramp that vanishes on $t\le 1/5$ and equals one on $t\ge6/5$. The expectation of its sum on $(d_v-\mu)/\sqrt n$ is bounded below by a positive constant times $n$ by the binomial CLT; the negative-ramp counterpart has the same expectation. Changing one arc alters either sum by at most $2/\sqrt n$, so bounded differences gives the exponential failure bound for the two counts at the stronger $1/5$ margin. For any fixed vertex $v$, reveal the orientations not incident with $v$. The leave-one-out degrees differ from their full values by at most one. Thus on the stronger-margin event there are linearly many leave-one-out vertices in each tail at margin $\sqrt n/7$, which is more than $\sqrt n/10+1$ for all sufficiently large $n$. Conditional on the leave-one-out board, the incidences of $v$ to those fixed sets are independent fair bits. The event that such a set is large but has fewer than a fixed positive fraction of the requested incident arcs has probability $e^{-\Omega(n)}$. Union bound over $v$. The weaker tails in the statement are then genuine surplus and deficit, for any balanced $s$. In particular $B\ge c_2n^{3/2}$ for some absolute $c_2>0$.

Set $R=\epsilon n^{3/4}$, with fixed $\epsilon>0$ sufficiently small, and $t=\lceil n^{1/4}\rceil$. Two more events hold with combined failure $O(e^{-c\sqrt n})$:

- Every $|d_v-s_v|\le R$, simultaneously for balanced targets. This follows from the binomial tails for $d_v$ and $|s_v-\mu|\le1/2$.
- Every ordered disjoint pair $X,Y$ of sizes at least $t$ has $e(X,Y)\ge |X||Y|/4$. For sizes $a,b$ the binomial lower-tail failure is $e^{-\Omega(ab)}$, whereas there are at most $n^{a+b}$ pairs. Use $ab\ge(t/2)(a+b)$ to sum the bounds.

Consider a rectangle with positive right-hand side. If $|X|<t$, then $\beta(Q\setminus Y)<\alpha(X)\le R|X|$, so at most $Rt$ vertices of $Q$ lie outside $Y$. Each $x\in X$ has at least $c_0 n$ edges to deficit vertices. If $\epsilon$ is small enough, at least $c_0n-Rt>R$ remain in $Y$ for all large $n$. Hence $e(X,Y)>\alpha(X)$, as required. If $|Y|<t$ argue with incoming edges from surplus vertices. If both sizes are at least $t$ and their maximum is at least $4R$, density gives $e(X,Y)\ge R\min\{|X|,|Y|\}$, already an upper bound on the right-hand side. In the remaining case $\alpha(X)+\beta(Y)<8R^2<B$ for sufficiently small $\epsilon$, contradicting positivity. This proves the claimed simultaneous bound.

## Size of the common distance

Let $Z=\frac12\sum_v|d_v-\mu|$. For distinct $v,w$ the two absolute deviations are uncorrelated: condition on the shared arc $vw$; the two remaining degree sums use disjoint bits, and their conditional means after taking absolute deviation from $\mu$ do not depend on the shared arc, by binomial reflection. Thus $\operatorname{Var}(Z)=\frac n4\operatorname{Var}|\operatorname{Bin}(n-1,1/2)-\mu|=O(n^2)$. The normalized binomial absolute first moment tends to its Gaussian value (uniform integrability follows from the second moment), giving $\mathbf E Z\sim n^{3/2}/(2\sqrt{2\pi})$. At odd order $L=Z$; at even order each balanced vector differs coordinatewise from $\mu$ by $1/2$, so $|L-Z|\le n/4$. The stretched-exponential equality probability transfers the limit to $D$. This contrasts random scores and arcs under the labeled product law with extremal three-block boards and is not a claim for uniform unlabeled classes.
