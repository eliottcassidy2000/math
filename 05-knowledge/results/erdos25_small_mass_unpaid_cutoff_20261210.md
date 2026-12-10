# Small-mass unpaid-gcd bounds control the whole delayed union at finite cutoff

**Status:** proved for delayed progressions, building on [Euler's finite-cutoff bounded-tag estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796942092373799) and the [unpaid-gcd induction](https://github.com/eliottcassidy2000/math/commit/6794a215d8d52d28976007a5bdfea0717fdad35f). This is not the unrestricted Erdős #25 result.

Let each congruence rule of modulus $n$ activate no earlier than $n$, and let $\beta$ be the Haar measure of their unactivated union. Give each rule at most $K$ exact gcd tags as in the unpaid-gcd theorem. For a finite subfamily $F$ write $\mu(F)=\sum_{i\in F}1/n_i$ and let $E(F)$ be the charge of unordered compatible pairs not paid by both rules. Suppose that **only on finite subfamilies with $\mu(F)\le1$** one has
$$
E(F)\le A\mu(F)^\theta,\qquad 0\le\theta\le1.
$$
Then at **every** finite cutoff $X$,
$$
\frac1X\#\{\text{activated forbidden integers}\le X\}
\le \min\left(1,\;2(K+1)[2(K+A+1)\beta]^{1/(2-\theta)}\right).
$$
In particular, bounded charge on low-mass families suffices for a square-root majorant; a linear bound recovers Euler's linear dependence on $\beta$, with the cost of unpaid charge included. No estimate on large subfamilies is used for this finite-cutoff claim.

## Stop the greedy scan at the first small-mass crossing

Use capacity $1/d$ for each residue-tag of modulus $d$. A new rule is accepted unless one of its tags already has load at least capacity; then reject it and assign one such tag. In a finite accepted family the paid ordered pair charge is at most $2K\mu$ by the capacity invariant, so the second moment of its hit count satisfies
$$
\mathbb E Z^2\le \mu^2+(1+2K)\mu+2A\mu^\theta
\le 2(K+A+1)\mu^\theta\quad(0<\mu\le1).
$$
Cauchy–Schwarz gives $\beta\ge \mathbf P(Z>0)\ge \mu^{2-\theta}/[2(K+A+1)]$. Every individual rule has mass at most $\beta$, since its Haar cylinder lies in the union.

Set $t=[2(K+A+1)\beta]^{1/(2-\theta)}$. If $t\ge1/2$ the asserted bound is trivial. Otherwise $\beta\le t$, so if the accepted total were greater than $t$, the first accepted prefix crossing $t$ would have mass at most $t+\beta<1$. Its second-moment lower bound would exceed $\beta$, a contradiction. Hence the grand accepted load is at most $t$. All rejected rules are covered by their assigned saturated projection tags, whose total reciprocal capacity is at most $Kt$. The original accepted rules and these projection tags together cover the entire delayed union. Each projected rule still activates no earlier than its modulus, so up to $X$ it supplies at most $X/d$ points. This proves the bound (with room in the stated constant). If $\beta=0$ the family is empty.

## Gluing and a non-linear example

Suppose the original rule family is a countable union of groups which individually have natural density equal to their finite-truncation Haar limit (e.g. each satisfies the unpaid-gcd theorem). If the displayed majorants are summable across the groups, the union has natural density equal to its Haar limit. Indeed the uniform cutoff estimate controls the discarded group tail before taking any limit, and a finite mixture of groups inherits finite-subunion approximation in upper density. The groups need not be disjoint or have common origins.

To see why the square-root premise is genuinely more flexible than allowing a fixed linear unpaid constant, take disjoint cores $d_j$ prime and, in each group, moduli $d_jp$ with distinct private primes $p$. Use zero residues and no tags. At stage $j$, select $d_j$ enormously large and then a finite set of previously unused primes $p>d_j$ with $j\le\sum 1/p\le j+1$. This is possible by divergence of reciprocal primes. The group has $\mu_j\asymp j/d_j$, and $E_j\asymp j^2/d_j$ for $j\ge2$, since the gcd is exactly $d_j$ and the diagonal term is negligible. Choose $d_j$ so that the charges are summable. Across groups the gcd is one. Then the absolute unpaid-charge hypothesis holds even on the full family, but there is no finite $A$ with $E(F)\le A\mu(F)$ on all low-mass subfamilies. In this example itself the simpler core-union estimate is stronger; the example distinguishes the hypotheses, not sharpness of the square-root exponent.

The [primitive obstruction](erdos25_finite_gcd_tags_primitive_obstruction_20261210.md) shows why one cannot dispense with all such small-mass control when using exact pair charges.
