# Equal-rate inflation of the two-edit witness misses almost all septuple targets

**PROVED with a finite-exact input.** Start with the 13-site circular $-17$ shadow at displacement 39. Keep the two physical reversals $5\to10$ and $12\to11$. Choose any nonempty subset of the nine other sites and replace every chosen site by a transitive chain of the same length $m$. Take the union over all 511 choices and all $m\ge1$. The set of integers $k$ for which these tournaments attain $7(2^k+1)$ has **upper natural density zero**. The same conclusion holds after adding the 26 families formed by inserting one new transitive block anywhere on the signed projective circle, with either lift, while retaining all 13 original sites and both edits. The original $m=1$ witness gives $k=16$. [The chronological tournament and exact edit square](../shadow_entropy_prescribed_switch_20261202/DISTANCE.md)

The obstruction comes from how a spanning path can revisit growing blocks. A cyclic triangle among those blocks permits factorially many visits. Transitive growing blocks yield an exact finite sum of exponentials. Such a sum can cover a positive-density set of septuple powers only by satisfying an exact identity at every positive chain length.

## Simultaneous inflation

Let $T$ be any finite tournament and $S$ a nonempty subset of its vertices. Replace each $x\in S$ by a transitive chain of $m$ labeled vertices. Keep every comparison between distinct blocks as prescribed by $T$. Denote the number of directed Hamiltonian paths of the resulting tournament by $h(m)$.

**PROVED.** If $T[S]$ has a directed triangle, then $h(m)\ge (m!)^3$. For three blocks $X\to Y\to Z\to X$, order the $m$ members of each independently. Interleave the three orders as $X_1,Y_1,Z_1,X_2,Y_2,Z_2,\ldots,X_m,Y_m,Z_m$. Every resulting sequence is a directed Hamiltonian path on the three blocks. An induced path extends across an extra site by insertion at an end or at a change of comparison along the path. Choosing one insertion per extension gives an injection, since restricting the extended path recovers the original sequence.

If $T[S]$ is transitive, there are nonnegative integers $A_{\boldsymbol r}$ depending only on the finite template such that for every $m\ge1$
\[
h(m)=\sum_{\boldsymbol r} A_{\boldsymbol r}
          \prod_{x\in S} r_x!\,{\left\{\begin{matrix}m\\r_x\end{matrix}\right\}} .
\]
The braces are Stirling numbers of the second kind. To construct a term, order the fixed sites $T\setminus S$. In each gap between them or at an end, choose the subset of growing types that occur there. Those types must follow their unique transitive order, and the used endpoints must obey the comparisons across each boundary. An empty gap must also obey the comparison between adjacent fixed sites. Require each growing type to occur in at least one gap and let $r_x$ be its number of occupied gaps. The coefficient $A_{\boldsymbol r}$ counts precisely these admissible choices. Splitting the $m$ labeled sites of $x$ among its $r_x$ ordered nonempty gaps is a surjection, with one increasing path in each part. This realizes the product and gives a unique decomposition of each path. The case $S=T$ uses one gap and the same argument.

By inclusion-exclusion,
\[
r!\,{\left\{\begin{matrix}m\\r\end{matrix}\right\}}
   =\sum_{j=0}^r(-1)^{r-j}\binom rj j^m .
\]
Consequently $h(m)=\sum_{j=1}^{R} c_j j^m$ with integer coefficients. The largest occurring base is exactly
\[
R=\max_{A_{\boldsymbol r}>0}\prod_{x\in S}r_x .
\]
Each term with that product contributes positively to $c_R$ by taking the leading power from every factor. All other choices of powers give a smaller base.

The same calculation handles prescribed unequal integral rates. Give type $x$ a chain of length $a_xt+b_x$ with integers $a_x\ge1$, $b_x\ge0$ and $t\ge1$. Each product of surjections expands into integer multiples of $(\prod_x j_x^{a_x})^t$, with fixed factors $\prod_x j_x^{b_x}$. The largest base is $\max_{A_{\boldsymbol r}>0}\prod_x r_x^{a_x}$. If the growing types have a cyclic triangle, each of its three chains contains at least $t$ vertices, giving the lower bound $(t!)^3$.

For a single growing site $x$, this specializes to the inherited maximum visit degree $R=1+\nu(x)$, where $\nu(x)$ is the matching number of the bipartite graph of arcs from an out-neighbor of $x$ to an in-neighbor. Between consecutive visits to the growing type, an excursion must contain one such crossing arc. Distinct excursions are vertex-disjoint. Conversely a matching of size $\nu$ supplies $\nu$ excursions between $\nu+1$ distinct copies of $x$. Path insertion places the remaining ordinary vertices while preserving the separations. The matching formula and its exact factorization when $\nu=1$ are prior results. [One-return star surgery and its S303/S315 lineage](../session317_exact_anchor_atlas_20261113/ONE_RETURN_STAR.md)

## When a finite collection can cover every exponent

**PROVED.** For each fixed equal-growth template, or fixed unequal-rate ray as above, its attained exponents $k$ either have upper density zero or arise from an identity
\[
                h(m)=7(2^{a m+b}+1)\qquad(m\ge1)
\]
with integers $a\ge1$ and $b\ge0$. Therefore any **finite** collection of such templates covering all sufficiently large $k$ must contain identities whose exponent progressions $a m+b$ already cover all sufficiently large integers.

For cyclic growing types, $h(m)\ge(m!)^3$ implies that the exponent range $k\le K$ can be hit by at most $O(K/\log K)$ values of $m$. For transitive growing types use the exponential sum above. If $R=1$ the height is constant. For $R>1$, on any sequence of hits we have $k=m\log_2 R+O(1)$.

Suppose $R$ has an odd prime factor. If infinitely many pairs of hits were separated by a bounded positive difference in $m$, we could choose a fixed difference $d$. Their height ratios tend to $R^d$. Their differences in $k$ stay bounded, so on a further subsequence they are a fixed integer $e$. The ratios of the septuple targets tend to $2^e$, contradicting the odd factor. Thus gaps in $m$ between hits tend to infinity, which gives upper density zero in both $m$ and $k$.

If $R=2^a$, a hit satisfies $k-am\to\log_2(c_R/7)$ along any unbounded hit sequence. These are integers, so infinitely many hits require them to be eventually constant, say $b$. The positive integer $c_R=7\cdot2^b$ forces $b\ge0$. Subtract the proposed identity. A nonzero sum of distinct positive integer powers has eventually the sign of its largest nonzero coefficient. Infinitely many zeros therefore force the identity for all $m\ge1$. Finally a finite union of arithmetic progressions eventually has a periodic complement. If the complement is nonempty at arbitrarily large indices it has positive density, which the remaining zero-density templates cannot cover.

## Exact evaluation at the 13-site witness

A chain may replace an untouched site in a circular parent by placing its members consecutively at the same lift, inheriting every external comparison. Each edited parent still differs in exactly the same two entries of the tournament's list of unordered pairs. Applying the substitutions after both edits gives the same board. The labeled raw cuts determine the parent up to converse; the projective slots, counts and the target-height test are unchanged by converse. This recovers growth information from the raw cuts together with the two edit addresses. [Signed-circle reconstruction](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

The 511 choices split as follows. The cyclic column counts choices whose induced subtournament contains a directed triangle.

| Number of growing sites | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Transitive | 9 | 36 | 69 | 81 | 61 | 29 | 8 | 1 | 0 | 294 |
| Cyclic | 0 | 0 | 15 | 45 | 65 | 55 | 28 | 8 | 1 | 217 |

For all 294 transitive choices the replay duplicates every chosen site once and counts paths by an independent subset DP on the resulting board. The heights $h(2)$ range from **1,612,527** to **87,024,767,843**. Exactly 45 are divisible by seven. None satisfies $h(2)=7(2^k+1)$ for any $k$. Thus every proposed exact identity already fails at $m=2$. The theorem on exponents covers the 217 cyclic choices directly.

For context, the single-site visit bases on the edited board in chronological order are $(5,4,4,4,4,4,4,4,4,4,5,4,6)$. Extending the calculation to the four edited endpoints describes inflation of the **finished** board at those sites. Cloning a changed endpoint this way may replicate the edit across multiple copies. The 511-choice intervention theorem uses only the nine untouched sites.

A new block has 13 possible gaps in the projective ordering and two possible lifts. For each placement add one site $x$ with its signed-circle comparisons to the original 13, keeping both edits. Inflating $x$ then gives the entire family for that placement. The visit bases of these 26 families are $4$ in 15 cases, $5$ in six, $6$ in three, and $7$ in two. None of their one-copy heights is a septuple target. This rules out an exact identity at $m=1$ and proves the stated density result for their union.

The witness-specific conclusion allows isolated larger exponents. It covers a fixed subset growing at one common rate and fixed placement/lift for each added-block family. The general identity test also applies to any specified integral affine growth ray, but the finite census here checks equal doubling. Unequal sizes varying independently, new exponent-dependent templates, and different choices of the two physical edits are separate questions.

Build and run the [finite-exact replay](growth_check.cpp) from this directory.

~~~sh
c++ -O3 -std=c++17 growth_check.cpp -o /tmp/septuple-growth
/tmp/septuple-growth
~~~

The largest DP uses 21 sites. Directed path counts here fit in unsigned 64-bit arithmetic. For any tournament on $n$ sites, independently swapping the vertices in disjoint consecutive pairs partitions all permutations into sets of $2^{\lfloor n/2\rfloor}$, of which at most one satisfies every such forward comparison. This bounds each path count by $n!/2^{\lfloor n/2\rfloor}$, below $2^{64}$ through order 21.
