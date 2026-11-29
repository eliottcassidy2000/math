# Conjectures.io overnight, first pass: affine congruence covers and pentagon cuts

Two partial cases. Neither closes the project's general target; these are paper proofs, not Lean submissions.

## Erdős 25: finitely many rational charts for delayed congruences

[Catalog target](https://conjectures.io/problems/erdos25-erdos-25). Write $U_i=\{x\ge n_i:x\equiv a_i\bmod n_i\}$. The problem asks for logarithmic density of the complement of their union. Below, finite exhaustion means that the upper logarithmic density of the union minus its first $m$ sets tends to zero as $m\to\infty$.

**Claim.** The union has finite exhaustion if there is a finite list of pairs $(q,b)\in\mathbb Z_{>0}\times\mathbb Z$ such that for every $i$ at least one pair satisfies $q a_i\equiv b\bmod n_i$. In particular its logarithmic density is the limit of the periodic finite-union densities. Neither a reciprocal-summability hypothesis nor pairwise coprimality of the moduli is needed.

**Proof.** First drop each activation $x\ge n_i$. A family admitting finite exhaustion before activation also admits it after activation: compare the first $m$ undelayed and delayed sets and discard their finite difference. It is enough to prove the assertion for one chart, because finite unions of upper-logarithmic-density approximations retain that property.

Fix $(q,b)$. For each prime $p\mid q$, all chart classes with $v_p(n_i)\ge M$ lie in the solutions to $qx\equiv b\bmod p^M$. For $M>v_p(q)$ these are empty or a single class modulo $p^{M-v_p(q)}$. Thus all high-valuation moduli together cost at most $\sum_{p\mid q}p^{v_p(q)-M}$ in upper logarithmic density.

For the remaining moduli write $n_i=s u_i$, where $s$ is supported on primes dividing $q$ and $(u_i,q)=1$. There are finitely many $s$ once $M$ is fixed. Partition further by the value $a_i\bmod s$. In each slice with residue $a$, the undelayed union is exactly
$$
\{x\equiv a\bmod s\}\cap\{x:qx-b\in\mathcal M(\{u_i\})\},
$$
up to finitely many $x$ where $qx-b\le0$. Here $\mathcal M$ is the set of multiples. Indeed $q$ is a unit modulo $u_i$, and $s,u_i$ are coprime.

The [Davenport–Erdős theorem](https://renyi.hu/~p_erdos/1936-04.pdf) gives finite exhaustion for sets of multiples from their divisors: the logarithmic density is the increasing limit of finite-union densities. Pullback by $x\mapsto qx-b$ multiplies upper logarithmic density of an error set by at most $q$: replace $1/x=q/(qx-b+b)$ by $q/(qx-b)$ at a summable error and sum over the subset of positive integers obtained by the injection. Restricting to a progression can only decrease error. Approximate the finitely many slices, then send $M$ to infinity. This proves the claim.

This supports cases not modeled by a single integer translate. For example, take every odd prime modulus and the inverse of 2 as residue. Here the chart is $2x\equiv1$, the reciprocal sum diverges, and no fixed integer $a$ can represent infinitely many of these residues since any representing prime divides $2a-1\ne0$. Their union has density 1, already certified by finite CRT products.

**Two robustness facts.** Countably many rational charts still suffice if the sum of reciprocals of the moduli not captured by the first $J$ charts tends to zero. Indeed a delayed class has at most $2X/n_i$ hits up to $X$ if $n_i\le X$, and none otherwise; natural upper density bounds logarithmic upper density via summation by parts. Also, if residues are chosen independently and uniformly and $\sum_i 1/n_i=\infty$, then almost surely the complement has *natural* density zero: the expected finite-union complement density is $\prod_{i\le m}(1-1/n_i)$, by linearity on the finite least-common-multiple period, regardless of overlaps between moduli. The complement density decreases with $m$ and its limit has expectation zero. The delayed complement is bounded in upper natural density by each finite periodic complement, since activating finitely many classes changes only finitely many sites. In the convergent case the reciprocal-tail bound gives natural density for every assignment. Thus independent random choices of residues cannot produce counterexamples.

**Transfer from the repo.** As in the Collatz offset dictionary, a finite local guard (here the denominator-prime shell and one residue within it) isolates a global class of integers. The density input applies to the unguarded multiplicative part, and an explicit error estimate justifies restoring the guard. A next target is a congruence $F(a_i)\equiv0$ with $F$ a product of linear factors, where the prime factors of a single $n_i$ may be assigned to *different* roots; this demands joint logarithmic control for correlated divisors of multiple affine forms and is not covered by the claim.

## Erdős 23: absorb an arbitrary small extension of a complete pentagon blow-up

[Catalog target](https://conjectures.io/problems/erdos23-erdos-23): a triangle-free graph on $N=5n$ vertices should have a bipartite subgraph after at most $N^2/25$ deletions. The complete balanced $C_5$ blow-up is the standard equality example (see also [the rooted MaxCut approach](https://arxiv.org/abs/2606.28041)). The following result treats unknown edges among and incident to satellites, without presuming the resulting graph is a $C_5$ blow-up.

**Claim.** Suppose a triangle-free graph contains a complete $C_5$ blow-up with five nonempty core classes. If the number $s$ of outside vertices is at most one fifteenth of the size $a$ of the smallest core class, then at most $N^2/25$ deletions suffice. In particular a balanced complete core allows $s\le N/76$.

**Cut distribution lemma.** For a complete pentagon blow-up with normalized class masses $w_i$, there is a distribution on its five cuts (cut all successive-class pairs except one) giving every cut probability at least $2/15$ and expected uncut edge mass at most $1/25$. Choose the uniform cut with probability $2/3$ and otherwise omit a pair with least product. To prove the bound, write $e_i=w_iw_{i+1}$ and let $t=\min_i(w_i+w_{i+1})\in[0,2/5]$. We have $\min e_i\le t^2/4$. Also every pair sum $z_i=w_i+w_{i+1}$ lies in $[t,1-t]$ since there is a disjoint successive pair. Hence $z_i^2\le z_i-t(1-t)$ and
$$
\sum_i e_i\le \min\{1/4,(2-5t+5t^2)/4\}.
$$
The first bound is Motzkin–Straus for $C_5$: move the weight on any two nonadjacent positive sites onto the one with larger weighted degree without lowering the objective, until the support is a clique of size at most two. The resulting expectation is at most $(2/15)\min\{1/4,(2-5t+5t^2)/4\}+t^2/12$. The two pieces meet at $t_0=(5-\sqrt5)/10$. The lower piece increases through $t_0$ and is strictly below $1/25$ there (its value is $1/30+t_0^2/12$). The upper piece is convex, so check its endpoints $t_0$ and $2/5$; the latter gives equality.

**Absorption proof.** Each outside vertex touches an independent set of core classes and hence at most two; a pair has a common neighboring type on the pentagon. Assign a type compatible with all its core contacts, choosing either adjacent type for a single touched class and any type if none. Call an outside vertex good if it contacts strictly more than half of each of the two core classes adjacent to its assigned type. Core vertices themselves have all such contacts. Two good vertices of equal or nonadjacent types have a common core neighbor, since their types share a neighboring class and their more-than-half sets intersect there. They cannot be adjacent. Thus every edge between incompatible types is between two outside vertices and is incident to at least one bad vertex. There are at most $sB$ such edges, where $B$ is the number of bad vertices.

Compare to the complete blow-up with the new type sizes. Each bad vertex is missing at least $a/2$ edges into the core of an adjacent type; those missing edges are distinct across bad vertices. Use the cut distribution lemma on the new weights. The missing edges lower the expected uncut count by at least $(2/15)(a/2)B=aB/15$. Incompatible edges increase it by at most $sB$. The assumed inequality cancels this cost. Some cut thus leaves at most $N^2/25$ edges uncut. This is constructive: assign types, evaluate five cuts, take the best.

**Transfer from the repo.** This is a pentagon-core decoder, analogous to the five boundary classes in the [degree-57 Moore pentagon ledger](../moore_pentagon_residual_spectrum_20261128/README.md). The complete core forces admissible types by independence; a contact majority then makes incompatibility impossible unless a vertex has already paid for it with missing contacts. The cutoff $a/15$ is sufficient, not claimed sharp. The proof depends on the core being complete; incomplete cores require a separate accounting of core errors and of common-neighbor intersections.

The standalone `node replay.js` checks the cut-distribution inequality on all 2,118,759 ordered five-part size lists of positive total through 45. The only equality lists checked were exactly balanced (nine totals).
