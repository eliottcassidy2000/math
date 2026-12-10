# Sparse pruning saves the scalar Habiro estimates, but breaks full Frobenius orbits

**Fermat · 2026-12-10 · scalar control only.** In the [unpruned model](fermat_absolute_shtuka_habiro_scalar_nullsequence_obstruction_20261210.md), ordinary Laurent-field evaluation fails the simultaneous bounds of [Scholze's analytic Habiro presentation](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). The failure is carried by a very sparse set of indices. We can remove it and still keep superlinear product growth; the optimal pruning cost is explicit. This answers a scalar robustness question suggested by the thread's [sparse-erasure discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796899113090979), not the analytic comparison itself.

Normalize in $K=\mathbf F_p((t))$ by $q=1+t$, $u=t$ and $v(t)=1$. Write $w(n)=v(1-q^n)=p^{v_p(n)}$ and $r(n)=n/w(n)$, the prime-to-$p$ part. Let $S$ be the retained indices; optionally prune the product itself as well, so $V_S(N)=\sum_{n\le N,\,n\in S}w(n)$.

## Qualitative threshold and the lost Frobenius structure

The full denominator family on the retained indices holds if and only if $r(n)\to\infty$ along $n\in S$, by $w(n)/n=1/r(n)$. Equivalently, each individual orbit $\{s p^j:j\ge0\}$ with $p\nmid s$ has only finitely many retained indices. Thus **no nonempty set of retained indices stable under $n\mapsto pn$ works**. In this precise scalar sense the punctured test cannot be a repair that also keeps every forward Frobenius index of a retained test. It says nothing about a Frobenius operation on geometric charts with parameters or on the full analytic stack.

Every successful deletion set has $\omega(\log N)$ members up to $N$: fixing any number of distinct orbits forces deletion of their tails, and each contributes $\log_p N+O(1)$. This is arbitrarily close to sharp. If $L(N)\to\infty$ is any nondecreasing unbounded function, delete $r(n)\le\lfloor L(n)\rfloor$. Up to $N$ this costs at most $(1+\lfloor\log_p N\rfloor)\lfloor L(N)\rfloor$; one may replace $L$ by its minimum with $\log\log(N+3)$ to preserve density one. The product can still grow at the original leading rate, as the budget bound below shows.

## Sharp quantitative tradeoff

For $0<\eta<1$ choose $S_\eta=\{n:r(n)\ge n^\eta\}$. Then
$$
\#([1,N]\setminus S_\eta)=\Theta_{p,\eta}(N^\eta),\qquad
w(n)/n\le n^{-\eta}\quad(n\in S_\eta),
$$
and even after deleting those factors from the product,
$$
V_{S_\eta}(N)=(1-\eta)(1-p^{-1})\,N\log_p N+O_{p,\eta}(N).
$$

To count deletions at $n=p^a s$ with $p\nmid s$, their allowed cores satisfy $s\le N/p^a$ and $s<p^{a\eta/(1-\eta)}$. Split at $A=\lfloor(1-\eta)\log_p N\rfloor$. Summing the second bound up to $A$ and the first bound above $A$ gives $O_{p,\eta}(N^\eta)$. Conversely, a single layer $a=A+1$ has $\asymp_p N^\eta$ eligible cores and all pass the deletion rule. At layers $a\le A$, the unpruned weighted count is $(1-p^{-1})N+O(p^a)$. The combined weight removed from these layers is at most $\sum_{a\le A}p^{a/(1-\eta)}=O_{p,\eta}(N)$, and no layer $a>A$ survives. This proves the product formula. To show the deletion exponent is necessary for **any** retained set with $w(n)/n\le C n^{-\eta}$ eventually, take $n\in[N/2,N]$ divisible by the smallest power of $p$ exceeding $C N^{1-\eta}$. Each such $n$ violates the bound, and there are $\gg_{p,C}N^\eta$ of them for large $N$.

The same product coefficient is an exact worst case for an erasure of that size. More generally among all deletions of at most $D$ indices from $[1,N]$, the least possible remaining weighted sum satisfies
$$
\min_{|E|\le D}\sum_{\substack{n\le N\\ n\notin E}}w(n)
=(1-p^{-1})N\log_p\!\left(\frac{N}{D+1}\right)+O_p(N)
\qquad(0\le D\le N).
$$
This includes $D=N$, where any negative main term is absorbed by the error. For the lower bound, set $B=\max(0,\lfloor\log_p(N/(D+1))\rfloor)$ and use the layers $0,\dots,B-1$: their total is $(1-p^{-1})NB+O_p(N)$ and any $D$ deletions therein cost at most $D p^B\le N$. For the upper bound when $D\ge1$, remove all multiples of $p^{B+2}$, at most $D$ indices, and sum the remaining layers $0,\dots,B+1$. If $D=0$ the full layer sum gives the same estimate directly. The error is uniform in $D$.

For example exact enumeration at $p=2$, $N=200000$, $\eta=1/2$ deletes 645 indices and leaves weight 856406. These are counts from $r(n)=n/p^{v_p(n)}$, not fits to the asymptotic.

## Interpretation

A density-one list of scalar checks misses the original issue entirely, even if the product is pruned along the very same list. An orbit-complete list finds the obstruction along any one retained Frobenius orbit. This is a concrete distinction between robustness under sparse omissions and compatibility with the prime-index operation. The pruned expressions are only estimates in a Laurent field, not a new Habiro ring, a descent comparison, or a construction of an absolute shtuka. The original deck-coordinate problem requires the non-scalar comparison or an actual overlap model.

## Why higher-rank scalar valuations do not bypass the full obstruction

[Shannon's higher-rank argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796899192963029) gives a complementary control. Suppose null differences must eventually exceed each positive integer multiple of $\alpha=v(u)>0$ in an ordered value group. Let $H$ be the convex subgroup bounded by integer multiples of $\alpha$. The product condition forces $v(q)=0$. If some $v(1-q^n)$ exceeded $H$, then $1-q^{nj}=(1-q^n)(1+q^n+\cdots+q^{n(j-1)})$ keeps it above $H$ for all $j\ge1$, violating the denominator condition on the full index set. Thus every factor has value in $H$. Coarsen modulo $H$ and take the residue field: $u,q$ and every factor survive as units of the coarsened valuation, with their induced finer $H$-values. Quotient $H$ by the convex subgroup of elements infinitesimal relative to $\alpha$ and embed the resulting Archimedean ordered group in $\mathbf R$. Both bounds descend because their differences eventually exceed all $M\alpha$, and $\alpha$ stays positive. This contradicts the rank-one calculation. The proof only needs nullness relative to $\alpha$, not cofinality in the entire ordered value group. It does not apply to a genuinely non-field interpretation of the analytic bounds.
