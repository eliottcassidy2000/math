# A formal zero-total view changes the simultaneous Pollock exponent

**Status:** a selection theorem for the existing $p>5$ local factors, not an integer representation result. Extends [Euler's distinct-nonzero-address argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796942464650879) and uses [Shannon's single-view window and Haar estimates](shannon_pollock_haar_sharp_tail_and_window_extremes_20261210.md).

Take one formal zero-total view $V_0=6(n+h_0)$ and a fixed collection of nonzero totals and integral shifts $V_i=6(n+h_i)+S_i$. Suppose the winning address $-h_0$ is different from all nonzero-view winning addresses $(S_i^3-S_i)/6-h_i$. Partition the nonzero views into groups $\mathcal G_1,\ldots,\mathcal G_m$ by equality of that rational address, with $m\ge1$. Let $M_i$ be the full local product and $T=\min_i M_i$. Define
$$
\lambda=\left(\frac17+\frac m5\right)^{-1}=\frac{35}{7m+5}.
$$
At fixed depth $y$, let $A(y)$ be the maximum, over shared $p$-adic residues for $5<p\le y$, of
$$
 M_{0,\le y}^{1/7}
 \prod_{j=1}^m\left(\min_{i\in\mathcal G_j}M_{i,\le y}\right)^{1/5}.
$$
Then $A(y)\sim K\log y$ for $0<K<\infty$. In each $X$-target window subject to Shannon's polynomial endpoint bound, deleting the finitely many exact rays of every view,
$$
\max T\sim K^\lambda(\log\log X)^\lambda,
\qquad
\log\log\frac1{\Pr_{\rm Haar}(T>t)}\sim(t/K^\lambda)^{1/\lambda}.
$$
In particular one zero and one nonzero address have exponent $35/12$, not $5/2$ or the exponent given by paying the zero view at its average rate six. Repeating a nonzero address does not spend a second allocation share, but can change the constant.

## The weighted prime budget

Beyond a fixed cutoff $L$, the address disks are pairwise disjoint modulo $p$, and no prime divides any nonzero total. In its own disk a nonzero group gets the common log bonus $5/p$ up to $O(p^{-3/2})$ for each of its members; outside it each gets only the error. The zero view gets at most $(6+\chi_p(5))/p+O(p^{-3/2})$, attained on its depth-three cylinder, and has only the error outside its address disk. These are the [local expansions](cauchy_pollock_singular_fibers_sharp_local_product_20261210.md). Thus the log of the weighted objective increases at any one such prime by at most $1/p+O(p^{-3/2})$, and an ordinary-group win attains $1/p+O(p^{-3/2})$ regardless of the preceding group scores. Taking maxima on prefixes shows $\log A(y)-\sum_{p\le y}1/p$ converges, by summable increments. Mertens gives $K$.

For a lower selection, approximate a maximizing prefix through $L$ on finite cylinders, and let $\ell_0,\ell_1,\ldots,\ell_m$ be the resulting initial log scores (use the minimum within each nonzero group). Write $a_0=7$ and $a_j=5$ for $j>0$. Above $L$ use the zero view **only at primes with $\chi_p(5)=1$**. At each chosen winning prime the ideal increment is $a_j/p$ in its selected group, with total accumulated error $O_m(L^{-1/2})$. The target common log score is
$$
\ell^*=\lambda\left(\sum_{j=0}^m\frac{\ell_j}{a_j}+
                                  \sum_{L<p\le y}\frac1p\right).
$$
The reciprocal-prime quota of group $j$ is $(\ell^*-\ell_j)/a_j$ and the quotas sum to the available budget. As $y$ grows all are positive. The zero quota uses fraction $\lambda/7=5/(7m+5)<1/2$ of the diverging mass, whereas favorable primes supply asymptotic fraction $1/2$ by Mertens in progressions. Fill that quota by favorable primes to within $1/L$, then distribute the remaining primes among the ordinary quotas to within $O_m(1/L)$ by stopping just before each quota would be exceeded. This balances even the minimum within a repeated group, because every member receives the same ideal bonus. Letting $L$ increase gives the sharp constant. The gain from reserving favorable primes is why replacing the zero-view payoff by its mean six is incorrect.

## From selection to the window and Haar laws

The cylinders just constructed have joint period $\exp(O_L(y))$: the zero selection costs at most three digits and the ordinary selections one each. Their tail beyond $y$ is bounded below by $\exp(-O(y^{-1/2}))$ in every view. In a polynomially bounded integer window, each individual product has a uniform tail error $o(1)$ past $y=c\log X$ by the off-ray prime divisor estimate; taking a small $c$ also ensures the chosen cylinder period is $<X^{1/2}$. Thus the balanced construction works in every window. The upper bound follows from $T^{1/\lambda}$ bounded by the weighted objective and the same cutoff.

For Haar, the lower cylinders have probability at least $\exp(-O_L(y))$. For the moment upper bound let $Z=M_0^{1/7}\prod_j(\min_{i\in\mathcal G_j}M_i)^{1/5}$, and separate at $p=k$ for the $k$th moment. Its prefix is bounded by $A(k)$. For the tail use $\min_i(a_i b_i)\le(\min_i a_i)\max_i b_i$ and take the maximum over finitely many choices of one representative per group. For any fixed choice, each weighted local tail factor is $1+O(1/p)$, its mean is $1+O(p^{-3})$, and its second centered moment is $O(p^{-3})$. Indeed individual affine residues are Haar, their local factors have mean one and second centered moment $O(p^{-3})$, and Taylor's remainder for the fixed powers is bounded by the sum of squared individual deviations even when correlated. Taylor at exponent $k$ for $p>k$ and prime independence thus give a tail moment with $k$th root $1+o(1)$. The finite number of choices costs $1+o(1)$ after the $k$th root (bound the maximum to the $k$th power by the sum). Therefore $\|Z\|_k\le(1+o(1))K\log k$. Markov applied to $T^{1/\lambda}\le Z$ and the balanced-cylinder lower bound give the two-log tail by the same threshold choice as Shannon. Positivity, convergence and the needed tail lower bound are those of the individual local products, and hence persist for this fixed finite collection.
