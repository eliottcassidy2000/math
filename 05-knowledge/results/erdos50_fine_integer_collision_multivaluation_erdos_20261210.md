# Erdős #50 companion: the exact-radical collision law through logarithmic scales

**PROVED.** Fix $k\ge2$ and $0<\eta<1/(k-1)$. For $k$ independent uniform integers at most $X$, the probability that their scalar totient readings $\varphi(n)/n$ have diameter at most $h$ is
$$
(K_k+o(1))X^{1-k}
\qquad\text{uniformly for }0\le h\le X^{-2}(\log X)^\eta ,
$$
where $K_k$ is the exact-radical constant. This extends the [single-valuation bound](https://github.com/eliottcassidy2000/math/commit/da4a568b6d4654e1771acad207239ee4a6abf103) to several simultaneous valuation tags. It does not establish the leading constant at larger scales or answer the pointwise derivative question in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

## 1. Radical weights

Write $r=\operatorname{rad}(n)$, $z(r)=\varphi(r)/r$, $m_r=\#\{n\le X:\operatorname{rad}(n)=r\}$ for squarefree $r\le X$. Distinct $r$ have distinct $z(r)$: cancel common prime factors in the product and inspect the largest prime in the symmetric difference. For each fixed integer $j\ge1$,
$$
\sum_r m_r^j=O_j(X).
$$
To show this and recover the constant of the [exact-radical law](https://github.com/eliottcassidy2000/math/commit/a942a7e8d07491e7ad4467134c1ec479c1706985), write $n_i=ru_i$, $U=\max_{1\le i\le j}u_i$, $d=\operatorname{rad}(\prod_i u_i)$. The count of eligible $r$ is the number of squarefree multiples of $d$ up to $X/U$. It is at most $X/(Ud)$, and
$$
\sum_{\mathbf u}\frac1{Ud}
\le
\prod_p\left[1+\frac{(1-p^{-1/j})^{-j}-1}{p}\right]<\infty.
$$
The inequality uses $U\ge(\prod_i u_i)^{1/j}$. For fixed $\mathbf u$, squarefree multiples of $d$ have density $c_d=(6/\pi^2)\prod_{p\mid d}(p+1)^{-1}$ by the squarefree sieve (equivalently inclusion-exclusion over square divisors). Thus dominated convergence gives $\sum_r m_r^k\sim K_k X$, $K_k=\sum_{\mathbf u} c_d/U>0$. All fixed real moments of order $\ge1$ are bounded by the next integer moment.

## 2. Valuation-tagged sparsity, using all primes without a primorial error

Let $\mathcal L$ be a fixed finite set of valuation primes. For $S\subseteq\mathcal L$ and constants $0<t_\ell<1$, define the strongly multiplicative function
$$
g_S(n)=\prod_{\ell\in S}t_\ell^{\,v_\ell(\varphi(\operatorname{rad} n))}.
$$
Its prime value is $\prod_{\ell\in S}t_\ell^{v_\ell(p-1)}$; in particular $0\le g_S\le1$. Define
$$
A_\ell(t)=1-\frac1{\ell-1}+\frac{t}{\ell-t},\qquad
I_S=1-\prod_{\ell\in S}A_\ell(t_\ell).
$$
Then
$$
\frac1X\sum_{n\le X}g_S(n)
\ll (\log X)^{-I_S+o(1)}.
$$
For the prime average, CRT and [Mertens in fixed arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) show that the reciprocal-prime-weighted valuations are independently distributed across the finite set $S$. At a particular $\ell$ the mass at 0 is $1-1/(\ell-1)$, and at $a\ge1$ it is $\ell^{-a}$. One can truncate each valuation at fixed depth; the omitted relative reciprocal-prime mass is $O(\sum_{\ell\in S}\ell^{-A})$ at depth $A$, so letting $A\to\infty$ gives $\sum_{p\le X}g_S(p)/p=(1-I_S+o(1))\log\log X$.

For completeness the needed multiplicative mean upper bound is elementary here. Since $g_S(p^a m)\le g_S(m)$, expanding $\log n$ by prime powers and using Chebyshev gives
$$
\sum_{n\le X}g_S(n)\log n
\le \sum_{m\le X}g_S(m)\sum_{p^a\le X/m}\log p
\ll X\sum_{m\le X}\frac{g_S(m)}m.
$$
Discard $n<\sqrt X$ at cost $\sqrt X$; for the rest divide by $\tfrac12\log X$. The harmonic sum is at most $\prod_{p\le X}(1+g_S(p)/(p-1))\ll\exp(\sum_{p\le X}g_S(p)/p)$. This step is what yields a power of $\log X$, not just a power of $\log\log X$.

## 3. Assign each minimum to a vertex and use spacing only inside its tagged layer

Write $h=X^{-2}c$ and take $1\le c\le(\log X)^A$ for any fixed $A>0$; for $c<1$ there are no distinct readings at this distance. In an off-diagonal cluster of $k$ radicals, for each $\ell\in\mathcal L$ assign the minimum of $v_\ell(\varphi(r_i))$ to one coordinate attaining it. One coordinate, called the anchor, gets a subset $S$ with
$$
\sum_{\ell\in S}\frac1{\ell-1}\ge\frac1k\sum_{\ell\in\mathcal L}\frac1{\ell-1}.
$$
Keep only these tagged valuations. Write their vector of minima as $\mathbf j=(j_\ell)_{\ell\in S}$ and $D=\prod_{\ell\in S}\ell^{j_\ell}$. Every radical in the cluster is in the layer $D\mid\varphi(r)$, and the anchor realizes all equalities. For any two different members of the layer the cross-determinant $\varphi(r)s-\varphi(s)r$ is a nonzero multiple of $D$. Thus distinct layer readings are spaced at least $D/X^2$. Since the cluster is off-diagonal, $D\le c$. The graph on the layer joining points within distance $h$ (including loops) has maximum degree $\Delta\ll c/D$, not merely $O(c)$.

Let $A$ denote the anchor set in this layer and $\delta=|A|/X$. For every fixed $0<\theta<1$, the weighted count of clusters with this anchor condition is at most
$$
C_{k,\theta}X\Delta^{k-1}\delta^\theta.
$$
To see this, let $T$ be the adjacency matrix and $m=(m_r)$ restricted to the layer. The count is at most $\sum_{r\in A}m_r (Tm)_r^{k-1}$, by dropping distance constraints between nonanchor coordinates. Bound it by $\|m1_A\|_p\|Tm\|_{(k-1)p'}^{k-1}$ with $1/p>\theta$; the symmetric graph matrix has $\ell^r$ operator norm at most $\Delta$ for $r\ge1$, by convexity and row/column sums. Interpolating on $A$, choose a finite moment order $s$ with $1/p-1/s\ge\theta$. The radical moment bounds give the asserted $X$ and power of $\delta$.

Choose $t_\ell=\ell^{-(k-1)/\theta}$. Every anchor contributes $g_S(r)=D^{-(k-1)/\theta}$; counting squarefree anchors among all integers gives
$$
\delta\ll D^{(k-1)/\theta}(\log X)^{-I_S+o(1)} .
$$
This cancels the $D^{-(k-1)}$ in the degree bound. Each stratum therefore costs $O_{k,\theta}(Xc^{k-1}(\log X)^{-\theta I_S+o(1)})$. Since $t_\ell\le1/2$, one has $1-A_\ell(t_\ell)\ge 1/[2(\ell-1)]$. By divergence of prime reciprocals, choose the fixed set $\mathcal L$ so large that $I_S$ is as close to 1 as needed, **for every possible anchor subset satisfying the displayed weight bound**. For every fixed $\epsilon>0$ choose $\theta$ and then $\mathcal L$ so that $\theta I_S>1-\epsilon/2$ in every stratum. The number of layer vectors is at most $(1+\log_2 c)^{|\mathcal L|}$, hence subpower in $\log X$. The off-diagonal count is $O_{k,A,\epsilon}(Xc^{k-1}(\log X)^{-1+\epsilon})$ uniformly in this range. For $c\le(\log X)^\eta$ and $(k-1)\eta<1$, take $\epsilon<1-(k-1)\eta$ for $o(X)$. Dividing by $\lfloor X\rfloor^k$, the diagonal alone gives the stated probability.

**Scope.** Distinct-radical collisions may already occur within the enlarged window; the claim is that their **total weighted count** is negligible. The endpoint $\eta=1/(k-1)$ is not covered. The key was to give a single anchor ownership of a large share of the valuation primes; it is generally false that one vertex attains *every* valuation minimum.
