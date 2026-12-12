# Erdős #600: full blocks beyond the critical dilation

**Proved partial result; Erdős #600 remains open.** Let $F_j(n)$ be the largest edge count of an $n$-vertex graph in which every edge belongs to between one and $j$ triangles, so $e(n,j+1)=F_j(n)+1$. For fixed integers $k\ge1,m\ge2$ and any $\epsilon>0$, there are arbitrarily large $N$ such that at **every integer** $n\in[N,mN]$,

$$
\frac{e(n,mk+1)}{e(n,k+1)}-1\ \ge\ \frac{1}{(\log n)^2(\log\log n)^{2+\epsilon}}.
$$

In particular $k=1,m=2$ gives the endpoint $[N,2N]$ previously excluded by the strict-block argument, with a weaker envelope than for the subcritical windows. This proves neither a uniform all-order bound nor the ratio limit. It does not assert that the endpoint envelope is optimal.

## Balanced lifts and their natural cutoff

For integers $n\le M\le mn$, write $M=bn+d$, $0\le d<n$. Choose a uniformly random $d$-set, replace its vertices by $b+1$ independent clones and the rest by $b$ clones. For every base edge, its lifted book size is the sum of the fiber sizes over the original common neighbors. It is positive and at most $mk$; at $M=mn$ every fiber has exactly $m$ vertices. The expected number of lifted edges per original edge is

$$
b^2+2bd/n+d(d-1)/(n(n-1))=(M/n)^2-d(n-d)/(n^2(n-1)).
$$

Writing $f(n)=F_k(n)/n^2$, this yields $F_{mk}(M)/M^2\ge (1-1/[4(n-1)])f(n)$. For $M>mn$ use the balanced $m$-fold lift and append isolated vertices, giving $F_{mk}(M)/M^2\ge(mn/M)^2f(n)$.

This generalizes the same fixed-size covariance as [Kaczynski's strict-block argument](https://github.com/eliottcassidy2000/math/commit/a17e205446eab2510d1c6936d9303d27d111c048). Exact integer replay: for $2\le n\le160,\ 2\le m\le9,\ n\le M\le mn$, clearing denominators in the displayed equality gives identical positive numerators in all 464,916 parameter cases. The algebra, rather than the replay, holds at all sizes.

## The boundary: two prices, two subsequences

Set $h(x)=\log x\,(\log\log x)^{1+\epsilon/2}$ and $s(x)=\lceil x/h(x)\rceil$ for sufficiently large integers. Call an order bad if its threshold gap is below $h(x)^{-2}$. If no arbitrarily large full blocks exist, every sufficiently late window $[x,mx]$ contains a bad integer. From a large $n_0$ recursively pick a bad $n_{i+1}\in[n_i+s(n_i),m(n_i+s(n_i))]$.

- The intervals $[n_i,n_i+s(n_i)]$ have disjoint interiors. On each interval $h(t)\sim h(n_i)$ and $t\sim n_i$, uniformly as $n_i\to\infty$. Thus $\sum_i h(n_i)^{-2}<\infty$ by comparison with $\int^\infty dt/[t h(t)]$. The same argument gives $\sum_i1/n_i<\infty$ by comparison with $\int^\infty h(t)dt/t^2$.
- The padding charge occurs only when $n_{i+1}>mn_i$. The **starting orders of those steps** form a subsequence with ratios at least $m$, regardless of how many slow steps intervene. At each such step the normalized padding loss is $O(s(n_i)/n_i)=O(h(n_i)^{-1})$. The sum of these losses is finite, since along that subsequence $\log n_i$ grows at least linearly in its index and $\sum_{j\ge2}1/[j(\log j)^{1+\epsilon/2}]<\infty$. Charging padding on every step would not give this bound.

Write $g(n)=F_{mk}(n)/F_k(n)-1$ for large $n$. At a bad order $g(n)<2h(n)^{-2}$, since $F_k(n)\ge1$ and the threshold ratio uses $F_k(n)+1$. The two lift estimates give

$$
(1+g(n_{i+1})) f(n_{i+1})\ge(1-\ell_i)f(n_i)
$$

with $0\le\ell_i<1$ and $\sum_i\ell_i<\infty$ by the two charges above. Both products converge to finite positive values, forcing $f(n_i)$ to stay bounded away from zero. But a cap-$k$ graph has $O_k(n^2)$ triangles and one must delete at least $F_k(n)/(3k)$ edges from an extremizer to kill them all: there are at least $F_k(n)/3$ triangles and any deletion hits at most $k$. The [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17) gives $f(n)\to0$, a contradiction.

## Stronger result: beyond the critical dilation

Using [the independent largest-next-bad-order refinement](https://github.com/eliottcassidy2000/math/commit/72a3e1a1659a81d5c50f9cbc3a0b2fc70a08ccd9) gives a stronger statement: for any fixed $\epsilon,\eta>0$, arbitrarily large $N$ have

$
\frac{e(n,mk+1)}{e(n,k+1)}-1\ \ge\ \frac{1}{\log n\,(\log\log n)^{1+\epsilon}}
$

at **every integer** in the window

$
\left[N,\ mN+\left\lfloor\frac{N}{\log N\,(\log\log N)^{1+\eta}}\right\rfloor\right].
$

In fact the excess can be $\lfloor N\rho(N)\rfloor$ for any eventually nonnegative nonincreasing $\rho$ with $\int^\infty \rho(x)\,dx/x<\infty$. Define $B(x)=mx+\lfloor x\rho(x)\rfloor$, and use the displayed stronger envelope to define bad orders. If every sufficiently late window $[x,B(x)]$ has a bad order, take $n_{i+1}$ to be the **largest** bad order in $[n_i+1,B(n_i+1)]$. Then $n_{i+2}>B(n_i+1)\ge m(n_i+1)$: otherwise $n_{i+2}$ would already have been a larger eligible bad order at step $i$. This only uses the realized window, so no monotonicity of $B$ is required. The even and odd subsequences thus each grow at least geometrically. Both $\sum_i1/n_i$ and the sum of the stronger gap envelope are finite. On a padding step the loss is at most
$
1-(mn_i/n_{i+1})^2=O_m(1/n_i+\rho(n_i+1)).
$
The last quantity is summable, since on either geometric subsequence, monotonicity of $\rho$ compares that sum with the integral of $\rho(x)/x$. Apply the same product contradiction from the previous section. The factor-$m$ regime is therefore not an exact wall: a diverging sublinear number of extra orders is available without sacrificing the strict-block envelope. This does not cover $[N,(m+\delta)N]$ for any fixed $\delta>0$.

## Archive transfer and boundary

- [Collatz scaling discrepancy](https://github.com/eliottcassidy2000/math/blob/8d0c48d3c0f8a0bad44f3101a2005dc265421d74/05-knowledge/results/collatz_guards_20260921_discrepancy.md) keeps the multiplicative clock and accumulated carry separately. Here a separated clock also matters: it is the *padding subsequence*, not the whole sequence, that is geometric. The analogy does not give any Collatz convergence result.
- [Arbitrary root incidences and the two-bin path constant](https://github.com/eliottcassidy2000/math/blob/8d0c48d3c0f8a0bad44f3101a2005dc265421d74/session202/fixed-block-entropy/PROOF.md) exposes an exact within-block second observation. The graph lift likewise requires the joint both-endpoint expectation, but neither a tournament cover count nor a free incidence word realizes graph books.
- [Source-preserving Keller inverse clock](https://github.com/eliottcassidy2000/math/blob/8d0c48d3c0f8a0bad44f3101a2005dc265421d74/05-knowledge/results/keller_inverse_clock_20261015f.md) distinguishes cheap representatives from transport of the same cokernel class. Isolate padding preserves a numerical extremal lower comparison and all old books, but is no inverse to cloning and cannot manufacture a same-order extremizer.

**Next test:** Can a construction just above (mn) preserve the normalized count at quadratic rather than linear cost? For the present isolate operation the loss is exactly (1-(mn/M)^2), i.e. first order. Replacing the operation, not improving the arithmetic bound for padding, is needed for that route to a stronger critical envelope.
