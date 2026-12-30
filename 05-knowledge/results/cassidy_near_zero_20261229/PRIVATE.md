# Taking the distinguishing prime product all the way to the square root

**PROVED for the pure spectral test.** The [concurrent prime-factor restriction](../../../research/torus-hardy-prime-factors.md#the-order-160-improvement) removes a large class of terms from the 160th moment. Here we raise its threshold from $M^{79/160}$ to $\sqrt M$, and at the same time increase the permitted degree of a forbidden pair relation to $O(\sqrt M)$. The proof saves two slots for integration. The last two factors would be lost by a pointwise absolute estimate.

Fix even $p=2q\ge4$. For each dyadic band $M$ fix a set $E_M$ of $O_p(\log(2M))$ primes including 2. It can include all primes through $\log(2M)$ and the primes dividing the fixed dilations. For every nonempty subset $J$ of tuple positions require that some $i\in J$ satisfy
$$
 \boxed{\displaystyle
 P_i(J)=\prod_{\substack{\ell\notin E_M,\ \ell\text{ prime}\\
             v_\ell(m_i)=1,\ \ell\nmid m_j\ (j\in J\setminus\{i\})}}
                     \ell>\sqrt M .}                               \tag{1}
$$
All these primes are $1\bmod4$ since the coefficients are supported on sums of two squares. In succession one can remove slots carrying such a product, and they remain removable as other slots leave. This forces independence of all square classes, since a square product on any subset would contradict its witness. One can additionally forbid pairs in any fixed symmetric graph on the band of maximum degree $O_p(\sqrt M)$, including $|m_i-m_j|\le\sqrt M$.

Use the spectral weights $a_m$, the sum $S_M$ and the gap $\Delta$ from [the tent test](TENT.md). Let $B_M^\sharp(t)$ be the real exponential polynomial restricted to (1) and to allowed pairs, with the same sign split as before. Each of the following upper-bound questions is unchanged under the indicated substitution.

1. In the smooth band moment $Y_p$, replace $|S_M|^p$ by $B_M^\sharp$. The equivalence holds at the fixed allowance $R^{1+\beta}$, also for any subcollection of bands.
2. At $p=160$, replace the measure in all [fourteen counts](FOURTEEN.md) by the measure restricted as above. This works for the original tents and the common smooth average. It preserves the one-sided test at $R^\beta$ uniformly in the auxiliary upper limit.

This is an integrated assertion. We do not assume a pointwise approximation by the more restricted exponential polynomial.

## A pair estimate on arbitrary subsets

Let $W$ on the line have $|\widehat W(v)|\ll(1+|v|)^{-2}$. For $R\ge M$ and any real $u$,
$$
 \sum_{m,n} |a_m a_n|\,|\widehat W(R(u\pm\sqrt m\pm\sqrt n))|
      \ll \left(\sum_m |a_m|^2\right)^{1/2}
          \left(\sum_n |a_n|^2\right)^{1/2}.                        \tag{2}
$$
Either slot may range over its own subset. The matrix in the middle has uniformly bounded row and column sums by frequency spacing, so apply Cauchy–Schwarz. We can ignore arbitrary further restrictions on the two slots. Each unrestricted norm on the right is $O_\epsilon(M^{-1/4+\epsilon})$.

Consider any nonempty intersection of the exclusions in inclusion-exclusion. Let $F$ be the union of all selected subsets failing (1) and write $j$ for the total number of involved positions, including all endpoints of selected forbidden edges. If $i\in F$, then $P_i(F)\le\sqrt M$, since enlarging a set can only decrease the product. Thus the **whole union** can be treated as one failing group. This observation avoids conditioning a pair estimate on labels that depend on one of the two summed slots.

## Two ways to pay for a slot in a failing group

For a label of $F$ write $m=h u s w$. The factor $h$ contains all powers of the ignored primes. The factor $s$ consists of the full powers of primes outside $E_M$ dividing at least two labels of $F$. Then $u\le\sqrt M$ is the product of the remaining exponent-one primes and $w$ is squarefull, including 1. Group each slot by $d=\operatorname{rad}(s)$, the product of the distinct primes of $s$. For an upper bound allow any representation just described, without enforcing the precise sharing pattern until the radicals are fixed. For each $d$ write $\mathcal L_d$ for the set of labels so obtained having that radical. Define
$$
        F_1(d)=\sum_{m\in\mathcal L_d}|a_m|,\qquad
        F_2(d)=\left(\sum_{m\in\mathcal L_d}|a_m|^2\right)^{1/2}.
$$
Then
$$
           \|F_1\|_2\ll_\epsilon M^\epsilon,\qquad
           \|F_2\|_2\ll_\epsilon M^{-1/4+\epsilon}.                  \tag{3}
$$
For the first estimate use the [spectral factor count](../../../research/torus-hardy-prime-factors.md#the-price-of-a-failed-test). There are $M^{o(1)}$ choices of $h$, and likewise of $s$ with prescribed radical since both are supported on prescribed sets of $O(\log M)$ primes. For given $h,s$ sum $O(\sqrt{M/(hus)})$ over $u\le\sqrt M$, then multiply by $M^{-3/4+o(1)}$. The result is at most $M^{o(1)}s^{-1/2}$, whose square sum costs $M^{o(1)}$. For the second estimate each $m$ occurs for at most $\tau(m)=M^{o(1)}$ possible radicals since $d\mid m$.

As in that count, group every shared prime by its exact incidence subset of $F$ and use the product of primes in that group as one variable. Each $d$ is the product of its incident variables. Every variable occurs at least twice. Iterating Hölder in these variables bounds the sum of products of vertex factors by the product of their $\ell^2$ norms up to $M^{o(1)}$ for the bounded-length divisor decompositions of each $d$. This applies to **any mix** of $F_1$ and $F_2$. An isolated vertex has $d=1$. In particular summing all slots of $F$ absolutely costs $M^{o(1)}$. Taking two of them in (2) instead saves $M^{-1/2}$ up to arbitrarily small powers. Apply (2) first for fixed incidence products and all other labels. At that step the two individual supports are already contained in their respective $\mathcal L_d$.

## Accounting for forbidden edges

For a component of selected edges containing a vertex of $F$, grow a forest from those vertices. Each new slot has mass $O_\epsilon(M^{-1/4+\epsilon})$ for a fixed parent, by the degree bound. For a separate component, the first slot costs $O(M^{1/4})$ and each subsequent one gains $M^{-1/4}$ up to small powers. A separate component of size at least two therefore costs $M^{o(1)}$ or less. Discard extra edge restrictions when taking these bounds.

If $j\le p-2$, leave the untouched factors summed with their signs. The contribution to the pointwise error is bounded by
$$
 M^{o(1)}|S_M(t)|^{p-j}
       \le \eta |S_M(t)|^p+C_{\eta,\epsilon}M^\epsilon |S_M(t)|^2   \tag{4}
$$
for every $\eta,\epsilon>0$. Here $p-j\ge2$ is essential.

If $j=p-1$ or $p$, the absolute total **after integrating each tuple** against $W(t/R)dt/R$ is $O_\epsilon(M^{-1/2+\epsilon})$. Here are the choices of the two slots in (2). A slot with no constraint at all is called free, and there is at most one.

* With two or more vertices outside $F$ attached to $F$ by paths, first remove two successive leaves of the rooted forest, outside $F$. Sum these two by (2) with unrestricted supports. The remaining rooted trees cost $M^{o(1)}$. If there is a free slot, instead pair it with just one such leaf.
* With exactly one attached vertex outside $F$, use it with the free slot if present, otherwise with any slot of $F$. The latter uses $F_2$ and all other slots of $F$ use $F_1$.
* With no attachments, use any two available slots from $F$ and the free slot, provided there are at least two such slots altogether. If there is just one, pair it with a leaf in a separate component of size at least three, using a spanning tree. Such a component exists since the remaining number $p-1$ is odd.
* With no $F$ and no free slot, take the two vertices of a two-vertex component if one exists. Otherwise remove two leaves of a tree of size at least four, or one leaf from each of two three-vertex trees. These cases exhaust the possibilities since $p$ is even.

In every case the remaining separate components have size at least two. Both summed slots gain $M^{-1/4}$ up to small powers. Dropping additional constraints after taking absolute Fourier weights is legitimate even if an involved vertex no longer has an incident selected edge. The bound is on a sum of absolute values over tuples **after** the one-dimensional Fourier integral.

## Transfer to the moment and the fourteen counts

There are finitely many intersections depending only on $p$. In the smooth band moment take $W=w$. Equation (4) integrates with the expense of an arbitrarily small multiple of the full moment and the [ordinary second moment](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs) times $O_\epsilon(R^\epsilon)$. For the last two cases multiply the bound after (4) by $R\sqrt M$. Summation costs $O_\epsilon(R^{1+\epsilon})$ after adjusting losses. This proves the first assertion in both directions.

For the second assertion use $W=K$ from [the fourteen-count proof](FOURTEEN.md). The Fourier transform has compact support. In that proof start with $A_N$ itself in the definition of $F_N$, so the positive inverse and endpoint estimates require no assertion about $B_M^\sharp$. Cut to the middle, then restore $|t|<M$ for the **full** moment exactly as there. Compare the resulting uncut integrals with the restricted ones. The two last cases cost $O_\epsilon(R^\epsilon)$ in total after multiplying by $\sqrt M$ and summing. For (4) the absolute kernel is $O((1+|t|/R)^{-2})$ and is $O((|t|/R)^{26})$ at the origin. Its integrated second moment with factor $\sqrt M/R$ is $O_\epsilon(R^\epsilon)$ per band by spacing and dyadic summation (or dominate the kernel by a constant times $(1+(t/R)^2)^{-1}$). The $p$th moment term on $|t|<M$ costs $O_\epsilon(R^\epsilon)$ in total by the short-radius and origin estimates. Elsewhere the full cost multiplied by $\eta$ is $O(\eta L_N R^\beta)$ in the [notation of the inversion](TENT.md#physical-normalization). Choose $\eta$ sufficiently small along with the tail error there. This proves both directions without loss in the target exponent.

The same proof applies to the common smooth average. Its single-scale **signed** estimate (3) of [the expansion](EXPANSION.md) persists under (1) and the wider pair exclusions: apply (4) with fixed $\eta$, the integrated bounds above and the same rapid kernel decay. No expansion of the individual restricted counts is asserted here.
