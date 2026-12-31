# Many sparse sums see one peak at exactly the same radius and width

**PROVED reduction.** On each large cap one can choose positive integer reweightings of $r_2$ on disjoint sets of labels. They approximate every high dilation maximum **simultaneously, in complex value**. The same method gives a finite integer test for Hardy with two disjoint prime sets and at most $X^{1+o(1)}$ pairs per polynomial-sized row. The necessary cancellation is **OPEN**.

The key input is the centered prime expansion in [the concurrent comparison of positive moments](../../../research/torus-hardy-positive.md#centering-the-error-without-changing-the-positive-mean). The [disjoint-color result](../../../research/torus-hardy-colors.md) gives one family valid at all scales, comparing integrated moments. Here we allow the selection to depend on the cap, pay logarithmic factors in prime probabilities, and use the fact that **every slot in a centered power must be occupied**. This gives pointwise approximation at the same peak. We give both the smooth and integer versions.

## A local envelope for the full disk

Let $F$ tend to infinity and take all $1/2\le M\le t$ with $t\sqrt M\le F$. Use [the smooth disk band](../cassidy_concentration_20261229/MIXED.md) and define
$$
       A(M,t)=\max_{d\ge1,\ d\ {\rm integer}} |S_{M/d}(\sqrt d\,t)|.
$$
All terms with $d>2M$ vanish. This finite set is closed under further integer dilations, and every nonzero term belongs to the cap. Let $L=\lceil\log_2 F\rceil$, $l=\lceil\log_2 L\rceil$, $K=l^2$, $\Lambda=L l^6$, $Y=(2\Lambda K)^2$.

One can choose $K$ sums
$$
 G_i(M,t)=\sum_{m\in\mathcal D_i} w(m)\phi(m/M)r_2(m)m^{-3/4}e(t\sqrt m)
$$
with $\mathcal D_i$ pairwise disjoint, $w(m)$ a positive integer at most $\sqrt m$, and
$$
 \begin{split}
 \#\{m\in\mathcal D_i:m\le B\}&\le B^{1/2} F^{o(1)}\qquad (1\le B\le 2F),\\
 \boxed{\quad |G_i(M,t)-S_M(t)|&\le 2 A(M,t)/l+F^{o(1)}
                    \qquad(1\le i\le K).\quad}                     \tag{1}
 \end{split}
$$
The $o(1)$ is uniform as $F\to\infty$. Every $\mathcal D_i$ is defined using the factorization of $m$, independently of $M,t$. In particular at any peak of height at least $F^\eta$ with fixed $\eta>0$ and $A(M,t)=O(|S_M(t)|)$, all $K$ ratios $G_i(M,t)/S_M(t)$ tend to one uniformly for a fixed implied constant. At an arbitrary high peak, pass if necessary to the largest of its own integer dilates. This keeps $t\sqrt M$ unchanged. Equation (1) does not give relative precision where the value is tiny compared with that local envelope.

## Integer comparisons on disjoint primes

Alternatively, take [one integer table](INTEGER.md) with $F=j$ and the same parameters. Color only split primes above $Y$ through $32j^4$. Each prime receives at most one of $K$ colors. For each color keep nonunit squarefree labels all of whose primes are of that color. Define
$$
 u_i(h)=\sum_{\substack{X<m\le2X\\m\ {\rm kept\ in\ color}\ i}}
                  2^{\omega(m)} w(m)b(jhm),\qquad X=j^{11}/h.
$$
Here $w(m)=\prod_{p\mid m}\lfloor\sqrt p/\Lambda\rfloor$ on retained labels. The number of active labels of each color in each row is $\le X^{1/2}j^{o(1)}$. All cross-color products are squarefree. There are choices for every large $j$ with
$$
 \boxed{\quad \text{Hardy}\quad\Longleftrightarrow\quad
          u_1(h)u_2(h)\le C_\epsilon j^\epsilon X^{3/2}
       \quad\text{on all tested tables and rows, for every }\epsilon>0.\quad} \tag{2}
$$
In fact **any** pair of distinct colors may be chosen separately for each row. Every table with a power-sized maximum has a single row where all the colors have the same sign and a large normalized value. The tables may be restricted by the Cassidy return in [the integer test](INTEGER.md#the-finite-table). A deterministic finite rule for the choices is given below.

## The common sampling argument

For each eligible prime $p\equiv1\bmod4$ above $Y$ let $a_p=\lfloor\sqrt p/\Lambda\rfloor\ge K$. Draw uniformly from $1,\ldots,a_p$ independently over primes. Keep colors $1,\ldots,K$ and discard larger outcomes. Use only primes through $32F^4$ throughout. For $m$ call a prime marked if eligible and $p\parallel m$. For a fixed color $i$ multiply the original coefficient by
$$
                  \prod_{p\ {\rm marked\ in}\ m} a_p [p\ {\rm drew}\ i].
$$
Before dropping unmarked integers this has mean one. For the smooth problem use all $m$ with $r_2(m)>0$, then drop integers with no mark. With this deletion the supports are disjoint even though the integers in different colors may still have small prime factors in common. For the integer problem start with the function $f_Y$ supported on squarefree numbers on eligible primes, with value $2^{\omega(m)}$, including 1. Here the only unmarked label is 1.

Write $U$ for the starting sum, $U_i^*$ for the random one before the deletion, and $U[D]$ for the starting sum restricted to labels marked at all primes of a squarefree $D$. In the integer case use $U=T_{f_Y}(h)$ with the normalization $X^{-3/4}$. The local envelope $A$ in this case is the maximum of $|U|$ on multiples of $h$ in the table. In both settings
$$
 |U[D]|\le A\prod_{p\mid D}b_p,\qquad b_p\le 5p^{-3/4}.              \tag{3}
$$
For the full disk the local multiplier is $2z(1-z)^2$ since the split-prime factor of $r_2/4$ is $(1-z)^{-2}$. For the squarefree table use $2z/(1+2z)$. Substitute $p^{-3/4}$ in the absolute series and use the exact dilation identities. This works on any one chain of multiples, with no supremum over unrelated times.

Set $Z_p=a_p[p\ {\rm drew}\ i]-1$. Then
$$
                       U_i^*-U=\sum_{D>1} U[D]\prod_{p\mid D} Z_p.
$$
Take an even power $s=2L$ of the modulus. In the expansion use conjugates for half the slots. Each surviving prime occurs in at least two slots by centering, and $\mathbb E |Z_p|^a\le 2a_p^{a-1}$ for $a\ge2$. Crucially each of the $s$ factors has $D>1$. Thus the total number of prime occurrences, counting multiplicities, is at least $s$. For any $w\ge1$, insert a factor $w$ for each occurrence and divide by $w^s$ **before** dropping the requirement that every slot is occupied. By (3),
$$
  \mathbb E |U_i^*-U|^s \le
  (A/w)^s\prod_p\left(1+2\sum_{a=2}^s\binom sa(wb_p)^a a_p^{a-1}\right).
                                                                    \tag{4}
$$
Choose $w=l^2$. Uniformly $swb_pa_p\ll sw/\Lambda=o(1)$. The logarithm of the product is
$$
   \ll s^2 w^2 \sum_{p\le32F^4} b_p^2 a_p
   \ll \frac{s^2 w^2}{\Lambda}\sum_{p\le32F^4}\frac1p
   \ll s/l .
$$
Only eligible primes are included in the first two sums. The last bound uses the elementary Euler-product estimate in [the single-peak calculation](SINGLE.md#exact-finite-transforms). Markov gives
$$
                 \Pr\{|U_i^*-U|> A/l\}\le l^{-s}\exp(O(s/l)).
$$
For $A=0$ the error is zero by (3). This beats every fixed inverse power of $F$. One union bound covers the $K$ colors and all integer rows, without any row or color independence assumption.

For the smooth problem take a mesh of squares of side $F^{-8}$ in the $(M,t)$ plane and one point in the cap from each occupied square. There are polynomially many points. All the sums $U_i^*,U$ and every fixed dilate defining $A$ have derivatives of size $O(F^3)$ there and on intervening segments. Indeed $M\ll F$, $m\le 2M$ on the band, the weight is at most $\sqrt m$, a time derivative costs $O(\sqrt F)$ also for dilates, and a width derivative costs $O(1/M)$ on its support. The divisor bound suffices after summation. The maximum has the same Lipschitz bound. This yields the smooth conclusion before the deletion with error $A/l+O(F^{-5})$.

## Support size and the deletion

The expected indicator of membership, including unmarked labels with nonzero starting coefficient, is a multiplicative weight $q(m)$ with a factor $1/a_p$ for each mark. For fixed $0<\epsilon<1/4$,
$$
 \log \sum_{m\le32F^4} q(m)m^{-1/2-\epsilon}
 \le O_\epsilon(1)+O\left(\sum_{n\le Y} n^{-1/2-\epsilon}
                 +\Lambda\sum_{n>Y} n^{-1-\epsilon}\right)=o(\log F).
$$
In the smooth case $q$ is zero on nonsums of two squares, so unmarked large primes can only occur at exponent at least two. Those terms cost $O_\epsilon(1)$ in the logarithm. In the integer case all primes of a nonunit label are marked. We used $Y=L^{2+o(1)}$. The same estimate bounds the expected sum of $m^{-1/2}$ over active labels by $F^{o(1)}$, by paying $(32F^4)^\epsilon$ and then letting $\epsilon$ decrease. Markov and a union bound give this estimate simultaneously over $K$ colors with probability tending to one. This proves the asserted support sizes. It also bounds the deterministic cost of deleting unmarked integers by $F^{o(1)}$ in the smooth sum, since $r_2(m)m^{-3/4}\ll m^{-1/2}$ and all unmarked labels in its support have inclusion probability one. This proves (1).

## Why the sparse integer test suffices

Let $A_Y=\max_h |T_{f_Y}(h)|$ and $A_j$ be the original maximum with the cutoff 5. By the prime calculation in [the integer test](INTEGER.md#the-prime-calculation-at-fixed-j),
$$
             j^{-o(1)} A_j\le A_Y\le j^{o(1)} A_j.
$$
Indeed adding or deleting primes through $Y$ costs at most $\exp(O(\sum_{n\le Y}n^{-3/4}))=\exp(O(Y^{1/4}))=j^{o(1)}$ by the corresponding factors $1+2z$ or their reciprocals. Use colorings for which the pre-deletion normalized errors at all rows are at most $A_Y/l$. Among these minimize the largest active count divided by $\sqrt X$ over colors and rows, breaking ties lexicographically in increasing prime order. For small parameters where the test is undefined or no solution exists, use the full pair test instead. This rule involves finite integer and algebraic comparisons only. The proved bounds guarantee a coloring for all sufficiently large tables and a minimum of size $j^{o(1)}$.

Deleting 1 costs at most $2^{3/4}$. Thus all normalized sums are at most $(1+1/l)A_Y+2^{3/4}$ in absolute value. At a maximizing row, after multiplying by the sign of that row, they are all at least $(1-1/l)A_Y-2^{3/4}$. This proves (2) by the [one-sided equivalence](INTEGER.md#what-a-peak-forces). A single smooth peak of polynomial height therefore forces one common row in **each** of the tables in (3) there with all the sparse normalized sums large, up to subpower losses. The maximizing row can vary with the table.

**Remaining loss.** In a polynomial-sized row the two sparse lists have at most $X^{1/2+o(1)}$ entries each, with weights at most $X^{1/2+o(1)}$ per entry. The required signed count is still smaller by a factor $X^{1/2-o(1)}$ than the resulting trivial pair bound. The selections are designed to track the same bias, so independent-cancellation heuristics between colors do not supply this factor.
