# Cutting a square border into tetrahedral sums

**PROVED here using the cited estimates.** Almost every large tetrahedral index $t$ gives a whole run of consecutive square intervals, starting at $m_t=\lceil\sqrt{T_t}\rceil$. In each interval one can find many primes equal to **that same** $T_t$ plus four positive tetrahedral numbers. Both distances from the prime to the bounding squares also have four-term constructions. The theorem still holds for almost every starting index after iterating the map $k\mapsto m_k$ twice. For every large $t$ the same holds with a prime or product of two primes. Below, “almost every” has a power saving.

**OPEN here.** [Pollock's five-tetrahedra problem](https://mathworld.wolfram.com/PollocksConjecture.html) prescribes the entire integer. [Legendre's problem](https://arxiv.org/abs/2602.22502) prescribes every square interval and requires a prime. The construction selects the integer, and the prime guarantee still has exceptional intervals.

## Two drawings on the same cut

Stack triangular layers $\Delta_i=i(i+1)/2$ into $T_t=\sum_{i=1}^t\Delta_i=\binom{t+2}{3}$, with $T_0=0$. A square of side $n$ splits into triangles of sizes $\Delta_n,\Delta_{n-1}$. Expanding it to side $n+1$ adds the L-shaped border of $2n+1$ counters. Read along that border, cutting after $d$ counters, $1\le d\le 2n$. Write
$$
q=n^2+d,\qquad e=(n+1)^2-q,\qquad d+e=2n+1.
$$
The two pieces can be restacked separately. All constructions concern integer counts, with rearrangement of unit counters allowed.

For the second drawing take the bipartite subgraph of the [square-sum graph](../pollock_pell_square_letters_20261128/README.md) with left labels $4q$ for cuts in this border and right labels $j^2$ for $1\le j<n^2$. The sides are disjoint since $q$ is nonsquare. Draw an edge exactly when $4q+j^2=h^2$. The [factor of four](../moore57_overlap_20261227/SQUARES.md) now accommodates both parities of a rectangle's sides.

**PROVED.** The neighbors of $4q$ are exactly $(b-a)^2$ for integral rectangles $ab=q$ with $2\le a<b$. Indeed $h,j$ have the same parity, so $a=(h-j)/2,\ b=(h+j)/2$ recover the rectangle. The unit-width rectangle gives $j=q-1\ge n^2$ and every other one gives
$$
 j=b-a\le q/2-2\le n^2/2+n-2<n^2 .
$$
Consequently the left degree is $\tau(q)/2-1$, where $\tau$ counts positive divisors. It vanishes exactly at primes. A product of two distinct primes gives one edge. Degree one alone also permits a prime cube, as at $q=8$. This is a literal drawing of the gap between almost-primes and primes. It also gives a short finite test by trying $2\le a\le n$.

## Results for prescribed borders

Let $\mathcal F$ be the set of sums of **four positive** $T_i$ with odd indices. Fix $\alpha,\beta\ge0$ with
$$
                         156\alpha+155\beta<1.
$$
Require the cut to be central, $n/4<d<7n/4$, and impose
$$
 d+r,\ e+r\in\mathcal F\qquad (r\in\mathbb Z,\ |r|\le n^\alpha).
$$
In particular any small move of the cut in this range retains both decompositions, using shifts of opposite sign. Primality is only required of the original cut.

1. **Every sufficiently large $n$** admits $\gg n/\log n$ such cuts with $q$ a prime or a product of two primes. In addition, $q$ is a sum of six positive tetrahedral numbers with the first two fixed throughout the border.
2. **Outside $O_\epsilon(R^{2/3+\epsilon})$ bases $n\in[R,2R]$**, there are $\gg n/\log n$ such cuts with $q$ prime and itself a sum of five distinct positive tetrahedra. For any fixed $\eta>0$ each of those five counts can be within $\eta q/5$ of $q/5$.
3. **For every sufficiently large $t$**, in every border
   $$
                 m_t\le n\le m_t+\lfloor m_t^\beta\rfloor
   $$
   the prime-or-two-primes conclusion of part 1 holds with the extra condition $q-T_t+r\in\mathcal F$ for every indicated $r$. This gives five terms with the first prescribed. **Outside $O_\epsilon(U^{159/260+\epsilon})$ indices $t\in[U,2U]$**, every one of these borders has $\gg n/\log n$ actual prime cuts with the same prescribed first term and the two border decompositions. For example $\alpha=0$ permits every fixed $\beta<1/155$.

## Proof

**CITED inputs on sums.** The [four-term diminishing-range result, commit 098855f026](../pollock_four_tetrahedra_almost_all_short_range_20261210.md) gives
$$
 \#([1,Y]\cap\mathbb Z\setminus\mathcal F)\ll_\epsilon Y^{155/156+\epsilon}.
$$
Even centered indices there mean odd ordinary indices here. The [balanced five-term estimate](../cauchy_pollock_five_distinct_balanced_values_exception_20261210.md) gives $O_{\eta,\epsilon}(Y^{5/6+\epsilon})$ exceptions to the balanced condition up to $Y$, by dyadic summation. This distinction matters. The [two equal-center construction](../pollock_hadwiger_pythagorean_hinge_20261129/README.md) has density zero despite meeting every congruence.

**Transport by one cut.** Any fixed list of translations or reflections $q\mapsto\pm q+c$ with positive values $O(n^{1+\beta})$ on the central cuts can be imposed in $\mathcal F$ simultaneously, including every shift $|r|\le n^\alpha$, provided shifted values stay positive. Each map is injective, so at most
$$
 O_\epsilon\left(n^{\alpha+(1+\beta)(155/156+\epsilon)}\right)
                   =o(n/\log n)
$$
cuts fail, choosing $\epsilon$ sufficiently small. The number of maps before shifts is bounded independently of $n$. Apply this to $d,e$. For part 1, take $u$ one less than the largest index with $T_i\le n^2$ and then $v$ largest with $T_v\le n^2-T_u$. By the triangular layer formula $n^2-T_u\asymp n^{4/3}$ and $0\le n^2-T_u-T_v=O(n^{8/9})$. Thus $u,v$ are positive for large $n$, and the additional map $q-T_u-T_v$ takes values between $n/4$ and $O(n)$. For part 3, $0\le n^2-T_t=O(n^{1+\beta})$ directly, so the map $q-T_t$ works alone. The shift range costs the same power in every case.

**Supply in every border.** [Halberstam–Heath-Brown–Richert, as stated in Iwaniec–Laborde, Theorem 1](https://www.numdam.org/item/10.5802/aif.848.pdf#page=3) give $\gg x^{0.455}/\log x$ primes or products of two primes in $(x-x^{0.455},x]$ for sufficiently large $x$. Pack these intervals from right to left inside the central cuts, starting at $n^2+3n/2$ and stopping as soon as the next left endpoint would fall below $n^2+n/2$. Their lengths are $\asymp n^{0.91}=o(n)$, so they cover $\gg n$ length in total. The resulting $\gg n/\log n$ cuts absorb the loss above.

**Supply of primes and the thin family.** Use the [Brocard interval argument](../brocard_gap_conditioned_exception_bound_20261210.md) with [Gafni–Tao, Theorem 1.3 and Tables 1–2](https://arxiv.org/pdf/2505.24017v1#page=6). For $\theta=1/2$ the exceptional measure exponent $\mu$ is bounded above by
$$
 \inf_{\nu>0}\ \sup_{0\le\sigma<1,\ A(\sigma)\ge2-\nu}
 \left(\tfrac12(1-\sigma)A^*(\sigma)+4\sigma-3\right).
$$
Here $A$ is the zero-density exponent and $A^*$ its additive energy counterpart. We kept just the fourth-moment bound from their minimum. Table 1 gives $A\le39/20$ for $\sigma\ge79/100$, so one can restrict to smaller $\sigma$ by taking $\nu<1/20$. Below $1/2$ the expression is $4\sigma-3/2\le1/2$. Above it Table 2 gives
$$
                    \mu\le183/260 .
$$
For reproducibility, [`check_exponent`](check_figurate.py) lists all twelve rational functions $(a+b\sigma)/(c+d\sigma)$ for the bound on $(1-\sigma)A^*(\sigma)/2$ through $79/100$. It verifies $c+d\sigma>0$ and
$$
 (183/260+3-4\sigma)(c+d\sigma)-(a+b\sigma)\ge0
$$
on each piece by endpoints and the vertex for convex quadratics. Integer square roots round the three irrational boundaries outwards. This finite inequality is tight at $\sigma=7/10$. In particular the real $x\asymp R^2$ for which $\sum_{x<k\le x+\sqrt x}\Lambda(k)<\sqrt x/2$ occupy measure $O_\epsilon(R^{183/130+\epsilon})$. Here $\Lambda$ denotes the von Mangoldt function.

For $R\le n\le2R$ all windows starting at $n^2+n/4\le x\le n^2+n/2$ lie within the central cuts for large $R$. Prime powers of exponent at least two contribute $O(\log^2 R)$ per window since there are $O(\log R)$ exponents and at most one power of each exponent between the squares. A nonexceptional start therefore gives $\gg n/\log n$ prime cuts. If none exists, the exceptional set contains the whole start interval, length $n/4$. These intervals are disjoint, so at most
$$
                  O_\epsilon(R^{53/130+\epsilon})
$$
bases are lost. Deleting the failed translations leaves the claimed prime counts.

For part 2 discard also any border containing at least $c R/\log R$ exceptions to the balanced five-term estimate, for a sufficiently small constant $c>0$. The borders are disjoint and $q=O(R^2)$, so the number discarded is $O_{\eta,\epsilon}(R^{2/3+\epsilon})$. For part 3 the balanced condition is unnecessary. The runs of bases are disjoint for large $t$ since $\sqrt{T_{t+1}}-\sqrt{T_t}\asymp t^{1/2}$ while $m_t^\beta=O(t^{3\beta/2})$. For $t\asymp U$ all their bases are $\asymp U^{3/2}$. One failed run consumes at least one failed base, giving exponent $(3/2)(53/130)=159/260$. The strict inequality $53/130<2/3$ is what allows the thinner set of starts.

**A second iteration.** For $k\in[V,2V]$, take $t=m_k$ and start the next run at $m_t$. Outside $O_\epsilon(V^{477/520+\epsilon})$ values of $k$, both runs have the prime conclusion of part 3, first with $T_k$ pinned and then with $T_t$ pinned. Indeed $k\mapsto m_k$ is eventually injective and $t\asymp V^{3/2}$. Apply the exceptional bound at both scales, using $(3/2)(159/260)=477/520<1$. Thus the operation “stack a tetrahedron, then take the smallest enclosing square by count” can be applied twice to select the bases. The estimate loses its power saving at a third application.

## A construction and its limits

**FINITE-EXACT.** With $t=256$, $T_t=2\,829\,056$, $n=1682$, the prime $q=2\,829\,583$ gives the following unrestricted positive tetrahedral counts.

| Portion | Count | Four stacks |
|---|---:|---|
| $d$ | 459 | $1+10+84+364$ |
| $e$ | 2906 | $1+35+1330+1540$ |
| $q-T_t$ | 527 | $1+20+220+286$ |

Run `python3 check_figurate.py` in this directory. The [checker](check_figurate.py) builds four layers of attainable counts, recovers the stacks by reversing the layers, and tests primes by a sieve. It checks the drawing directly through $n=40$. For each $32\le t\le512$ and $n=m_t,m_t+1$, it searches the full central interval until a prime works for all three portions and shifts $-1,0,1$. Of 962 pairs, 9 miss with unrestricted positive indices and 945 miss when all four-term decompositions require odd indices. See the [output](check_figurate.out). These are failures of the specified simultaneous test. No effective asymptotic cutoff follows from the counts.

The remaining geometric questions differ. For Legendre one must force at least one zero-degree left vertex in **every** border. For Pollock, after choosing one stack below a prescribed height, one must avoid the four-term exceptional set at **that height**. The translation estimate controls how many cuts can fail and leaves both pointwise questions open.
