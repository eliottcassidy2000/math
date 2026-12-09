# Vitali packing for fixed-short Chan–Pak bands, and an infinite three-order overlap rail

2026-12-09. **PROVED:** an infinite common-height rail at three consecutive strong orders, hence existential overlap at every neighboring pair from order 7 on; a capacity bound on fixed-short width in arbitrary bounded-apex words; and its quantitative covering consequences. **OPEN:** connecting wide, consecutive odd bands across orders to cover every sufficiently large odd height, or deriving an unrestricted ternary recursion.

Inheritance: [finite fixed-short overlaps and finite-template rigidity](chanpak_short_fibre_interval_overlap_and_template_rigidity_20261209.md), [moving long/short ledger](chanpak_odd_cycle_size_fibres_20261209/README.md), [the rooted shared-triangle move](chanpak_ternary_return_and_square_sum_nine_block_20261209.md), [micro/macro descent atlas](micro_macro_descent_atlas_20261205/README.md), [actual pointed-set carries](chanpak_f1_physical_carry_20261114/f1.md), and [the Ferrers ternary columns](zeckendorf_ferrers_ternary_double_carry_20261208/README.md). The relevant two Vitali ideas are an interval packing lemma and a warning about projections that forget pointwise depth; neither is a nonmeasurability claim about these discrete sets.

## 1. There is an actual overlap at every adjacent strong order

The following uses the same directed spanning-cycle mask convention as the previous interval note. Keep \(0\to1\to\cdots\to n-1\to0\); on all remaining pairs in lexicographic order read bits low first, with 1 reversing the increasing edge. Let \(h=H(T)\) and \(M_t\) be the number of failed rooted seams at \(t\), as in the inherited shared-triangle construction.

| input order | mask | root | \(h\) | \(M_t\) | child count |
|---:|---:|---:|---:|---:|---:|
| 7 | 34 | 1 | 65 | 99 | 393 |
| 8 | 533025 | 6 | 131 | 0 | 393 |
| 9 | 101711875 | 7 | 131 | 0 | 393 |

Replay each base by ordinary subset path DP. In addition compute \(R_t=\sum_{P\text{ starting at }t} H(T-V(P))\) with \(H(\varnothing)=1\), and subtract \(h\); equivalently count ordered two-path covers whose second path starts at \(t\), including an empty first path. This gives \(R_t=164,131,131\), respectively. All input boards are strong by the fixed spanning cycle.

The shared-triangle extension adds \(u,v\) with \(u\to v\to t\), and all other old-to-new arcs forward. It preserves strongness (all old vertices reach \(u\); \(v\) returns to the strong old core via \(t\)). Its Hamilton count is \(3h+2M_t\). Its **new** root \(v\) has \(M'_v=0\): its sole exit is \(t\), and deleting \(v\) leaves \(u\) as the sink, so no residual Hamilton word ends at \(t\). Thus all three 393 boards, of orders \(9,10,11\), can be pumped identically from a root with zero defect.

**Consequently for every \(j\ge0\), \(393\cdot3^j\) has strong realizers at orders \(9+2j,10+2j,11+2j\).** The already known 131 witnesses at \(7,8,9\) finish the statement for adjacent orders from 7. This is a permanent adjacency-in-order theorem, not yet a permanent band-in-height theorem: the overlap rail itself supplies only logarithmically many different heights up to \(X\). The pumping does not preserve an original full moving-cutoff ledger, and multiplying intervals would multiply their gaps as well. No claim is made of width larger than a singleton at these pumped overlaps.

## 2. Long-cycle capacity without a finite template assumption

Let \(T\) have order \(n\). Suppose deleting a set \(A\) of \(k\ge1\) apices leaves a transitive spine of order \(m=n-k\); apex contacts can be arbitrary and may use an unbounded number of positional roles. Give each directed odd-cycle packing weight \(2^{\#\text{cycles}}\) as in [Grinberg–Stanley](https://arxiv.org/abs/2307.05569). Fix the entire packing ledger for cycles of length **less than** \(n-r\), with \(0\le r<n/2\). For \(r=2\) this is precisely the moving short/long boundary of the previous note. A pack has at most one cycle of length at least \(n-r\); its remaining contribution, for each such \(C\), is \(2H(T-V(C))\). The fixed short weight is therefore a common baseline for the whole fibre.

**Capacity theorem.** Even comparing different contact words or different boards with a transitive deletion of size \(k\), the span of heights in any one such fibre is at most
\[
 B(n,k,r)=2(k-1)!\,k^{\,n-k}\sum_{j=0}^{r}\binom nj.
\]
For the original \(r=2\), use only odd remaining lengths in the sum, in particular just \(j=1\) when \(n\) is even.

**Proof.** Fix the complementary support of a candidate long cycle; suppose it contains \(a\) apices and \(b\) spine vertices. The cycle must use \(k-a\ge1\) apices, since a transitive spine has no directed cycle. Root the cycle at its least apex, order its other apices, and assign each retained spine vertex to one of the \(k-a\) gaps around that cycle. Each gap's order is forced by transitivity. The residual Hamilton word has some order of the \(a\) remaining apices and assigns its \(b\) spine vertices to \(a+1\) ordered runs. This gives at most
\[
 (k-a-1)!\,a!\,(k-a)^{m-b}(a+1)^b
 \ \le\ (k-1)!\,k^m
\]
pairs (cycle, residual path) for each complementary support. The inequality uses \(a+1\le k\) and \(k-a\le k\). A valid pair can be decoded from its marked support, its two apex orders and two finite assignment maps; legality only shrinks the target finite sets. Sum over at most \(r\) omitted vertices, multiply by 2, and use the common short baseline and nonnegativity. This is a physical \(\mathbb F_1\) lens, not construction of a field with one element: one is counting compatible maps to gap sets, without fractions, independence assumptions, or forgetting the apex order.

The base \(k\) in the count of near-full-cycle terms really can occur. Take a transitive spine with \(k+1\) left guards \(L_0,\dots,L_k\), a free ordered bulk of \(b=n-3k-2\) sites, then \(k+1\) right guards \(R_0,\dots,R_k\). Add apices \(A_1,\ldots,A_k\). Impose \(R_{i-1}\to A_i\to L_i\), and \(A_k\to L_0,\ R_k\to A_1\). Assigning bulk sites freely to \(k+1\) increasing runs gives \((k+1)^b\) Hamilton words, using guard pair \(L_i,R_i\) in run \(i\). For spanning directed cycles, use \(k\) gaps between successive apices: the wrap gap from \(A_k\) to \(A_1\) contains the two left and two right guards indexed \(0,k\), in increasing order, and the other gaps use their usual guard pairs. This gives \(k^b\) Hamilton cycles and proves strongness. At odd \(n\) these are long odd cycles. This example shows sharp *exponential scales* for the raw reads, not sharpness for width inside one equal-ledger fibre.

## 3. When the capacity is too small for overlap

For fixed \(k\) and \(r=2\), the bound is \(O_k(n^2 k^n)\), whereas the full-run scale above is \((k+1)^{n-O(k)}\). This remains true with many nonhomogeneous contact words, unlike the earlier finite-template theorem. In the relaxed boundary \(r\le\rho n\), \(0\le\rho<1/2\), the binomial-volume estimate \(\sum_{j\le \rho n}\binom nj\le\exp(n\mathfrak h(\rho))\) gives an exponential separation whenever \(\mathfrak h(\rho)<\log(1+1/k)\), with \(\mathfrak h(x)=-x\log x-(1-x)\log(1-x)\). The test follows, for example, by bounding the binomial sum with \((1+t)^nt^{-\rho n}\) at \(t=\rho/(1-\rho)\). The boundary values of \(\rho\) at \(k=2,3\) are about .14028 and .08369. Thus allowing companions below the longest cycle and moving the cutoff by a small linear fraction still need not recover the full-run scale. For the original \(r=2\), even varying \(k=o(\sqrt{n/\log n})\) makes \(B/(k+1)^{n-3k-2}\to0\): the log ratio is at most \(-(n-k)/(k+1)+O(k\log(k+1)+\log n)\).

**Cross-order obstruction.** Suppose a proposed chain takes at most \(M\) certified intervals per order from these bounded-\(k\) fibres and, in a height shell \([X,2X]\), uses only boards on a lane \(H\ge c\lambda^n\) with \(\lambda>k\). This last condition is a location hypothesis; it is not a claim about all strong tournaments. Orders relevant to the shell are \(O(\log X)\), at most \(\log_\lambda(2X/c)\). The total number of covered odd cells in the shell is therefore
\[
 O_{c,k,\lambda}\!\left(M X^{\log_\lambda k}(1+\log X)^2\right)\quad(k>1),
\]
and \(O_c(M(1+\log X)^3)\) if \(k=1\) and \(\lambda>1\) is fixed. Counting hulls instead of verified intervals can only increase these upper bounds. In particular \(M=O(1)\) cannot cover a positive fraction. Even if a single chosen band per order has touching successors, summing its widths up to order \(n\) cannot move a connected chain from a fixed start to heights growing at rate \(\lambda^n\). A finite transient or a fixed shift in the order origin cannot change this exponent mismatch.

**Vitali version, with an actual packing certificate.** Replace each attained odd rank by a unit cell and retain only *unbroken* certified intervals intersected with the shell. Repeatedly select a longest interval and discard those intersecting it. Every discarded cell lies in a triple-length enlargement of a selected interval, since its own interval is no longer. Thus positive shell coverage \(\eta X\) gives disjoint genuine witness intervals of total length at least \(\eta X/3\), and hence at least \(\gg_{\eta,c,k,\lambda}X^{1-\log_\lambda k}/(1+\log X)^2\) disjoint pieces for \(k>1\) on the specified lane; the preceding mass bound gives the analogous logarithmic-power denominator for \(k=1\). This is a quantitative lower bound on how many genuinely separate fibre-location choices a full-coverage construction needs. It is not legitimate to start by taking hulls and then count their masses as realized witnesses.

## 4. The two-dimensional reading, and what chaos can and cannot mean

- **Micro to macro:** the marked seam can propagate the same height into three distinct strong orders forever (§1), but height density is a separate axis. The explicit gap-set count identifies what is erased by reporting just the long-cycle scale. This is the same lesson as the [marked micro/macro atlas](micro_macro_descent_atlas_20261205/README.md): preserve the interface that returns, not the accidental equality of a readout.
- **Ferrers/Zeckendorf:** order and absolute height form a two-coordinate witness table. Multiplication by three supplies a vertical pump in the older fixed-unit Ferrers columns; it does not fill horizontal gaps. An actual Zeckendorf-like decoder has disjoint, adjacent rank ranges for its legal prefixes. For this problem the corresponding attainable sets need a verified rank interval **and** its absolute position. Neither the local width nor the orbit depth alone selects the target.
- **Square sums:** the [scale-nine bounded reset](square_sum_nine_gluing_20261209/README.md) is a real ternary macro action with marked parity, and its finite initial seed is explicit. But the known certified table has missing continuation cylinders. A finite shift or seed change does not by itself erase these cylinders: a missing length-\(j\) prefix excludes one whole \(\asymp9^{k-j}\)-cell block at depth \(k\) for that table. Closing a returning profile language, rather than measuring its density or lengthening its transient, is the analogue of the exact interval-cover requirement here.

The decisive positive test is now sharper: exploit growing interface complexity to give new interval **locations** as well as width, or exhibit a lower-height lane whose certified bands can actually join before the long-cycle capacity becomes negligible. The first order-overlap task has a positive answer (§1); the horizontal all-height cover has not been proved.
