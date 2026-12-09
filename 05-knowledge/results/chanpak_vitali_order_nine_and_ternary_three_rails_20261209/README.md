# Vitali handoff through order nine, a moving short-score pump, and three square-sum rails

**FINITE-EXACT:** the widest consecutive fixed-short-*score* band grows from 7 to 15 to 54 odd heights at orders 7, 8, 9. The widest full-short-*ledger* bands are only 7, 5, 7. Orders 8 and 9 share a band of 14 odd heights from single score charts; the largest intersection of two full-ledger charts has only three.

**PROVED:** for every odd \(k\ge3\), two genuine fixed-short-score intervals at adjacent orders \(9+k,10+k\) meet edge-to-edge with no missing odd height. This produces four consecutive odd counts at each of infinitely many scales, not a widening or cofinite theorem. On the square-sum side three signed histories, or three positive histories with a parity-dual seed, fill the complete balanced radix-nine address interval. Three histories still do not make one path at their sum.

Inherit the [actual Vitali cross-order windows](../chanpak_vitali_cross_order_band_20261209/README.md), the [capacity bound and single-height overlap rail](../chanpak_vitali_long_cycle_capacity_and_order_overlap_20261209.md), the [micro/macrocosm atlas](../micro_macro_descent_atlas_20261205/README.md), the [Ferrers and ternary-column decomposition](../zeckendorf_ferrers_ternary_double_carry_20261208/README.md), and the [positive pointed-set carry model](../chanpak_f1_physical_carry_20261114/f1.md). Finite sets and their marked representatives are the \(q=1\) analogy here; no field operations are used.

## 1. Exact absolute height windows, not their convex hulls

By [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), each packing of disjoint odd directed cycles contributes two choices per cycle. A cycle of length at least \(n-2\) meets every other odd cycle. If \(L\) counts these long cycles, \(H=S+2L\), with \(S\) the short contribution including the empty packing. At orders 8 and 9, the short ledger is \((c_3,c_5,d_{33},d_{35},d_{333})\) and
\[
 S=1+2(c_3+c_5)+4(d_{33}+d_{35})+8d_{333}.
\]
This uses the entire short packing contribution, even when the shorter cycles fill most or all vertices together.

The [atlas generator](atlas.cpp) builds all tournament isomorphism classes by adjoining a vertex with all possible contact masks. To canonicalize a child it refines invariant score classes by outgoing counts into each class, then minimizes the comparison code over the remaining permutations within those ordered classes. Every order-\(n\) tournament has an order-\((n-1)\) deletion so the generator is complete. There are 456, 6,880, 191,536 classes at orders 7–9, and 353, 6,008, 178,133 strong classes respectively. Counts are from odd-cycle support lists; an independent ordinary Hamiltonian subset DP tests the ledger on a regular subsample.

| Restriction | Widest at 7 | at 8 | at 9 | Largest intersection of a single chart at 8 and a single chart at 9 |
|---|---:|---:|---:|---:|
| Fixed full short ledger | 7 | 5 | 7 | 3 |
| Fixed short contribution \(S\) | 7 | 15 | 54 | 14 |

One record order-nine score chart, \(S=769\), gives all the odds in **1207–1313**. The largest order-nine ledger band is **2193–2205** at \((25,127,76,158,7)\). For a literal large intersection take \(S=341\) at order eight, band **477–503**, and \(S=321\) at nine, band **469–521**. Their shared band has 14 consecutive odds. Allowing the score chart to vary, the union of non-singleton score intervals at orders 8 and 9 shares every odd from 143 through 575; this statement about two unions must not be mistaken for one pair of charts.

The exact greedy interval-cover rule (pick the interval reaching farthest right from the first uncovered odd) needs **76 non-singleton score charts** to cover every odd from **59 to 2667** using orders 7–9. It is optimal within these intervals by the standard replacement of the first interval; the replay checks each actual step. The coverage uses attained cells only. It is not a new unconstrained finite Chan–Pak frontier.

## 2. A literal finite-to-infinite handoff for the moving cutoff

Let \(v\) be a root of a strong seed on \(n\) vertices. Append \(k\) ordered near-sinks, so old nonroot vertices beat every new vertex, new vertices form a transitive chain, and all new vertices beat \(v\). Write \(K=H(T-v)\), \(E\) for paths ending at \(v\), and \(Q\) for two-slot covers with the second path starting at \(v\) (first may be empty). The [rooted transfer](../chanpak_tagged_residue_and_height_20261209/README.md), with all attachment digits 1, gives
\[
 H_k=B\,2^k+C,\qquad B=Q-K,\quad C=H-Q+2K-E,\quad k\ge1.
\]
This retains strength: the old core reaches the chain and each new vertex returns to \(v\).

Let \(A_j\) be the sum of Hamiltonian path counts starting in the out-neighborhood of \(v\) in all \((n-1-j)\)-vertex induced restrictions of \(T-v\). For \(k\ge3\) every long cycle must meet the chain and the root, and follows one such old path and a nonempty increasing sublist of the tail. Thus the number of cycles omitting exactly \(r\le2\) vertices is
\[
 c_{n+k-r}=\sum_{j=0}^r \binom{k}{r-j}A_j
\]
when \(n+k-r\) is odd. It follows that the moving short contribution is
\[
 S_k=
 \begin{cases}
 B2^k+C-2(A_1+kA_0),&n+k\text{ even},\\
 B2^k+C-2\left(A_0+A_2+kA_1+\binom{k}{2}A_0\right),&n+k\text{ odd}.
 \end{cases}
\]
For a seed bank of the same order and slope \(B\), the two signatures to hold fixed are therefore \((A_0,C-2A_1)\) and \((A_0,A_1,C-2(A_0+A_2))\). They are different. In fact, two fixed seeds with distinct pumped heights cannot maintain score equality on infinitely many orders of *both* parities: the exponential terms first force common slope, and comparing the two polynomial signatures forces a common intercept. The finite transient is real (\(k\ge3\) suffices for the equation); waiting longer does not erase the parity distinction.

Here is a **gapless handoff at every odd \(k\ge3\)**. Each listed seed has order nine. A code bit at \(j(j-1)/2+i\) means \(i\to j\), for \(0\le i<j<n\). See [small verifier](pump_check.py).

| Target order | Seed code, root | \(B,C\) | \(A_0,A_1,A_2\) |
|---|---|---|---|
| \(9+k\), even | 43089667362, 1 | 1384, 39 | 92, 189, 191 |
| \(9+k\), even | 35503211648, 0 | 1384, 41 | 92, 190, 198 |
| \(10+k\), odd | 2349930497, 1 | 692, 43 | 29, 80, 101 |
| \(10+k\), odd | 2349205541, 1 | 692, 45 | 29, 80, 102 |

Use \(k\) new vertices on the first two boards and \(k+1\) on the last two. The slopes match absolutely because \(692\,2^{k+1}=1384\,2^k\). The lower two values \(1384\,2^k+39,41\) lie in one even-order short-score fiber, and the upper two \(1384\,2^k+43,45\) in one odd-order short-score fiber. The bands **abut on the odd lattice**, not share a value. The first certificate is 11111, 11113 at order 12 and 11115, 11117 at order 13. Other seven-site seed banks in the verifier give a three-odd interval on each even order from 10 and a two-odd interval on each odd order from 11 (independently centered). These results use the moving cutoff, not a fixed cap on cycle length. They give actual repeated handoffs, but fixed widths at geometric centers cannot fill the gaps between scales.

## 3. A two-coordinate Vitali test that tolerates distributed holes

This sharpens the [coprime widening criterion](../chanpak_vitali_cross_order_band_20261209/README.md) in the situation where total hole counts grow with scale. Let \(A\subseteq[0,U]\), \(B\subseteq[0,V]\) be integer survivor sets and \(a,b\) coprime positive weights. Normalize the rows by splitting \(A\) modulo \(b\) and \(B\) modulo \(a\), and stripping each residue. Suppose **every** length-\(w\) consecutive window lying wholly in each permitted row of \(A\) misses at most \(d_A\) cells, each such window of \(B\) misses at most \(d_B\), and \(d_A+d_B<w\). If \(U\ge bw-1,\ V\ge aw-1\), then
\[
 [\,G+ab(w-1),\ aU+bV-G-ab(w-1)\,]\cap\mathbb Z
 \subseteq aA+bB,\qquad G=(a-1)(b-1).
\]
No bound on the *total* holes is required. To prove it, apply the full-box coprime interval lemma to \(t-ab(w-1)\) in the smaller boxes \([0,U-b(w-1)]\) and \([0,V-a(w-1)]\). One solution \((x,y)\) gives \(w\) distinct candidates \((x+jb,y+a(w-1-j))\). The two coordinate rows trace opposite consecutive windows along the same diagonal; together their holes kill fewer than \(w\) candidates. This is the finite Vitali selection on a Ferrers strip: preserve the row alignment until selecting a survivor. At equality one can kill the entire diagonal (take \(a=b=1\), \(w\) positions on the diagonal at \(t=w-1\), split the holes between the two rows). It does not permit sliding one box based merely on its average density.

For tournaments the test only applies when the two survivor sets share the **actual** gluing readouts that make the height \(aA+bB\); equality of the short score alone does not give that interface. In return for fixed-width edge losses, the test asks for a local defect bound instead of a global one. This is a precise widening target to combine with the pump, not an assertion that the tested banks meet the hypothesis at all scales.

## 4. Three square-sum histories now cover the entire address window

Inherit the [scale-nine F-to-F physical profile](../square_sum_nine_gluing_20261209/README.md), not the scalar recurrence alone. From even seed 54, subtract \(55\,9^k-1\) at depth \(k\). Histories have displacements changing by \(x\mapsto9x+d\), where \(d\in\{0,1,2,4\}\) if \(x\) is even and \(d\in\{0,-1,-2,-4\}\) if \(x\) is odd. The previous [even-only four-history proof and two-history persistent hole](../chanpak_vitali_triangle_localization_and_square_sum_four_rail_20261209.md) keep all displacements even. Allow odd parity and keep **three** histories \(x_1,x_2,x_3\), reading \(x_1+x_2-x_3\).

Invariant: at least one positive history has the same parity as the negative history. Use that matched pair to produce any even contribution in \([-4,4]\) by choosing from the signed \(0,2,4\) digits of their common parity. Their parities stay fixed. If the wanted balanced digit \(t\in[-4,4]\) is even, the unused positive history contributes zero. For an odd \(t\), it contributes its allowed \(+1\) or \(-1\); the residual is still even and in \([-4,4]\). This preserves the invariant in all six allowed parity states, starts from \((0,0,0)\), and proves that every integer in
\[
 [-(9^k-1)/2,(9^k-1)/2]
\]
is an exact three-history contrast from profiles returning to F at each step. In this same centered difference problem two histories are insufficient in general (the old 46 hole at depth 3). The third row has supplied a parity digit, not an independent extra even coordinate. This is why forgetting the parity along with the weights loses the mechanism.

There is also a **positive sum** version. The verified one-step image \(495/496\) supplies an odd F seed. An odd seed gives the opposite unsigned displacement to the even-seed history by taking the parity-dual digit at each step. Use two initial indices 54 and one 495. At depth \(k\) the sums of their three actual indices contain the whole interval above translated by \(606\,9^k-3\). Each summand labels a real nice pair; the sum itself is not yet certified as one nice pair. This is exactly the distinction between choosing a representative of a finite fibre and inventing a physical gluing.

## Replay

~~~sh
c++ -O3 -std=c++20 -fopenmp atlas.cpp -o /tmp/atlas
OMP_NUM_THREADS=8 /tmp/atlas > /tmp/atlas9.tsv
python3 replay.py /tmp/atlas9.tsv
python3 pump_check.py
~~~

**Frontier.** The microscopic data now transfer to genuinely adjacent fixed-short fibers after a small transient, and a three-rail positive sum is interval-complete at the scalar square-sum level. To prove eventual Chan–Pak coverage this still needs a mechanism that widens the physical bands fast enough, or produces enough aligned centers. To turn the three indices into one square-sum witness one needs a certified endpoint-preserving sewing operation, not a translation of paths by their index sums. Neither conclusion is claimed here.
