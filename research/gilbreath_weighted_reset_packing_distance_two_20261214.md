# Weighted reset packing: certify two required edits in a single window

This strengthens the [one-edit disjoint-window bound](https://github.com/eliottcassidy2000/abstract-structures/blob/8af52dc87dd97b0dc9089688cf8e6c40d4d7c1b6/cards/marked-ray-escape/gilbreath-copy-reset-packing-edit-lower.md). On the million-sign eight-copy tape, making the **whole tape nonreset** requires at least **46,839** physical sign flips at twist zero or **46,795** at twist one. These are unconditional finite lower bounds in the joint parity-edit optimizer. They are exact for the interval relaxation with both one- and two-edit requirements, not exact whole-tape edit distances or integer Gilbreath claims.

## 1. The weighted interval relaxation is exact

A physical column interval \([l,r]\) has certified demand \(t\) if every modification of fewer than \(t\) signs inside those columns still resets. All global nonreset repairs must then satisfy \(\sum_{i=l}^r e_i\ge t\), where \(e_i\) is the number of sign edits in column \(i\). Demand is monotone under enlarging a physical interval: a subwindow that resets makes any containing window reset, before or after any local edit budget.

For any collection of interval demands, the exact minimum of the resulting relaxation with \(e_i\ge0\) equals the maximum total demand of pairwise disjoint intervals. To see this directly, let \(D[r]\) be the maximum packed weight through column \(r\), with \(D[-1]=0\). Then
\[
D[r]=\max\left(D[r-1],\ \max_{([l,r],t)}(D[l-1]+t)\right).
\]
The differences \(e_r=D[r]-D[r-1]\) are feasible for **every** demand since \(D[r]-D[l-1]\ge t\), and their total is the packing optimum. Integer demands therefore have an integer optimum even in the real-valued relaxation. With only \(t=1,2\) these increments are at most two, so the physical per-column capacity does not lower the comparison. When packing two windows the final column of one cannot be the initial column of the next. For a fixed end and a fixed demand, only the shortest suffix with that demand is needed. This is the weighted counterpart of the Vitali/earliest-finish idea; it does not identify an edit assignment satisfying the actual optimizer.

## 2. Test every single edit without replaying the whole window per edit

For each update write \(T_j(d)=pH_j+\epsilon_j\operatorname{clip}(d,-q|J_j|,q|J_j|)\). In a window, store the **prefix image** interval at every column by applying these maps to both endpoints of the previous image, starting from the full real line. Separately store the **open suffix dependence domain** at every column: it is the incoming messages on which all later maps act without clipping. Start with the full real line at the final column. Work backward by taking the inverse under \(d\mapsto pH_j+\epsilon_j d\) of the next domain and intersecting with \((-q|J_j|,q|J_j|)\). Empty domains stay empty. This is just the [transported-interval criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/682e47efef2debbb9693ec37add393eb6b381d9d/cards/marked-ray-escape/gilbreath-copy-exact-reset-interval.md) in message coordinates.

One sign edit at column \(k\) changes only the field \(H_k\) and the two adjacent couplings \(J_k,J_{k+1}\), dropping any update outside the window. Recompute at most two maps on the stored prefix image through column \(k-1\) (or start at the full real line for the first column). Intersect the resulting image with the unchanged suffix domain after the last modified map. **Positive width** is exactly survival; touching at a point does not count. This determines whether that edit destroys reset in constant work per bit after the two sweeps. Thus a length-\(W\) window of \(m\) rows costs \(O(mW)\) to certify against any single edit. It gives the same criterion as the [odd half-integer decoder](https://github.com/eliottcassidy2000/math/commit/9dc9594a5267ed64889e63c779a4676738842c6f) at one edit without exploring all corrected masks. No independence of overlapping edits, signs, or resets is assumed.

## 3. Exact replay results and algorithm

Use the prime sieve, absence of one-edge overlap, coordinates, and sign conventions of the [price-threshold scan](https://github.com/eliottcassidy2000/abstract-structures/blob/67fb959782897adf333a8637aca5d49fb54ef06a/cards/marked-ray-escape/gilbreath-copy-reset-price-threshold.md): eight copies, \(B=2^{17}\) physical columns, unit prices, and twist undone before forming fields. The [sliding census](https://github.com/eliottcassidy2000/math/commit/79d8e2c4854b82b795bdf071d09c1bbcd3bdd12c) certifies that every 20-update window resets. A 41-update window contains two such resets on disjoint physical columns, so has demand at least two.

For each end \(r\), binary search the latest starting column with demand one among up to 20 updates, and the latest with demand two among up to 41 updates; on early ends permit intervals of smaller length or no admissible suffix. Monotonicity justifies both searches. For demand one test whether the unedited prefix image collapses. For demand two first require the unedited reset, then scan the \(m\) possible edits at each column using §2. To reproduce the scan using the raw observed sign masks \(x_k\), if bit \(b\) is toggled at column \(k\), change \(H_k\) by \(+2\) for an observed minus sign and by \(-2\) otherwise; at each affected edge change \(J\) by \(+2\) if \(b\) was a disagreement and \(-2\) otherwise. All interval computations use integers and the two exact infinite endpoints. Feed the latest starts into the recurrence above. One optimal backtrack in each twist gives:

| Twist | Only demand 1 | Demand 1 and 2 | Demand-1 windows used | Demand-2 windows used |
|---:|---:|---:|---:|---:|
| 0 | 35,419 | 46,839 | 17,005 | 14,917 |
| 1 | 35,444 | 46,795 | 17,079 | 14,858 |

The largest shortest observed two-edit suffix has 23 updates for twist zero and 24 for twist one. The gain over unweighted packing is about 32 percent. A larger demand oracle can be substituted into the same exact interval relaxation, but neither the displayed gain nor the relaxation proves an integer wall result.

Archive routes: [all-price Hall decoding on incidence forests](erdos600_hall_incidence_forest_strongly_polynomial_all_prices.md) shows how shared witnesses become priced constraints; [native Collatz survivor packets](../05-knowledge/results/collatz_survivor_packets_20261015e.md) preserve the unspent budget across consecutive packets; [prime packing with a binary inverse](../05-knowledge/results/prime_packing_inverse_20261116/README.md) distinguishes actual disjoint address volume from declaring several correlated reads independent.
