# The cross-packet margin code has distance ten, with an exact mixed whole-mask defect

In the conditional Moore-57 minimum-eigenword layout, keep the named five-anchor blocks. The two named coverage banks can be described by the linear map
```
X ↦ (F,G) = (X N_-^T, N_+ X).
```
Here N+ and N− have one column per packet, each the indicator of five same-sign anchors; two distinct columns in either bank intersect in at most one anchor. The physical masks are complements of these margins. [Turing's uniqueness result](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) recovers the true cross matrix from these two margins. We show that the pair of real-valued margins themselves has **scalar Hamming distance exactly ten**. This corrects any s named scalar erasures and e wrong values when 2e+s<10, even across both shores. This is not the same as losing ten entire packet masks. The analysis is conditional and does not decide the 90-site layout.

## Distance ten

Two elementary facts about either N, also used in [the one-shore nine-whole-mask theorem](https://github.com/eliottcassidy2000/math/blob/7923db5424b832e0ef4f8fbb82daed7de76d0379/research/moore57-named-cross-packet-margins-nine-erased-packets.md):

1. A nonzero linear combination with m≤5 nonzero coefficients has at least m(6−m)≥5 nonzero anchor values: each selected block has at least 6−m private anchors.
2. Every nonzero real kernel vector of N has at least ten nonzero coefficients. Pick a positive block; its five anchors require five distinct negative blocks to cancel. A negative block in turn requires five distinct positive blocks.

Apply the compatibility equation N+F=G N-ᵀ to a nonzero pair of margin differences. Let r and s be the number of scalar nonzeros in F and G respectively. If one bank is zero, any nonzero column or row in the other must have weight at least ten by fact 2. If both are nonzero and r+s≤9, interchange shores so that s≤4. Each column of N+F is supported on at most s positive anchor rows, because that is true of G N-ᵀ. Hence every nonzero column of F needs at least six nonzero coefficients by fact 1. There is therefore only one nonzero column of F. But now every row of G N-ᵀ is supported on at most one negative anchor, whereas applying fact 1 to any nonzero row of G gives at least five. This contradiction proves the distance bound. An elementary matrix with one nonzero cross entry changes exactly five anchor values in each bank, giving distance ten.

The decoder may first recover missing margins using only the linear compatibility constraints; if necessary it can enumerate which scalar reports were wrong, solve linear equations, and select the unique compatible pair at the prescribed radius. The proof used only compatibility, so uniqueness at that radius also holds in this enlarged linear decoder. Given the uncorrupted margins, apply the known nonnegative decoder to recover the true matrix. Sharpness refers to arbitrary real cross matrices, and also to nonnegative matrices compared to the true adjacency (remove a true cross edge); it is not an example of two full Moore graph completions.

## Missing whole masks on both shores

A whole mask means a row of F indexed by a positive packet, or a column of G indexed by a negative packet. Let S and T be the respective erased index sets, each of size at most nine. For two compatible copies of the surviving data, their differences necessarily have the form
```
F_S = W (N-_T)^T,       G_T = N+_S W,
```
with every other mask difference zero, for a **unique** real |S|×|T| matrix W. Indeed compatibility reads N+_S F_S=G_T (N-_T)^T; apply a left inverse for N+_S (fact 2) to recover W from G_T, then use the row independence of (N-_T)^T to recover that G_T=N+_S W. Conversely a change W supported on the erased packet rectangle produces precisely these margin differences. If either side is empty, the remaining erasures are determined, recovering the one-shore result. If both sides are nonempty, an erased mask on each side already allows a free scalar in the real margin model: there is no uniform whole-mask guarantee against mixed erasures without extra data. For mixed erasures that hit a true cross edge the same example works with nonnegative candidates by subtracting that entry. Neither the rectangle formula nor the example says that a competing Moore graph exists.

Archive routes: [the noisy sign mask](https://github.com/eliottcassidy2000/math/blob/81842362c238ce8d4f4c0dd82a0610889fa150de/research/moore57-support90-optimal-two-packet-sign-mask.md) motivates measuring errors in actual coordinates; [the two fixed endpoint carry read](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md) keeps the two banks rather than only their pooled shadow; [marked five-packet peeling](https://github.com/eliottcassidy2000/math/blob/8dfd39f2ba928391e5e9d1d3e5929b883618448d/research/moore57-support90-marked-five-packet-peeling.md) is the related but different peeling test with intact masks. Here the fault distance comes from private anchors and compatibility alone, prior to any use of a Moore graph degree or zero-packet budget.
