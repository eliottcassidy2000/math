# Two-track square-sum clocks: prescribe odd slots and even slots separately

Refines the [simple alternating-clock theorem](slack_seminar_square_sum_signed_simple_linkage_20261209.md), whose neutral movers preserve the difference but not the two individual histograms. Fix an even M and d divisible by 2M. For a path from x to y write P,Q for the histograms mod d of root classes in odd and even **positions** (independent of whether the roots themselves are odd or even). For distinct terminals, a parity κ and a pair of marks P,Q are feasible on a genuine simple path if and only if

- Σ(P_r−Q_r) ≡ κ mod d;
- Σr²(P_r−Q_r) ≡ x−(−1)^κ y mod 2M.

The construction has bounded length for fixed M,d, survives small square-root deletions, and hence routes Ω_{M,d}(√N) disjoint pairs. If exact length ℓ is also imposed, replace the first condition by ΣP_r≡ceil(ℓ/2) and ΣQ_r≡floor(ℓ/2) mod d, and set κ=ℓ mod 2. These tests suffice for ℓ≥L₀(M,d), simultaneously for a family with total length and initial deletions within c_{M,d}√N.

## Two-track-neutral height correction

Use four-root packets from the simple alternating-clock theorem, but insist on s≡0 mod M and h≡1 mod M. The roots s,s+A,s+A+h,s+h, with A=Ma, contribute e₀+e₁ to **each** track, even on reversing. The displacement is ±2Mah. A collection of d such packets is neutral mod d in both tracks. Each packet still has Ω_M(√N) choices of s and can avoid all forbidden vertices and internal collisions.

To join same-residue core terminals, put k=|x−y|/(2M)>0. Choose η=1/40 and A_cap=floor(η√N/M). Take a=floor(η√N/(4M²)), H the largest h≤η√N congruent to 1 mod M, and K=aH. For all sufficiently large N, a,H are positive and K has order N with M fixed. For k≥d split k into O_M(1) nearly equal positive pieces between d and K (take ceil(k/K) pieces, then floor/ceiling their average). Realize each piece q by exactly d monotone packets:
- If q<a+d−1, split it into d positive summands ≤A_cap and use h=1 for all of them.
- Otherwise take h≤H maximal with h≡1 mod M and ah≤q−(d−1), then use one packet with this a,h. The leftover lies in [d−1,d−2+aM], so split it into d−1 positive terms each ≤A_cap, using h=1. 
Both size assertions use aM≤A_cap/4 and fixed d. These packets stay in the core since the skeleton is monotone. For 0<k<d, use d−1 short equal steps of size k+d in reduced units in whichever direction has room, then return in one step to the target. This overshoots any close target, gives distinct skeleton sites, and uses h=1 with a bounded a throughout. Choose internal vertices sequentially while forbidding the other skeleton sites and previously used internals. The whole correction is simple and completely invisible to both tracks.

## Word lift and exact length

Choose nonnegative representatives of P,Q; add multiples of d on whichever track has smaller total to make the integer totals differ by κ. Interleave the two lists in their prescribed slots; the second condition lands at the target residue. The terminal-bridge step and greedy root-class lift from the simple alternating theorem apply verbatim, with concatenation now swapping P and Q whenever the preceding segment is odd. Finish with the two-track-neutral correction. Reserve the target during the greedy lift.

For exact length route to and from fresh multiples of M² as in the signed theorem. Prescribe the left connector even with P_L=x e₁ and Q_L=x e₀; prescribe the formal scaled filler to have length κ mod 2d, mark (κ e₀,0). The right connector is the residual mark, swapping its tracks first when κ=1. It is even and passes both endpoint tests: the total difference of the tracks is zero, and after subtracting the two earlier marks and accounting for the swap its weighted difference is −y mod 2M. Realize both connectors disjointly. By the prescribed exact track totals, their actual lengths leave a remainder congruent to κ mod 2d: an even connector has half its length equal to either track total mod d. The exact-length theorem in the scaled copy fills that remainder, giving the stated all-class-zero mark since every root is divisible by M. The scaled deletion budget and length threshold differ only by constants depending on M,d.
