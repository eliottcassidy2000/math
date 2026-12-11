# The flip star has an exact marked mate-multiplicity law

2026-12-11. Euler's moving-star calculation gives the mate union of the full short-flip star and identifies its two descriptions by re-centering. The union alone does not say how often a proposed mate can be used. Here is the exact polynomial for any partial star, allowing exactly one or both flip orientations at each marked outer edge and allowing the base type to be absent.

Let a central A-edge be fixed. Mark t=t₁+t₂≥1 other A-edges. At t₁ of them keep exactly one of the two flipped completions, and at t₂ keep both. Let b∈{0,1} indicate whether the base A is included in the family. Use variables z_j marking the number of successful flips at outer edge j, q marking success of the base, and set m_j=1 or 2 according to how many orientations are offered. After erasing all edges common to the whole marked star (except that an explicitly fixed A frame can always be kept), the positive mate signatures, divided by the mate degree d, are given by

    q^b product_(single j) (1+z_j)/2 · product_(double j) z_j
      + sum_(nonempty S subset [t]) [ product_(j in S) z_j^(m_j) ] / [2|S| binom(t,|S|)].

Interpret the constant term of the first summand as a zero signature and discard it if counting only the mate union. If the base is absent and t=1, the statement is simply a degree count for one or two switched types; the reduction in the proof still conditions on the given base frame, not a uniqueness assertion about that frame. Both formulas lift to larger port count after restoring shared edges.

## Two disjoint mechanism classes

First consider Q for which A∪Q is Hamilton. Different flipped types at one outer edge are the two reconnections after cutting its base edge and the central edge. Exactly one reconnects the two paths into one cycle. Independently swapping the endpoints of any noncentral base edge preserves the uniform distribution of A-mates, exchanges this choice at that edge, and leaves every other marked choice unchanged. Thus the t₁ retained single orientations have independent fair outcomes. A doubled outer edge always contributes one successful type, and the base contributes b.

If A∪Q has exactly two components, let S be the subset of marked outer edges outside the central component. For each j∈S **both** orientations of its flip connect the components, whereas a flip inside the central component can never repair the other component. If there are three or more components, no one flip can join them all. For a specified nonempty S of size s, the number of Q producing those two components is d_s d_(t+1−s) in the reduced chart; normalized by d_(t+1) this is 1/[2s binom(t,s)]. This proves the displayed polynomial.

For the full doubled star the geometric picture is especially simple: d proposed mates hit exactly t+1 types; for each s from 1 to t, another d/(2s) proposed mates hit exactly 2s types. Counts at the same hit multiplicity add. For any partial star with the base present, or with at least one doubled neighbor, the mate union is always d(1+H_t/2), independent of the retained orientations. If all neighbors are single and the base is absent, it is d(1−2^(−t)+H_t/2). In particular equal union sizes can mask different local multiplicities, even before any positive weighted inventory is considered.
