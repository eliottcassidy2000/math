# Exact distance for arbitrary composite targets on a marked reflective clock lane

This extends the [ternary parity-split theorem](https://github.com/eliottcassidy2000/math/blob/cc148b06c0fa9e7694c9222bb4a01d1224260fb8/research/collatz-ternary-mark-exact-parity-split-bank-distance.md). Work with any finite bank where row i has period L_i and equality of two reports means either e−f=0 mod L_i, or e+f=c_i mod L_i for its optional center c_i. On the lane e=r mod B, decode e mod T. This includes composite targets and targets with a binary digit. No primality, extra arithmetic descent, or Collatz hypothesis is required.

For each prime q with v_q(T)>v_q(B) and each η∈{0,1}, make one branch. For a proposed difference Δ=f−e, the branch imposes v_q(Δ)≤v_q(T)−1 and Δ/B≡η mod 2. Equivalently the branch has these finite upper bounds on valuations:
* at q, the target bound v_q(T)−1;
* when η=1, at 2 the bound v₂(B);
* elsewhere no bound. At a repeated prime use the smaller bound.

Discard a branch if its bounds conflict with the lower bounds from B|Δ, or with v₂(Δ)≥v₂(B)+1 on the even branch. In a surviving branch, let R be the rows whose L_i violates at least one upper bound. In R keep only reflection rows whose c_i is compatible with S≡2r+ηB mod 2B. Join rows whose center congruences agree on the gcd of their lengths. Let C be the maximum clique weight if row weights are nonnegative. **The exact minimum weighted distance between distinct targets is the minimum over the surviving branches of w(R)−C.** If T divides B, there is only one target value and no such distance to compute.

## Why the bound attains

For an actual pair take η=Δ/B mod 2 and any q witnessing distinct target residues; then on R direct agreement is impossible. The common sum S obeys the displayed lane congruence, because 2e=S−Δ must be 2r mod 2B. Every pair agreement on R is a compatible reflection, so its weight is ≤C.

Conversely let D be the lcm of B and the periods outside R; in an even branch also include 2B. By construction D obeys the upper bounds, and on an odd branch it has exactly v₂(B) powers of 2. Use Δ=D. This makes all rows outside R agree directly, forces the required distinct targets, and has the intended lane parity. Pick S from CRT for the maximizing clique together with S≡2r+ηB mod 2B. Then e=(S−Δ)/2 and f=(S+Δ)/2 lie in the lane, and attain exactly the stated loss (further positive-weight agreements would contradict the clique maximum). Add a sufficiently large multiple of all the periods and 2B to S if positive labels are required.

The same CRT test decides empty, injective, and robust cases: for ordinary unweighted distinct slots, t wrong reports and b flagged erasures are correctable exactly when the computed distance is at least 2t+b+1. A useful special case is a binary refinement T=2B: only the odd branch survives, with cutoff v₂(B). An odd-only analysis of a mixed target can therefore miss the worst pair. Conversely, if target and lane have no new binary digit, the odd branch may still charge weak even clock periods, as in the ternary theorem.

[Signed CRT holonomy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-coset-overlaps-signed-crt-holonomy.md) keeps the common mark through local decisions; here distinct targets split into valuation branches, but all reflecting rows within a branch still require **one** common sum. This is an address-only result.
