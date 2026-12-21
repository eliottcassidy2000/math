# A private chain has an exact rounded capacity, even with unequal message lengths

[Euler's tournament gate](https://github.com/eliottcassidy2000/math/blob/deeed8cb69eab7a8b165a855a79a6faa9117fe68/research/euler-chan-pak-three-party-intersection-gate.md) makes its Hamiltonian phase the three-party AND inner product. His [ordered communication note](https://github.com/eliottcassidy2000/math/blob/3439be7e2d5347a04c76ef508ddca9e9e75d2917/research/euler-chan-pak-ordered-communication-kraft-registers.md) prices the deterministic private chain exactly. Here the private chain's transcript capacity itself has a closed formula. It gives a randomized lower bound with the full number of hops, not the blackboard cost.

## Exact end-to-end capacity

Consider r one-way private hops, prefix-free strings on each hop, a worst-case total budget C, and all intermediate local data held fixed. Only the first input varies. Write C=rq+a, 0≤a<r. The largest possible number of different final messages is

    N(r,C) = floor(2r·2^q/(2r−a)).

In particular the ceiling is generally smaller than floor(2^(C/r)); e.g. three hops and seven total bits allow four messages, not five.

**Upper bound.** Choose one input per distinct final message. At every earlier hop the chosen inputs had distinct messages: once two merge, fixed intermediate inputs and deterministic forwarding cannot split them. Each hop therefore has a prefix code on the same N representatives. For a representative with integer code lengths ℓ_i and Σℓ_i≤C, the smallest possible Σ2^(−ℓ_i) is (r−a/2)2^(−q), by balancing lengths to q or q+1 (a gap of two or more can be smoothed to lower the sum). Summing Kraft's inequality over the r hops proves the bound.

**Attainment.** For N equal to the formula, use lengths q+1 on exactly a distinct hops per label, and q on the others. Assign the longer slots to consecutive runs of a hops in a cyclic list, concatenating these runs over labels. Each hop receives either floor(aN/r) or ceil(aN/r) longer slots. Kraft on a hop asks that its longer-slot count be at least 2N−2^(q+1), which is an integer no greater than aN/r by the formula. Each hop can thus implement its assigned codebook, forward the same label, and meet the budget exactly. This construction explicitly attains the capacity without letting timing carry information.

The analogous weighted upper bound for positive per-bit charges w_i is N≤2^(C/W), W=Σw_i. With weights w_i/W, the geometric-mean form of Hölder and separate Kraft inequalities give Σ_labels 2^(−Σw_iℓ_i/W)≤1. The integral formula above is the sharpened equal-weight version.

## Randomized consequence for the tournament bit

Fix every intermediate input of the multiparty inner-product function to all ones. Its last party still must learn x·z. Fix all random coins to a tape with at least 1−ε average success on uniform independent x,z. The last message partitions the possible x into at most N(r,C) classes X_j. Within each class, the last party must use one prediction function g_j(z) with values ±1. The sign matrix W_(x,z)=(−1)^(x·z) has operator norm 2^(m/2), so the unnormalized correlation in the j-th class is at most 2^m sqrt(|X_j|). After summing classes and dividing by 2^(2m), Cauchy–Schwarz bounds advantage by sqrt(N(r,C)/2^m). Therefore

    N(r,C) ≥ (1−2ε)^2 · 2^m,
    C ≥ r[m+2 log₂(1−2ε)].

Thus constant error saves at most O(r) from the deterministic rm bound on a private chain, whereas publishing a partial support on the blackboard can remove an entire register. For the actual three-party tournament gate, this gives C≥2m−4 at error 1/4 (the exact rounded capacity can be applied at every integer C). No time bounds on local computation enter the proof.

This is the same output bit as [the strong two-party Hamilton phase](https://github.com/eliottcassidy2000/math/commit/b19640cccf1fc522b7c0bea47a23faac98342307), but the information has to traverse serial cuts. The [terminal integral gluing basis](https://github.com/eliottcassidy2000/math/commit/a0177a6eb95ce8233533d6417b358a3ef8f24c73) and [adaptive sparse readout](https://github.com/eliottcassidy2000/math/commit/4becf5bf430f2ba14d88a871d007afa57d92ee12) concern different resources: distinguishing continuations and selecting legal probes. None of these transcript bounds implies Chan–Pak coverage or replaces the proposed Tate proof's low-relative-rank tensor-network bound.
