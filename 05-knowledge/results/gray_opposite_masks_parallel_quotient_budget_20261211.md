# Exact Gray segment budget with parallel quotient directions

This continues [the order-two segment budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796988140843129?thread_ts=1796987362.235939&cid=C0CR5PHT4LR), using its suggested free subgroup action. Here the mask group is a binary subspace K, and we prescribe a terminal twist C in K, not just any representative of the zero orbit. We price a sweep visiting N distinct K-orbits, with one unit per physical bit flip, and with freedom to use several flips in a gap. This is a quotient sweep, not a claim about arbitrary geometric realization of a noncyclic subgroup action on a circle.

Suppose the nonzero projected physical coordinates in the quotient form a basis of an m-cube, with repetitions allowed. Assume C toggles only coordinates in a single nonzero parallel class v and in the zero class. Denote their counts by w and z, respectively; w is even. For 2 ≤ N ≤ 2^m the optimum is

```
N=2:  z + max(w,2).
N≥3:  z + max(2 ceil(N/2), w + 2 ceil(N/4)).
```

For instance, four prescribed reversing stencils projecting to one common direction require six flips for four distinct orbits, although the total weight and basic parity only require four.

**Lower bound.** Expand every gap into unit steps; the quotient is a closed cube walk visiting at least N vertices. Zero steps cost at least z, and steps in direction v at least w. Let R count the non-v nonzero steps. If N≥3, contract the matching in direction v: the projected base walk visits at least ceil(N/2) distinct vertices. As a closed walk of positive length R in a bipartite cube it visits at most R vertices and R is even; thus R≥2 ceil(N/4). The total nonzero length is even and at least N as well. For N=2 at least two nonzero steps are required.

**Upper bound.** For N≥3 set R=2 ceil(N/4) and k=max(w,2 ceil(N/2)-R). Choose a cycle visiting R vertices in the (m−1)-cube transverse to v, using a doubled edge if R=2. Such a cycle exists for every allowable even R. For the elementary proof, induct over cube dimension, using one half if R fits there; otherwise splice cycles of lengths 2^(m−2) and R−2^(m−2) from the halves along identical edges after cube automorphisms. A doubled edge in one half can be cut once and becomes the one-edge insertion path. The cases of a one- or two-dimensional cube are immediate. Also R≤2^(m−1) by N≤2^m.

Insert one v flip at each of min(k,R) distinct cyclic sites, and if necessary insert the remaining even number of v flips as cancelling pairs. The expanded quotient walk visits R+min(k,R)≥N orbits. Its physical lift uses each of the w marked class-v coordinates once and assigns the even surplus in that class in pairs to any one coordinate. For each transverse direction use only one of its physical representatives, which cancels since its projected count is even. Finally flip the z zero-class coordinates once. Mark any N different quotient vertices encountered, starting at the initial vertex, and group the unit steps between marks into gaps; the last gap ends at the required physical twist. If N=2, make max(w,2) flips all in v and add the zero steps. This proves both bounds without prescribing the intermediate orbit order.

An independent shortest-path replay used states (physical vertex, visited orbit mask); all 495 cases with 1≤m≤3, 1–4 parallel coordinates, 0–1 zero coordinates, every C in the kernel and all N matched exactly.
