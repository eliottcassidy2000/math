# Finite address feedback changes the whole interval-verifier first-hit curve

The [open-loop row law](https://github.com/eliottcassidy2000/abstract-structures/blob/452f30dba9338fbe37550a910262d9e2d9efe0d6/abstract-concepts/interval-verifier-gap-first-hit-law.md) makes the lifetime independent of a prescribed generator word. The [nonuniform address-channel result](https://github.com/eliottcassidy2000/math/blob/ba8c5219a06f7b5640dcf22d79c74c0689593787/research/interval-verifier-first-hit-nonuniform-address-channel.md) separates that lifetime from the surviving address. Now allow a controller to learn one label of the **initial** address before selecting moves. Subsequent observations are only whether the trajectory is still in the gap row. The label can be designed arbitrarily, but has at most m distinct values.

For W initial addresses and generator width d, put L_l=max(W−d l,0). If the initial address is uniform, the maximum possible survival curve is
```
S_max(l) = min(1, m L_l/W).
```
One label map and one policy attain these optima **simultaneously at every depth**. The minimum survival curve is L_l/W if m=1; already m=2 labels attain the universal lower bound
```
S_min(l) = max(0, 2 L_l/W−1).
```
The lower policy is optimal at every depth even for an arbitrary nonuniform starting law, with interval lengths replaced by the appropriate starting mass. Random labels or private randomization cannot exceed these envelopes. This is a synthetic gap-row first-hit law, not a way to control actual Collatz or Gilbreath trajectories.

## The interval available under each label

As in the open-loop formula, a surviving trajectory after l moves with offset sum B has initial address in [d l−B, W−1−B]. Thus for L_l>0 each prescribed prefix keeps an interval of length L_l, whose start s_l can take any integer from 0 to W−L_l. A sequence of starts can be realized provided s_0=0 and 0≤s_(l+1)−s_l≤d; the next offset is d−(s_(l+1)−s_l). Within a label the surviving path has no different observation histories, so its selected prefixes are fixed (conditional on its private random seed if it has one). The total survivor set is therefore contained in the union of m such intervals. For a uniform start, this gives the upper bound. Even for a random label the survival probability at a given address is at most the largest of its incidences in the m selected intervals, so the same bound holds.

Every interval of length L_l contains the common central interval [W−L_l,L_l−1] when 2L_l>W. Consequently no policy, even with the full address, can kill a starting point there by that depth. With one label the uniform law retains exactly L_l points, recovering the open-loop statement.

## Attain the upper curve at all depths

Partition the addresses from left to right into m balanced contiguous bins, capped at W nonempty bins if m>W. Let a be the left endpoint of the observed bin and w its length. Use
```
s_l = min(a,W−L_l)
```
at every depth for which L_l>0. This is a legal start sequence: the increments of W−L_l are d while survival is possible, and clipping can only reduce them. When L_l≥w, the interval contains the entire bin (if it clips against the right edge it still contains a through a+w−1). When L_l≤w the interval begins at a and is contained in the bin. Exactly min(L_l,w) addresses survive under that label. The balanced bin lengths differ by at most one; for an integer L_l their sum of clipped lengths is min(W,m L_l). This proves that optimizing one survival depth does not create any conflicts with optimizing the others.

## One bit attains the lower curve at all depths

Split once at the midpoint of the initial row (either side can take the middle point when W is odd). For a left-half address choose the **rightmost** surviving interval, using start W−L_l; for a right-half address choose the **leftmost** interval, using start zero. These are legal schedules. Their respective surviving intersections with the labeled halves together give exactly the central interval when it exists, and no addresses otherwise. Thus this policy attains the universal pointwise lower bound and it remains optimal under any starting probabilities. For example on a 14-address row of width d=4, the uniform open-loop survival numerators are 14,10,6,2,0. One bit lets the maximizing controller obtain 14,14,12,4,0 or the minimizing controller obtain 14,6,0,0,0. A modular bit in the prior address-channel result can instead reveal an offset without changing this clock: *which partition* is exposed matters, not just the number of bits.
