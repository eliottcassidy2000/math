# Every fixed-width Rule 30 damage front synchronizes

Extend the [three-bit damage recursion](https://github.com/eliottcassidy2000/math/blob/cfb083387410b54526c5f66aed0b088d2b20ef74/05-knowledge/results/hadamard_rule30_ambiguity_three_bit_damage_front_20261211.md) and [Euler's five-bit reset](https://app.slack.com/archives/C0CR5PHT4LR/p1797005488857349). Condition on survival of the extreme discrepancy for w layers, and retain any fixed number m of downstream bits in each copy. Their common driving extreme bit and its complement produce a finite two-copy transfer. **For every m this transfer has a synchronizing word**, and its law tends exponentially in w to one unique stationary law. This gives a stationary discrepancy profile for every fixed observed width, not a bound uniform as m→∞ or a statement about unconditioned damage.

## Escape a zero column even from a hostile initial state

A strip has a constant zero boundary at column zero, a freely driven column one, and the triangular Rule 30 forward recursion to its right. At column s≥2, fix any initial strip state, including a fixed initial driver value if desired. Some driver word makes column s equal one within O(s 2^(s/2)) steps, with an absolute constant in the bound.

To see it, suppose instead the right boundary at s stays zero for T observed times. As in the [backward forbidden-pulse argument](riemann_rule30_first_column_ambiguity_poisson_all_lags_20261211.md), the penultimate time word y determines all interior columns from the right boundary zero, with anticipation floor((i−1)/2) at distance i from that boundary. It therefore determines the driver except for at most floor(s/2) final bits. It also must avoid 10^(ceil(s/2)−1): a one followed by that many zeros would propagate a one at that time all the way to the left zero boundary.

Set L=ceil(s/2). A uniform time word of length T avoids the pulse with probability at most C exp(−c T 2^(−L)). Indeed in a chunk of length 2^L+L−1, testing all 2^L starts gives mean count one and second moment at most two (overlapping copies are incompatible). Disjoint chunks are independent. Thus even after allowing all completions of y to a driver, the fraction of driver words surviving from any specified initial state is at most C·2^floor(s/2) exp(−c T 2^(−L)), with an absolute factor for the initial time. For T of order s2^(s/2) this is below one. This escape proof does not require enumerating all strip states or finding one periodic drive that avoids zero at all spatial distances.

## Reset smaller columns first, then the next one

In a single copy, the nearest downstream bit resets as soon as the drive is one. Suppose a common prefix of driver letters has synchronized the first i−1 downstream bits for **all** starting states. Use the escape lemma to make the (now common) previous bit one. At that instant the next update of bit i is independent of its old value, because its OR with the previous bit is one and its other input is already synchronized. Earlier bits stay synchronized. Inducting yields one common single-copy reset word of length O(m2^(m/2)); the geometric series of stage lengths has that bound. If the second copy uses the complement of the drive, follow this reset word by its complement. The first copy stays synchronized and the second sees the same reset on the second half. Hence the *pair* synchronizes for all starting states.

A reset word of length R appears in any specified disjoint block of fair driving letters with probability 2^(−R). Common-driving coupling therefore bounds the pair's distance to its stationary law by (1−2^(−R))^floor((w−1)/R). Existence of a stationary law is finite-state; coupling proves uniqueness. Here the first driving bit can be fixed and the next w−1 are iid fair under survival, by the left-permutive pivot construction. The stationary distribution is an exact rational solution of the finite transition equations. The projection onto any smaller width has its own unique stationary law, so the fixed-width profiles are mutually consistent.

For illustration, the common single-copy word 10100000001111101001111010 resets all 65,536 sixteen-bit downstream states. Concatenating it with its complement gives this pair word (length 52):
```
1010000000111110100111101001011111110000010110000101
```
An exhaustive replay on each copy separately gives its final states 29505 and 12471, respectively, with the nearest bit low. Separate replays suffice since only the common external drive couples the copies.

## The stationary shape is a valid rare-event mark

At a surviving site, the depth-w damage shape is a finite right-halo read. Each extra gate for the remaining lifetime uses a new fair pivot strictly to the left of all its input coordinates, even if the observed downstream window is wider. Thus the shape at depth w is independent of the geometric remaining lifetime at the same site, conditional on survival. This does not make it independent of the free-parity input payload already determining much of the drive.

At bounded rare intensity, augment the [marked Poisson process](riemann_rule30_marked_ambiguity_depth_poisson_geometric_20261211.md) by any such fixed-width shape: the finite new halo only enlarges dependency neighborhoods by a fixed amount, and summing conditional mark categories preserves the original pair cost. The limiting mark law is the stationary discrepancy profile just established, independently drawn across Poisson points, with independent geometric excess at each point. The proof gives no linear lower bound on the optimal synchronizing-word length; the 52-bit example is a certificate, not an optimum.
