# Sharp physical height for minimum-bit two-root banks under missing slots

Fix two odd roots in opposite mod-4 classes with finite B=v_2(x+y)≥2. We keep the shortest one-wrong-reply bank, four reads, and insist on its [minimum possible extra-bit budget](https://github.com/eliottcassidy2000/math/blob/a35c06fc47befcacaa48a416e01d398d52767014/research/project03-two-root-optimal-heterogeneous-precision-kraft-law.md), min(4B,3B+2). Suppose an adversary removes f time slots before we choose the bank, and times are the available indices in 0,...,H. The least H that always suffices, writing f=4q+r and 0≤r<4, is
```
B≥3: H=8q+4+r.
B=2: H=8q+[3,5,6,7]_r.
```
The change at B=2 comes from a second optimal precision shape, not from a different fault distance. This is a before-selection availability problem, as in the [three-root repair frontier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a14454ceae3c8ee72aeed06ef0053963606d49b2/sources/project03-binary-time-availability-adversarial-repair-frontier.md); it is not an adaptive online erasure budget.

## All optimal patterns and the deletion threshold

The distance-three condition for four reads says their time cylinders are disjoint. Any clean cylinder occupies an entire parity. If one is present, the three other cylinders must fit in the opposite parity; the unique optimal depths there are 1,2,2 relative to a clean cylinder, at cost 3B+2. This pattern exists exactly when at least one parity has three occupied classes mod 8 and the other parity is nonempty. Among any three classes mod 8 of one parity, one class is alone mod 4 and gets depth one; the two others are siblings and get depth two.

If none is clean, each read costs at least B. Hence B≥3 forces the previous pattern. At B=2 all four may instead use depth one, at cost 4B=3B+2. This second pattern works exactly when both parities contain both of their mod-4 classes.

These conditions also give the destruction threshold on an arbitrary finite set of time slots. Let n_i be the number in parity i, u_i the sum of the two smallest counts in its four mod-8 classes (including zeros), and v_i the smaller of its two mod-4 counts. For B≥3, destruction takes exactly min(n_0,n_1,u_0+u_1) removals. Indeed one can empty a parity, or else must suppress at least two residue classes on each side. For B=2 the threshold is min(n_0,n_1,v_0+u_1,u_0+v_1): if both parities survive, we must also make one parity occupy only one mod-4 class, which already occupies at most two mod-8 classes. Each displayed cost is achievable by deleting the named classes. Every failure is of one of the displayed types.

For a consecutive interval, increasing H by eight adds four times per parity and one per mod-8 class; u_i and v_i each rise by two. The threshold therefore rises by four. Directly applying the threshold at H≤11 gives the first windows for f=0,1,2,3: (4,5,6,7) when B≥3 and (3,5,6,7) when B=2. Periodicity then proves the formula. For example, roots 3 and 5 require one of the first thirteen slots to be available outside the simple period-two pileup when f=4: H=12 is sharp, and allowing only H=11 can destroy every four-read, eleven-extra-bit optimum.
