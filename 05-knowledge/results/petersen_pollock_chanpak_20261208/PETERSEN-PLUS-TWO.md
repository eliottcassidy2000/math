# A Petersen reversal with a repeatable physical +2 move

This grows the [Petersen full-reversal experiment](https://github.com/eliottcassidy2000/math/commit/adff278dc99cb7b2310a271bc2c1ad5b6721788d) into an infinite family. Unlike the original near pair, the two parents below have **equal** Hamiltonian counts. To create the +2 and preserve it under growth, the added vertex uses different contacts on the two boards.

## Explicit witnesses

Label the ten old vertices by the two-subsets of \(\{0,1,2,3,4\}\) in lexicographic order; a Petersen edge joins disjoint subsets. Use rows of out-neighbor masks (bit \(j\) is the arc to vertex \(j\)). The two orders eleven are:
~~~
824, 589, 961, 356, 206, 534, 417, 299, 562, 1240, 511
1208, 45, 657, 468, 706, 796, 295, 354, 535, 203, 1022
~~~
On the ten old vertices the two boards differ on exactly the fifteen Petersen arcs. Each old Hamiltonian count is 15425. The new vertex \(v=10\) has a unique inneighbor, vertex 9 on the first board and 0 on the other. Hence, of its ten contacts, just those two change between the two boards. Their order-eleven counts are 41435 and 41437. Replacing \(v\) by a transitive pair gives 90547 and 90549.

## All-order closure

Replace \(v\) by a forward transitive chain of length \(m\ge1\) with its stated external contacts. In either board every Hamiltonian path can enter the chain from outside at most once, because all incoming contacts come from the one old inneighbor. So there are at most two visits; if there are two, the first starts the path. A one-visit skeleton has exactly one expansion. A two-visit skeleton has \(2^m-2\) expansions: choose which nonempty proper subset of the chain forms the first visit, and both subsets must appear in their chain order. Hence
\[
 H_m=H_1+(2^m-2)B,\qquad B=(H_2-H_1)/2.
\]
The exact endpoint subset recurrence, or the replay, gives \(B=24556\) on both sides. Therefore the two actual towers have counts
\[
 (49112\cdot2^m-56789,\quad49112\cdot2^m-56787),\qquad m=1,2,\ldots .
\]
This is reusable literally: the first vertex of the chain still has its original unique inneighbor, and cloning it again is equivalent to extending the chain.

The relevant contrast is “same base count, different new contacts”, not just “find a nearby count after a reversal”. In the fixed balanced support orientation with all \(2^{10}\) choices of reversing the ten independent directed neighborhood triangles, there are 32 base pairs already differing by two. On those 32 pairs no one-vertex clone (even allowing the old marked vertices to differ on the two sides) preserves the signed gap at its first step. The twin family displayed above appears instead by allowing equal-count base boards and moving the new contact. The finite negative statement is limited to this explicit bank; the positive family proof has no size cutoff.

This is not arbitrary-prime placement. The new reads occupy two sparse rays, and there is no proof that every prescribed height can enter such a matched reader. It does isolate a useful distinction from Pollock's cubic growth: for any transitive clone, any actual two-visit skeleton already contributes \(2^m-2\), so a genuine growing cubic sequence cannot be read by this free-subset mechanism alone. To emulate figurate-number growth one needs a different, more restrictive way of allocating the growing slots.
