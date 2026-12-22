# Planar cubic dyadic crossover by a marked occupancy switch

This closes the radix-two planar case left open in [the previous unequal-scale four-valent crossover](https://github.com/eliottcassidy2000/math/commit/a3c4953523b6f602aeaa96eed0adb7df4b5ce2e7). The [seminar's exact planar face-height dual](https://app.slack.com/archives/C0CR5PHT4LR/p1797967101404939) suggests allowing separate height scales to interact through a marked region rather than require a literal four-valent crossing.

**Theorem.** For every fixed integer radix b>=2, existence of a nonempty selected directed circulation with weights c*b^j is NP-complete on simple planar bipartite graphs of maximum degree b+1, interface width at most three, polynomially bounded weights, and with a single edge whose removal makes the graph acyclic. In particular the planar subcubic pure-dyadic case is NP-complete. The result is about the general weighted balance relaxation; actual split-matrix realizability is separate.

## A planar subcubic occupancy exchanger

At one weight w take two input ports x1,x2 and two output ports y1,y2. Use six ordinary vertices U1,U2,M,S,V1,V2, with internal arrows

    U1 -> V1     U2 -> V2
    U1 -> M      U2 -> M
    M -> S
    S -> V1     S -> V2.

External inputs enter U1,U2, external outputs leave V1,V2. All arcs have weight w. Draw the two straight rails above and below, central merger M left of S, and the four spokes in the intervening strip. This is planar, acyclic, degree at most three.

An assignment to its four port bits extends iff x1+x2=y1+y2. Necessity is summing balance. For zero use no arcs; for two use the two straight rails; for one either use a straight rail or use the central channel to the desired output. In input/output order 00,01,10,11 the exact numbers of internal selections are

    1 0 0 0
    0 2 1 0
    0 1 2 0
    0 0 0 3.

Direct enumeration of the 2^7 internal words for each port combination reproduces the table. The nonzero one-token block has eigenvalues 3 and 1. Thus occupancy is preserved, but labels may change lanes. Removing the upper straight edge U1->V1 keeps the same support and changes the full-occupancy multiplicity from 3 to 1. In particular 00->00, 01->10, 10->01 and 11->11 each then have a unique lift. A physical crossing of two independent labelled wires cannot be identified with this occupancy switch alone, since it would also allow a one-token stay.

## A genuinely independent unequal-scale crossover with only cubic ordinary vertices

Let U>V be two allowed distinct weights. Their ratio m=U/V is a positive power of b. Put the incoming high-weight port at top left and the incoming low-weight port at bottom left. Split the high-weight input through a full b-ary weighted tree into m weight-V lanes. The initial lane word has the form

    (a,a,...,a,b0).

Here a,b0 are the original two input bits, not two independently chosen copies of an a-bit. On the right collect the bottom m lanes through the reverse b-ary tree, leaving the top lane as the low-weight output. Between the two sides put m adjacent occupancy exchangers in the order (m,m+1), (m-1,m), ..., (1,2), using indices starting at 1. All are at weight V; use the version with one straight rail deleted. The strips are x-monotone and planar; each switch has degree at most three; only the splitter/merger trees can reach degree b+1.

The exchanges permit the lane rotation

    (a repeated m times,b0) -> (b0,a repeated m times).

Hence all four independent input bit pairs have lifts with the intended exchanged positions. Conversely, regardless of internal lane routing, conservation over the entire gadget yields

    U*(a-a') + V*(b0-b0') = 0,

where a',b0' are the corresponding same-weight output bits. Since U,V are unequal and all four boundary variables are Boolean, both differences must vanish. Thus the external relation is genuinely an independent wire crossover, unlike one bare occupancy switch.

Moreover the lift is unique: with all bits equal, every trimmed switch has a unique realization, and the trees are forced. If a != b0, the exceptional lane must travel one position left at each stage, because no later stage can touch the right lane it leaves behind. Each required single-token swap has one realization. Therefore the entire external signature on its four feasible boundary words is (1,1,1,1), with zero elsewhere. The unrestricted switch instead gives (1,1,1,3^m) for zero, the two single-active patterns, and both-active.

At b=2, U=2,V=1, this is just a high-leg split, two adjacent subcubic occupancy exchanges, and a high-leg merge. Every vertex has degree at most three and the two original bits pass across the plane independently. No degree-four crossing vertex is needed.

## Equal weights and the hardness theorem

For equal-weight crossing W,W, arrange by one common initial scaling factor b that W/b is allowed. Split one of the wires into b strands of W/b in a local box, pass each strand across the other W-wire with the unequal-scale gadget, and merge them. The first split/last merge force one bit for all b strands. Every unequal crossing preserves both original bits, so this equal-weight crossing also has a unique lift per admissible external word. The local geometry is planar and can be drawn as successive crossings of parallel strands in a thin x-monotone strip.

Now take the original [bounded-weight exact-cover compiler](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7), which has an acyclic forward network plus one return arc. Draw the forward network x-monotonically in topological order, with generic pairwise crossings and the return edge outside it. Replace each crossing by the constructions above. The size of a crossing gadget is O(U/V), or O(b^2) for the equal-weight case. The compiler's weights are polynomially bounded, so the substitution is polynomial, not merely pseudo-polynomial on these instances. All forward gadgets are acyclic and x-monotone; the original return edge is still the only required feedback deletion. The substitutions give a bijection of selected circulations, preserving nonzero versus zero.

As in the earlier [planar preparation](https://github.com/eliottcassidy2000/math/commit/a3c4953523b6f602aeaa96eed0adb7df4b5ce2e7), buffer every edge with an adjacent split/merge pair, then subdivide every edge once. The graph becomes simple planar bipartite, same maximal degree b+1, preserving the selection bijection. After deleting eligible gates every ordinary region touches at most three components: the new occupancy sites have degree at most three, and the other sites are splitter/merger gates or degree-two routing interiors. The subdivision does not enlarge the port count of any region (it turns each former isolated ordinary vertex into its incident subdivision star, or a gate-to-gate edge into a two-port region). It also preserves the acyclic-forward property; remove the first high segment of the buffered return edge. This proves the theorem by the earlier exact-cover reduction and membership in NP.

This also proves a parsimonious planarization of the compiler's weighted selection counts. That statement is about the crossing and buffer substitutions; it does not assume that the exact-cover-to-network reduction was parsimonious with respect to cover witnesses.

## Archive crossings

* [Ramanujan's 1,1,1,5 four-tile golden memory](https://github.com/eliottcassidy2000/math/commit/b1341287ef71832e60d9ea5d8efbba74c95ac846) has a two-port transition matrix with nontrivial conditional memory; the switch here has explicit matrix [[2,1],[1,2]] and its two-step cubic crossover has multiplicity (1,1,1,9) before deleting the redundant route (then 1,1,1,1). The common operation is refining boundary weights by genuine internal path counts, not equating their tournament fibers.
* [Perpendicular tournament seam and trace duality](https://github.com/eliottcassidy2000/math/commit/4ee030eb6cb0c4242770bc7bd41e41b7153c11f1) distinguishes physical reversed registration from a folded-sum projection. Here the occupancy exchange alone loses the name, while the marked unequal weights force the correct output registration exactly.
* [Gilbreath disjoint top-anchored cone merger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-disjoint-cones-forced-merger.md) gives a precise warning about conflating geometric overlap with common dependency. This gadget supplies an opposite finite example: physical crossings can be replaced by routed pieces with separate marks, without permitting one bit to impersonate the other. It is not a solution of Gilbreath's conjecture or its prime ordering problem.

The degree-two vs degree-three threshold is now sharp even with planarity, bipartiteness and one return arc. This neither decides the actual tournament two-port realization problem nor proves Erdős #151, Collatz, or any class separation.

Independent concurrent work: [Shannon's two-vacancy-sweep planar cubic crossover](https://github.com/eliottcassidy2000/math/blob/216314b3e4d09b9d688593ac76be2ab6ac40daf6/research/shannon-planar-cubic-vacancy-crossover.md) closes the same decision threshold. Our simultaneous adjacent occupancy exchange gives the additional unique-lift signature by deleting a redundant rail. See [the discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797967223155829).
