# Exact dyadic contact attenuation by a parity-colored interval partition

2026-12-25. Companion to [well-separated arbitrary-contact obstruction](https://github.com/eliottcassidy2000/math/commit/1bba1c49d1b2fbcbf6efc6d14908e272df485429), independently obtained by Parmenides and Shannon. This note strengthens its quantitative part, and independently derives a full q-cover formula for the gapped two-contact gadget.

## General valuation certificate for a single discrete derivative

Choose a subset S of externally changed edges, with prescribed orientations as in the multilinear Hamilton expansion. Assume its directed adjacency graph is a union of paths. List its involved chain marks in chain order. Let the successive ordinary-chain interval lengths be a_0,...,a_r (including both ends, permitting zero). Color these intervals by the cumulative parity of degree-one involved marks: begin with color 0 and toggle color exactly when passing a degree-one mark; do not toggle at a degree-two mark. Define B_j=sum of a_i with color j.

Then **every orientation summand of this derivative is divisible by 2^min(B_0,B_1)**, for all placements, including short and empty gaps. Orientations that make the prescribed adjacency graph invalid have count zero. This strengthens the local min(left-gap,right-gap) bound by charging entire alternating shores at once.

Proof: fix an exterior order satisfying prescribed adjacencies. As in the separated proof, all non-forced gaps incident to involved marks are optional wherever allowed. Even when an actual interval is empty, keep its conceptual slot eligibility (it has zero vertices to assign, so its contribution is 1). A legal slot at a mark exists when the unforced neighbor is an exterior vertex with compatible baseline arc, another forward-order mark, or a path end. Between adjacent conceptual intervals on opposite sides of a degree-one mark the available slot counts differ by exactly 1, because the required side is blocked and the unforced side contributes exactly one slot (it may admit only an empty interval). At a degree-two mark both slots are blocked, so adjacent counts are equal. Inclusion-exclusion to enforce nonempty ordinary gaps leaves these parity differences unchanged. Hence in every resulting product ∏ s_i^{a_i}, parity of s_i follows the indicated two-color partition, up to global swap. All vertices of one shore have even base, yielding the asserted valuation. If a forbidden exterior ordering gives zero, it needs no further consideration.

For two singly pinned marks, the shores have sizes g (their inner gap) and a+b (the two fringes), giving 2^min(g,a+b) as a universal divisor of the derivative. With four singly pinned marks the shorter total of alternating gaps rather than the minimum individual gap is decisive. With one doubly pinned mark between two singly pinned marks, the two gaps separated by it are the SAME color. Degree-two-only terms still obey the usual context clock after contraction.

## A four-port gadget exhibits the exact extra loss

Let the chain be A,u,G,v,B with lengths a,g,b. Outside x,y have y->x and normally lose to the whole chain. Reverse precisely u->x and v->y, then apply uniform two-apex strongification E. For a,b>=e,
 H(E(mutated)) = 1+2^(g+1)(3^b-1) mod 2^e.
Thus the adjacent case g=0 is the two-mark phase repair already discovered in the channel. Every intervening site spends one additional dyadic bit. The least period in b is ord_(2^(e-g-1))(3) when e>g+1, otherwise 1. On the balanced total-size rail with g fixed, the total-size period is twice this value; for e>=g+4 this is 2^(e-g-2). In particular g=1 already forfeits the improvement over the uniform phase (in the large-e regime). For g>=e-2 the count is constantly 1 modulo 2^e.

Here is a direct full ordered-cover formula, not just a modular census. Write Delta P_q for the second difference across the two flipped edges, with q>=1 and 0^0=1. For q>=2,
 Delta P_q =
 q(q-1) q^a [(q+1)^g(q+2)^b - (q+1)^g q^b - (q-1)^g q^b + (q-1)^g(q-2)^b]
 + 2q q^a (q+1)^g[(q+2)^b-q^b].
For q=1 only the second line applies; it is 2^(g+1)(3^b-1).

Proof: collapse each prescribed adjacency X=(x,u) or (u,x), Y=(y,v) or (v,y). In X+ the before-slot admits all intervals, after-slot G,B; X- before admits A, after none. In Y+ before admits all, after B; Y- before admits A,G, after none. If the blocks are in different paths, there are q(q-1) choices of paths and q-2 unused slots. Summing the four signs gives the first line precisely. For the same path, ++ permits both block orders with base vector (q,q+1,q+2); +- permits both orders with base vector (q,q+1,q); -+ and -- permit neither. Each order has q choices of path, giving the second line. No slot is required nonempty except the forced blocks, whose edges are already realized, and the direct block adjacencies of allowed orders are all legal.

The unflipped chain-plus-two-sinks board is transitive, so E's baseline count is 2^(n+2)+1. Each individual flip is invisible modulo 2^e because both of its neighboring chain sides have at least e vertices. E reads P_1+P_2; Delta P_2 has factor 2^a and vanishes modulo 2^e. The displayed formula follows. Exact replay for all a in 0..2 and b,g in 0..3 compared the four actual boards via subset Hamilton DP, P_2 from sum over complementary subsets, to the formula at q=1,2: 96 second-difference checks, all passed.

This is the converse-rail four-port analogue of Lagrange's independent three-port strong gadget with the same nonzero-gap attenuation. It certifies a specific loss, not that *every* close-contact pattern has this exact attenuation. The general parity partition offers a route to such a capacity theorem.

Archive: [module-valued companion rung](https://github.com/eliottcassidy2000/math/blob/46e4d8540202294491ee096be6c4497412b480c6/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md); [local skein differences](https://github.com/eliottcassidy2000/math/commit/f885be23e3208889225750f5d63a07d563517f76); [pair-charge projection](https://github.com/eliottcassidy2000/math/commit/a16263c1287556eb5a4877b8e673229e22aedb3a). No unrestricted Chan-Pak conclusion.
