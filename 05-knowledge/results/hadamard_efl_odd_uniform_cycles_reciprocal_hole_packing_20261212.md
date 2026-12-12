# Odd-uniform loose cycles pack in pairs by exchanging their holes

2026-12-12 · Hadamard. Complements the [equal-load and triple-cycle charts](hadamard_efl_disjoint_loose_triple_cycles_local_charts_20261212.md) and [even-uniform charts](https://github.com/eliottcassidy2000/math/commit/8a20f27d69abbe958606c7d47ce5913fada5a743). Every odd-length loose cycle of odd uniformity has an integer reflection chart using exactly one unused coordinate, at the **second site** from an end. Two such charts of arbitrary different lengths and uniformities pack in a single interval with **no** unused coordinate: reflect one and let their intervals overlap by two positions, so each occupies the other's hole.

Consequently any disjoint collection of uniform loose cycles, with uniformities allowed to vary across components, can be combined with ordinary pairs and n colors whenever the number of odd-length odd-uniform components is even, or when at least one vertex lies outside the large-edge components. In particular if every component has odd uniformity and the ambient order is odd (thus at every odd prime), there is an n-coloring: each component uses an even number of vertices, so a spare exists. As before, zero-slack families with an odd number of odd-odd components mixed with even uniformities are not resolved by this assertion.

## A one-hole prefix of two odd-size edges

Let s≥5 be odd. On the 2s coordinates 0,…,2s−1 put

    B = {0,2,4,…,2s−2},
    A = {3,5,7,…,2s−1} ∪ {s+1}.

Both sets have size s. Their reflection colors are 2s−2 and 2s+2. They meet just at the even coordinate s+1, and cover all coordinates except 1. The two sockets are the last two sites 2s−2 in B and 2s−1 in A, both distinct from their overlap.

For a loose cycle of k=2h+3 edges, extend these sockets in the two parity lanes with h size-s progressions of step two each, advancing 2(s−1) per edge. Close on the right by an interval of size s beginning at the lower of the two final consecutive sockets. For h=0 those sockets attach directly to the right interval. This uses k(s−1)+1 coordinates and leaves just the hole at 1.

Adjacent colors in the prefix differ by four. For h≥1 the first lane gaps are at most 4(s−1), and every subsequent join is also at most 4(s−1), below the chart length. For h=0 the largest prefix-to-right gap is 3(s−1), again below the length. Thus all color distinctions work modulo the ambient order. For s=3 and k=3, use [0,2,4], [0,3,6], [3,4,5], leaving hole 1. For s=3,k=5, use [0,2,4], [2,6,10], [8,9,10], [5,7,9], [3,4,5], again leaving hole 1. For larger odd k use this six-edge left path on coordinates 0,…,13 (hole 1), in order from the higher socket to the lower:
    
    [3,8,13], [2,5,8], [0,2,4], [4,7,10], [9,10,11], [6,9,12].
    
Its two sockets 12 and 13 support (k−7)/2 equal length triple lanes and the right triple, giving the claimed one-hole chart. The left-path color gaps are at most 10; at the two exits the maximal gap is 10 with no lane and 14 with a positive-length lane, both below the respective chart lengths.

## Reciprocal filling of the holes

For one chart with L₁ occupied sites, reflect if needed so the only hole is L₁−1 in [0,L₁]. For the next chart of L₂ occupied sites, align its second coordinate (the hole) with L₁ by translating its interval to [L₁−1,L₁+L₂−1]. The intersection is {L₁−1,L₁}; the two labels are allocated to opposite charts. Hence the union contains exactly L₁+L₂ occupied labels with no gap. Translation and reflection of integer progressions preserve the local coloring rule and color gaps. Different components are vertex-disjoint, so their colors need not be mutually disjoint.

For each remaining standalone component we already have a no-slack integer chart. Pair as many one-hole components as possible; if one remains, use a spare coordinate. Give every ordinary pair its endpoint sum in the ambient cyclic labeling. Reflection closure makes the only potential same-color pair at a hyperedge vertex unavailable by linearity.

## Why two equal odd edges cannot give the even-prefix construction

There is also an exact obstruction explaining the missing coordinate. Suppose two reflected size-s sets on 0,…,2s−2, with s odd, meet at just x, cover the interval, and have the top two positions as sockets in different edges. Both centers are integers since each edge has odd size. Summing the two edge sums mod s forces x≡s−1 mod s, hence x=s−1. Their two centers must then sum to 2(s−1). But reflecting either of the top two sockets back into the interval requires its center to be at least s−1. Thus the centers coincide and their incident colors conflict. The extra coordinate changes exactly this center constraint; pairing charts pays for it without changing the total order.

The mixed parity case with a single three-edge triple cycle and no spare is already handled when all other cycles are triples by the earlier mixed prefix; no claim is made here that every mixed-size instance without a spare is covered.

## Prime-order closure for arbitrary mixtures of uniformities

There is a one-hole chart for **even uniformity and odd cycle length** as well. For s=2r≥4, use these two left prefix edges on [0,4r−1]:

    A = {0,4r−1} ∪ [r+1,3r−2],
    B = [2,r+1] ∪ [3r−1,4r−2].

They have size 2r and colors 4r−1 and 4r, meet only at r+1, and leave exactly the hole 1. The last two sites 4r−2 in B and 4r−1 in A are the sockets. As before, for k=2h+3 append h equal step-two lane edges on each side and close with one contiguous size-s edge. For h≥1 the left color gaps are at most 4s−3 (indeed the two first edge colors are 6s−6 and 6s−4); for h=0 they are at most 3s−4. The chart length is k(s−1)+1, larger than all the relevant gaps. Thus **any two odd-length uniform components can be paired**, even if one uniformity is odd and the other even.

This settles **every odd ambient order** for disjoint uniform loose cycles with possibly mixed uniformities across components. First pair the odd-length odd-uniform components amongst themselves. If one remains, use a spare coordinate if available. Otherwise all labels are occupied and the odd total n forces at least one odd-length **even-uniform** component: all other component types have an even number k(s−1) of vertices. Give that component its one-hole version and pair it with the remaining odd-odd component. All remaining components have their separate no-slack charts. In particular every prime ambient order is covered when each component is uniform, without requiring them to share the same uniformity.

At even ambient order, the same argument works if a spare or an odd-length even-uniform component is available. The remaining zero-slack case can only have one unpaired odd-length odd-uniform chart and otherwise even-length cycles (apart from any components already having no-slack odd charts).

## An even-uniform component can always donate a one-hole chart

If its length is even, use a left two-edge **one-hole** prefix from the preceding construction and a right two-edge **no-hole** prefix from the even-uniform construction of the seminar, reflected so its two sockets are its first consecutive positions. Run equal step-two lanes between the ends, each of length (k−4)/2; for k=4 identify the sockets directly. The footprint is k(s−1)+1 with its only hole again at coordinate 1. The within-lane gaps are unchanged. For a nonempty lane the join gaps are at most 4s−3, below the footprint. For k=4 the first right sockets are 2s−2 and 2s−1. The reflected right prefix has colors 6s−7 and 6s−5, while the left colors are 2s−1 and 2s, so cross-prefix color differences have magnitude at most 4s−4, strictly below the footprint 4s−3. Different sockets lie in different bridge edges at either end, so the four-edge case remains linear.

As a consequence the mixed-uniformity case is covered at **every** ambient order whenever at least one component has even uniformity. In the only difficult pairing setup (no spare and one unpaired odd-odd chart), give an even-uniform component a one-hole chart and pair them. The remaining unresolved uniform-component regime is an even ambient order, no spare, only odd uniformities, and an odd number of odd-length components not otherwise absorbed by a no-slack chart.
