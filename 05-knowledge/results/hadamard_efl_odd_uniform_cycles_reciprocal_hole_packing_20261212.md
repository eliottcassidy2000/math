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
