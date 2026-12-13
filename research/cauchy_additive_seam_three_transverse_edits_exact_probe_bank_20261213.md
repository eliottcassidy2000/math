# Detecting up to three transverse edits: a sharp triangle-free bank

Fix the known optimal seam and let its quotient colors be F₂^d, d≥2, with equal multiplicity. A transverse edit at a vertex is a nonzero linear form on the quotient. A direct-edge probe reveals whether that edge changed relative to the known optimum.

For detecting the unchanged mask versus any set of **one, two or three edits at distinct vertices**, every fixed bank needs at least

    ceil(d(d+2) q / (2(d+1)))

probes, and so does deterministic adaptive detection. When each color occurs a multiple of d+1 times, the bound is attained. In particular on binary seams with the three-bit quotient and q≥32 a power of two, the exact budget is **15q/8**. In a fixed quotient dimension the leading coefficient is sharp on powers of two. This is a detection result, not a claim to recover all three edits.

## Lower bound: a high star cannot serve two low vertices

A queried star must span the quotient to detect one edit. Every degree-d vertex can therefore change any prescribed single incident read, and two degree-d vertices cannot be adjacent (their shared edge could cancel). Call the degree-d vertices low.

A degree-(d+1) star has a d-dimensional space of local signatures, the kernel of one nonzero parity check on its d+1 coordinates. If two of its incident edges lead to low vertices, this code contains a signature supported just on one or both of those two coordinates: if one coordinate has parity coefficient zero, its singleton works; otherwise the pair works. Assign the center that edit and assign each selected low neighbor the edit changing just the shared edge. This gives a nonempty invisible set of at most three edits. Consequently every degree-(d+1) vertex has at most one low neighbor.

For a nonlow vertex v write D_v for its degree and l_v for its number of low neighbors. Then

    D_v ≥ d+1 − 1/(d+1) + l_v/(d+1).

At degree d+1 this uses l_v≤1. For D_v≥d+2 it already follows from l_v≤D_v. If there are a low vertices, their own degree sum is da and Σ_nonlow l_v=da. Summing the displayed inequalities cancels a and gives total degree at least q(d+1−1/(d+1)), proving the probe bound. In deterministic adaptive detection the unchanged transcript is all zero; the queries along it must form a bank detecting all allowed alternatives, so the same lower bound applies.

## Upper bound: cube types without triangles

Take the circuit C=(c₀,c₁,…,c_d) consisting of a basis c₁,…,c_d and its sum c₀. Give one row of every color to a low type L and to each high type H_i, i=1,…,d. Connect L(x) to H_i(x+c_i). Within H_i put a cube using the d directions C minus {c_i}. Those directions form a basis. Do not query edges between different high types.

The low star sees a basis. A high star sees the full circuit, so a nonzero edit changes at least two incident probes. The graph is triangle-free: each high type is a cube, there are no cross-type high edges, and each low vertex has only one neighbor in each high type. Also each high vertex has exactly one low neighbor.

For an invisible set, every changed probe at an edited vertex must be joined to another edited vertex, which has to change it too. So in the induced graph on at most three edited vertices every low vertex needs at least one neighbor and every high vertex at least two. With no high vertex this is impossible. With exactly one, that high vertex has at most one low neighbor. With two or three high vertices it would need at least two degree-two vertices, impossible in a triangle-free graph on at most three vertices. Thus the bank detects every permitted set.

Each packet uses d+1 copies of the color space. Per color there are d low incidences, d ordinary edges from low to high, and d internal cubes contributing d²/2 edges. This gives d(d+2)q/(2(d+1)) probes in total. Packets may be repeated on disjoint sets of named rows. For powers of two with at least two copies of every color, any bounded residual number of copies can be kept even (use an even number of packets if d+1 is odd). Pair the leftover copies and join opposite-copy vertices across each of the d+1 circuit shifts. This fallback is triangle-free with every star even, so it detects three edits as well, at only O_d(1) additive cost. At d=3 and q≥32 the packet count is integral with no fallback.

This sharpens the [two-edit Latin circuit result](https://github.com/eliottcassidy2000/math/commit/df870df4fa7fda1f4a0b7f907e9c31be1f248926). There a high circuit star can have two low neighbors that cancel its two-edge signature. The extra protection here isn't merely greater degree: it is a local code condition plus a restriction on triangles.

## Archive draws

- [Ternary Hamming product at 27](https://github.com/eliottcassidy2000/math/commit/1fc567a5f06691f926ee99766b6e6189e0d49add): a product graph has a simple local geometry. Here each high type instead uses a binary cube, with one separate inter-type direction completing a circuit.
- [Exact spindle-free chromatic rebuild](https://github.com/eliottcassidy2000/math/commit/6f57f95b2ffa664bc8b34a76f7d7454d6e87ba0f): retaining the forbidden local subgraph matters even when coarse graph counts agree. Here the forbidden object is a triangle on three possible edited centers.
- [Lucas summand geometry](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): an address-level cube is judged by the moves it supports, not just its order. Here a change of basis of a high-type cube reassigns the missing local circuit direction without creating triangles.
