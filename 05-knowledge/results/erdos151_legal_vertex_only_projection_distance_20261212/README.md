# The exact distance from an optimal tagged palette to a legal untagged one

December 12, 2026. This compares two different encoding classes on the connected 81-vertex ternary Cayley board. On the tagged side use all 216 labeled optimum nine-phase palettes (225 red edges). On the untagged side use **any legal palette whose two phase-vertex labels alone determine an edge color**, with any admissible nine-phase linear quotient. The target phase graph may contain ghost triangles; no original physical triangle may be monochromatic. This is therefore a less restrictive target than an untagged triangle-free phase graph. Distance counts physical edge recolorings at the endpoints; no legal flip path is required.

| Optimum tagged palette type | Count | Nearest legal untagged distance | Fewest reds among nearest | Nearest with the untagged optimum of 234 reds |
|---|---:|---:|---:|---:|
| Binary direction tag | 144 | **195** | 252 | 201 |
| Three direction tags | 72 | **183** | 252 | 189 |

Thus even the closest legal forgetting must change at least 183 physical edges, and must move to a different phase kernel. Requiring the cheapest untagged palette costs another six changes. This does not change the unrestricted physical red minimum.

## No legal default in the original kernel

Each of the six optimal tagged kernels retains at least three **distinct mixed triangle types** in the quotient, out of the four 3-of-4 ternary direction sets. For form pairs (4,37), (4,47), (5,37), (13,28), (16,28), (16,29) the corresponding counts are 4,3,3,3,4,3. This follows by mapping the four original relation triples (1,3,4), (1,9,10), (3,27,30), (10,27,37) and retaining their distinct projective triples. By [Euler's three-type obstruction](https://github.com/eliottcassidy2000/math/commit/cb5c9350de1c0cce465d7a3522decfc51df0f5c1), no legal vertex-only assignment exists on those kernels even if arbitrary ghost triangles are allowed. The exact enumeration below also sees zero assignments for all six.

Compare this with the [unconstrained default distance](https://github.com/eliottcassidy2000/math/blob/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431/05-knowledge/results/kaczynski_erdos151_optimal_phase_direction_tag_pareto_20261212.md): independently choosing the majority bit at every phase pair changes just 189 edges in the binary-tag case or 144 in the three-tag case (21 or 16 direction-by-phase entries, each with nine physical copies). Those cheap projections need not be legal. The exact legal costs are strictly larger and involve a different quotient.

## Physical overlap between two different quotients

For each fixed original direction s, count edge starts x at which both palettes are red. If the covector planes of the two quotients are disjoint, their combined four-dimensional map is invertible; the overlap then factors as the product of their two red row sums. If they share one marked covector, their combined rank is three. Phases are compatible exactly when the shared read agrees; each compatible phase pair has three physical starts. So for that row the overlap is three times the dot product of the two distributions of red starts over the three shared values. This is a marked comparison formula before summing directions.

The implementation uses the equivalent direct physical read: for each target unordered phase pair, record how many of its underlying starts were red in the source. Pulling back a target bit then gives the exact distance as 225 + |R_target| − 2|R_source ∩ R_target|. It does not estimate distance using global totals or compare unordered direction rows with misaligned starts.

## Exact replay and completeness

[verify.cpp](verify.cpp) embeds the 216 optimum words from [Fermat's exhaustive nine-phase inventory](https://github.com/eliottcassidy2000/math/commit/3fde41a7f45c1bebf3b2983bf4e2cc68d4899d5c). Independently enumerate the two-dimensional covector planes (choose two line representatives and quotient by the set of four projective points), keeping the 50 that kill no direction. Every origin triangle is then projected, as are all its translates. Each resulting phase triple imposes a two-color not-all-equal constraint on its three phase edges. No nonlifting triple is constrained. Forced-color propagation and exhaustive binary branching enumerate all feasible phase-edge masks. Fixing one bit to red during branching and also collecting the complementation of every result is exact because the triangle constraints are complement-invariant.

There are 32 successful kernels with 3,230,784 feasible masks in total, 144 of them costing 234. Compare every one to every optimum word using its exact 648-edge pullback as above. At equal distance choose the smaller red budget to read the fourth table column. The program asserts all three distance outcomes for every one of the 216 palettes, according to its tag type. Two example witnesses are also printed via their phase normal labels and target mask.

```sh
g++ -O3 -std=c++17 verify.cpp -o verify
./verify
```

Three archive cues: [Pollock's exact distance-two dyadic overlap](https://github.com/eliottcassidy2000/math/blob/9fce5324629b5d12937c45deb8be884111505bc5/05-knowledge/results/pollock_distance_two_dyadic_complete_20261210.md) suggested computing an actual joint overlap rather than differences of individual densities; [fixed noisy sibling Hamming codes](https://github.com/eliottcassidy2000/math/blob/487f633e9edcfea84cea507de63f81e840c6ee1b/research/fixed-sibling-noise-affine-hamming-codes.md) suggested an exact distance to an entire representable family rather than to one guessed default; [the prime-period Hodge joint-index criterion](https://github.com/eliottcassidy2000/math/blob/adfde7744886b534bffba2ccaf14a27636bd1d91/05-knowledge/results/heraclitus_hodge_prime_period_composite_sb_fibers_20261210.md) suggested separating the ambient quotient from the shared comparison. This is a finite marked-forgetting theorem, not a statement about absolute shtuka.
