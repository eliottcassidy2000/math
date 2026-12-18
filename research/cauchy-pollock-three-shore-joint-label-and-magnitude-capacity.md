# Sharp joint slot capacities after the four/five cycle tests

The [balanced-arity spectrum](https://github.com/eliottcassidy2000/math/blob/4793284ff066dd74f906974a8aea00f18d01b1cf/research/heraclitus-pollock-balanced-arity-five-cycle-threshold.md) allows repeated labels. What if each residue label can be used at most q times, and each named magnitude can appear at most h times **with each sign**? In a three-factor majority bank whose graph has no directed squares or pentagons, the exact positive paired arities are
```
3, 6, ..., 3 sum_blocks min(q a b, h a),
```
where each cyclic strongly connected block has shore sizes sorted as a≤b≤c. If the sum is zero, no positive paired arity is available. Distinct representatives in different periods are not the same constraint as distinct residue labels. Usual periodic CRT lifting does not impose either cap.

## Reduction and bound

As in the majority construction, any paired tuple uses only tied two-support labels, since the total normalized sign score is zero and every other allowed label has positive score. Tied labels are distinct directed edges. A paired tuple is a nonnegative integral circulation; each edge has capacity q, and each vertex has total outgoing capacity h, equal to its incoming count. Any integral circulation decomposes into directed cycles, so only edges internal to a strong component can be used. The [four/five structural theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/a7b1d8e5ba57e4138335d7d74d466c8ef3c25515/abstract-concepts/pollock-tripartite-four-five-cycle-majority-structure.md) makes each nontrivial component a cyclic triangle blow-up. Each of its three ordered shore interfaces carries the same number T of edges counted with multiplicity. The smallest interface yields T≤qab; the smallest shore yields T≤ha.

## Simultaneously attain both constraints

Put d=min(h,qb). On the interface between the two smallest shores allocate d edges per vertex on the a side. Use consecutive positions in the infinite cyclic list of the b other vertices, with disjoint consecutive d-position intervals for successive a-vertices. This permits at most ceil(d/b)≤q copies of any edge. Each vertex on the b side has degree at most ceil(ad/b)≤d, and the total is T=ad.

Color these interfacing edges by c colors so that each color occurs at most q times at each endpoint, and at most h times globally. Here is a direct construction. Split each bipartite vertex into clones with degree at most c by breaking its incidence list into groups of size c, allowing a final partial group. This bipartite multigraph has a proper c-edge coloring: pad the shores to equal size and augment degrees to c with spare parallel edges, repeatedly remove a perfect matching using Hall's condition, then restrict to the original edges. Balance the size of color classes by alternating-path swaps. If one color class exceeds another by at least two, some connected component of their two-color graph is an alternating path with one more edge of the larger color. Swap its colors, preserving propriety and reducing the sum of squared class sizes. At termination every class has size at most ceil(T/c)≤h. On merging clones, a color occurs at an original vertex of degree e at most ceil(e/c)≤q, since e≤d≤qb≤qc.

Use each color as the vertex of the third shore that completes its interface edges to directed triangles. Pairwise edge multiplicities involving the third shore are exactly the per-endpoint color counts. Every vertex in the first two shores sees at most d≤h triangles; each in the third sees at most h. This reaches T=min(qab,ha) with triangles. Keeping any subset of these triangle copies attains every intermediate T, independently across components.

Without the vertex cap, distinct labels give capacity 3 sum ab (take q=1 and h large). Without the label cap, but with each signed magnitude used at most once, the capacity is 3 sum a. For a 2×2×2 cyclic block the two distinctness interpretations give twelve versus six slots. Exhaustive edge subsets at sizes (1,1,1), (1,2,3), (2,2,2), and (2,2,3) verified both unit-cap spectra. When both caps are removed the supports can repeat indefinitely, in line with the earlier arity spectrum.

## Transfer ledger

- [March inverse Euler transform](https://github.com/eliottcassidy2000/math/commit/5895b5bfa5c041bcbd6a08eaedce02eb926460c0) suggests extracting connected structure. Here the relevant notion is a strongly connected component, and capacities add rather than multiply.
- [March tournament gap inventory](https://github.com/eliottcassidy2000/math/commit/f4342132b13e9119d3412008ef28cd6180e267d0) suggests testing whether the gap set persists after an additional mark is kept. Here a bounded label register changes unbounded multiples into a finite interval of multiples.
- [Marked Zeckendorf Ferrers fibers](https://github.com/eliottcassidy2000/math/commit/7760b5b795ff60d6657f6b7aaf068307ef8d6c2e) suggests retaining the individual fiber sizes along the seam. The two smallest shores determine the cap, but constructing a witness still requires enough individual colors in the third shore.

Sparse marked magnitudes recover true modular solutions through a fixed budget as in the arity paper. In full fields, five or more slots may meet the first and third moment equations without balancing every named magnitude. Neither this capacity nor the graph classification proves a positive-index Pollock bound.
