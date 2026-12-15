# Fixed pooled localization with persistent label faults

The [mod-192 two-layer guard](https://github.com/eliottcassidy2000/math/blob/e08a44fec64781a8c25059e01e05802931dd5e6b/research/gilbreath_288_two_layer_persistent_label_and_report_faults.md) keeps five promised bands for 0≤e≤59 physical label lies. Write d=2e+1 and N=4d. Use the minimum physical acquisition bank: all four forced blocks of d labels, no additional labels. A report XORs a pair of those stored labels, or returns one stored label (an edge to a trusted, fixed-zero dummy). Reports can sustain f further lies and s erasures; write D=2f+s+1. Unlike the verdict problem, now distinguish **each of the five bands**, though not positions within a band.

The exact fixed report count is **ceil(5d/2)** if D=1 and **ceil((4d+1)D/2)** if D≥2. In the second regime no pair or singleton need repeat for D≤4d; beyond that, repetitions are necessary in this minimal physical alphabet.

## Report noise: the dummy now pays its own degree

Each real vertex still needs degree at least D: adjacent bands can be made to differ only at that vertex by splitting d−1 input discrepancies evenly between the two worlds. The extreme bands **both pass** but now also must be separated. Their honest difference is all ones on the N real vertices, so only dummy edges report a difference. The dummy also needs degree at least D, giving the bound by summing degrees.

For D≥2 choose a D-edge-connected graph on N+1 vertices with ceil((N+1)D/2) edges. Every nonzero perturbed difference is a nontrivial cut because the dummy remains 0. Perturbing d−1 coordinates cannot make any honest difference zero; that difference originally occupies one or more full blocks. D-edge-connectivity therefore suffices for all pairs. [Harary's construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) attains the size with a simple graph for 2≤D≤N. For D>N, write D=qN+r with 0≤r<N. Use q copies of K_(N+1), plus a simple Harary graph if r≥2. If r=1, add an edge cover with ceil((N+1)/2) edges. Every nontrivial cut of the q complete graphs other than a singleton or its complement already has at least 2q(N−1)≥qN+1 edges; the added edge cover pays the remaining unit at singletons. These multigraphs have exactly the claimed number of edges.

## No report noise: the extreme-pair obstruction is stronger than dummy degree

With D=1, two stored strings have identical reports iff their difference is constant on each component, and is zero on the component of the dummy. To localize the extremes, the dummy component must contain at least d real vertices; otherwise the two worlds cancel all its ones with d−1 input flips in the difference. No real vertex may be isolated. If the dummy component contains a real vertices then at least a+ceil((N−a)/2) reports are necessary, minimized at a=d.

Name the real blocks 1,2,3,4 and let h=(d−1)/2. Connect all d vertices of block 2 to the dummy. Match disjoint labels across 1/3 with h+1 edges, across 1/4 with h, and across 3/4 with h. Connect the one leftover label of block 4 to the dummy. Thus all real labels not anchored to the dummy belong to a disjoint matched pair, and there are ceil(5d/2) reports.

An honest band difference is a nonempty consecutive union of whole blocks. If it includes block 2 then d anchored labels are already different. If it is a singleton block not 2, all d labels yield disjoint differing reports (or a singleton anchored at the dummy). The only other possibility is the union of blocks 3 and 4; then the d pair edges from block 1 all differ. In each case at least d distinct label flips are needed to hide these reports: the differing reports use disjoint real supports. This also explains why a degree-one lower bound alone misses localization when e>0.

For one persistent physical lie: D=1 costs 8 reports to locate, versus 6 to decide; D=3 costs 20, versus 18 to decide; D=4 costs 26, versus 24 to decide. This is a finite guard/observer theorem, not a claim for unbounded prime differences.
