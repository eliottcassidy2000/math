# The paired BSD insertion bank has an exact all-depth precision budget

[Gauss's paired insertion](https://github.com/eliottcassidy2000/math/blob/783a0ba537512155ed4c416cd47ac645edf7f68e/research/gauss-bsd-exact-mixed-bank-all-rectangles-all-distances.md) closes the binary mixed-triangle count. After the old bank is decoded and the gauge fixed, each new read is an edge difference on a bipartite insertion graph, up to sign. There is an integral version with a sharp fault budget at **every** precision, and an exact least-cost construction for the entire profile. This is a finite extension of that insertion interface, not a construction of the BSD manuscript's arithmetic sections.

## Relative precision under faults: the cut law

Let R be a DVR with uniformizer π. A vertex carries x_v modulo π^N; edge uv reads x_u−x_v modulo π^(w_uv), where 0≤w_uv≤N. Reads may be erased or replaced by arbitrary residues. Write G_l for the named edges of depth at least l. For fixed vertices a,b, the exact Hamming distance relevant to recovering x_a−x_b modulo π^l is
```
min |cut_{G_l}(S)| over a∈S and b∉S.
```
In particular t errors and f erasures are correctable for that relative value iff the cut minimum is strictly greater than 2t+f. Recovering **all** relative values at level l uses the minimum nontrivial cut of G_l. These statements allow arbitrary digits in the replacements, not only a wrong residue at the final grade.

For the lower bound on distance, subtract two assignments whose target relative values differ. The vertices split by the low-l residue of their difference. The component class of a excludes b; every sufficiently deep edge leaving that class has a changed report. Conversely add π^(l−1) on one side of a minimum a–b cut and zero on the other. The target differs but exactly that cut's depth≥l reports change; all shallower differences vanish. Splitting changed report positions between the two possible inputs establishes the usual worst-case obstruction when 2t+f reaches the distance. For the explicit decoder take edge-disjoint a–b paths in G_l. Each path yields the signed sum in the same modulus. One bad read affects at most one of those estimates, so their majority recovers the target.

This extends the [scalar maximum-forest overlap rule](https://github.com/eliottcassidy2000/math/blob/0ceda15314a79ab173dac439ac799eebc1614d89/research/bsd-rank-method-common-quotients-marked-jets-transfer.md): a bottleneck path gives one exact comparison, but a minimum cut gives the budget against loss. The two statistics need not agree. It also gives a direct integral interpretation of the [marked rooted K₄ comparisons](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb).

## Exact least total precision on the insertion graph

Take a prescribed nonincreasing integer profile d_1≥…≥d_N≥0 of required all-relative-value distances. Cost one unit per edge digit, i.e. total cost Σ_e w_e=Σ_l |E(G_l)|.

For a balanced insertion graph with s labels on either side, the exact minimal cost is Σ_l c(d_l), where
```
c(0)=0,    c(1)=2s−1,    c(d)=s d for d≥2.
```
Use only distances in the supported prefix range of Gauss's construction. In a paired insertion the labels are the two kinds of new edges on either shore; the allowed shift list is 0,1,3,… and it includes the indicated d in that construction. In ordinary square cross-comparisons use shifts 0,1,2,… instead.

Lower bounds: a connected graph needs 2s−1 edges, and edge connectivity d≥2 forces every vertex on each shore to have degree at least d. For attainment, use the first d matchings of the shift list when d≥2. Every such graph is d-regular and vertex-transitive, and shifts 0 and 1 already make a spanning cycle. Thus it is d-edge-connected by Gauss's cut lemma. When d=1 take a spanning path inside that first cycle; when d=0 use nothing. These banks **nest as d grows**, so one digit length per edge installs every layer at its own minimum simultaneously. The degree bound at one precision is not being bought again by a new choice of labels at another precision.

For a single insertion in a rectangle with s vertices on the smaller shore and t≥s on the other, the same formula becomes
```
c(0)=0,    c(1)=s+t−1,    c(d)=t d for 2≤d≤s.
```
Use the balanced prefix on s-by-s, then attach each extra vertex to the same first d distinct opposite vertices at level d. Adding a degree-d vertex preserves d-edge connectivity, and choosing its neighbors in a fixed order keeps the layers nested. The lower bound counts the degrees on the large shore. This applies to *a named insertion block after the old values are exact*: it does not grant unproved global robustness when earlier blocks are only approximately decoded.

Example: on four-by-four, a profile (4,4,2,1,0) costs 16+16+8+7=47 edge digits, and the deepest connected grade keeps one spanning path. If the third digit must withstand one adversarial error, change the third entry from 2 to 3, costing **exactly four additional edge digits**. The remaining layers do not have to be redesigned.

This is the finite precision counterpart of retaining [marked Smith stages on one integral atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and the additive difference relation matches [the source manuscript's use of a common quotient of evaluations](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L513-L548). Their obstruction is establishing the common space and the height comparison. Here those maps are an explicit finite hypothesis, not a consequence of a Paley trace or a volume count.
