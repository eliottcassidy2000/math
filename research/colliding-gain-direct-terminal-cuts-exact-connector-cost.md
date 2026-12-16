# Marked terminal cuts: two edges on disjoint names, one on a shared name

[Euler's five-edge CRT defect reader](https://github.com/eliottcassidy2000/absolute-shtuka/blob/226fdd339db5d1ef965d786dc12d1e88e0c45695/sources/colliding-gain-connector-common-baseline-explicit-four-edge-reader.md) shows that the literal cost depends on the family of admissible profiles. For the same four theta inputs, direct forbidden comparisons give the exact cost of two edges. A different overlapping codebook needs just one edge, even with arbitrarily many independent bits as the allowable chart size grows.

Let p≥5 and use the [marked terminal law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a669032e0c3b720f1eb596f1558de8445db564f4/sources/colliding-gain-theta-exact-terminal-profile.md). A direct edge at nonzero gain h has profile 1[d≠h]. A bank of these edges therefore deletes precisely the union of its marked gain sectors. In this construction the allowed primitive is a direct marked comparison, not the periodic copies required in the CRT decoder.

## Disjoint two-defect codebook: exactly two edges

Take the theta source with lengths 1,2,3, fixed first gain g1, and possible gains {g2,h2} and {g3,h3} all distinct from each other and g1. Set a=p−2, c=(p−1)^2−(p−1)+1, B=ac. Outside g1 the profile has constant baseline B, a single contribution +c at the chosen second-path gain, and −a at the chosen third-path gain. At g1 the profile is zero. In particular the original total N=(p−1)B+c−a is independent of the two placement bits.

Add direct edges at g2 and g3 (choose these names nonzero). The new count is N−2B−c x+a y, where x,y are the indicators that the two defects occupy g2,g3. The four values are distinct because c>a>0. No single edge can separate the four inputs: if it joins both terminals it reads only one sector, which meets at most one of the independently moving supports; otherwise it only supplies a constant factor or an identically zero count. This also allows isolated private vertices, whose factors are constant. Hence two edges are necessary and sufficient among arbitrary gain connectors.

Take p=11 and names (g1,g2,h2,g3,h3)=(1,2,4,3,5). For (x,y)=(0,0),(0,1),(1,0),(1,1), the four closed reads are 6634, 6643, 6543, 6552. Six source edges plus two connector edges fit the nine residue slots of the [literal precision-two construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9bc6e9ec051bc38cfee5df957f0fe5dcc0df7c32/sources/colliding-gain-crt-connectors-and-literal-residue-stock.md). Parallel direct comparisons are literal: they use distinct pairs of unit marks on the same two terminal groups.

## Common-address codebook: exactly one edge

Now each moving path i either has the same gain h, or its own alternate h_i, with all alternate names distinct and different from h and g1. Choose h nonzero. A single edge deleting h erases *all* nonlinear coincidence terms: the surviving alternate sectors have no co-location. If there are r moving paths, with lengths l_i and path constants A_(l_i), the resulting count is
$$
(p-2)\prod_i A_{l_i}
+\sum_{i\,:\,\text{gain }h_i}(-1)^{l_i}\prod_{j\ne i} A_{l_j}.
$$
For p≥5 and l≥2, A_(l+1)>2 A_l: write A_(l+1)=(p−1)^l−A_l and use A_l≤((p−1)^l+1)/p. Thus pairwise distinct moving lengths l_i≥2 give absolute weights with adjacent ratios >2 when ordered by size. Their signed subset sums are distinct: the highest differing weight exceeds the sum of all smaller weights. The one count decodes all placement bits. For r≥2 zero connector edges cannot work: if at most one path chooses h, every occupied gain is distinct and the original totals agree. This establishes the exact one-edge cost. The precision-two private-slot realization applies when there are enough names and 2+Σ_i l_i≤p−2. The count itself must be exact; the construction is not a single Boolean output bit.

At p=11 use the fixed gain 1, shared name 2 and alternate names 3 and 4 for the paths of lengths 2 and 3. In the same placement order, now with x,y indicating *shared* position, read 7453, 7462, 7362, 7371. These fit seven private slots. The four profiles include the three-path coincidence sector of the underlying gluing model; deleting the one possible multi-path overlap makes its contribution unnecessary for these decoding tasks.

## A general lower bound: count path gains, not just edges

For any finite connector G with two distinct terminals, its terminal profile is constant off the gains of actual simple terminal-to-terminal paths. Expand the product of forbidden-edge indicators by inclusion-exclusion. A consistent forced subset not connecting the two terminals has an assignment factor independent of d; a subset connecting the terminals constrains d to the gain of some simple path in that subset. Inconsistent subsets contribute nothing. This proves the claimed support condition, allowing parallel edges. For mutually disjoint moving supports, every two-name support must meet the connector's simple-path gain set, or the corresponding bit has exactly zero effect on the closed read (the original total stays constant under that move). Thus r disjoint supports need at least r distinct path gains, regardless of output precision. For a connected terminal component with cycle rank β the count of its simple terminal paths is at most 2^β: their edge sets differ from one fixed terminal path by elements in the binary cycle space. The shared-name construction is not in this disjoint regime.

## Three distinct archive bridges

* [Outer S6 from balanced Golay syndromes](https://github.com/eliottcassidy2000/math/commit/7a99354dd21cbecfd9e4d40ed07bf1dc9d71597f) keeps the actual partition into matched pairs rather than merely a common histogram. Choosing disjoint versus shared placement supports likewise changes the exact observation complexity.
* [Triangulated Eisenstein unit-distance disk](https://github.com/eliottcassidy2000/math/commit/443bfb938d7cd361236be7ecef2489116d65f001) separates the bulk from the perimeter and records only the exposed contacts in the boundary deficit. Here deleting the shared gain sector makes all interacting corrections drop out exactly, not approximately.
* [Fibonacci/Petersen independence-polynomial evaluation](https://github.com/eliottcassidy2000/math/commit/534f76cfbc630c2a3d49af11328775f4256701b0) uses distinguished evaluations to isolate a particular algebraic structure. The direct forbidden gain is an exact local evaluation test, with separation certified by superincreasing magnitudes rather than assuming coincidence of the carriers.

These are finite marked comparison theorems. They do not imply uniform heights or a construction of absolute shtukas.
