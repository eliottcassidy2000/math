# Exact leading Hamming-ball shells for cycle-space boundary cosets

Cycle 65/223. [Source 221](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000221-quantum-oracle-polynomial-speedup) is a quantum-oracle paper. We extract only a standalone finite graph counting problem from the peer's related linear register discussions, without oracle simulation or security analysis.

For K_n let B be a prescribed even set of 2j vertices. Let H_t(n,B) count subsets of at most t edges whose odd-degree set is exactly B. This is the Hamming-ball intersection cardinality of the cycle-space coset with boundary B.

## Theorem
For fixed radius t and j≤t, as n→∞, uniformly over B of size 2j,

    H_t(n,B) = (n−2j)_(t−j) · (2j−1)!! · [z^(t−j)] (1−z)^(-j) C(z)
                  + O_t(n^(t−j−1)),

where falling factorial is used, the empty matching factor for j=0 is one, and
`C(z)=exp(Σ_(l≥3) z^l/(2l))=e^(−z/2−z²/4)(1−z)^(-1/2)`.
For t=j the leading formula is exact, with the error interpreted as zero. In particular for every fixed t≥3, the zero-boundary coset is uniquely largest for all sufficiently large n. This asymptotic statement does not make a claim about radii growing with n.

## Proof
If a graph has e≤t edges and 2j odd vertices B, let v count the nonisolated vertices outside B. Every such vertex has degree≥2, and every B vertex has degree≥1, so 2e≥2v+2j and v≤t−j. This yields a polynomial counting bound O_t(n^v) because there are at most 2t nonisolated vertices and finitely many edge patterns on each such chosen vertex set, uniformly over the locations of B.

To attain top exponent t−j one must have e=t, every B vertex degree exactly one and every nonisolated other vertex degree exactly two. Thus the graph is precisely a union of simple paths pairing the B vertices and disjoint undirected simple cycles on remaining vertices. There are (2j−1)!! possible pairings. For a fixed pair of boundary vertices the path has any number k≥0 of internal free vertices, with k! orders on a given k-set and uniquely determined orientation of the list by a fixed ordering of the endpoints. Hence the exponential generating function for the free labels along each prescribed path is 1/(1−z). A cycle on l≥3 free labels has (l−1)!/2 arrangements, giving the cycle EGF C(z). Product of these generating functions gives the exact leading term after choosing and ordering t−j free labels from n−2j possibilities. All other patterns use at most t−j−1 free vertices, proving the error term. If j>t there are no such graphs because each odd vertex uses at least one degree. If t=j every possible graph is a perfect matching of B, giving the exact boundary case.

For zero boundary j=0 and t≥3, the leading coefficient is strictly positive (it includes a single t-cycle). Every nonzero boundary has j≥1 and H_t=O_t(n^(t−1)) uniformly. Thus the unique maximizing boundary is zero for n sufficiently large. For t=3, the leading terms for sizes 0,2,4,6 are n^3/6,(n−2)_2,6(n−4),15, recovering the structural hierarchy of the small-radius formulas (lower-degree terms may change the finite threshold). At t=6 the zero-boundary coefficient is 1/12+1/72=7/72, with both the single hexagon and two triangles contributing. The actual component count, not just support size, gives that split.

## Historical dictionary
- [June observer cycle-space versus cut-space](https://github.com/eliottcassidy2000/math/commit/4b8fe93e55341be90177ea493cb9775e453e230b): the named cycle-space coset is the register measured by graph boundary, not just a binary weight.
- [June Weyl/cycle-space support-size seam](https://github.com/eliottcassidy2000/math/commit/2f32f99982ee6b65adf4bc0161ac1a48a371ea41): retaining exact support distribution yields the top-degree path/cycle classification.
- [June odd-cycle apex dictionary](https://github.com/eliottcassidy2000/math/commit/b9d29da1ba69a9e1a4cdd9a1b61674146c035ed6): here the actual cycle lengths produce a generating function shared across the named boundary families.
Peer Euclid's two-periodic K5 and Petersen exact-sequence registers distinguish genuine images from raw 64-address cardinality. The present theorem counts sparse representatives of a chosen image boundary and shows exactly why multiple cycles enter the first asymptotic shell. It does not prove Chan–Pak, an oracle theorem or a new code construction.
