# Low-rank odd-torsion classification: Mersenne first and three families at rank three (141)

Manifest only: 000141-simple-tractable-csp-algorithm, tree bbfbce4b653759db05cac17268fcaea1d0accc74. Independent public graphic matroid arithmetic, not source complexity analysis. [140](https://github.com/eliottcassidy2000/math/commit/d75516d292775a3d0c7f0f7c3614b225f419b89a) realizes all odd abelian torsion groups with unbounded rank. Here classify the first two nontrivial rank levels exactly in the actual Rule30 quotient graph family.

Rank means quotient column-matroid rank, i.e. number of nonroot vertices in the connected multigraph representation, with loops inert. Each new complete quartet introduces exactly one vertex by subdividing one edge then parallel doubling. Rank-preserving steps simply double all nonloop edges. Across layers the graph is a wedge, so critical groups multiply.

## Rank one and two
Rank one has exactly one motif read, necessarily a canonical J_j. Its support has 2^(j+1) physical coordinates, all columns equal and nonzero; all others loops. Thus graph is two vertices with 2^(j+1) parallel edges, critical group cyclic of exactly that dyadic order. In particular although arbitrary odd groups occur at larger rank, no odd torsion occurs in any cyclic full critical group.

At rank two there are only two cases. Either the two subdivisions originate independent loops, giving a wedge of two parallel bundles and pure dyadic group C_(2^a) × C_(2^b) (a,b>=2), or the second subdivision occurs on one of the n=2^k parallel edges of the first bundle, k>=2. After that stage the triangle's three edge multiplicities are 2(n-1),2,2. Any subsequent rank-preserving steps double them all, say s times. By the b=1 case of 139 the complete critical group is
 C_(2^(s+1)) × C_(2^(s+1)(2n-1)).
So the only odd nontrivial groups at exact rank two are cyclic MERSENNE groups C_(2^(k+1)-1), k>=2, all realized. In particular the first is C7, not C3 or C5. The 127 Mersenne rank-two case corresponds to n64. The full group cannot be cyclic: all reduced-Laplacian entries even after the final doubling, so every Smith factor is nontrivial.

## Rank three: exact set of odd group types
The only connected non-wedge cases are:
1. One earlier rank-one parallel bundle, with TWO of its n=2^k edges subdivided simultaneously in the final rank-increasing step. Formula 139 with b=2 gives odd cyclic order n-1.
2. The rank-two triangle above, then ONE more edge subdivided. It can be from the long parallel bundle (direct edge), or either short alternate segment.

For a connected graph of spanning-tree count tau, subdividing one edge gives new tree count tau(2-R_e), where R_e is its unit-conductance effective resistance in the old graph. Indeed trees using the edge extend uniquely; unused edges yield two ways to attach the new midpoint. Subsequent parallel doubling contributes a pure power of two. The weighted triangle has effective resistance of a direct physical edge 1/[2^s(2n-1)], and of a short physical edge n/[2^(s+1)(2n-1)]. Its tree count is 2^(2s+2)(2n-1). Consequently the two possible odd orders from case 2 are
 direct: 2^(s+1)(2n-1)-1,
 short: oddpart(2^(s+2)(2n-1)-n),
 for k>=2,s>=0.
Each is coprime to 2n-1 at odd primes, since n is a power of two. At any odd prime dividing the new order, the old reduced Laplacian is thus invertible. Eliminating the new subdividing vertex uses a unit diagonal and changes the old weighted Laplacian by a rank-one update (conductance of that edge halved). Nullity is at most one, so the resulting odd-primary group is cyclic. In case 1 cyclicity already follows from the theta Smith formula.

All remaining rank-three constructions are wedges of rank1 and rank2 pieces (or three rank1 pieces), so add pure trivial odd group or the rank-two Mersenne orders. These cases exhaust the distribution of exactly three new vertices over the recursive graph construction, and each listed family is realizable by choosing the indicated actual one-pair/two-pair sites and padding with pure parallel steps. Thus the entire rank-three odd-primary spectrum is cyclic and explicitly listed; an odd noncyclic torsion group needs rank at least four.

Examples n=4,s=0: rank2 odd7; simultaneous rank3 odd3; direct next subdivision odd13; short subdivision odd3. At s=1 direct produces odd27, short13. At s=2 direct produces55. This explains why the small {3,5,7} mixed microcosm first appears at different ranks without incorrectly treating every prime as a rank-two option.

Roots: [Rule30 twin transitive module Hamilton period](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-twin-module-hamilton-sharp-dyadic-period.md) separates the named pair module from its enlarged graph; [Mersenne fixed-weight twin carries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-digit-histogram-mersenne-complement-obstruction-twin-carries.md) gives a different actual 2^k−1 obstruction; [odd clock coset fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/odd-clock-coset-reflection-fold.md) warns that visible period and arithmetic torsion are not interchangeable.

## Standalone physical record receipt complete
The new actual period-256 record at horizon1808271, width1808274 from rotation140 has independently decoded exact compressed receipt: [6790 bits](https://github.com/eliottcassidy2000/math/blob/3be5ece72bbf055f1bb8573cf12fe3fb27b23095/research/rule30-period256-1808271-standalone-receipt.txt). Feed that line to the previously published generic independent decoder at commit 689ec705430aa38f2268abacb590116f4dc8cdb0 with arguments:
```
1806386 500 1000 24659 1024 81
```
(encoder/decoder lookahead H=512). The standalone decoder used 879983291 calls and produced a byte-for-byte match of the independently verified physical word, SHA256 4be800def956f2e7a2d8284741a6adc96b71dfb894e93c795347ee714de8312b. Exact first128 mismatch index863, 256 and512 return, both appends fail256 and return512. Three precursor trees still pending; no claim of global maximum. The actual physical frontier and abstract matroid arithmetic are distinct.
