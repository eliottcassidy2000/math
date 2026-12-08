# The 27-word Berggren microcosm: collisions, reunion, and finite 3D closure

This extends the [ternary carry and Ferrers-board note](../zeckendorf_ferrers_ternary_double_carry_20261208/README.md), [the 27/19/37 phase selector](../collatz_27_erasure_prime_clock_selector_20261208/README.md), the [Singer 21-point pencil and its K5 orientation cube](../singer_pencil_mirrors_chanpak_20261208/README.md), the [Petersen and Hoffman–Singleton return comparison](../metagraph_fano_returns_moore_two_bank_20261208/README.md), and the earlier [Fermat ladder](../fermat_five_pepin_collatz_20261025/FIVE_LADDER.md). This separates tree arity, graph degree, and Euclidean dimension.

## 1. The 27 words do not give 27 distinct addresses mod 27

Use Euclid's (m,n) for the triple (m²−n²,2mn,m²+n²) with odd leg first. On parameters the three Berggren moves are

    A:(m,n)↦(2m−n,m),  B:(m,n)↦(2m+n,m),  C:(m,n)↦(m+2n,n).

From the root (2,1) these are exactly Berggren's three children. See [Quadratic forms and their Berggren trees](https://www.sciencedirect.com/science/article/pii/S0022314X1730344X) for the underlying recursion (the proof below only needs the displayed maps).

The projective address stores [m:n] modulo 3^s, up to joint multiplication by a unit, not the two absolute legs. At *exactly depth three* the 27 positive words are distinct as triples, but reduce to **4, 12, 21, 25, 27** projective addresses at moduli 3,9,27,81,243, respectively. In particular the sharp first readout precision for that level is 243. The six double fibres at 27 are

    AAA/CCC, AAC/CCA, ABB/BBC, ABC/BBB, BCA/CBB, BCB/CBA.

The signed determinants of the respective Euclid pairs are −27,27,−81,81,−54,54. Exactly the two middle pairs survive at 81. Thus 27→21 is a genuine address fold here; it does not send 27 triangles to a tournament with 21 Hamiltonian paths. In the unit charts the full projective line mod 3^s has 4·3^(s−1) addresses, so mod27 has 36 capacity; the loss of six here comes from actual collisions, not capacity.

## 2. The divisible leg tells you exactly which children collide and for how long

The three child-pair determinants AB, AC, BC are respectively

    −2mn,  −(m²+n²),  n²−m².

Because −1 is not square mod3 and the Euclid pair is primitive, the middle one is a unit at 3. Exactly one of the two legs is divisible by three. If it is the even leg, A and B collide; if it is the odd leg, B and C do. The two addresses remain equal through modulus 3^e and separate at 3^(e+1), where e=v₃(the divisible leg). Equality of projective addresses over this local ring is equivalent to the determinant vanishing, as a primitive vector has a unit coordinate. Over the 36 possible mod-27 parent addresses, the truncated collision lengths are 1 at 24 sites, 2 at 8 sites, and at least 3 at 4 sites. Indeed the four mod-3 exceptional directions are 0, infinity, +1, −1; each ramifies only by its three ordinary lifts per level, of which exactly one keeps the corresponding leg zero at the new modulus. No branches of the *integer* tree were merged.

For comparison, full level-by-level ternary resolution is possible if moves can be longer. In the unit-denominator chart, C^(j·3^s) adds 2j·3^s to m/n, making the three lifts independently addressable. For a nonunit denominator, A takes the address into the unit-denominator chart, and its inverse can be simulated modulo 3^(s+1) by a positive power of A (a permutation of a finite set). This finds an exact finite-rung selector without claiming a prescribed small exact integer witness. In contrast, a fixed Collatz odd word erases trits rather than applying a projective permutation.

## 3. Catalan controls a different exceptional transition

[Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048) says the only adjacent nontrivial integer powers are 2³=8 and 3²=9. It does not make 27 a second adjacent-power exception. There is a closer arithmetic bridge with the third ternary layer:

    (1+sqrt(−2))³ = −5+sqrt(−2),  so  3³ = 5²+2.

Here 3 splits in the quadratic norm chart x²+2y², while it is inert for x²+y². Thus 27 can be a cubic norm in the first chart but cannot be the hypotenuse of a primitive Pythagorean triple (3 cannot divide such a hypotenuse). The same 3-adic nonsplitting is why the AC sibling determinant never vanishes even at the first layer. The norm tower itself is infinite; the fixed coefficient of sqrt(−2) is a separate condition, and no exponential equation classification is inferred from it.

## 4. The 27 words versus Petersen's 27 walks

Degree-two Moore graphs are odd cycles at arbitrary diameter. A circle has two directions to start and one nonbacktracking continuation thereafter. In the degree-three Petersen graph, all length-three walks from a root do number 3³=27, but they are not a ternary tree of distinct destinations. Exactly twelve walks are nonbacktracking, because after the first edge there are two forward choices. They end twice each at the six distance-two vertices. The other fifteen are backtracking walks, five at each of the three neighbors. Equivalently, the cubic adjacency identity is A³=3A+2J−2I. This is the exact counterpart to Berggren at depth three: same number of formal words when backtracking is permitted; entirely different collision multiplicity and endpoint space. [Damerell](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA) supplies the global diameter cutoff for noncycle Moore graphs, not Catalan or the ternary word count.

Petersen gives a literal five-label interface: its ten vertices are the unordered pairs of five labels, adjacent when disjoint. The ten independent arc decisions of a five-vertex tournament can therefore be stored one per Petersen vertex. The 21-point Singer pencil gives the very same ten pair addresses as reciprocal-mirror pairs. Hence disjointness of tournament arcs is read directly by the Petersen adjacency, while reciprocal orientation is stored by the 21-point plane. This identifies address spaces and disjointness, not Hamiltonian path counts or the edge set of the full metagraph.

## 5. Why the five solids are a closure theorem, not a new prime theorem

At a convex regular solid positive angular defect is 1/p+1/q>1/2 (p sides per face, q faces per vertex). The integral pairs are (3,3),(3,4),(4,3),(3,5),(5,3), exactly one self-dual and two dual pairs. A regular polygon in dimension two has no such vertex-link condition. The only odd-prime face orders allowed here are 3 and 5, which happen to be the first Fermat primes. Gauss–Wantzel's constructibility filter still allows 17 and 257 as polygons, but their angles are too large for such regular solids. A sixth Fermat prime would add an allowed compass-and-straightedge polygon, not a sixth solid. These cutoffs close different objects.

The transferable principle is to test **which equivalence collapses the words**. Projective reduction merges Berggren addresses by a leg valuation, graph walks merge by common endpoints, and the Platonic count closes by an angle inequality. The numerical motifs persist, but a Chan–Pak proof still needs an absolute profile, not an identification of these three quotients.

Run replay.js for the 27-word table, all 36 mod-27 parent charts, and the Petersen walk counts.
