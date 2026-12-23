# Cycle session 16/223 — 000172: the first characteristic-two blind pentagon in tournament face readings

Start 157, current 172, next 173. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000172-circuit-bounds-hard-in-frege) uses masked pointers and notes that parity gates are materially different. The pure mathematical question here is when local triangular measurements of a global switching class acquire a rank defect specific to characteristic two. This is not a circuit lower bound or an attack on an implementation.

Let the directed edge coordinate x_ij for i<j be over an abelian group R, extend by x_ji=−x_ij, and identify edge arrays differing by vertex potentials. When R=F2 this is precisely vertex switching of tournament arc bits. Set x_0i=0 to fix the gauge. A triangular reading on i<j<k is x_ij+x_jk−x_ik. The free coordinates of the gauge-fixed system are the edges among vertices 1,…,n−1.

## First modular rank defect theorem (exact finite certificate)
For any subset of triangle readings on at most five vertices, the matrix rank over Q equals the rank over F2. On six vertices, the least number of triangles for which these ranks differ is ten. EXACTLY twelve ten-face banks exhibit the discrepancy, all in one S6 orbit.

One bank is

012, 013, 024, 035, 045 ; 125, 134, 145, 234, 235.

Over Z its 10×10 gauge-fixed reading matrix has determinant ±2 and Smith form diag(1,1,1,1,1,1,1,1,1,2). Its rank is 10 over Q and 9 over F2. Over Z/m, the fibers of every possible reading have cardinal gcd(2,m); in particular exactly 512 possible binary readings, each hiding two of the 1024 switching classes.

The hidden bit is explicitly a PENTAGON, not an unidentified kernel vector. The first five readings, from faces containing 0, force the coordinates 12,13,24,35,45 to zero in the homogeneous problem. The other five coordinates are 14,15,23,25,34; the remaining equations force them all equal mod 2. They form the cycle 1–4–3–2–5–1. Over Z all are zero in the homogeneous problem. Adding the reading for any omitted face 0ij with ij in the hidden pentagon makes the binary register injective, whereas adding any linear combination of the existing ten readings cannot help. Thus one genuinely new named leg suffices.

## Exhaustiveness and reproducibility
The signed triangular rows with 0 as vertex are the standard coordinate basis. Therefore every F2 dependency is uniquely specified by a subset A of the C(n−1,3) triangles without 0, plus exactly those root triangles whose coordinate occurs oddly in A. If there is a field rank discrepancy, there exists a Q-independent row subset that is F2-dependent; its binary dependency support is itself Q-independent. Conversely a nonempty binary dependency support with full rational row rank certifies discrepancy. This reduces the entire check to at most 2^10−1=1023 candidate dependencies at n=6; at n=5 only 15, n=4 only one, and n=3 none.

Exact enumeration pseudocode:

    for n in 3..6:
      for nonempty A subset of triples with 0 absent:
        P = xor of edge indicators in A
        C = A union {0ij : ij lies in P}
        if fraction_free_integer_rank(C) == |C|:
            record C if |C| is at most the best size so far

Compute each row as +1 at ij,jk and −1 at ik, omitting coordinates incident to 0. The integer rank uses row elimination a_i←pivot*a_i−a_i[pivot_column]*a_pivot. It is exact over Q and needs no numerical threshold. Results: n=3,4,5 no qualifying dependency; n=6 minimum ten, twelve minimizers. For each minimizer, a separate Bareiss calculation produced determinant ±2 (six of each sign in the enumeration ordering). Permuting all 720 labels of the displayed example yields exactly 12 distinct banks; all match the complete minimizing list. Rank9 mod2 follows from the explicit kernel; determinant±2 then forces the stated Smith factors.

## Petersen and the 3→5 shift
Every unordered pair of vertices occurs in exactly two of these ten triangles. Every vertex link is a 5-cycle, giving the six-vertex triangulation of the projective plane: Euler characteristic 6−15+10=1. Its triangular-face adjacency graph is literally Petersen. For an explicit identification, order outer faces 012,013,035,045,024 in a cycle; their partners are respectively 125,134,235,145,234. The partners connect at offsets ±2 modulo 5. These are the Petersen outer-cycle/spoke/inner-star relations, proved by shared edges. The same 3-local measurement bank produces a 5-cycle kernel and a cubic ten-vertex Moore dual. The equality of numbers is therefore structural, not merely numerological. In homological language the triangle boundaries generate an index-two sublattice of the graph cycle lattice; there is one order-two torsion class.

Three archival routes:
- [THM-4524 selfie tournament gauge](https://github.com/eliottcassidy2000/math/commit/22ba184396ad5efae6d525fa1046212290d0be8c): the cut/cycle duality on labeled switching classes acquires a precise minimum size for a named triangular-bank characteristic defect.
- [March S119 Kneser girth transition](https://github.com/eliottcassidy2000/math/commit/a91cf4c477a23738c10b58875153028af1ae91b8): the 5-cycle vs triangle transition is realized by the actual face dual here, not by the old conflict-graph conjecture (whose audit had a girth bug).
- [June HYP-3703 projective-plane/hexagonal 6/7 boundary](https://github.com/eliottcassidy2000/math/commit/7b0681448610d6114104b05d4f5bc214405562b1): an independent topological 5/6 boundary for minimal torsion in the complete tournament skeleton. The real projective plane here is not the finite incidence plane PG(2,6).

Euclid's newest exterior-power bank distinguishes ordinary fieldwise rank from named shrink resistance, with odd/even Catalan steps. This example separates even the underlying ordinary ranks across fields, in the simplicial boundary wedge rather than a generic linear combination. A pair-of-pants or shtuka analogy must retain this integral torsion: rational agreement alone loses the named order-two register. No claim that this establishes an absolute shtuka or resolves an open Erdős problem.
