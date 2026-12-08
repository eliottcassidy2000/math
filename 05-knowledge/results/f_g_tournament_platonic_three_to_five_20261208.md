# The arithmetic tetrahedron and a physical 3→5 handoff

This extends the [bucket f/g construction](bucket_tetrahedron_absorption_carry_20261208/README.md), [triangle cross-ratio](triangle_235_236_237_fourth_projective_mark_20261208.md), [rooted Moore simplex](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md), [Petersen hinge](moore_3_5_15_interpolation_hinge_spc_20261208.md), and [Pollock joint cancellation](petersen_pollock_cancellation_and_fermat_tape_20261208.md).

## Arithmetic: square is the return, not a third length

For a two-block cut of a tournament put a=m²,b=n² and mark both blocks. The visible quantities are sum s=a+b, product p=ab, and square/power. The return is

    (m²−n²)² + (2mn)² = (m²+n²)²,
    (a+b)²−4ab=(a−b)².

Thus addition reads the hypotenuse, multiplication supplies the mixed leg, and exponentiation (here square) closes the relation. The three operations themselves aren't lengths. The signed leg is the discriminant square root of X²−sX+p, and keeping its sign distinguishes the two orderings of the legs' source marks. With unequal arbitrary positive a,b the same identity holds with mixed leg 2√(ab); integer cuts give integral legs exactly when ab is a square. A multiplicative/exponential chart is t=log(m/n), for which the two normalized legs are tanh(t),sech(t) and the hypotenuse is 1. Doubling t reuses the rational Pythagorean chart but does not double the circle angle: explicitly tanh(2t)=2tanh(t)/(1+tanh²(t)), sech(2t)=(1−tanh²(t))/(1+tanh²(t)).

The four operations have different jobs. In the original proposed f law max is an exact absorption reading; replacing it by lcm measures mismatch by AB/gcd(A,B)^2 rather than absorbing it. In the counting channel the non-idempotent f-completion of merging two records is (a,u)⋆(b,v)=(a+b,u+v+ab). On u=binom(a,2) this literally counts all intra-block and cross-block tournament arcs. Associativity follows from the additive cocycle. The unshifted normalization (a+1)(b+1)=ab+a+b+1 displays exactly the two individual terms, a mixed term, and the unmarked baseline. Keep the four slots separate.

The exact g-completion does not identify the quotient with the remainder. At radix M, write x=r+Mk; multiplication and addition close on the pair (r,k) by long carry. Iterated g carries in any factorization M1 M2 M3 are strictly coherent as long as the remainder is retained: the unique expression r1+M1 r2+M1 M2 r3+M1 M2 M3 q, with 0≤r_i<M_i, is unchanged on regrouping and then reopening the grouped digit, by Euclidean uniqueness. Projecting to the least residue before that regrouping loses high information. This is a concrete f/add/multiply/g tetrahedron: increase a local record, combine records, create a mixed term, recover its scale.

All higher power readings descend from the same two marked data plus a loss test: a^k+b^k satisfies s_0=2,s_1=s,s_(k+2)=s s_(k+1)−p s_k. The power sum retains s,p algebraically for k=1,2 in characteristic not 2, but cannot recover the sign of a−b. Exactly the old counts/arrangements distinction arises in the primitive triangle: the mixed leg does not label which input was larger.

## The eight actual tilings split into three and five

Fix 1→2→3→4 and write the chord bits a,b,c for reversing 13,14,24; use mask a+2b+4c. There are eight boards, not eight isomorphism classes.

- The nonstrong boards are 0 (transitive), 1 (triangle plus sink), 4 (source plus triangle).
- The strong boards are 2,3,5,6,7. They are five presentations of one rigid four-vertex tournament. They all have five Hamiltonian paths.

The proof doesn't require summing all paths. If b=1 the spine closes to a spanning cycle. If b=0, only simultaneous a=c=1 is strong: the two directed triangles share 23. For the five presentations of one tournament, one explicit normal form is mask 2. Its five Hamilton paths are 1234, 2341, 2413, 3412, 4123. Reading its three free chords in those orders gives the set of all five strong masks. A sorted enumeration is a finite certificate, not a premise about higher orders.

Here is a relative-duality rule without choosing five arbitrary labels. On the nonstrong side, reflection with converse exchanges a,c so 1↔4 and 0 stays fixed. On the strong side, define a single involution: take full chord complement if that complement remains strong; otherwise reflect with converse. The complement survives exactly at 2↔5. Reflection gives 3↔6, and 7 stays fixed. The point 7 is the unique strong presentation whose full complement is the transitive presentation.

    coarse 0     ← 7
    coarse 1     ← 2,3
    coarse 4     ← 5,6

Up to choosing which paired sheet has which name, this is the relative model for a singleton and two splitting sheets. In particular ordinary reflection alone CANNOT implement geometric duality: its strong fixed count is 3, not 1. The induced subgraph on strong masks under one-bit flips is a square with one pendant leaf. Its only nonidentity automorphism swaps two cycle neighbors; it cannot implement two swaps. The conditional use of full complement is real extra structure, not a single universal cube symmetry. The map here is a finite marked encoding, not an assertion that a tournament embeds a Platonic solid.

## The exact flat-to-spherical correspondence

A regular flag with p edges on a face and q faces through a vertex has angles π/2,π/p,π/q. Zero curvature gives (p−2)(q−2)=4: triangular {3,6}, square {4,4}, hexagonal {6,3}. Positive curvature (strict <4) gives five solutions. There is a particularly useful canonical dictionary subject to the fixed square singleton, preserving the triangular face or triangular vertex of each of the other two flat charts:

| Flat chart | Compression | Spherical output |
|---|---|---|
| Triangular {3,6} | Retain triangular faces, close the high valence to 4 or 5 | Octahedron {3,4}, icosahedron {3,5} |
| Square {4,4} | Shorten both sides to 3; retain self-duality | Tetrahedron {3,3} |
| Hexagonal {6,3} | Retain trivalent vertices, shorten face size to 4 or 5 | Cube {4,3}, dodecahedron {5,3} |

Duality swaps the two outer charts and fixes the middle. The curvature increase can be counted without gluing approximate Euclidean faces: F=4q/D, E=2pq/D, V=4p/D with D=2p+2q−pq, from Euler and pF=2E=qV. At flat D=0 there is no finite spherical flag count. Positive D gives the exact integer incidence ledger. The tournament relative involution realizes the same orbit diagram. For example assign 7 to the tetrahedron, 2 and 3 to octahedron and icosahedron and 5 and 6 to the respective duals. There is an unavoidable naming choice within each two-element fiber; the rule produces the *pairing*, not a unique priority between the valence-4 and valence-5 tiles. See [the Schläfli conventions](https://pubs.rsc.org/en/content/articlehtml/2010/ce/b910671e).

## What actually carries to Moore, Fermat, and Pollock

Moore degree two permits every odd cycle when diameter varies. Under the positive spectral embedding a root plus its neighbors gives a triangular simplex at degree two and a tetrahedral simplex at degree three. Degree three at diameter two gives Petersen, whose 15 edges in five colors, with three complementary duad pairings per color, implement a different physical 3→5 move: at a marked duad the three complementary colors give a star plus a hexagonal belt, the remaining two colors attach the belt to the three star leaves. Cubic graph degree is not ternary forward branching: a cubic tree has two children after one arrival; the Berggren tree has three children and one parent. In degree two the actual ternary mechanism is the smallest nontrivial connected odd-sheet cover C_(3m)→C_m.

The Fermat connection is a finite curvature inequality, not a bound on Fermat primes. Around regular triangular faces positive curvature requires 1/p>1/6, so only odd primes 3 and 5 are allowed. The first two odd prime orders are also constructible; 17 and the later known Fermat sizes still produce constructible polygons, but the regular flag {3,17} and its larger analogues are hyperbolic. The additive simplex dimension and the polygonal side count remain different variables.

For Pollock, the positive-curvature outputs supply exact different layer recipes. Write U(n)=binom(n+2,3), the sum of the first n triangular layers, with U(0)=U(−1)=0. Then

    j²=T_j+T_(j−1);
    O(n)=n²+2 sum_(j<n) j²=U(n)+2U(n−1)+U(n−2);
    cube(n)=sum of n congruent n² layers.

So the tetrahedral and octahedral ladders really are built by different signed-side use of the same triangular and square layers. Positive defect classifies which regular boundary flag types close, but says nothing by itself about additive universality at all heights. In a proof attempt, the tournament tile is an exact finite interface for how the choices branch; the missing step is a carry or descent theorem that extends such patches while preserving the additive target.

The joint principle is not that the numbers 3 and 5 name one universal object. It is that closing the boundary leaves one symmetric state and two split pairs; the mark at which closure is tested must remain present if those five states are to mean anything under composition.
