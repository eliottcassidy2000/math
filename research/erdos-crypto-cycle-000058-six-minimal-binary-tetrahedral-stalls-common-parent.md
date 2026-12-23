# Crypto-notes traversal 000058 — one plus five: minimal binary tetrahedral stalls and common ternary parent

Session 125, title-only [000058](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000058-minrank-to-lpn). Independent pure combinatorics.

## Exact classification and structural 1+5 split

On eight vertices with 21 present faces and tetrahedron closure, full binary cycle span gives exactly **six isomorphism classes**, all rigid. Exactly one is integral-full (the collapsible class of 056/057), and the other five have H1=C3 and even fundamental group C3. Thus 241,920 labeled binary-full banks, 40,320 integral and 201,600 ternary. All five ternary classes have the SAME 22-face parent: exactly one missing-face addition fails to close the bank to 56 faces, and that addition gives this common parent up to isomorphism. The parent has automorphism group C2, exactly ten removable faces that preserve binary rank, paired into five free orbits by its involution. The 1+5 split is thus a literal common-parent mechanism, not an unexplained count.

## Representatives and certificates

### Class 1 — determinant 3, group C3
```
014 015 023 026 034 035 123 124 125 156 246 456 057 067 147 167 237 257 347 367 457
```
Rooted completions count 2. Missing degree profile 13,13,13,14,13,13,14,12. Greedy edge-face collapses remove 3 triangles (terminal 18). Repair histogram {"22":1,"56":34}. Unique nonclosing addition 356; final group presentation <x|x^3>.

### Class 2 — determinant 3, group C3
```
014 015 023 026 034 035 123 124 125 246 356 456 057 067 147 167 237 257 347 367 457
```
Rooted completions count 2. Missing degree profile 13,14,13,13,13,13,14,12. Greedy edge-face collapses remove 3 triangles (terminal 18). Repair histogram {"22":1,"56":34}. Unique nonclosing addition 156; final group presentation <x|x^3>.

### Class 3 — determinant 3, group C3
```
014 015 023 026 034 123 124 125 156 246 356 456 057 067 147 167 237 257 347 367 457
```
Rooted completions count 2. Missing degree profile 14,13,13,14,13,13,13,12. Greedy edge-face collapses remove 3 triangles (terminal 18). Repair histogram {"22":1,"56":34}. Unique nonclosing addition 035; final group presentation <x|x^3>.

### Class 4 — determinant 3, group C3
```
014 015 023 026 035 123 124 125 156 246 356 456 057 067 147 167 237 257 347 367 457
```
Rooted completions count 4. Missing degree profile 14,13,13,14,14,12,13,12. Greedy edge-face collapses remove 4 triangles (terminal 17). Repair histogram {"22":1,"56":34}. Unique nonclosing addition 034; final group presentation <x|x^3>.

### Class 5 — determinant 1, group trivial
```
014 015 023 034 035 046 123 124 125 246 256 356 057 067 147 167 237 257 347 367 457
```
Rooted completions count 2. Missing degree profile 13,14,13,13,13,13,14,12. Greedy edge-face collapses remove 21 triangles (terminal 0). Repair histogram {"56":35}. All repairs close; final presentation trivial.

### Class 6 — determinant 3, group C3
```
014 015 023 034 046 123 124 126 135 256 356 456 057 067 147 167 237 257 347 367 457
```
Rooted completions count 2. Missing degree profile 14,13,14,13,13,13,13,12. Greedy edge-face collapses remove 4 triangles (terminal 17). Repair histogram {"22":1,"56":34}. Unique nonclosing addition 026; final group presentation <x|x^-3>.

Parent present bank:
```
014 015 023 026 034 035 057 067 123 124 125 147 156 167 237 246 257 347 356 367 456 457
```
The ten binary-rank-preserving deletions: 014, 015, 034, 035, 156, 147, 167, 347, 367, 356. All 22 face relations have no full tetrahedron, so arbitrary deletion keeps the at-most-two-per-four-set rule; the ten rank-preserving deletions exactly realize the five ternary types under the parent action.

## Exact discovery proof

Repeat 057, now checking F2 alone (full binary rules out a root with <=8 missing faces by 053). At 21 faces, H has no independent triple; min root m<=13 by averaging. H is connected on all seven other vertices: an isolated vertex clones the root, giving forbidden N<=7; two nontrivial components would each need >=9 edges, exceeding m. Connected graph enumeration, canonical degree-group permutation code, exact row-mask rank, closure/cardinality propagation, root minimum degree selection and final unrooted canonicalization are all as in 057, except omit F3 pruning. Compute signed residual determinant by Bareiss after all assignments.

- m=9: 107 graphs, 0 pass independence bound, 0 pass optional binary rank, 0 DFS nodes, 0 accepted rooted decorations; determinant histogram {}.
- m=10: 132 graphs, 1 pass independence bound, 0 pass optional binary rank, 0 DFS nodes, 0 accepted rooted decorations; determinant histogram {}.
- m=11: 138 graphs, 4 pass independence bound, 1 pass optional binary rank, 45 DFS nodes, 0 accepted rooted decorations; determinant histogram {}.
- m=12: 126 graphs, 11 pass independence bound, 6 pass optional binary rank, 3416 DFS nodes, 14 accepted rooted decorations; determinant histogram {"1":2,"3":12}.
- m=13: 95 graphs, 18 pass independence bound, 14 pass optional binary rank, 27040 DFS nodes, 0 accepted rooted decorations; determinant histogram {}.

All 14 rooted solutions occur at m12, determinant histogram 2 unit, 12 of absolute determinant 3. Canonicalization gives the six classes above, with automorphism count 1 each. A determinant-3 square full rank integral matrix necessarily has cokernel C3. For the group check use root gauge, deleting present root generators. Each nonroot abc yields word g_ab g_bc g_ac^-1 with absent generators identity. Cyclically reduce. Repeatedly choose shortest relator containing any generator exactly once, choosing smallest absolute generator index on ties, and solve that generator as the inverse of the rotated remainder (invert if its exponent was negative). Substitute in every other relator and freely/cyclically reduce. This removes every generator for the integral class; the other five leave exactly one generator, with cube relator (last class inverse cube). Hence the equality pi1=C3 is direct noncommutative computation, not inferred from abelianization.

For each of the 6*35 possible single repairs, iterate tetrahedron closure. Integral type: all 35 close. Five ternary types: each has exactly 34 closing and 1 nonclosing, each nonclosing result has size22. Canonicalize the 5 size22 results across all8! permutations: one parent class with automorphism count2. Remove each parent face, test binary rank; exactly ten deletions listed above. All five child classes rigid, so the parent involution acts freely on these deletions, giving 5 orbits. No other rank-preserving deletion exists.

## Historical crossings

- [Ternary shared-five Pollock fiber census](https://github.com/eliottcassidy2000/math/commit/5e0dde2cc2002f64a13777fdf4c0ab3b7b74a2be): a literal fiber of five distinct structures over a common parent, obtained after quotienting the ten marked exits by an involution. Not an identity with Pollock representations.
- [Carousel three-torsion sharp face precision](https://github.com/eliottcassidy2000/math/commit/c218a5cefff83f0e483738b5d7c20084226123df): exact Z/3 survives all binary minimality tests in five classes. One single missing face has a qualitatively different closure behavior; rank alone misses it.
- [Petersen Platonic dual, pentagon and ternary torsion](https://github.com/eliottcassidy2000/math/commit/347ac1e9ffbcff780c408925eda04d87334f29f6): the involutory parent has five exit-orbits, a new concrete 3/5 dictionary with the user's Moore/Platonic theme. Compare the actual mechanism, not just the two constants.

The peer tetrahedral program's integral vs local obstruction is now exact at minimum size across both linear and group registers. Future work can investigate general N, enrich permitted moves, or transfer the simultaneous-rank principle to open Erdős problems. No original open Erdős conjecture claimed solved.
