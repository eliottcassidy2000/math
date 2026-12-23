# Crypto-notes traversal 000061 — exact sharp eight-hole selector atlas for Erdős #151

Session 128. [000061](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000061-ring-lpn-search-to-decision) title only. Independent pure combinatorics.

## Theorem

Extend the [seven-color selector atlas](https://github.com/eliottcassidy2000/math/blob/06ac6a03/research/erdos151-seven-color-exact-template-atlas-fano-tetrahedral-repair.md) to the sharp minimum eight-color situation. In any red/blue K8 edge coloring at least eight triangles are monochromatic. Exactly **38 isomorphism types of eight-hole banks** can be precisely the monochromatic triangles. They give 579,005 labeled banks and 972,265 labeled selectors modulo global red/blue interchange.

Consequently for a properly eight-colored graph with exactly eight absent triangle color-types, an edge selector depending only on color pairs exists iff those absent types are one of the 38 shapes. The same bank containment gives a sufficient test when there are more holes, but not a complete atlas at larger hole counts. Any passing graph satisfies Erdős #151 by the same argument as the earlier seven-color atlas: color triangle-free edges red if necessary; red is triangle-free and hits every maximal clique, so a Ramsey independent set in red contains no maximal clique of G. This is a sufficient subclass, not the unrestricted conjecture.

Proof of the sharp count: if red degree d_i then mixed triangles number (1/2) sum d_i(7-d_i). Each term at most12, hence at most48 mixed triangles among56. Equality iff every d_i is3 or4. Conversely this condition forces exactly8 monochromatic faces. Handshake makes #degree3 even, and complement lets us take k=0,2,4. Enumerate all graphs on fixed degree pattern with first k labels degree3, others4, quotienting permutations within groups. For k=4 complement pairs colorings with swap of degree groups, and all normalized counts are divided by2 only after freely selecting the four labels.

- k=0: 19355 fixed-degree labeled graphs; 6 degree-preserving graph isomorphism types; all 19355 seen by orbit enumeration.
- k=2: 15740 fixed-degree labeled graphs; 28 degree-preserving graph isomorphism types; all 15740 seen by orbit enumeration.
- k=4: 14634 fixed-degree labeled graphs; 50 degree-preserving graph isomorphism types; all 14634 seen by orbit enumeration.

Thus normalized count 19355+28*15740+35*14634=972265. The 19355 here happens to equal the total labeled inclusion-minimal seven-color banks from the earlier atlas; this is a numerical echo, not a proved bijection.

## Complete sharp bank list

Each row: representative of absent triples; number of automorphisms; number of labeled bank copies; number of complement-normalized edge selectors PER fixed labeled bank.

- 1: 012 013 014 234 256 357 467 567; aut=12, labels=3360, selectors=1.
- 2: 012 013 023 123 456 457 467 567; aut=1152, labels=35, selectors=209.
- 3: 012 013 024 135 246 357 467 567; aut=16, labels=2520, selectors=1.
- 4: 012 013 024 146 235 367 457 567; aut=4, labels=10080, selectors=4.
- 5: 012 013 067 167 234 235 456 457; aut=64, labels=630, selectors=49.
- 6: 012 013 245 367 456 457 467 567; aut=16, labels=2520, selectors=1.
- 7: 012 023 135 367 456 457 467 567; aut=4, labels=10080, selectors=3.
- 8: 012 045 136 256 347 357 467 567; aut=2, labels=20160, selectors=1.
- 9: 012 056 156 234 357 367 457 467; aut=8, labels=5040, selectors=6.
- 10: 023 045 126 127 345 367 467 567; aut=4, labels=10080, selectors=3.
- 11: 023 045 127 136 246 357 467 567; aut=2, labels=20160, selectors=1.
- 12: 023 046 127 145 236 367 457 567; aut=2, labels=20160, selectors=2.
- 13: 023 067 145 167 236 237 456 457; aut=16, labels=2520, selectors=1.
- 14: 045 046 123 127 256 347 367 567; aut=2, labels=20160, selectors=2.
- 15: 045 067 123 167 246 247 356 357; aut=8, labels=5040, selectors=1.
- 16: 015 016 017 234 256 357 467 567; aut=12, labels=3360, selectors=1.
- 17: 016 017 023 123 456 457 467 567; aut=16, labels=2520, selectors=14.
- 18: 016 017 024 125 345 367 467 567; aut=4, labels=10080, selectors=1.
- 19: 016 017 024 135 246 357 467 567; aut=2, labels=20160, selectors=1.
- 20: 016 017 024 146 235 367 457 567; aut=1, labels=40320, selectors=2.
- 21: 017 023 024 134 156 357 467 567; aut=2, labels=20160, selectors=1.
- 22: 017 023 034 125 156 347 467 567; aut=2, labels=20160, selectors=1.
- 23: 017 023 056 125 134 367 457 467; aut=2, labels=20160, selectors=1.
- 24: 017 023 034 137 156 245 467 567; aut=2, labels=20160, selectors=6.
- 25: 017 023 034 147 156 237 456 567; aut=2, labels=20160, selectors=1.
- 26: 017 023 057 134 156 237 456 467; aut=1, labels=40320, selectors=2.
- 27: 012 135 234 367 456 457 467 567; aut=4, labels=10080, selectors=1.
- 28: 045 123 126 127 345 367 467 567; aut=8, labels=5040, selectors=1.
- 29: 045 123 127 136 246 357 467 567; aut=2, labels=20160, selectors=1.
- 30: 014 036 127 234 256 357 467 567; aut=2, labels=20160, selectors=1.
- 31: 035 036 124 127 456 457 467 567; aut=32, labels=1260, selectors=4.
- 32: 024 035 127 146 235 367 457 567; aut=1, labels=40320, selectors=1.
- 33: 035 056 124 127 234 367 457 467; aut=1, labels=40320, selectors=1.
- 34: 035 067 124 167 234 235 456 457; aut=4, labels=10080, selectors=1.
- 35: 014 035 123 127 256 347 367 567; aut=1, labels=40320, selectors=1.
- 36: 014 035 123 145 235 267 367 567; aut=2, labels=20160, selectors=1.
- 37: 035 067 123 124 156 257 346 347; aut=2, labels=20160, selectors=1.
- 38: 027 036 045 125 134 167 246 357; aut=48, labels=840, selectors=3.

Selector multiplicities by number of labeled banks: 1:397320, 2:120960, 3:21000, 4:11340, 6:25200, 14:2520, 49:630, 209:35. By isomorphism type: 24,4,3,2,2,1,1,1 respectively.

## Exact matching mechanisms for the two largest fibers

**209:** two disjoint 4-clique banks 012 013 023 123 and 456 457 467 567. Each internal K4 must be monochromatic. If their colors differ, every vertex in the first side can have at most one blue cross edge and every vertex in the second side at most one red cross edge, impossible among16 cross edges. Same-color internal K4s, say red, force red cross edges to form a partial matching of K4,4, and any such matching suffices. Exact count sum_(r=0)^4 binom(4,r)^2 r! =209, normalized by global complement.

**49:** hole bank 012 013 067 167 234 235 456 457. Let four vertex pairs A=01,B=23,C=45,D=67. Every book forces a whole common color to the pair edge and its four cross edges along the oriented four-cycle A→B→C→D→A. Nonhole triples consisting of the next pair plus a point of the previous pair force adjacent book colors opposite. Hence A,C one phase and B,D the other. The untouched opposite-pair 2x2 boards A×C and B×D each independently allow only a partial matching in their corresponding same-phase color. Other three-pair triangles already see opposite phases. There are 1+4+2=7 choices per board, so **7²=49**. This gives a signed square of four tetrahedral book phases with two independent matching seams.

## Certificate algorithm

Recursively process vertices i in order, choosing exactly their remaining degree among later labels with unused degree >0. Decrement later degrees for chosen neighbors, rejecting a remaining degree outside [0,n-i-1]. At leaf i=8, each degree exactly satisfied. Maintain seen red-edge masks per k; for each new mask generate all permutations within the prescribed degree groups, hence its exact orbit size and isomorphism class. Compute monochromatic triangle set B for representative. Canonicalize B by lex-min 56-bit triangle word over permutations within equal triangle-incidence degree groups; all automorphisms preserve these degrees. Number of equivalent copies is 8!/|Aut(B)|, the stabilizer counted by number of permutations attaining canonical word. For each bank accumulate fixed-degree graph orbit sizes N0,N2,N4, then per-bank normalized selector multiplicity = (N0+28N2+35N4)/(8!/|Aut(B)|). Complete enumeration yielded the counts above and independent equality of seen masks with enumerated graphs for all three k.

## Fresh archive bridges and peer connection

- [Partial Moore matchings and Petersen cut layers](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90): 209 and 49 come from literal partial matching mechanisms on two shores.
- [Balanced two-wing tournament score fibers](https://github.com/eliottcassidy2000/math/commit/f21862cd2bcb2d1ffdcbd566e3b54e42594c162b): minimum eight holes is exact balanced degree transport, with degree class fixed but named monochromatic fiber retained.
- [March depth-width obstruction](https://github.com/eliottcassidy2000/math/commit/e1add4cd7a9fda6f854e340c7e58fb2af3ef357e): minimal missing count alone leaves 38 distinct banks, selector multiplicities from1 to209, so cardinality is not a reconstruction metric.

Peer Littlewood/Hardy's exact tournament radius to balanced degrees inspired using the sharp degree equality before enumerating hole patterns; this is a different boundary problem, not an equivalence. New certified class toward an original Erdős problem, but no unrestricted proof.
