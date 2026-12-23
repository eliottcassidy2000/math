# Cycle session 22/223 — 000178: exact local-anchor recursion on regular tournament towers

Start 157, current 178, next 179. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000178-graph-isomorphism-n-log-n) replaces large batches of guessed labels with deductions on summaries. The following is a concrete tournament-specific deduction budget. It is neither a new graph-isomorphism complexity bound nor a canonical labeling algorithm.

For a tournament T and named anchor set S, give a nonanchor vertex its binary vector of orientations toward S, and distinguish each anchor with its own identity symbol. Call S resolving if these codes are injective on nonanchors. Write β(T) for the least |S| and R(T) for the number of minimum anchor sets. A guessed anchor correspondence therefore determines at most one complete bijection when S resolves, but β is not the same as the base size of Aut(T).

## Lexicographic theorem
Let Q be a tournament with no 2-vertex module. Replace each vertex i by a nontrivial tournament H_i, and orient between distinct fibers uniformly by Q. For the resulting tournament T,

β(T)=Σ_i β(H_i),    R(T)=∏_i R(H_i).

Proof. Outside anchors cannot distinguish two nonanchors inside one fiber, so every anchor bank must resolve that fiber internally, and each fiber needs at least one anchor because |H_i|≥2. Conversely choose a minimum resolving set in every fiber. Two nonanchors in the same fiber are distinguished there. For vertices in different fibers i,j, the hypothesis ensures some third fiber k has different orientations from i and j toward k; an anchor in k then distinguishes them. This proves both the minimum and the product census.

Every regular tournament Q satisfies the hypothesis: if i,j form a two-vertex module they have identical external outdegrees, while their mutual arc changes one of the total outdegrees by one. Consequently for any regular P of order p and its r-fold lexicographic tower,

β(P^r)=p^(r−1)β(P),   R(P^r)=R(P)^(p^(r−1)).

For C3 this is β=3^(r−1), giving exactly one named anchor per bottom triangle and 3^(3^(r−1)) minimum banks. The higher-level guess is not free if there are unresolved bottom labels. In contrast, a transitive tournament on n vertices has β=floor(n/2): each gap between successive anchors, including end gaps, can accommodate at most one nonanchor. Its ordinary automorphism base is zero, so the distinction is substantial.

A general cross-fiber formula explains the missing hypothesis: if every fiber has a nonempty internally resolving bank and i→j is a two-vertex module of Q, a cross collision exists exactly when some nonanchor of i loses to every internal anchor of i AND some nonanchor of j beats every internal anchor of j. Thus one needs just two extreme-code flags for each fiber, in addition to its internal resolving property. All other cross pairs are automatically separated by an anchor in a third fiber. For a transitive quotient only consecutive pairs need this two-flag test.

## Paley census
For Paley tournaments on prime p≡3 mod 4, exhaustive search over named anchor subsets, with the elementary lower bound 2^s+s≥p, gives:

p : β, R, QR-affine orbit counts (orbit sizes).
3 : 1, 3, 1 (3).
7 : 3, 35, 2 (7) and 1 (21).
11 : 3, 55, 1 (55).
19 : 5, 4104, 24 (171).
23 : 5, 3542, 14 (253).
31 : 5, 1395, 3 (465).

All 19-vertex four-anchor banks fail; this is a genuine gap from the information lower bound 4. At 31 the minimum banks lie in just three affine orbits represented by {0,1,2,6,27}, {0,1,2,12,18}, {0,1,2,15,21}. All three induce the same five-vertex tournament class (minimum upper-triangle binary code 81 under all 120 relabelings, outdegrees 1,2,2,2,3, four directed triangles). This class restriction is necessary at p31 but not asserted sufficient for every embedding. The certificates above count QR-affine orbits, not a claim about other automorphism groups.

### Exact local explanation for p=11
A 3-anchor bank on Paley11 must give all 8 binary codes once on the 8 nonanchors. In a doubly regular tournament of order 11, each oriented pair has 2 common outneighbors, 2 common inneighbors, and its other two orientation patterns among the 9 remaining vertices occur 2 and 3 times. The excess pattern of size 3 is the directed-triangle completion pattern. Removing the third anchor must leave exactly 2 occurrences of every two-bit pattern, hence the anchors must form a directed triangle. Conversely {0,1,2} is cyclic, and the codes toward these anchors, in order for vertices 3,…,10, are 010,001,000,100,110,111,011,101. This bank resolves. The QR-affine group has order55, and the setwise stabilizer of a 3-set embeds into S3 (fixing all 3 implies identity). Since gcd(55,6)=1 its orbit has size55, equal to the number of cyclic triples (11*10*12/24). Thus exactly the cyclic triples are resolving banks.

## Three archived routes
- [March S339 fractal isomorphism modular/deletion fingerprints](https://github.com/eliottcassidy2000/math/commit/c920871013f9077bd119dd35fd9a012c5d62739a): instead of assuming A² fingerprints are universally complete, the anchor recursion is an exact guarantee for actual lexicographic fibers.
- [October THM-4725 Paley equivariant type bijection](https://github.com/eliottcassidy2000/math/commit/237f2800ee3adc899d3058236230d528a864c0ca): 7 and 11 show exceptional uniqueness in the old type transport, but the named resolving-set stabilizer is a distinct register. At 11 there is exactly one affine orbit of minimum banks and the triangle proof explains it.
- [October HYP-9365/67 doubly regular 19/23 code bank](https://github.com/eliottcassidy2000/math/commit/04155cd3d60f34b2289fd897f9f1eaab887c7336): the larger examples already distinguish non-Paley spectral lookalikes; the current named-bank table treats just Paley controls. A direct next task is to compare β and R for every non-Paley code in that historical bank.

Kaczynski's latest Young-level contraction spends the shared positive trace budget once. Here the shared intermodule comparisons likewise cost no additional anchors, but the within-module budgets cannot be reused across distinct fibers. This gives a precise limitation for any proposed recursive A000568 symmetry decoder: the order of the automorphism group alone cannot determine this adjacency-signature reading cost. No claim of resolving the recursive enumeration or a new open Erdős conjecture.
