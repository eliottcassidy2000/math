# 000047 — Local rank-defect tournament tilings: exact stars and eight Pasch/Fano orientations

Source encounter: [pinned 000047](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000047-key-agreement-from-any-code), README opening scope only. Independent induced-tournament combinatorics, no cryptographic code-equivalence analysis.

Continue [000046](https://github.com/eliottcassidy2000/math/commit/3947bf6e72ac22135d59db57db872c2337755563), where Golay image triples classify as star, Pasch, or Fano. The internal orientations themselves have an exact small-matrix dictionary.

## Star encoding
A star has named center v and t disjoint named leaf pairs. For each pair orient names intrinsically as a_i,b_i where v→a_i→b_i→v (the triple must be cyclic because its indicator is in the projection image). The condition A u_i = u_i for each triple indicator u_i forces every outside vertex to have even outgoing parity into the triple. Thus for pair i against pair j the 2×2 block with rows a_i,b_i and columns a_j,b_j must be
[[x,x],[x,1−x]]   with x∈F2.
Indeed row parities are respectively 0,1 because a_i loses to v while b_i beats v; using the reverse block complement gives column parities 0,1. These four equations leave exactly one binary bit. The reverse block is its entrywise complement transpose. No other equations remain, since each triple's internal cyclic row is odd.

Consequently all local orientations satisfying the named star defects correspond exactly to t bits selecting the leaf-name orientations, and an arbitrary tournament on t petal indices giving the off-diagonal bits. There are 2^binom(t+1,2) orientations, or a_t ordinary classes **with center and petal partition marked**, since marking the center makes each a_i,b_i intrinsic and any isomorphism permutes petals. In the usual named triangular tiling coordinate (all bits in an upper-triangle array), this is exactly the metagraph tiling count of size t+2: t=1,2,3 gives 2,8,64. The bijection is literal bit pairing (one marker vertex versus t petal indices), not a claim that the unmarked isomorphism classes of the two orders coincide.

## Pasch and Fano local orientation law
Let E denote the coordinate space of the six or seven defect sites. The Pasch span U has dimension3, Fano span dimension4. Their local tournament matrices obey A_E u=u for all u∈U. Differences are exactly alternating forms on E/U: they must be alternating and vanish on U, and any such addition preserves every named equation. Existence follows from the Golay complement extension, since these q'-singular spans are supported on at most seven sites, below distance8. Thus in both cases the local affine space has dimension binom(3,2)=3: precisely **eight** named orientations.

Pasch automorphism group on its incidence pattern is S4 of order24, Fano is GL(3,2) of order168. A stabilizer of a tournament has odd order (no involution may swap a pair). Hence each orbit in either 8-element set has size divisible by8; both actions are transitive. Fano's unique ordinary tournament is Paley7: its seven in-neighborhoods are exactly a Fano plane and have the required parity (check residues 1,2,4); every line is cyclic and every vertex outside has even out-degree into it. Removing the point corresponding to the common seventh site gives the unique Pasch orientation type, Paley7 minus a vertex. Fix a named completion of Pasch to Fano by adjoining its seventh vertex and the three opposite-edge matching triples. Restriction from eight Fano orientations to eight Pasch orientations is equivariant under the point stabilizer S4, transitive on both, hence BIJECTIVE. Each named Pasch has exactly one local Paley7 completion for that named Fano incidence.

Exact direct orientation equation solves:
```
{"P":[18314,2873,6550,21797,10314,25849,30294,15077],"F":[924458,1191513,1630998,317029,91306,1921497,1547414,764389],"restrict":[18314,2873,6550,21797,10314,25849,30294,15077]}
```
All eight restriction masks match pairwise; these are ordinary labeled upper-triangle bit masks in lexicographic vertex pair order.

## Arbitrary marked-support restrictions in a fixed Type II kernel
For any admissible singular image subspace U≤E disjoint from C, condition A u=u in the full fiber. Its differences are alternating bilinear forms on V/(C+U). The image of E in this quotient has dimension s−j−c, where s=dim E, j=dim U, c=dim(C∩E) (U⊂E). Restriction of alternating forms to this subspace is surjective (extend a basis). Thus the number of distinct local orientations in the conditioned full fiber is exactly 2^binom(s−j−c,2), with each local one having 2^[binom(r−j,2)−binom(s−j−c,2)] full lifts. This proves every local Pasch/Fano orientation is equally available in the actual Golay fiber, and the star tiling dictionary is fully available for t≤3. For a maximum eleven-petal star disjoint from Golay, j=11=r−1, the complete extension is unique (also c=11 on its 23 coordinates). More generally code restrictions remove exactly the named quotient directions.

### Archive and peer connections
* [March metagraph tiling 2,8,64 and 1,1,1,5](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e): the exact bit count returns as the local star sector at 3,5,7 physical vertices.
* [March two triangular tilings encode binary relations](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c): the 2×2 block now has precisely one independent bit and its reverse is constrained, so this is a compressed structural subfamily, not an arbitrary matrix.
* [July 2n+1 observer / odd-degree tournament table](https://github.com/eliottcassidy2000/math/commit/91559b507073f1250657e9351925a39da23f47f2): 2t+1 physical vertices carry a triangular t+1-address comparison register.
The peer minimal triple support root ambiguity (linear block graph) is repaired here by the exact orientation bit and the unique Pasch→Fano lift. The marked/unmarked distinction is deliberate. No general A000568 or open Erdős proof.
