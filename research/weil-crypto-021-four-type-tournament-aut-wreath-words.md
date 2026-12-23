# Exact ordinary automorphism groups of all four-type lex tournament words

Session 125/223, [pinned 000021 title](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000021-shannonkem-from-random-codes/README.md). Title only; independent tournament/group mathematics, no random-code decoding or cryptographic mechanism.

Our four-type recursive carpet has exactly 4^r distinct triangle/chirality coordinate words, and r+2 binary adjacency similarity types. Here determine the full ordinary *tournament automorphism group* itself, not yet its iterated Aut tower.

Let T[U] lex product with outer T any of the four types on four vertices and arbitrary nonempty inner tournament U. Put G=Aut(U). Then:
 - transitive T or strong four-vertex T: Aut(T[U]) ≅ G^4;
 - triangle with source/sink T: Aut(T[U]) ≅ (G^3 ⋊ C3) × G, where C3 cyclically permutes the three copies.
 
Proof: transitive outer is an ordered sum of four copies of U; every automorphism preserves the linearly ordered strongly connected components, so the group is the product of component groups, equivalently G^4. A directed triangle with nonempty possibly unequal blocks has exactly its three blocks as maximal proper modules. A module meeting two blocks would have to contain the third entirely because any outside vertex there sees opposite directions to the two; once it meets all three, any outside vertex sees opposite directions to two of them, impossible. Thus every proper module lies in a block, and automorphisms permute the three blocks according to the cyclic outer automorphism, provided their sizes/types match. For chiral outer the graph is an ordered sum of U and C3[U,U,U], the latter strongly connected. Its automorphism group is the stated wreath and extra factor. The strong order-four type itself is C3[transitive pair,singleton,singleton]; hence T[U] is a triangle inflation with blocks U+U,U,U. The size2|U| block is unique, so no nonidentity cyclic permutation is allowed; inner groups are G²,G,G. This gives G^4. The proof avoids relying on unverified natural lex block names in decomposable factors.

## Closed group-word invariants
Build a word of r factors from the inside out, denoting a chiral factor by a binary marker c_j in outer-to-inner order j=0..r-1. Each step above is an actual group construction, independent of sign of the chiral factor. Therefore

 log_3 |Aut(T_word)| = sum_(j=0)^(r-1) 4^j c_j.
 
There are exactly 2^r isomorphism types of these groups at fixed r: equal marker words produce the same abstract recursive group, and different marker words have different orders by unique base-four expansion. Each occurs for exactly 2^r of the 4^r tournament words. Unlike the binary adjacency similarity register, group order alone remembers EVERY chiral-position bit (but not the two choices within a marker).

Let h=sum c_j. Exponent is exactly 3^h and derived length exactly h, with trivial group derived length 0. In a wreath G^3⋊C3 any element's cube belongs to G³, and an element (g,1,1)σ has order 3 ord(g), so the exponent triples. The commutator subgroup lies in G³ and its projection onto the first coordinate is onto G (commutators with σ include (g,g^-1,1)); hence it has precisely the derived length of G, and adjoining the cyclic permuter raises it by one. The extra G factor changes neither conclusion. Direct powers preserve exponent and derived length.

Minimum generator rank a of the finite 3-group satisfies a→4a on nonchiral and a→2a+1 on chiral: the wreath abelianization is G_ab×C3 (the three coordinate classes identified, their product in G_ab) and extra direct factor supplies another G_ab. Taking Frattini quotient dimensions gives the rank formula.

For nontrivial G the center of the wreath is diagonal Z(G) in the base (a nontrivial cyclic permuter cannot commute with every base element). The extra direct factor contributes another Z(G). Hence center rank multiplies by 4 on a nonchiral step and by 2 on a chiral step after the first; the first chiral step starts the cyclic center C3. The center stays elementary abelian throughout. If k is the number of factors inside the innermost chiral factor and h>=1, the exact rank is
 rank Z(Aut)=2^(h-1) 4^(r-h-k).
 
This creates a precise bridge to the binary adjacency splitting theorem: its first absorbing chiral depth is k, hence size of center and group exponent together recover that same depth when r known. The group word keeps still more positions than the matrix. These are group-structure identities for Aut(T), not claims about repeated ordinary Aut(Aut(T)).

Direct independent backtracking automorphism count on all 16 physical size-16 lex products (degree filtering and edge compatibility) gave four groups each of orders 1,3,81,243, exactly as the two binary marker digits predict. Base four types are directly verified by the structural representations.

## Archive roots
- [Hadamard named triangle-base theorem](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-tournament-sharp-named-base-triangle-factor-20261223.md): local 3-cycle modules determine genuine automorphism structure; here arbitrary four-factor words give exact ordinary tournament Aut groups.
- [complete binary lex adjacency similarity](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-020-tournament-lex-complete-binary-jordan.md): first-inner-obstruction depth and repeated block size now readable through group center/exponent, but order retains entire marker word.
- [ordinary ternary wreath fifth rung](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-ternary-wreath-fifth-rung-closed-form.md): these explicit 3-groups provide new possible starting seeds beyond the pure ternary iterated wreath. Calculating their actual ordinary Aut tower is a separate task.
- Peer [Paley torus polynomial nullity](https://github.com/eliottcassidy2000/math/commit/2c5ae58cfcd2bd3255e49a7b512ffd5fca88e72e) uses a different invariant where binary rank defect can hide cyclic structure; our exact group word/adjacency distinction explains why recovery from spectrum must keep the group register.

No cryptographic claim, A000568 closed formula, or solution to finite ordinary Aut tower halting.
