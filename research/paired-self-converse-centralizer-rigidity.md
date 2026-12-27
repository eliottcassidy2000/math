# Sharp centralizer rigidity for self-converse tournaments

Fix an anti-involution J with m pairs and e in {0,1} fixed vertices. Sample uniformly from labeled tournaments for which J reverses all arcs. Let S=|Aut(T)∩C(J)| and set
```
λ = 4 binom(m,3) 2^(−4m+6−2e).
```
Then P(S>1)=(1+o(1))λ, E S=1+(2+o(1))λ, and conditional on S>1 the stabilizer is C₃ with probability 1−o(1). The exceptional probability and every fixed moment contributed by automorphisms moving at least five pairs are O(m^C 2^(−5m)) for a constant depending on the moment. The pushforward of the labeled law and uniform paired classes are at total variation distance (2+o(1))λ.

## The leading symmetry and its deficit

A tournament automorphism has odd order: a nonidentity involution swaps two vertices, contradicting their arc. Any automorphism commuting with J permutes the pairs, and this action is faithful since a flip within a fixed pair cannot preserve its arc. If the pair permutation moves three pairs it is a 3-cycle. Each unordered triple has four order-three lifts of a specified cycle (an even number of flips over its three pairs); using the inverse generator gives the same subgroup and is not counted twice.

The orientation coordinates are one bit per mirror pair, two per unordered pair of mirror pairs, and, when e=1, one per mirror pair meeting the fixed vertex. A specified lift acts by signed permutations on these coordinates. It has order three, so every three-coordinate orbit loses exactly two fair bits and a fixed coordinate loses none. For a specified outside pair, there are six coordinates meeting the three moving pairs, in two three-cycles, losing four bits. Inside the moving region the three single-pair bits and six cross bits lose six bits. At the optional fixed vertex the three contact bits lose two more. Thus the exact probability for one lift subgroup is 2^(−4m+6−2e).

## Larger supports and collisions

A pair permutation of odd order that moves q≠3 pairs moves q≥5. Every unordered pair-block touching this support lies in an orbit of length at least three: a fixed touching block would require a 2-cycle. There are q(2m−q−1)/2 such blocks. The loss is at least one bit per block, since a cycle of l blocks runs over 2l variables and leaves at most two free. The number of candidate lifts on q moved pairs is at most (2m)^q. For fixed j, in the j-th moment of the count of such automorphisms, sort tuples by their maximal support q, use at most (2m)^(jq+O(j)) tuples, and bound their intersection by the largest-support event. Summing over q≥5 gives O_j(m^C 2^(−5m)): fixed 5≤q<12 follows termwise, and for q≥12 use q(2m−q−1)/2≥q(m−1)/2 and a geometric sum.

Two distinct 3-cycle subgroups cannot share the same support by faithfulness. Disjoint supports give a product of support six. Supports meeting in one pair give a 5-cycle product. With two shared pairs one can choose generators whose product is a double transposition, impossible for an automorphism. Thus if two 3-cycle subgroups occur a larger-support automorphism occurs. The number of candidate subgroups is polynomial, so the first-moment sum λ has exponentially smaller collision error. It also follows that E S and the fixed-moment estimates have the asserted sharp first correction off S=1.

An exhaustive orientation check yields 32, 64, and 1024 nontrivial stabilizers out of 512, 4096, and 65,536 boards at (m,e)=(3,0),(3,1),(4,0), with no overlap. This is exact there because no pair permutation of odd order has support at least five.

## Class meaning

The pushforward of the fixed-J labeled law assigns mass proportional to 1/S to each paired class, whereas the uniform class law has density S/E S relative to this pushforward. For large m, E S<2, so the negative part of the density difference lies exactly on S=1. Its mass is P(S=1)(1−1/E S)=(2+o(1))λ.

There is exactly one paired class for each ordinary self-converse class. Indeed the group of automorphisms and anti-automorphisms has the odd-order automorphisms as index-two subgroup; all its involutions are conjugate Sylow 2 subgroups, and a conjugating anti-automorphism can be multiplied on the right by the first involution to make it an automorphism. This is a statement about paired isomorphism classes, not equality of H_J and H.

For reflected-path tilings the likelihood relative to the labeled pushforward is H_J/m!, whereas on uniform classes it also includes the inverse of S/E S. The fixed-order moment bounds in the reflected-path analysis together with the exponentially small fixed moments above remove this extra factor from any inverse-power asymptotic. This says nothing about the higher-shell estimate for weighting by all Hamilton paths.
