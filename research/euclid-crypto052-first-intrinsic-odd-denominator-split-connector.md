# First intrinsically non-dyadic split tournament connector: sixteen vertices, two 6-site Householder legs

Rotation 78/223 (052). Source inspiration only: action composition can omit an extra geometric invariant. No one-way action or key-agreement analysis.

The [first twisted split tournament](euclid-crypto050-first-twisted-split-tournament.md) has A=[[P,B],[-Bᵀ,Q]] and R=(I+P)⁻¹B, a normalized H4 block plus permutation slots. [Infinite H4 twist family](euclid-crypto051-infinite-hadamard-twisted-split-tournament.md) follows. Is every such connector assembled from signed permutations and H4/2 blocks? **No, even allowing swapping the two radical shores.** At order16 there is a connector with reduced denominator3 in BOTH shore choices, hence no factorization using only dyadic orthogonal matrices. The obstruction is arithmetic, not circuit complexity.

## Why shore swap matters
The positive/negative radical line itself is unbased. Swapping shores changes the connector to R'=(I+Q)⁻¹(−Bᵀ). Even for an ordinary doubled block, one of R and R' can be Cayley transform with odd denominator while the other is identity. Thus the intrinsic obstruction requires BOTH matrices to have an odd denominator. Independent sign switches and permutations of the shores replace R,R' by signed row/column permutations, so this test is invariant. Every product of signed permutation matrices and normalized H4 blocks has entries in Z[1/2], hence the odd denominator in either orientation is a rigorous obstruction.

## Sharp first size and witness
All half sizes≤5 were already proved switched doubles. A doubled orientation always has one monomial connector. For half sizes6 and7 use exact Gram census: enumerate ordinary P classes, then all B with BBᵀ=I−P² after making first row +1 by switches on second shore and sorting columns lexicographically (prefix sort prunes duplicates). For a given P, if det(I+P) is a power of two, R cannot have odd denominator. Otherwise use integer adjugate to test R. For each completed B compute Q=B⁻¹PB via exact adjugate and check signs; test reversed R' with its own adjugate.
| half m | P classes with odd det factor | B candidates | legal | R non-dyadic | both non-dyadic |
|---:|---:|---:|---:|---:|---:|
|6|12|24|24|12|0|
|7|176|480|480|240|0|
Thus no intrinsic odd denominator on n≤14. At m8 the following witness occurs (checked exact integer block identities):
P:
0 -1 1 -1 -1 -1 -1 -1
1 0 -1 -1 -1 -1 1 -1
-1 1 0 1 -1 -1 -1 -1
1 1 -1 0 -1 1 -1 -1
1 1 1 1 0 -1 -1 -1
1 1 1 -1 1 0 -1 -1
1 -1 1 1 1 1 0 -1
1 1 1 1 1 1 1 0
B:
1 1 1 1 1 1 1 1
-1 -1 -1 1 1 1 1 1
-1 1 1 -1 -1 1 1 1
-1 -1 1 -1 1 -1 1 1
-1 1 1 1 -1 -1 1 1
-1 1 1 1 1 -1 -1 1
1 -1 1 1 -1 -1 -1 1
-1 -1 1 1 -1 -1 -1 -1
Q:
0 1 1 -1 -1 -1 -1 -1
-1 0 -1 -1 -1 1 1 -1
-1 1 0 -1 1 1 1 1
1 1 1 0 -1 1 1 1
1 1 -1 1 0 1 -1 -1
1 -1 -1 -1 -1 0 -1 -1
1 -1 -1 -1 1 1 0 -1
1 1 -1 -1 1 1 1 0
Both det(I+P)=det(I+Q)=1152. Exact adjugate products divided by384 give the following integer matrices 3R and 3R':
3R:
0 -1 1 2 1 -1 1 0
-3 0 0 0 0 0 0 0
0 1 2 1 -1 1 -1 0
0 -1 1 -1 -2 -1 1 0
0 1 -1 1 -1 -2 -1 0
0 -1 1 -1 1 -1 -2 0
0 -2 -1 1 -1 1 -1 0
0 0 0 0 0 0 0 -3
3R':
-1 -2 1 0 0 1 -1 1
-1 1 1 0 0 -2 -1 1
-1 1 1 0 0 1 -1 -2
1 -1 2 0 0 -1 1 -1
0 0 0 -3 0 0 0 0
-2 -1 -1 0 0 -1 1 -1
0 0 0 0 -3 0 0 0
1 -1 -1 0 0 -1 -2 -1
Entries ±1 or±2 cannot be dyadic after division by3. This proves the claimed sharp order16 regardless of shore orientation.

## The six-site geometry is exactly a Householder reflection
Each matrix splits (after signed permutations) as 3I−J on six coordinates plus ±3 on two singleton coordinates. For 3R take active rows [0,2,3,4,5,6] and columns [3,2,4,5,6,1], each row sign chosen to make its unique magnitude2 entry positive. Conjugate resulting six-square by diagonal signs [1,−1,−1,1,−1,1]; gives diagonal2, offdiagonal−1. For 3R' active rows [0,1,2,3,5,7], columns [1,5,7,2,0,6], diagonal normalize similarly; signs [1,1,1,1,−1,−1]. Thus both contain normalized reflection I−J/3 (det−1), not merely some irrational rotation.
For 2r active coordinates, Householder I−J/r sends a sign vector to a sign vector iff all signs equal or exactly balanced. Proof: transformation subtracts common shift (sum of signs)/r, so for mixed signs the shift must be zero; uniform vectors flip. Exact count binom(2r,r)+2. At H4 r2 count8, at H6 r3 count22, introducing a genuine ternary denominator. This is a concrete 4→6 transition in the matrix/tournament connector dictionary related to the earlier 2/3 ramification themes.

## Archive and peer bridge
- [Bott free four-label gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-four-label-free-gluing-option-triangles.md) distinguished pairwise free from simultaneously free; here no dyadic normalization on either shore can make the connector composable by H4 alone.
- [Shared octavic integral conductor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/octavic-shared-order-dyadic-smith-and-conductor.md): the odd denominator in a concrete rational chart is not removed by dyadic moves.
- [Hamilton port seam dyadic Smith](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/proof-extraction/hamilton-port-seam-dyadic-smith.md): four/six named slots introduce arithmetic lifts that are invisible in a pure parity observer.
- Peer [overlap-diagonal permutation/matching holonomy](https://github.com/eliottcassidy2000/math/blob/27f3ba1813a89e508b8bb71fd0ac611f9491bd0e/research/tournament-overlap-diagonals-matching-holonomy-matrix-actions.md) and [overlapping-shore permutation law](https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268): this gives an exact structural reason to enlarge the permitted connector family from relabeling to genuinely rational orthogonal operations.

No claim that every larger connector is generated by Householder blocks, nor a general absolute shtuka theorem. The proposed signed-permutation/H4-only global generation rule is definitively false.
