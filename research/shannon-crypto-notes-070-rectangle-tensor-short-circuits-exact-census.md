# Rectangular parity tensor: exact 3-,4-,5-circuit census

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000070-pke-from-worst-case-sparse-lpn/README.md. Transfer only the abstract combinatorics of four-cell parity rows. No cryptographic mechanism, decoding or attack is investigated.

The rectangle bank on an m×n binary grid consists of tensors (e_i+e_j)⊗(e_k+e_l), i<j,k<l. Each is a physical four-cell indicator. For unordered distinct rectangle subsets, call one a circuit if its XOR is zero and no proper subset has zero XOR. Define a_r=binom(m,r), b_r=binom(n,r). Then exact counts are:
    C_3=a_2 b_3+a_3 b_2,
    C_4=3(a_2 b_4+a_4 b_2)+9 a_3 b_3,
    C_5=12(a_2 b_5+a_5 b_2)+72(a_3 b_4+a_4 b_3)+9 a_3 b_3.
All dependencies on 3,4,5 distinct rectangles are automatically circuits since weight1 and2 dependencies do not exist and a proper dependency would leave another nonempty dependency.

Proof. Write a zero sum of t tensors as UV^t=0, columns of U,V the two named factors. Then rank U+rank V<=t, since image V^t⊂kernel U. If one rank1 all factors on that shore identical, and other shore edges must form a simple cycle of length t (an Eulerian graph with t<=5 distinct edges and no smaller disjoint Eulerian remainder). Number of t-cycles on selected t labels is (t−1)!/2. These produce pure terms for all three t.

For t=4 both ranks>=2 forces ranks2,2. Nonzero weight-two factors in a rank-two binary space are at most three. If only two linearly independent first-shore factors occur, zero sum splits into separate dependencies, impossible in a circuit. Thus all three occur and form a triangle, named a,b,a+b. Group multiplicities 2,1,1; the two singleton groups have same second factor w, and the duplicate group uses two distinct factors u,v with u+v=w. Those are exactly a named triangle in the other shore. Choose the doubled first factor (3 options), and the singleton second factor (3); gives9 per pair of triangles. This is two triangles sharing a rectangle, with that shared rectangle canceled.

For t=5 and rank two on at least one shore (automatic unless rank1), again all three factors of a first-shore triangle must occur. Multiplicity splits are (3,1,1) and (2,2,1).
- (3,1,1): singleton groups have same second factor w; the three distinct second factors in the triple group sum to w. Four distinct weight-two edges summing to zero form a four-cycle. Choose first-shore triple group (3), second-shore four-cycle (3 per four vertices) and closing edge w (4). Gives36 a_3 b_4, ranks (2,3).
- (2,2,1): singleton second factor w equals sum of each of the two pairs. Each pair is the other two edges of a triangle containing w. If triangles coincide, ranks (2,2), choose singleton first factor and w, giving9 a_3 b_3. If triangles differ, ranks (2,3); choose singleton first factor (3), w (b_2), ordered two distinct other vertices ((n−2)(n−3)); gives36 a_3 b_4. Thus total rank(2,3) count72 a_3 b_4; swapping shores yields72 a_4 b_3. Rank(2,2) counted once. This exhausts because rank sum<=5.

Exhaustive subsets verified at 3×3 (6,9,9), 3×4 (18,45,108), and 4×4 (48,180,720). Formula gives 5×5 (200,1200,8340) and 8×8 (3136,39984,630336). In particular the 4×4 five-circuit count is 720=6!, a derived numeric echo rather than a symmetric group identification. The mixed rank(2,2) five-circuits are exactly complements of the four-circuits in the 3×3 triangle-factor bank. This is a literal triangle→pentagon local relation by shared-parity gluing.

## Archive roots
- [catalan-mod5-four-circuit-unique-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-mod5-four-circuit-unique-obstruction.md): four-port deletion circuit classification motivates enumerating all physical short relations rather than just dimensions.
- [checkerboard-crt-additive-prime-rectangle.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/checkerboard-crt-additive-prime-rectangle.md): the arithmetic checkerboard is a joint rectangle; here the tensor rectangle relation has a fully classified local circuit system.
- [chowla-two-cube-banks-one-error-rectangle.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chowla-two-cube-banks-one-error-rectangle.md): a returned rectangle corrects a cube-bank error; these counts identify precisely which short rectangle parity relations remain available.

Peer connection: triangle versus pentagon checks and the tournament binary matrix tiling dictionary now have an exact relation census for the two-edge tensor bank. This is not a proof about Hamiltonian-path values or primes.
