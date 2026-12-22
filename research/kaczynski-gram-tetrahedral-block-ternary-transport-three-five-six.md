# Tetrahedral Gram blocks turn the antipodal rung into signed ternary transport

2026-12-22. Following Euler's [odd-rung parity exclusion](https://github.com/eliottcassidy2000/math/commit/2d2a4a4513771aa62cc789066c96c0eed90d1646) and the [all-antipodal completion ledger](https://github.com/eliottcassidy2000/math/commit/e1d9fc0ffe782ec53d2bd1449395af86f19ded5f), consider the column-component size q=4. Here r=2t and s=3t, so the fully paired board is 12t×8t.

Remove one of each antipodal row pair to form B0 of size 6t×8t. The column deficit graph is precisely 2t intrinsic tetrahedral components (K4 with multiplicity t), and every row is balanced on each four-column block. The six signed balanced four-vectors are ±u_0,±u_1,±u_2 for
```
u0=(1,1,-1,-1), u1=(1,-1,1,-1), u2=(1,-1,-1,1).
```
They are orthogonal, norm²=4. Thus B0 is exactly a signed ternary word bank: each of 2t block positions chooses one of three axes and a sign. Replace each chosen signed vector by the corresponding signed coordinate basis element in a triple of coordinates. The resulting square W of size 6t has exactly one nonzero ±1 per triple in every row, and
```
WW^t=2t I.
```
Conversely any such ternary weighing matrix lifts to B0 with orthogonal rows of length 8t, then adding negatives gives the required balanced pair-capped rectangle. The columns automatically have the required Gram: the rows span the block-zero subspace, whose projector is block-diagonal I_4−J_4/4. So B0^t B0=8t times that projector, and the full paired bank doubles it. This is not a soft analogy: it is a bijective translation in named block charts.

## Transport matrices construct entire support families

Assume a t×t Hadamard matrix H exists. Split the 2t block positions into two t-position shores. Let N=(n_ab) be any nonnegative integer 3×3 matrix with every row sum and column sum t. For each first-shore axis a use the t signed rows of H, partitioned into sets of sizes n_ab indexed by b. For each second-shore axis b use the t signed rows of H partitioned into sets of sizes n_ab indexed by a. Match the two sets in every cell (a,b). For a matched pair p,q make the two signed ternary rows with axis a and signs p on the first half, axis b and signs q or −q on the second half.

Rows from different matches are orthogonal: if a common axis occurs in a half, its two different H rows are orthogonal, and distinct axes are automatically orthogonal. The two rows from a single match have inner product t−t=0. There are 2·sum n_ab=6t rows of norm²2t in W, so the whole family is exact. A support word (a repeated t, b repeated t) occurs 2n_ab times among the representatives, and there are exactly #nonzero(N) distinct support words.

The support word count is unchanged by the allowed Gram-block relabelings, axis permutations, and signs. Thus these families include genuinely different tilings with the same signed Gram data; they are not all a product of one Hadamard matrix with three disjoint axis sheets.

## An explicit 3→5 split, and the cyclic alternative

At t=1 the transport matrix must be a permutation matrix, with three support words. It is the earlier 12×8 degree-two to tetrahedral degree-three board. At t=2 use the sum of two permutation matrices. Relative to the first:
- identity + identity: 3 supports.
- identity + transposition: 5 supports, literally one unchanged axis with two copies, while each of the other two old axes now has two distinct possible continuations.
- identity + 3-cycle: 6 supports, every axis splits.

The three explicit tables are N=2I, N=[[1,1,0],[1,1,0],[0,0,2]], N=[[1,1,0],[0,1,1],[1,0,1]]. Each gives a 24×16 balanced board with identical Gram block types. The 5-support case is the user's abstract 3→5 pattern in a literal support transport operation, with the cyclic alternative separated rather than silently equated. At t=4 one can use all nine support words, e.g. N=J+I. This is the same 3×3 transport dictionary at a larger rung.

## Three archive mechanisms
- [Hadamard core plaquette shells and multitoggle trade distance](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3407-hadamard-core-multitoggle-response-plaquette-shells-and-trade-distance.md): switching actual marked coordinates can change the support geometry while maintaining some determinant/Gram data. Our transport gives fixed Gram with variable support words.
- [Three-axis balanced GRH probes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/grh_three_axis_balanced_fixed_conductor_21_or_23_20261210.md): distinguish independent three-axis sign marginals from the full joint register. Here the 3×3 table is exactly the joint axis register, not merely balanced marginals.
- [Pollock's three-factor zero-axis tournament classification](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-pollock-three-factor-zero-axis-tournament-classification.md): directed cyclic exceptions are visible when zero axes are kept. Here the 3-cycle transport and transposition transport are likewise distinct actual support patterns.

No claim about the full Pollock, Fermat, Hadamard-order, or Erdős 151 conjectures. This is a constructive dictionary and a realizable 3→5 special case.
