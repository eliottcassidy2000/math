# The missing seven-state binary impulse lift closes by factoring one zero read

Completes [Hardy's seven-state residue-133 lifting question](https://github.com/eliottcassidy2000/math/blob/7af83b27579bd1e3317afbd8856b5b06e91a79ad/research/hardy-binary-tournament-impulse-census-and-hensel-lifting.md).

**Theorem.** Every monic P over Z_2 with degree 7, zero first two nonleading coefficients, and residual polynomial X^7+X^2+1 (mask 133) admits a full odd-weight signed tournament with endpoint impulse z^6/(z^7 P(1/z)). Along with the previous 27 residue charts this closes ALL 28 realized binary polynomial classes at n=7 to arbitrary precision. The four missing classes remain excluded mod 2, independently of weights. No global integer lift claim.

Use vertices 0..6, marked source 0 and sink 6. Choose binary row masks
    [48,113,115,7,8,24,57].
Bits specify the out-neighbors. It has the required binary impulse and characteristic mask133. There are no walks from 0 to 6 of lengths 1,2,3. At length 4 the only four walks are
    0→4→3→1→6, 0→4→3→2→6,
    0→5→3→1→6, 0→5→3→2→6.
Thus with arbitrary weights the fourth read is exactly L*R where
    L=w04*w43+w05*w53,
    R=w31*w16+w32*w26.
All odd weights make both L,R even, so the Jacobian of the product is zero mod 2. This explains the earlier rank deficiency. Replace the fourth zero equation with L=0 (or R=0), which is strictly stronger but still satisfied mod 2 and implies the required fourth read exactly.

Use the same seven remaining reads as Hardy: times 5,6,9,10,11,12,13 must match the desired target impulse (the top two nonleading coefficients force times 7,8 to be zero once the delay is established). The edges in lex order are
    (0,4),(0,5),(1,0),(1,4),(1,5),(1,6),(2,0),(2,1),(2,4),(2,5),(2,6),
    (3,0),(3,1),(3,2),(4,3),(5,3),(5,4),(6,0),(6,3),(6,4),(6,5).
Encode their derivative row by a 21-bit mask. Differentiating L and the remaining seven time reads at all weights 1 yields masks
    [49155,62499,90274,63291,355977,1573973,1048614,131072].
Gaussian elimination over F2 gives rank 8. Replacing L by R, whose mask is 13344, also gives rank 8. Thus either factor identifies a smooth local chart covering every target coefficient lift. The product equation was singular only because two smooth zero branches met at their common residual point.

At each precision 2^h, add 2^h times a binary solution of this full-row-rank Jacobian to kill the next digit. The derivative mod2 is unchanged and every arc remains odd. The initial read delay gives a unit Hankel determinant, hence target reads determine precisely P by the recurrence. The complete Z_2 lift exists, with L identically zero on the first chosen chart. All 32 distinct next-digit coefficient words with arbitrary further perturbations were lifted and checked to mod4096 with exact arithmetic.

Independent binary enumeration on fixed marks found 120 supports at mask133, all having Jacobian rank7 on 8 reads. This proof uses just one explicit triangle-free short-path product and not the full enumeration.

## Three archive connections

* [October 2026 S147 forced/optional unicyclic edges](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/05-knowledge/results/session147_square_sum_20261103/unicyclic/THEOREM.md): stripping a forced region lets one vary only the actual optional carrier. Here forced short walks vanish structurally; the first nontrivial read has four paths with a common middle vertex.
* [March S116n signed tiling polynomial](https://github.com/eliottcassidy2000/math/commit/7d0a1633a38f18ff8c3e1933cf94fc9ac472fcad): the determinant/read polynomial preserves actual intersecting path terms. Here factoring them rather than perturbing the pooled fourth read removes a spurious singular Jacobian. (Related route used earlier for nilpotent mod4 identity; the mechanism here is product splitting.)
* [S169 paired interval proof via affine zero price](https://github.com/eliottcassidy2000/math/commit/05e94132f1fafe972f074de901784b2f1e9d85fe): a literal zero-position guard, here imposed on one named physical subpath before the global impulse is lifted. The underlying clean-ruler construction is not identified with the tournament.

This is a local all-coefficient lifting theorem on a fixed support, not an exact global signed integer lift or general Skolem theorem.
