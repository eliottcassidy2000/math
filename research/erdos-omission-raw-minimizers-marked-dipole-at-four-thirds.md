# The tied raw minimizers form an exact directed dipole at 4/3

[Hadamard's two-word theorem](https://github.com/eliottcassidy2000/math/blob/7a6a7aabfa46d9e2e712bb3453ec042737a76461/research/hadamard-erdos-two-eventually-exact-raw-seam-minimizers.md), independently obtained by [Shannon](https://github.com/eliottcassidy2000/math/blob/21a39e9b7f918a6964f3e1184a885d0e6748c0db/research/shannon-erdos-dyadic-raw-gap-eventual-exact-two-words.md), proves an exact magnitude tie between B^(L−2)AB and B^(L−5)ABBAB in chart (1,0) at all sufficiently large lengths L. Their locations, directions and full mass profiles are not tied. Both signed imbalances point inward toward 4/3, and cancel as full shape measures only after forgetting the two centers.

## Exact locations and directions

Set m=L+2 and ε=(-1)^(L+1). The two words give respectively the dyadic points
```
z_1 = 4/3 + ε·7/(3·2^m),
z_2 = 4/3 − ε·71/(3·2^m).
```
To verify, prepend first bit zero and append the final split bit one; the common prefix alternates, so in units 1/(3·2^m) the remaining offset depends only on parity. At L=5 the two fractional addresses are 0101101 and 0010011, giving offsets 7 and −71. At L=6 they are 01010011 and 01101101, giving −7 and 71. Adding two initial switches preserves the offsets, by the base-four recursion of 0.010101…=1/3. This proves the formulas for L≥5. In particular the two centers are always separated by 26·2^(−m), even though their relative positions swap on successive depths.

With the compact repeat/switch row, the signed right-minus-left test is twice the oriented form g=2u−3v+2w, with positive sign if the last common-prefix bit is 0 and negative if it is 1. The common input row to the five-letter tails is x=(0,4,0)B^(L−5)=(u,v,w). Both tails produce exactly g=−256u−64v. Their final bits have opposite parity (the words contain L−1 and L−2 switches), so the seam to the left of 4/3 favors the right and the seam to the right favors the left. Restrict this statement to lengths at which the numerator is nonzero; it holds in particular eventually.

By [the all-seam signed law](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md), at any common additional zoom k≥2 the difference of the reflected right and left distance laws is exactly a multiple of G. Denote the shared positive absolute amplitude by a_(L,k). The pooled signed law with the centers retained is therefore
```
a_(L,k) (δ_(min z_i) − δ_(max z_i)) ⊗ G .
```
It vanishes for every distance test when the center is discarded, but its spatial first moment against any distance test ψ is −26·2^(−m) a_(L,k) ∫ψ dG. After centering at 4/3 and measuring position in units 2^(−m), the two dipoles have alternate locations but the *same* moment −26 times the amplitude.

## The leading unsigned weights nevertheless differ

For final compressed state (U,V,W) in either bit orientation the common leading coefficient on each side is 16U+4V. Multiplying the two suffixes gives respectively
```
b_1 = 2816u+2048v+1792w,
b_2 = 8192u+2944v.
```
For example the two suffix products in state order (u,v,w) are
```
[96 320 256; 96 128 64; 96 64 0],
[384 512 256; 144 160 64; 0 0 0].
```
By Perron convergence, (u:v:w) tends to (1/λ:1:4/λ²) for λ³=4λ+16 with λ>3. Thus b_2/b_1 tends to (8192/λ+2944)/(2816/λ+2048+7168/λ²), strictly greater than one: the numerator minus denominator is 5376/λ+896−7168/λ²>0. The farther center therefore has greater leading unsigned weight eventually, even though their signed differences tie exactly. At fixed sufficiently large L the b coefficients describe the limit as the common zoom k increases, separating this assertion from finite-k mixtures.

Archive transfers: the [atlas's named overlap principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a tied scalar read from equal states. The [center-marked pooled zoom](https://github.com/eliottcassidy2000/math/blob/68fcdd48c08fb14e2a51ba50fccd57c54dd63896/research/erdos-omission-balanced-seam-spatial-second-order-law.md) likewise retains spatial displacements invisible to distance tests alone, but uses fully balanced seams rather than the raw minimizers. The [signed census](https://github.com/eliottcassidy2000/math/blob/bebfc0c8b6cce5c62dd6a2df9c861316056fa526/research/erdos-omission-four-label-signed-seam-census-and-variation.md) gives global cancellation; the dipole gives an exact two-witness cancellation localized at a specific non-dyadic point.

Scope: the shared omission-host reference model, not either unrestricted Erdős problem.
