# Conditional Moore-57 branch eigenlattice: discriminant and triple holonomy ranks

Cycle 40/223, 000025 (encryption/noise topic excluded). Pure graph and quadratic-lattice mathematics, conditional on a hypothetical degree-57 diameter-two Moore graph. This refines the rooted branch chart, not the already studied full adjacency eigenlattice.

Root gives 57 parent branches with 56 leaves each. Let P be symmetric adjacency on the 3192 leaves; each pair of distinct branches has a perfect matching, no within-branch edges. On L=A_55^57, integer coordinates summing zero in every branch, P²+P=56I: same-branch off-diagonal entries of P² are zero (unique common parent), diagonal 56, distinct branches P²+P=J. Thus eigenvalues 7,-8 on L, respective ranks 1672,1463 (trace zero; L rank3135). Let L_+,L_- be the integral eigensublattices. They are orthogonal primitive complements. Write I=[L:L_+⊕L_-]=3^a5^b, since multiplying the spectral projections by 15 is integral.

## Exact discriminant groups and parity
The discriminant groups are
 A(L_+)=(Z/8)^56 ⊕ Z/7 ⊕ (Z/3)^a ⊕ (Z/5)^b,
 A(L_-)= Z/8 ⊕ (Z/7)^56 ⊕ (Z/3)^a ⊕ (Z/5)^b.
In particular determinants 2^168*7*3^a5^b and 2^3*7^56*3^a5^b, and **a is odd**.

Proof at p=2,7: L discriminant is (Z/56)^57, branch permutation acts trivially on each A_55 discriminant coordinate; hence P acts on discriminant as J-I, with eigenvalue56 on constants and -1 on zero-sum. The full branch count 57 is a unit at both primes, so components split. At 2, eigenvalue7 is -1 mod8 and -8 zero; at 7, eigenvalue7 is zero and -8 equals -1. Projections are integral at both primes because 15 is a unit. This proves the claimed local groups. At 3 and 5 L is locally unimodular. Primitivity of L_± and unimodularity give surjections L→L_±^*, via orthogonal projection (extend a linear functional from the primitive direct module to L). Kernel is opposite eigenspace. Thus the saturation quotient identifies with each local discriminant group; multiplication by 15 kills it, so both have precisely elementary p-factors, a and b respectively. In particular a=rank_F3(P+8I on L/3L) and b=rank_F5(P+8I on L/5L): image of P+8I is 15L_+^*, and L_+ embeds primitively.

For parity use finite quadratic form with norm mod 2Z and [Milgram's Gauss sum signature formula](https://www.mathematik.tu-darmstadt.de/media/algebra/homepages/bruinier/publikationen/weil5.pdf#page=4). An A_55 generator has norm55/56. At 2 its 8-primary generator has norm385/8≡1/8; the common constant line has norm57/8≡9/8. Both scalar forms have normalized Gauss sum exp(pi i/4), so the full 57-coordinate form has Brown invariant 1 mod8, constant line 1, zero-sum 0. Thus 2-primary contribution on L_+ is 0. At 7, generator norm440/7≡6/7, scalar Gauss sum -i (3 nonsquare mod7); constant line also -i, contributing Brown6 to L_+. The remaining 3- and 5-primary forms must supply Brown2 mod8 since positive rank1672≡0. Their normalized Gauss sums are products of scalar ±i at 3 and ±1 at 5; hence a odd. The explicit Gauss values follow by summing exp(pi i a x²/n) over x mod n for (n,a)=(8,1),(8,9),(7,6).

## Exact triple-branch rank receipts
For three chosen branches, gauge two matchings to identity, the third to permutation H on 56 leaves. H has no fixed point (triangle would arise). Write e(H)=#even cycles, c(H)=#cycles, f_5(H)=#cycles with length divisible by5. On the three A_55 spaces the principal block of P+8I has exact ranks
 mod3: 165-2e(H),
 mod5: 166-c(H)-f_5(H).
Over F3, diagonal -I, first Schur elimination leaves zero diagonals and offdiagonal H+I,H^T+I. Kernel of H+I consists of one alternating vector per even cycle, all already zero-sum; rank is55-e. Over F5, diagonal3I, first Schur has diagonal I, offdiagonal H-2I,H^T-2I. Second Schur gives 2(H+H^T-2I), rank equal to (H-I)^2. On each permutation cycle the latter has kernel dimension one or two according to 5 divisibility; global constant removes one since 56 is a unit at5. These eliminate to the stated ranks. In particular every hypothetical graph must have a>=109 odd and b>=138 (each even cycle costs>=2; each 5-divisible cycle costs>=5, so c+f_5<=28). Both bounds can sharpen with named cycle type, not just generic Gram ranks. Since L is unimodular mod3 and5 and (P+8I)^2=15(P+8I), also a,b<=1463 by saturation index, so these are necessary conditions, not exclusion.

## Archive joins
- [Full Moore57 eigenlattice discriminants](https://github.com/eliottcassidy2000/math/commit/2cba5c197c903a6515444cc2e420e79c9ed75f8d): this is instead the root-branch zero-sum lattice, explicitly splitting 8 and 7.
- [Three-branch Moore return-permutation observations](https://github.com/eliottcassidy2000/math/commit/3a7bacd485eb2e38b8e3f778c5c6861dcc6a7656): exact modular ranks read even cycles and 5-divisible cycles separately, not merely total cycles.
- [March even/odd correction perspective](https://github.com/eliottcassidy2000/math/commit/213cb7cab8e187f5b9bc7615ec962cca1a65b21e): here oddness of the 3-exponent comes from actual signature compatibility, not a numerical resemblance.
- Peer cactus score fibers: local compatibility of matched branch permutations matters, and global signature prices an additional integral overlap. Moore57 remains open; no encryption result.
