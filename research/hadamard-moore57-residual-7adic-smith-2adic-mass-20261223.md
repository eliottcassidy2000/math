# Conditional Moore57 exterior 7-adic Smith profile and 2-adic mass (pass 158)

Directory 000097: operational technology excluded. Independent continuation of [conditional residual binary/3-adic rank](https://github.com/eliottcassidy2000/math/commit/af21d9af72041ea06c96edfaef59d0a3b0e1cc3d). Assume saturated induced matching225 in a hypothetical Moore57, exterior adjacency C size2800, rational kernel W row lattice (225 rows) with WW^T=112I; spectrum 48 once,7×1280,0×225,−2×224,−8×1070. Write a_p for valuation of saturation index of W in primitive rational kernel K over Z_p.

**7-adic profile is fully determined by one actual marked rank.** Let a=225−rank_F7 W. Then a=a_7, 0<=a<=112. The Smith valuations of C at7:
- zeros225,
- exactly 1055+2a entries of valuation1,
- exactly 1520−2a units.
No valuation>=2. This is not obtained just from rational multiplicities1280; the actual kernel saturation moves the count by an even correction.

Proof: all nonzero W Smith valuations at7<=1 since WW^T=7·16I. If a primitive row coefficient combination produced a row divisible49, multiplying by W^T forces coefficients divisible7. Thus a is rank defect. Gram determinant of primitive kernel K has valuation225−2a>=0. For any symmetric integer matrix C of rational rank r with primitive kernel K, product of nonzero Smith factors equals absolute pseudo-determinant divided by det Gram(K) (as a valuation identity). Indeed r-th exterior map has rank1, equals pseudo-determinant times projection onto exterior image. Primitive vector of that line is Hodge dual of wedge of primitive kernel basis; norm squared is precisely kernel Gram determinant, and gcd of pair products of its primitive entries is1. Apply at7: pseudo-determinant valuation1280, subtract 225−2a gives1055+2a.

Over Z_7, factor minimal polynomial into t(t−7) and (t−48)(t+2)(t+8), coprime mod7. Bézout gives an integral direct decomposition. Second summand invertible; on first C²=7C. For any vector in saturated rational image of this first restriction, C acts as7, so 7 kills its torsion image cokernel. Hence all positive Smith valuations of C at7 equal1, proving profile. Remaining unit count=2575−(1055+2a).

## Exact 2-adic total mass, bounded carry depth
At2 let a_2 be saturation valuation of W (actual row Smith exponents can be 0,1,2,3,4 because WW^T=2^4·7I; none larger). Its primitive kernel Gram valuation is900−2a_2, with a_2<=450. Since W mod2=G, if g=rank_F2 G then

    225−g <= a_2 <= min(450,4(225−g)).

Pseudo-determinant C valuation is 4+224+3*1070=3438. Thus total valuation of all nonzero C Smith factors is EXACTLY

    2538+2a_2.

Rank_2 C from pass157 gives precisely 1280+2g−2epsilon+2eta units and 1295−2g+2epsilon−2eta nonzero factors of positive valuation; 225 zeros persist. Each positive valuation <=8: split off unit eigenvalue7 over Z2 by polynomial Bézout, then on rational image of other component the annihilating polynomial (t−48)(t+2)(t+8) gives constant coefficient with valuation8, hence kills saturated-image quotient up to a unit. This bound and total mass constrain the carry distribution without pretending a scalar total encodes all elementary divisors.

All primes outside2,3,7 have no nonunit factors, by pseudo-determinant and kernel Gram formula; the 3-adic factor was already exactly one valuation1.

## Atlas roots
- [Anchor-chain hidden Smith carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-chain-smith-mixed-four-phase-tower.md): local product valuation may miss an actual primitive sublattice.
- [Frobenius Ferrers rank increments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): distinguish total height from density of nonzero strata.
- [Cyclic intermediate norm divisor fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-intermediate-norm-fibers-by-divisors.md): named pieces reveal which exponents actually survive.

Gauss's new RH equivalence explicitly distinguishes an actual Smith cyclic factor from an independent geometric register; this conditional residual likewise separates the true primitive kernel from rational eigenvalues. There is no claim of global RH or degree57 existence.
