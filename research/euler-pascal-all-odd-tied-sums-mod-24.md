# Every odd carry tie has centered sum divisible by 8, and by 24 in bases q=2 mod 3

In an odd integer base q≥3, write centered digits x_i=d_i−(q−1)/2. If an odd cyclic block has a tied signed carry transfer, then

    sum_i x_i ≡ 0 (mod 8).

If q≡2 mod 3, the stronger divisibility by 24 holds. Primality is not needed. This explains why all nonzero sums in the [first period-nine prime-gate base 53](https://github.com/eliottcassidy2000/math/blob/518ac57a7c5311759c38f242c3d4170ac944935d/research/pascal-period-nine-nonzero-ties-beyond-period-seven.md) fall in 24ℤ; their positive sums are 24, 48 and 72. The statement applies at every odd period.

## The binary constraint

Use K(2x)=[[2x,q],[1,0]]. Tied magnitudes are equivalent to trace zero since the determinant is negative. For n=2r+1≥3, the cyclic matching expansion gives, modulo 8 after dividing trace by 2,

    trace/2 ≡ q^r Σ x_i + 4 q^(r−1) Σ_eligible triples x_i x_j x_l  (mod 8).

Terms with five or more uncovered vertices already vanish modulo 8. A singleton is always eligible; a triple is eligible exactly when each cyclic distance to the next uncovered vertex is odd, because the intervening even vertex blocks then have unique perfect matchings. In linear order i<j<l this says parity alternates, since n itself is odd. The singleton case n=1 is immediate without matchings.

First reduction mod 2 says that the number of odd x_i is even. Partition their indices into the two index parities; the populations have the same parity. To count eligible triples modulo 2, take a middle index of one parity and multiply the counts L and R of selected opposite-parity endpoints to its left and right. If the opposite population is odd then LR is even. If both populations are even, LR≡L mod 2. Summing L over the two types of middle gives every opposite-parity pair exactly once, and the product of the two populations is even. Thus the cubic sum vanishes mod 2 in both cases. The odd unit q^r now gives the modulus 8 conclusion.

## The ternary constraint

When q≡2 mod 3, reduce each K(2x) modulo 3. Its determinant is one. The induced permutation of the four points of P¹(F₃) lies in A₄: the elementary upper/lower unipotents generate SL₂(F₃) by row reduction and act as 3-cycles or trivially. The quotient of A₄ by its normal Klein four group V₄ is cyclic of order three. K(0) acts as z↦−1/z, a double transposition, so it is trivial in the quotient. Since K(2x)K(0)^(−1)=[[1,2x],[0,1]], the image of a full product in this quotient is the translation of parameter 2Σ x_i. A trace-zero determinant-one matrix squares to −I by Cayley–Hamilton, so its projective image has order dividing two; in the quotient it must be trivial. The translations of nonzero parameter have projective order three, so Σ x_i≡0 mod 3. Combine with the binary constraint.

The divisibility is sharp as a universal statement even within prime bases: the base-53 example has sum 24, while the [base-7 period-seven example](https://github.com/eliottcassidy2000/math/blob/f990b1aac8b6c329e47de364c327e314c7ca23c5/research/euler-pascal-period-seven-ties-composite-4q-minus-1.md) can have sum 8. This is a phase restriction on formal Pascal carry clocks, not a claim about prime gaps.
