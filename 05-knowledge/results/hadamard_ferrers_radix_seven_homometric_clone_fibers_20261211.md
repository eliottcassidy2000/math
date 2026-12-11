# Four homometric choices in radix seven

The [radix-12 quartet](https://github.com/eliottcassidy2000/math/blob/24ef5cbc5b3971563ee0bbd27a516d8c5be94648/05-knowledge/results/gauss_ferrers_homometric_clone_fiber_packing_20261211.md) avoids carries by putting all exponents below its radix. Euler's radix-three construction instead allows exponents above the radix, provided the residues remain distinct. Combining those principles yields four choices per radix-seven layer and strictly improves the multiplicity exponent of both constructions.

Use these four digit supports (the last two are reverses of the first two about 8):

    {0,1,3,6,11,12,16}    {0,1,5,10,11,13,16}
    {0,4,5,10,13,15,16}   {0,3,5,6,11,15,16}.

Each is a complete residue system modulo 7. They have the same nonnegative difference counts, from distance 0 through 16:

    7,2,1,2,1,3,2,0,1,1,2,2,1,1,0,1,1.

For each choice sequence form Z(X)=product of the chosen digit polynomials evaluated at X^(7^j), j=0,...,k−1. A coefficient is 0 or 1: equality of two exponent sums, reduced modulo 7, identifies the term of the first factor uniquely; subtract it, divide by 7, and repeat. None of the four choices has identical coefficients through degree 6. So at the first differing layer j, after cancellation of lower common factors, the product differs below X^(7^(j+1)), before any higher factor can contribute. Thus the 4^k polynomials are distinct. The identical difference polynomials multiply, so all products again have the same difference polynomial. Their common trimmed bit length is l=1+16(7^k−1)/6.

Set z=Z(2), Q=the l-bit reversal, and K=zQ, independent of the choices. In the [two-clone inverse](https://github.com/eliottcassidy2000/math/blob/65e6584b10aa9e20516f2a0bed9f8e1fee31004a/05-knowledge/results/hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md), use (Q,V,X)=(rev_l(z),z,the middle word z). The shared response is J=2^l K, A=2J−K, B=2J+K (A,B are half-jumps, J is the quarter mixed difference). The [exact autocorrelation height formula](https://github.com/eliottcassidy2000/math/blob/9c8cfea57c193d30b570327cd8a8e0a734af8b2c/05-knowledge/results/hadamard_ferrers_exact_autocorrelation_fiber_spacing_20261211.md) gives H(z)=constant+(3z−1)/2+((z−1)/2 mod 2), which is strictly increasing on odd addresses. No multiplier is needed.

All 4^k tournaments are strong (the word starts L and ends R, so the spine closes through the apex). They have the same order 3l+3=8·7^k−2, since all have l bits in each of the prefix, middle and suffix. Consequently, with up to n vertices, one fixed two-clone response has Ω(n^(log_7 4)) distinct strong starting heights. The degree-16 block with seven occupied residue classes carries four choices; this is a typed generalization beyond the binary-factor radices, not a universal upper bound.

[Replay](https://github.com/eliottcassidy2000/math/blob/395c489b105398e75d04f3e093781210ba013990/03-artifacts/scripts/hadamard_ferrers_radix_seven_quartet_replay_20261211.cjs): all 84 witnesses through k=3, including literal counts in all four cloned rail words, proof checks on the quartet, and independent exact-height gaps. The quartet was found by grouping normalized seven-point sets with distinct residues by their difference counts; only explicit finite identities from the selected quartet enter the proof.
