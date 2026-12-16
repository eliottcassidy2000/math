# Growing odd and mixed wheels: use a counting block before Fourier escape

The [odd-wheel escape estimate](https://github.com/eliottcassidy2000/math/blob/4b716c66c3786aebb8bdbd7537448b2cd854dca7/research/gilbreath-doubling-collar-odd-wheel-fourier-mixing.md) and [mixed-wheel split](https://github.com/eliottcassidy2000/abstract-structures/blob/4609a52a57d679e0b991419b491813c9c2eaf515/concepts/residue-tree-precision/doubling-collar-mixed-wheel-fourier-escape.md) bound every eligible Fourier coefficient by a constant loss per O(log m) bits. Instead of paying for every frequency up front, spend one or two initial blocks to bound Fourier energy by counting. This extends the regime from log m=o(√n) to nearly subexponential in n.

Normalize to one compatible parity and write the effective modulus as M=2^a q with q odd. The free center coordinate is, up to translation,
    Σ_(j=0)^(n−1) (2^(d+j)−1) ε_j,
where the bits are independent and fair. The result below is uniform over d≥1, so it also applies after fixing a low ruler mark. Put k=ceil(log2 q), L=k+2, and ρ=cos(π/16). For q>1 and n≥2k+a, the non-pure-dyadic contribution to *pointwise relative error* is bounded by
    2^(a+1)(k+1) ρ^floor((n−2k−a)/L).
Add the original bounded-Gaussian pure-dyadic contribution, which tends to zero for 2^a=o(√n). Thus pointwise relative mixing holds uniformly when
    2^a=o(√n) and log q · (1+a+log log(3q))=o(n).
For q=1 there is no odd contribution. For a pure odd wheel this in particular gives log q · log log(3q)=o(n). The bound is entirely in the doubling model.

## Counting, not assuming fresh frequencies are independent

A block of k bits at any starting coordinate contributes A i−popcount(i), with A a power of 2 and 0≤i<2^k. For a fixed desired residue modulo q and a fixed integer digit count v, invert A mod q. At most ceil(2^k/q)≤2 indices i can satisfy the resulting single congruence. Consequently each residue mod M (which also specifies one mod q) has mass at most 2(k+1)/2^k. Fourier energy is therefore bounded by M·2(k+1)/2^k ≤2^(a+1)(k+1). The same elementary bound applies to any k-bit block. Finite Parseval is Σ_t |φ(t)|²=M Σ_x μ(x)², so two blocks give by Cauchy–Schwarz a total absolute Fourier budget ≤2^(a+1)(k+1). This is the prefactor in the displayed bound.

Ignore a further a bits so that every subsequently doubled character has odd denominator after multiplying by 2^a. For a non-pure-dyadic character the distance of that phase from zero is still at least 1/q, not merely 1/M. If L consecutive phases were each within 1/16 of the same character, two consecutive phases would force the character within 3/16 of zero. The phases would all stay within 1/4 of zero, where doubling doubles the distances from zero, impossible for L consecutive phases. This is exactly the escape argument on the remaining blocks, with q in place of M. Multiplying the bounded absolute Fourier budget by the uniform contraction proves the result. For pure-dyadic characters retain the original diffusion bound, using all n factors rather than only the trailing block.

## Fixed starting exponent: full subexponential TV range on an odd wheel

If d is fixed and a=0, one counting block can be bounded by a constant depending only on d. A i−popcount(i) is strictly increasing: stepping i by one increases popcount by at most one. Its entire span is less than A·2^k, so any residue occurs at most 2A+1 times. The Fourier energy is O(2^d). A single trailing escape after that block therefore gives TV ≤ C_d ρ^floor((n−k)/L), which tends to zero for **log q=o(n)**. Fixed heights and a fixed number of forced least significant bits are included. This stronger conclusion is in TV, not uniform pointwise relative error.

Convolving with a band offset or the three-point exact-height sampling does not increase either error in use. Clipping the terminal endpoint in the exact-height law changes TV by O(2^−n) and pointwise relative error by O(M2^−n), both negligible in the regimes above. These facts do not bound an actual prime gap or impose the missing relation between the prime tape and the model.
