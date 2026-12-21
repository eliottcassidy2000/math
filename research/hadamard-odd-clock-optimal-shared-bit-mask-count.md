# Counting optimal shared-bit masks, with and without the antipode

Combine [Gauss's unrestricted rotating-mask classification](https://github.com/eliottcassidy2000/math/blob/496613fd55c8f0ebaf295d03c9dacbdffc02894e/research/gauss-odd-clock-all-binary-circulant-commutator-carriers.md) with the [reciprocal orbit factor budget](https://github.com/eliottcassidy2000/math/blob/bfd756c9e6731f8784561d9eaaccbb18df141fa8/research/hadamard-odd-clock-even-long-legs-reciprocal-factor-budget.md). For odd ℓ, let w₁,…,w_t be the reciprocal-orbit degrees for the factors of X^ℓ−1 other than X+1. Define

    P(Z) = ∏ (1 + Z^wᵢ + Z^(2wᵢ)).

The number of optimal marked distance masks **using** the antipodal distance ℓ is [Z^(ℓ−1)]P. The number **omitting** it is [Z^(ℓ−3)]P. These count distance masks, not group isomorphism types or the possible rotating actions.

The reason is that the full long window centers an optimal reciprocal divisor of degree ℓ−1 of (X^ℓ−1)^2. Each ordinary reciprocal orbit has even degree and comes with a multiplicity digit 0,1,2. The X+1 factor can have exponent only 0 or 2 because the total degree is even. Over F₂ a reciprocal polynomial of even degree evaluates at 1 to exactly its central coefficient: all other terms pair off. The central coefficient is the antipodal leg under centering, so exponent zero keeps the antipode and exponent two removes it. The two coefficient formulas follow.

For ℓ=15 the orbit degrees are 2,4,8. There are **four** optimal masks: one uses the antipode, three omit it. For ℓ=3 and ℓ=9 the split is 1+1. More generally, if ℓ is prime and 2 has order ℓ−1 mod ℓ, the only ordinary reciprocal block has degree ℓ−1. Thus for ℓ>3 there is **exactly one** optimal unrestricted mask and it must use the antipode, even though all choices of even long legs have the same (larger) carrier order. The ternary digits count multiplicities in a repeated root polynomial; they are not independent physical distance choices.
