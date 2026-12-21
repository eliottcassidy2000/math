# Counting optimal shared-bit masks, with and without the antipode

Combine [Gauss's unrestricted rotating-mask classification](https://github.com/eliottcassidy2000/math/blob/496613fd55c8f0ebaf295d03c9dacbdffc02894e/research/gauss-odd-clock-all-binary-circulant-commutator-carriers.md) with the [reciprocal orbit factor budget](https://github.com/eliottcassidy2000/math/blob/bfd756c9e6731f8784561d9eaaccbb18df141fa8/research/hadamard-odd-clock-even-long-legs-reciprocal-factor-budget.md). For odd ℓ, let w₁,…,w_t be the reciprocal-orbit degrees for the factors of X^ℓ−1 other than X+1. Define

    P(Z) = ∏ (1 + Z^wᵢ + Z^(2wᵢ)).

The number of optimal marked distance masks **using** the antipodal distance ℓ is [Z^(ℓ−1)]P. The number **omitting** it is [Z^(ℓ−3)]P. These count distance masks, not group isomorphism types or the possible rotating actions.

The reason is that the full long window centers an optimal reciprocal divisor of degree ℓ−1 of (X^ℓ−1)^2. Each ordinary reciprocal orbit has even degree and comes with a multiplicity digit 0,1,2. The X+1 factor can have exponent only 0 or 2 because the total degree is even. Over F₂ a reciprocal polynomial of even degree evaluates at 1 to exactly its central coefficient: all other terms pair off. The central coefficient is the antipodal leg under centering, so exponent zero keeps the antipode and exponent two removes it. The two coefficient formulas follow.

For ℓ=15 the orbit degrees are 2,4,8. There are **four** optimal masks: one uses the antipode, three omit it. For ℓ=3 and ℓ=9 the split is 1+1. More generally, if ℓ is prime and 2 has order ℓ−1 mod ℓ, the only ordinary reciprocal block has degree ℓ−1. Thus for ℓ>3 there is **exactly one** optimal unrestricted mask and it must use the antipode, even though all choices of even long legs have the same (larger) carrier order. The ternary digits count multiplicities in a repeated root polynomial; they are not independent physical distance choices.

## Pure versus mixed parity among the unrestricted optimizers

The first exponent of an unrestricted optimizer is a=(ℓ+1)/2. Thus a pure-parity optimum can have only the parity of a, and the centered reciprocal divisor must have even exponents only: it equals h(X)^2 for a reciprocal divisor h of X^ℓ−1 of degree (ℓ−1)/2. Conversely every such h gives a pure-parity unrestricted optimum. For Q(Z)=∏(1+Z^wᵢ) this gives:
- If ℓ≡1 mod 4, the pure optima are odd masks and are counted by [Z^((ℓ−1)/2)]Q. They use the antipode because h has even degree and hence does not contain X+1.
- If ℓ≡3 mod 4, the pure optima are even masks and are counted by [Z^((ℓ−3)/2)]Q. They omit the antipode because h has odd degree and hence contains X+1.

At ℓ=15 precisely one of the four unrestricted optima is pure (even); the other three mix odd and even long legs. At ℓ=9 neither of the two unrestricted optima is pure, since 4 cannot be made as a subset sum of 2 and 6. Thus the parity-restricted minima can be strictly worse on both shores, even though the unrestricted rank formula is attainable.
