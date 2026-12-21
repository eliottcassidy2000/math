# An exact parity switch for optimal odd-clock supports

The [even-leg](https://github.com/eliottcassidy2000/math/blob/cfec4ca6cf684a2753f27a280b9d969441340a49/research/littlewood-odd-clock-even-leg-optimum-reciprocal-divisor.md) and [odd-leg](https://github.com/eliottcassidy2000/math/blob/1ea37fa2c2fddea4df7fafc4403ab709d5f4c107/research/littlewood-odd-clock-odd-leg-optimum-bipartite-divisor.md) divisor rules give an exact comparison at every odd length ℓ≥3, and a closed odd-versus-even answer at prime length. These count supports and price auxiliary shared-bit carriers, not full finite marked models or lifts of a single support.

## Arbitrary odd length: a one-target comparison

Let W be the even width of the odd-leg window. Form
```
F(Z) = ∏ (1+Z^e)
```
over reciprocal blocks of the squarefree polynomial X^ℓ−1 other than X+1, with e the block degree, counted once per block. Every exponent occurring in F is even. Put M(H)=max{h≤H : [Z^h]F>0}. Define g_e and g_o to be the two maximum gcd degrees giving carrier exponents 2(ℓ−g_e)+1 and 2(ℓ−g_o)+1.

- If ℓ≡1 mod 4, the even window has width W−1, so g_e=1+M(W−2). If [Z^W]F is zero then g_o=g_e. Otherwise g_o=W, so odd-only is cheaper, and already reaches the unrestricted optimum since W=(ℓ−1)/2.
- If ℓ≡3 mod 4, the even window has width W+1, so g_e=1+M(W). If [Z^W]F is zero then g_o=g_e. Otherwise g_o=g_e−1, so odd-only costs exactly four times even-only.

Indeed w_o=W=ℓ−1−2ceil((ℓ−1)/4), and w_e=ℓ−2ceil((ℓ+1)/4). The even rule requires X+1, so use the one leftover degree; the odd rule can use a full-width even divisor without X+1 or the best shorter divisor with X+1. Those are all cases. No field-size or random-support assumption is needed.

## Count the parity-restricted optima without listing masks

For the chosen parity take its window width w and maximum g=deg gcd. The exact number of supports is
```
 [Z^(g−(g mod 2))]F(Z) · (2^(floor((w−g)/2)+1)−1).
```
To see this, center all masks in the *fixed* window, keeping any leading and trailing zeros, and fix a maximal available reciprocal divisor D of degree g. Its parity determines whether it contains X+1. A centered mask divisible by D is DQ with Q reciprocal in the fixed residual width w−g. That coefficient space has dimension floor((w−g)/2)+1; discard zero. For even legs the fixed width is odd so the mask automatically contains X+1. For odd legs and odd g the residual width is odd so Q has another factor X+1, harmless because X^ℓ−1 is squarefree. For even g in the odd-leg case, maximality forces g=w (otherwise add X+1). Thus every counted nonzero polynomial has gcd exactly D, and different D choices give disjoint sets. This generalizes the [prime even-leg support count](https://github.com/eliottcassidy2000/math/blob/6d9c3dd323ebaba46591270a835a572f0b3b9924/research/hardy-prime-odd-clock-even-leg-price-and-optimal-mask-count.md).

## Prime lengths and the composite Mersenne family

For an odd prime ℓ, e=|⟨2,−1⟩| mod ℓ and J=(ℓ−1)/e give F=(1+Z^e)^J. Except at ℓ=3, there are exactly two cases:
- **J even:** necessarily ℓ≡1 mod 4; odd legs attain the unrestricted exponent ℓ+2 and have binom(J,J/2) optimal distance supports. Even legs cost 2e−2 extra bits.
- **J odd:** the parity prices agree (even and odd support counts need not agree), costing e−2 bits over unrestricted long legs.

For ℓ≡3 mod 4, e cannot divide W=(ℓ−3)/2 unless e divides 2, implying ℓ=3. At ℓ=3 the even-only exponent is 5 and the odd-only exponent is 7. In particular the Fermat clocks of lengths 17, 257 and 65537 reach the unrestricted price using odd legs alone, even though the even-only penalties are 14, 30 and 62 bits. There is no implication about additional Fermat primes.

The same equal-weight argument applies to [Heraclitus's composite Mersenne family](https://github.com/eliottcassidy2000/math/blob/ac202c539b44085465e12651ca4128d2eab63ad2/research/heraclitus-odd-clock-optimal-mask-count-and-mersenne-family.md): for ℓ=2^s−1 with s an odd prime, every nontrivial reciprocal block has e=2s and J=(2^(s−1)−1)/s odd, whether ℓ is prime or composite. Both parity-only prices are then 2^(2s−2) times the unrestricted price. The parity comparison sees a coefficient support seam, not the solvability of the halting problem.
