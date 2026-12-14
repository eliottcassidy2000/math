# A 3D/2-digit stopping bound for binary clocks and D digits at odd primes

The [8-clock calculation](https://github.com/eliottcassidy2000/math/blob/4cc6f7e834eab4592f5301431e9a8ba1eb43342d/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md) needs exactly 12 digits; the [conductor trace bound](https://github.com/eliottcassidy2000/math/blob/c1667d0bafa67d61fa07894d54c25e24958ab699/research/rule90_binary_clock_terminal_precision_ramified_trace_20261214.md) gave a uniform sufficient 2D−1. For every D=2^h with h≥3, **modulo 2^(3D/2) suffices**, even over an unramified coefficient extension. The proof separates the highest conductor using a quadratic eigenspace, rather than treating its valuation as an arbitrary dyadic fraction. The quarter-turn lower construction passes 3D/2−h digits, so the upper/lower gap in the stopping exponent is now at most h−1.

Let O be unramified over Z_2 with fraction field K, σ apply the coefficient Frobenius φ and send J to J² on O[C_D]. Work on the zero-augmentation branch; the [unit branch already stops at h+1 or earlier](https://github.com/eliottcassidy2000/abstract-structures/blob/d4fc91efed357947fda66a5dfc4564be7176574a/abstract-concepts/rule90-clock-sharp-unit-frobenius-digits-and-mod4-count.md). Set e=D/2, r=3e, and suppose F=σ(U)−U² lies in 2^r O[C_D] with augmentation of U even.

## Squeeze one additional valuation digit out of the trivial character

At J=1 the Frobenius congruence forces U(1)∈2^r O, since on an even number the valuation of φ(u)−u² equals that of u. Subtract U(1) as a constant, preserving the congruence and the seed. Now U(1)=F(1)=0 exactly. In particular F(−1)∈2^(r+1) O, because its integral coefficient sum vanishes. For coherent primitive roots ζ_k of order 2^k (ζ_1=−1), put y_k=φ^(−k)(U(ζ_k)), where coefficient Frobenius fixes those roots. Then y_0=0, y_k²≡y_(k−1) mod 2^r, and y_1²≡0 mod 2^(r+1). Ordinary iteration first gives v₂(y_k)≥r/2^k≥3/2, for k≤h. Now square the comparison k−1 more times for each k≥2. The first squaring multiplies its difference by a sum of valuation at least one, so y_k^(2^k)≡y_(k−1)^(2^(k−1)) mod 2^(r+1). Consequently the primitive top value V=U(ζ_h) has
```
v₂(V) ≥ (r+1)/D > 3/2.
```

## At the top conductor, an apparent fractional valuation below two must be half-integral

Suppose d=v₂(V)<2. Iterating the equation h−1 times gives V^e≡φ^(h−1)(U(−1)) mod 2^r. The right side lies in K. Thus for every τ in G=Gal(K(ζ_h)/K), the unit R_τ=τ(V)/V satisfies v₂(R_τ^e−1)≥r−ed>e.

Choose the nearest e-th root of unity ξ_τ to R_τ. For any other root the distance valuation is bounded above by its distance valuation to ξ_τ (ultrametric plus the maximizing choice). The sum of these other valuations is h−1 by the derivative of X^e−1. Therefore
```
v₂(R_τ−ξ_τ)>e−(h−1)≥h−1≥2.
```
Distinct binary roots of unity have difference valuation at most one, so these choices are unique. The identity R_(τσ)=τ(R_σ)R_τ and the same separation force the choices to satisfy the exact crossed-cocycle rule.

Write G using ι:ζ↦ζ^−1 and τ_5:ζ↦ζ^5. Put ξ_ι=ζ^w, ξ_(τ_5)=ζ^u with u,w even because the selected roots have order dividing e. Commutation gives 2u+4w≡0 mod D. Multiply V by ζ^(w/2). The adjusted cocycle now takes value 1 at ι and ζ^(u+2w)∈{1,−1} at τ_5, hence it is an exact sign character χ. Denote the adjusted element by V'. Averaging χ(τ)τ(V') over G projects to that sign eigenspace. Every summand differs from V' by valuation >d+e−(h−1). Division by |G|=2^(h−1) loses h−1, but e≥2(h−1) for h≥3, with strict inequality already supplied by r−ed>e. Thus the projected element is nonzero and has exactly valuation d. It is fixed by ι and τ_5², so it belongs to K(√2) (the fixed field of that index-two subgroup, since ζ_8+ζ_8^−1 is fixed there). Its valuation must belong to (1/2)Z. This contradicts 3/2<d<2.

## Recombine the conductor traces

The top conductor is now divisible by 2². For each lower primitive order 2^k, v₂(U(ζ_k))≥r/2^k≥3·2^(h−k−1). The cyclotomic trace on integral elements at that conductor is divisible by 2^(k−1), via the powers basis or the Ramanujan sums. Thus each conductor term in the inverse Fourier sum has valuation at least h+1: for k=h use 2+h−1, and for k<h use k−1+3·2^(h−k−1). The trivial term vanishes. Dividing by D loses h and shows U≡0 mod 2. Therefore no nonzero zero-augmentation seed survives the test, and the exact single-rail classification follows with the separate unit test.

For h=3 this matches Neményi's exact 12-digit minimum. For h≥4 it gives sufficient exponents 24,48,96,… instead of 31,63,127,…, within h−1 digits of the current quarter-turn barrier. This is a comparison-ring statement, not an assertion of absolute shtuka descent or Gilbreath's conjecture.

## Odd primes: D digits suffice by the same missing-digit argument

Let now D=p^h, E=D/p, p odd, r=D, and use an unramified coefficient ring at p. The same augmentation argument lets us set U(1)=F(1)=0 exactly. Then F(ζ_p) is divisible by p^r(ζ_p−1), since the integral polynomial representing F/p^r vanishes at 1. The first p-power comparison gains 1/(p−1) digits. Ordinary iteration already places the values U(ζ_(p^k)) at valuation at least r/p^k≥1. In each later power comparison, the two compared entries have valuation ≥1 and differ by valuation ≥r, so raising to a pth power gains at least one more digit (factor the difference as a product and a sum of degree p−1). It follows that the top primitive value V has valuation d≥(r+1/(p−1))/D>1.

If d<2, V^E is ≡a scalar in K modulo p^r by h−1 iterations. The τ(V)/V ratios have E-th power within valuation > (p−2)E of 1. The same nearest-root argument gives approximations by μ_E with error valuation > (p−2)E−(h−1). This exceeds the separations of these p-power roots (at most 1/(p−1) for h≥2), and remains positive even after averaging at a further cost h−1. For h=1 there is only the root 1 and averaging has no cost. The Galois group is cyclic; choose a generator τ with τ(ζ)=ζ^g where g−1 is a p-adic unit. If its selected cocycle value is ζ^w, solve (g−1)j≡−w mod D and replace V by ζ^jV. The rounded cocycle becomes trivial at the generator, hence everywhere. Averaging now yields an element of K having exactly valuation d, so d is integral, impossible in (1,2).

The top value therefore has valuation ≥2. Each lower conductor has valuation at least p^(h−k), and its trace supplies k−1 more digits. All terms of the coefficient inverse Fourier transform are divisible by p^(h+1) before division by D. Thus U reduces to zero. With the unit test this gives a sufficient odd-prime exponent D (for h=1 the exact first-wild result is known independently). Together with the lower witness at D−h, the gap in the odd-prime stopping exponent is again at most h−1.

The concurrent [binary peeling bound](https://github.com/eliottcassidy2000/math/blob/75d5e442923e9cb8bee3cff3fe97f1fec8a13d88/research/rule90_binary_clock_zero_branch_three_halves_upper_bound_20261214.md) and [closest-root bound at all primes](https://github.com/eliottcassidy2000/math/blob/33bca51beb92c42713e05cc3583259f3f5877f7a/research/rule90_near_sharp_zero_clock_recognition_primitive_valuation_descent_20261214.md) use one extra digit. The gain here comes from normalizing the augmentation integrally before evaluating the first nontrivial character, not from further sharpening the nearest-root rounding.
