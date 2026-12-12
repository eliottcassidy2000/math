# Rational trace denominators change the A₄ code discriminant in three dyadic regimes

Proved December 12, 2026. Extends [Shannon's integer trace law](https://github.com/eliottcassidy2000/math/commit/ee69bdefcc7d987e41bf1bd36c14f71a9850d510). These are number fields carrying the finite code chart, not global absolute shtukas.

Let S∈Q and assume f_S(t)=t³−St²+(S−3)t+1 is irreducible. Its roots are the orbit for t↦1/(1−t), so K is a real cyclic cubic. Let E be the A₄ closure for the self-dual code and L any quartic subfield; over K the code adjoins square roots of a=t/(1−t) and b=−1/(1−t). The three conjugate square classes are nonzero, have product a square, and are distinct by the real sign pattern of −t at the three embeddings, as in the integer case. Thus E/K is V4 even when denominators occur.

Write d for the positive reduced denominator of S, k=v₂(d), R for the product of odd primes having odd valuation in d, and set

    e(0)=6, e(1)=6,
    e(k)=4 for even k≥2,
    e(k)=8 for odd k≥3.

Then the absolute field discriminants are

    Δ_L = 2^e(k) Δ_K R²,
    Δ_E = 2^(3e(k)) Δ_K^4 R^6.

The dyadic field itself, not just its discriminant, changes in the denominator cases as recorded below. The cubic discriminant Δ_K is odd.

## Splitting at every denominator prime

For any p dividing d put q=1/S∈pZ_p. The equation q f_S(t)=q t³−t²+(1−3q)t+q has the two simple finite roots 0,1 mod p. Hensel gives a root t near 0; its cyclic transforms are near 1 and infinity and give all three roots in Q_p. Thus K is totally split there. The root near zero has valuation v_p(q), since t(1−3q−t+q t²)=−q.

At any odd denominator prime, 1−t and t/(−q) are squares of units (both congruent to 1). Hence the exact local code extension is Q_p(sqrt(−S),sqrt(−1)). If v_p(d) is even this is unramified; if it is odd the inertia has order two. Its nontrivial element acts on four letters by a double transposition, yielding quartic discriminant exponent 2 and closure exponent 6. More explicitly a ramified case can have unramified degree 2 exactly when p≡3 mod 4. Off the denominator, the polynomial is monic integral locally with f_S(0)=1,f_S(1)=−1, so both t and 1−t are units. The old local argument therefore still applies at odd primes: at a ramified cubic prime the code adds nothing to the local cubic (no subgroup of order six in A₄), and the quartic contribution equals that of K. At unramified primes off d there is no extra discriminant.

## Two-adic table

When k=0, the integer-trace calculation still works, since it needs only S mod 4. The cubic is unramified of degree three at 2. Its irreducible cubic modulo 2 means the root order is maximal there. For S mod 4 =0,1,2,3 respectively, the quantities t⁸+t mod 4 are 2+2t, 2, 2t², 2t+2t², none zero. Thus the Kummer subextensions have relative quadratic discriminant exponent 2 over the unramified cubic, their V4 compositum exponent 6, and the quartic and closure exponents are 6 and 18 as before.

Now k>0, so K is split at 2. Put q=2^k u with u a dyadic unit, and use the root near zero. The formal solution starts t=−q−2q²−2q³+3q⁴+O(q⁵), by substitution in q f_S and the unit linear term at q=0. Hence a=−q−q²+q³+O(q⁴) and b=−1−a. The exact square-class representatives are therefore determined by parity k and the two residues

    a/2^k ≡ −u(1+q−q²) (mod 8),
    b     ≡ −1+q+q²      (mod 8).

For k=1, b is 5 or 1 as u≡1 or 3 mod 4, respectively. The odd-valuation a gives a ramified quadratic of exponent 3; b supplies at most an unramified quadratic. For k=2, b≡3 mod 8, both classes have even valuation. For k≥3, b≡7 and the first unit is −u mod 8. These formulae determine the local field for every case.

The dyadic quadratic discriminant exponent is 3 for odd valuation, 2 for units 3 or 7 mod 8, and 0 for the unramified unit 5. A square is the trivial extension. These rules follow from the discriminants of the standard quadratic generators (or the local conductor–discriminant formula). If the local group is C2, its action on four letters consists of two quadratic factors, so the quartic exponent is twice the quadratic exponent. If it is V4, the regular four-letter action gives the sum over its three nontrivial quadratic conductors. Thus:
- k=1: 6, whether the unramified factor is trivial or quadratic.
- k positive even: 4, from two ramified unit characters or two copies of the same ramified quadratic factor.
- k odd at least three: 8=3+3+2. Here the compositum is totally ramified of degree four since all three quadratic subextensions are ramified.

When K splits at a denominator prime, the closure has three copies of the four-letter local étale algebra in its regular representation, so its discriminant exponent is three times the quartic's. Combining the cases proves the global formula. Direct dyadic replay of all four unit residues u modulo 8 through k=6 checked the square-class table. For examples S=1/d with d=2,4,8,16,5,25,40 are irreducible by reduction mod 3; d=5 versus 25 illustrates the odd valuation switch.
