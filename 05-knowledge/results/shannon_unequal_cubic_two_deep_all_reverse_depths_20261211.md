# Opposed cubic overlap: a shallow singular degree absorbs the whole clock

December 11, 2026. This extends [Fermat's one-shallow computation](https://github.com/eliottcassidy2000/math/blob/63adbf8baf432877cda8240e3b4aa75404e5ba8b/05-knowledge/results/fermat_higher_one_shallow_cubic_overlap_nilpotent_ring_20261211.md), [Nemenyi's normal form](https://github.com/eliottcassidy2000/math/blob/6116519f164826a2c34814841a7472eb29683f35/05-knowledge/results/unequal_cubic_clock_all_power_split_prime_normal_form_20261211.md), and [Ramanujan's short-depth Smith staircase](https://github.com/eliottcassidy2000/math/blob/102f4a9c6b8c2ff2356ce0255cf81795cce298fe/05-knowledge/results/ramanujan_unequal_cubic_overlap_depth_one_and_short_smith_20261211.md). We treat only a selected split prime branch; reversing exchanges the two roles. No claim is made at the ramified cubic prime.

Let ℓ≥7 split, e=v_ℓ(N)≥1, and let the second Hensel root have contact order h>0 with the cubic root. After translating the latter to T=0, the forward relation is T^u(T−θ)^u, where v_ℓ(θ)=h; the opposite powered relation is T^v. The clock is C=(1+T)^(ℓ^e)−1.

**All-depth clock reduction.** If 2u≤ℓ−1, then for every reverse depth v, the completed local ring is
    Z_ℓ[T]/(T^v, T^u(T−ℓ^h)^u, ℓ^e T).
The depth v need not be below ℓ. In particular, the clock cannot introduce a new wild factor in this range, although the two-root overlap can still have extra base-ℓ Smith resonances.

Proof. First impose just T^u(T−θ)^u. The ideal (T) is the regular module of the finite free algebra B=Z_ℓ[T]/(T^(u−1)(T−θ)^u), via the injection of B that multiplies by T. Reduction of powers in its monic relation gives
    T^k ∈ ℓ^[h max(0,k−(2u−2))] B.
Indeed its relation of degree 2u−1 has coefficient of T^j divisible by ℓ^[h(2u−1−j)], and reduction preserves this weighted divisibility. The multiplier C/T acts in B. At a summand with index j (coefficient binom(ℓ^e,j) and power T^(j−1)), the coefficient has valuation at least e−v_ℓ(j). For j≥ℓ, the displayed T bound gains at least h(j−2u+1)>v_ℓ(j) since 2u≤ℓ−1. For j<ℓ, all scaled coefficients are integral and the j=1 coefficient becomes 1. Thus (C/T)/ℓ^e lies in B and is a unit: modulo ℓ it is a polynomial of constant term 1 in the nilpotent residue of T. The marked clock ideal is literally ℓ^e(T), before imposing T^v. Now an arbitrary unit rescaling of T is allowed and sets θ=ℓ^h.

## The first fully explicit two-deep branch

For u=2, v=1 there is no torsion; v=2 gives one exponent e. For v≥3 set d=v−2 and
    a_d = (d−1)h + min(h,v_ℓ(d)),    b_d = 2dh−a_d.
The positive Smith exponents of the torsion ideal are
    e, min(e,a_d), min(e,b_d),
omitting zeros. The entire multiplication is given by the displayed local ring.

The exponent e comes from the T coordinate, which no forward equation touches. In the block starting at T² the quotient before the clock cap is Z_ℓ[T]/(T^d,(T−θ)^2). Translate T=Y+θ and reduce modulo Y². Multiplication by T^d has diagonal entries θ^d and one off-diagonal entry d θ^(d−1). Its two Smith exponents are the least entry valuation and the complementary determinant valuation. Imposing ℓ^e caps each; changing basis first is valid because the cap is scalar. This works for d=1 too, where a zero exponent corresponds to a trivial summand.

There is an exact nilpotency threshold. Put C₀=ceil(e/h), and let d₀ be C₀ if v_ℓ(C₀)≥e−h(C₀−1), otherwise C₀+1. The nilpotency index of (T) on the depth-v branch is min(v,2+d₀). To see this, the depth tower is the sequence of quotients by T^v of the same clock-capped ring, and T is already nilpotent there by weighted reduction. The first stationary depth must thus be the first depth with the full torsion length 3e. Indeed if consecutive depths agree, T^j lies in (T^(j+1)), and iteration then shows T^j=0. In the Smith list full length first occurs when a_d≥e, giving precisely d₀.

Example: with shifts (1,5), ℓ=7, h=1, e=12 and reverse depth 9, d=7 and the exact exponents are (7,7,12), not (6,8,12) from formally continuing the short-depth staircase. At e=7, the same resonance shortens the first stable reverse depth from 10 to 9. The resonance is from the binomial coefficient 7 coupling two repeated-root columns, not from an uncanceled cyclotomic clock.

Replay: 1,656 full truncated relation matrices for ℓ=7,13,19; e=1,…,8; h=1,2,3; and v=1,…,23. The replay kept the original clock coefficients binom(ℓ^e,j), reduced modulo ℓ^(e+1), and independently extracted least-valuation pivots. All positive Smith exponents agreed with the formula.
