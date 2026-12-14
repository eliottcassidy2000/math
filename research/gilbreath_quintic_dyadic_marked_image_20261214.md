# Quintic wheel at 2: exact marked image and the nested critical shell

For F(x)=x⁴(x+1), the [good-prime quintic readout](https://github.com/eliottcassidy2000/math/blob/5c9285aa4e2328873380d88a5910595d82818dfd/research/ramanujan_gilbreath_quintic_prime_power_wheel_single_trace_read_20261214.md) uses the deficiency of the nonzero critical branch when it lacks a simple companion. At 2 there is always a simple companion. The [dyadic cubic atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4cadcea873f14601bc6dec4c1054381dd1dd5567/abstract-concepts/gilbreath-cubic-wheel-all-prime-powers.md) suggests retaining the marked even branch instead. Its exact image depends nontrivially on both critical points.

Odd x give exactly one preimage of every even target at each power of 2: F'(x)=x³(5x+4) is odd on odd x, so the mod-2 root lifts uniquely. The full image is exactly the even targets. Write C=256/3125=F(−4/5) in Z₂, and use notation [u]_k for the class u mod 2^k. The marked image F(2Z₂) is the following disjoint union:
```
{0,C}
∪ 2^4 ( [3]_3 ∪ [7]_3 )
∪ ⋃_(t≥3) 2^(4t)[v_t]_4,       v_3=9, v_t=1 for t≥4
∪ ⋃_(j≥1) ( C + 2^(9+2j)[w_j]_3 ),  w_1=5, w_j=7 for j≥2.
```
The three nonsingleton families correspond to source valuations 1, at least 3, and 2 respectively. Their target valuations separate them (4, at least 12, and 8), and within the last family one reads valuations relative to C. Their absolute Haar masses are 1/64, 1/61440, and 1/12288 respectively. Thus the marked image occupies **161/5120 of the even target mass**. By the [short-window lemma](https://github.com/eliottcassidy2000/math/commit/78f02ea7d53ff6ce0ac649e14caca67b2483ab1a), the limiting fraction of free starts attaining the shortest full-image window is its absolute density, 161/10240.

**Outer valuation shells.** For x=2^t u with u odd the normal form is 2^(4t)H_t(u), H_t(u)=u⁴(1+2^t u). At t=1, H_t(u) mod 8 is 3 or 7, and H_t'(u) has valuation 1. Incrementing u by 2^i for i≥2 flips bit i+1 of H_t(u), because the higher Taylor terms are divisible by 2^(i+2). Each odd u-class mod 4 fills its target class mod 8. At t≥3, H_t'(u) has valuation 2 and H_t(u) mod 16 is 9 at t=3 and 1 thereafter. The quadratic Taylor coefficient 6u²+10·2^t u³ has valuation at least 1, so a change by 2^i for i≥2 flips bit i+2 without altering the lower bits. Each mod-16 class therefore fills.

**Nested critical shell.** At t=2 write u=−1/5+h with h even. Expansion gives
```
H_2(−1/5+h)−1/3125 = h²(−2/25 + (4/5)h − 3h² + 4h³).
```
For h=2^j z with z odd, dividing by 2^(2j+1) gives an odd unit congruent to 5 mod 8 if j=1 and 7 otherwise. The normalized expression as a polynomial in z has derivative of valuation 1, since its quadratic coefficient is −1/25 and the remaining coefficients are divisible by 4. The same one-bit argument fills each stated class. Multiplying back by 2^8 gives the critical offsets at valuation 9+2j.

**Replay.** Project the displayed cosets to each modulus 2^e, e=3,…,19, and compare to enumerating all polynomial values, with the even and odd sources separated. All 2,097,136 membership comparisons matched; the marked image has 1,033 targets mod 2^16 and 8,246 mod 2^19. No assertion is made about the primality or consecutiveness of any offset pattern.
