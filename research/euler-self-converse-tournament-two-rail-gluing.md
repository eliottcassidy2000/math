# Adding the central fixed point: two precise self-converse congruences

Write s_n for the number of self-converse unlabeled tournaments. The [Harary–Palmer converse enumeration](https://doi.org/10.1112/S0025579300003910) is a second read of the odd divisor diagram. For m≥1 the two rails satisfy

    s_(2m+1) ≡ 2 s_(2m)    (mod 2^(m+3)),  m odd;
    s_(2m+1) ≡ 4 s_(2m)    (mod 2^(m+7)),  m even.

In particular for odd m the two valuations are m−1 and m exactly. These compare the self-converse piece in the tournament tiling metagraph, not the total A000568 count.

## Why the converse diagram uses doubled cycles

The coset version of Burnside counts self-converse classes by (1/n!)Σ_g #Fix(g followed by converse). Indeed a labeled self-converse tournament has exactly |Aut(T)| anti-automorphisms, and summing over its n!/|Aut(T)| labelings contributes one. A permutation which reverses a tournament must have only even cycles, except for at most one singleton: an odd cycle of length at least three would give a fixed orientation contradiction on a directed orbit of consecutive pairs. Furthermore each even length is 2a with a odd. The antipodal pair returns with ends swapped at step a, so reversing a times must be odd for consistency. These conditions suffice: every other pair orbit has even length and returns with its ends in place. The singleton exists exactly when n is odd and its edges to each doubled cycle contribute one free bit.

For the half-partition λ=(a₁,…,a_k) of m into odd parts, write E for the ordinary tournament pair-orbit count (m−k)/2+Σ_{i<j} gcd(a_i,a_j), and z_λ=∏_a a^(m_a)m_a!. Doubling every cycle gives Σ_i a_i within-cycle orbits and 2 gcd(a_i,a_j) between cycles. Its centralizer denominator is 2^k z_λ, so

    s_(2m+ε) = Σ_(λ odd partition of m) 2^(2E+ε k)/z_λ,   ε=0,1.

Thus the ordinary divisor exponent is doubled, but the central singleton multiplies each summand by 2^k, not a universal 2. Only at fixed low precision can it be replaced by a universal power.

## Extracting the two congruences

The 2-adic valuation of the denominator z_λ is at most k−1: all a_i are odd, and v₂(∏ m_a!)≤v₂(k!)≤k−1. Also 2E≥m−k+k(k−1)=m+k²−2k.

For odd m, k is odd. The k=1 term cancels exactly in s_(2m+1)−2s_(2m). Every other term gains one factor of two from (2^k−2); at k≥3 its valuation is at least m+k²−3k+2≥m+2. At k=3 with three distinct parts the denominator is odd and the valuation is at least m+4. If at least two entries repeat and that common entry is ≥3, the pair with repeated entries has gcd≥3 and gives four more powers. The only remaining potentially lower term is (1,1,m−2) for odd m≥5 (or (1,1,1) for m=3). Its valuation is exactly m+3: the loss in the denominator is one bit, not k−1=2, and the numerator has at least m+4. Thus the first congruence holds. The k=1 contribution on the even rail is 2^(m−1)/m, and all k≥3 terms are more divisible by two, proving the odd-m valuations.

For even m, k is positive even. The k=2 terms cancel exactly in s_(2m+1)−4s_(2m). For k≥4, (2^k−4) has valuation two, giving at least m+k²−3k+3≥m+7. This proves the second congruence. The ordinary and converse rails therefore use the same relative phase counts differently: the fixed central vertex first sees how many simultaneous odd-cycle tracks the retained permutation carried.
