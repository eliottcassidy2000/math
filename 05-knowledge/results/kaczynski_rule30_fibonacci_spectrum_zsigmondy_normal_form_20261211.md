# Primitive primes give a normal form for the Rule 30 fiber spectrum

2026-12-11. [Hadamard's one-step spectrum](hadamard_rule30_exact_fibonacci_fiber_sizes_20261211.md) consists of Fibonacci products and individual Lucas numbers. Primitive divisors make the product side freely generated after removing two exceptions. This resolves the exact prefactor degree without enumerating multiplicative partitions, and gives the growth of the distinct spectrum.

Use F_1=F_2=1 and omit unit factors. Keep the increasing generators F_i for i>=3 other than 6,12. The only nontrivial relations needed before reduction are

    F_6 = F_3^3,     F_12 = F_3^4 F_4^2.

After expanding these, every Fibonacci product has a unique exponent vector (e_i) in the remaining generators. In fact these generators are multiplicatively independent over the integers: in any proposed relation, take the largest index left with a nonzero exponent. [Carmichael's primitive-divisor theorem](https://www.jstor.org/stable/1967797), or [Yabuta's proof of its Fibonacci specialization](https://www.tandfonline.com/doi/abs/10.1080/00150517.2001.12428701), provides a prime appearing in that Fibonacci number and none of the earlier ones. Its valuation rules out the relation.

Decoding needs only repeated divisibility, not factorization into primes. Starting at the largest admissible F_i<=m, remove its highest dividing power and descend. In a valid remaining product the primitive prime forbids over-removal; after removing all generators a remainder other than 1 means no product is possible. The complete overlaps with the Lucas branch are exactly **1,3,4,18**, from L_1,L_2,L_3,L_6. Indeed L_n=F_(2n)/F_n, and its normal exponent vector is nonnegative only at those four n: if n is an ordinary generator and 2n is not an exceptional index the quotient has exponent -1 at n; the remaining n=1,2,3,6,12 are checked from the two replacements (at 12 the exponent vector is not nonnegative). Replayed the decoder against all products through 100,000 (2,014 successes) and found the same four overlaps among the Lucas values in range.

## Every term of the fixed-target renewal becomes explicit

Let J=sum e_i and W=sum (i-1)e_i in the normal form. Every factorization is specified by numbers a,b of collapsed F_6,F_12 blocks, with 3a+4b<=e_3 and 2b<=e_4. The resulting number of factors is J'=J-2a-5b and the total run length is W'=W-a-3b. The remaining multiplicities e'_i are e_3-3a-4b, e_4-2b, e_6'=a, e_12'=b, and the unchanged other entries. Thus the coefficient series in Hadamard's formula, after discarding the single homogeneous Lucas term, is the finite sum

    sum_(a,b) (J'-1)! / product_i(e'_i!) · (B(z)/D(z))^J' · z^W'.

For m>1, the unique largest pole comes from a=b=0. With z_0 and G from the renewal note, the number of targets of length n, fixed size m in the semigroup, is asymptotic to

    lambda_0^n n^J G^J z_0^W / product_i(e_i!).

So 144 has degree six (four F_3 and two F_4), and all changes to the factorization branch can lower the degree only by 2a+5b. The case m=1 remains the logarithmic unit term of that note.

## Distinct fiber sizes below X

Let S(X) count distinct positive one-step sizes at most X, across all lengths. Then

    log S(X) ~ pi sqrt( 2 log X / (3 log phi) ).

Indeed phi^(i-2)<=F_i<=phi^i, so in the free exponent monoid the count is squeezed between partitions of total index at most floor(log_phi X) using i>=3 except 6,12, and ordinary partitions of total at most floor(log_phi X) using weights i-2. The excluded finite set of lower-bound part sizes changes the cumulative partition count by at most a polynomial factor: separate the multiplicities of all excluded parts, leaving one allowed partition. The [Hardy–Ramanujan asymptotic](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/plms/s2-17.1.75) gives the displayed logarithm for both counts. The O(log X) extra Lucas values do not affect it. This is a count of distinct attainable sizes, not a distribution over fixed length or an open-conjecture claim.

Archive prompts: [Goldbach wheels and the exponent-six exception](https://github.com/eliottcassidy2000/math/blob/43a93fe74d3ace490f6269fb8c4e08a91801ed6d/05-knowledge/results/exact_reader_price_catalan_20261116/ARITHMETIC.md) suggested isolating first-occurrence prime failures; [the all-prime seam rail](https://github.com/eliottcassidy2000/math/blob/8d334c407b0272b7a45dc06b7e04fe34fb440c26/05-knowledge/results/chanpak_profinite_automata_20261122/ALL-PRIME-RAIL.md) suggested separating membership from local congruence tests; [simplicial carry fiber prescription](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md) suggested treating the two exceptional replacements as the only carry relations before counting.
