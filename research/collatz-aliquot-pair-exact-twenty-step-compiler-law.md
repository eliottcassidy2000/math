# The 20-step Collatz compiler on aliquot pairs

Use exactly the [dyadic–ternary 20-step compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md), not a revised horizon. Its forward miss proportion on odd inputs is

    d=27328/524288.

Its reverse trie accepts 247889 of 531441 residues mod 3^12. None is 0 mod 3; all 177147 residues that are 2 mod 3 are accepted. Thus on uniform ternary units its acceptance is

    ρ=247889/354294;

on one uniform sheet 1 mod 3 it is r_1=2ρ−1=70742/177147. Its guarantees apply without a small-input exception for values at least 25. A receipt is a certified arrow with a smaller positive seed on one end; one receipt for an aliquot partner alone does not certify the original seed.

## Odd p²qr: exact paired, not independent, law

Let N=p²qr for distinct primes >3, and let Y=s(N) be its ordinary aliquot sum, not the nonunit version. Write P=p²+p+1. Then

    N=p²qr,    Y=P(1+q) + [P(1+q)−p²q]r.

This is the same [three-prime F=U+S branch of the double-null aliquot filter](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/aliquot_220_820_double_null_log_zeta_20261209.md). Its multiplicative divisor factor has two even factors (q+1),(r+1), so Y≡−N mod 4. In every pair *exactly one is 1 mod 4*, with a strict two-shortcut descent; hence the two 20-step forward misses are disjoint. Separately, each marginal is uniform among odd residues mod 2^20: fixing p,q makes either map of odd r an odd-unit affine bijection with even constant.

The ternary output N is uniform among units. For Y the coefficient of r is always a unit mod 3. Its intercept is 0 mod 3 except on the quarter of (p,q) addresses with p=−1,q=1 mod 3. Indeed P=0 if p=1, and P=1 if p=−1. On that exceptional quarter the intercept is 2 mod 3, so Y is uniform across the two sheets 0 and 1. Consequently its reverse acceptance is precisely ρ−1/8. The two ternary success events are in general correlated. We need only their marginals, because on the dyadic side *at most one* proof is missing.

Under independent uniform prime unit addresses, the exact fraction where **both** N and Y have their own compiler receipts is

    1 − d(2−2ρ+1/8)
      = 11170384543/11609505792
      ≈ 96.21757156%.

This is also the limiting proportion of ordered distinct prime triples in independent boxes p,q,r≤X, by the fixed-modulus [prime number theorem in arithmetic progressions](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/an-elementary-proof-of-the-primenumber-theorem-for-arithmetic-progressions/4777B9A63C6938A14FA318C1BB593CE4). The CRT independence used is between the dyadic and ternary prime-address banks, not between the two aliquot-paired outputs. This is not a density over integers ordered by the size of the product N.

## The old 20q family: 220 and 820

The [20q aliquot lane](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/aliquot_20q_balanced_log_zeta_20261209.md) has s(20q)=2(11q+21). Strip the exact dyadic valuations from both endpoints. Their odd cores are

    A=5q,    B=(11q+21)/2^u,    u=v₂(11q+21)≥1.

The mod-3 receipts on the cores point to opposite sheets for odd u and the same sheet for even u. The limiting distribution of u over primes is 2^(−u), so opposite sheets occur exactly 2/3 of the time. To compute compiler coverage of **both** odd cores:

* If u=1, q≡3 mod 4; A is uniform on the 3 mod 4 sheet and B uniform on all odd addresses. Their respective forward miss proportions are 2d,d. Exactly one core is always on ternary sheet 2 and the other is on sheet 1, with either orientation occurring half the time and each sheet marginal uniform at high precision. Thus the failure proportion for both receipts is (3d/2)(1−r_1).
* If u≥2, q≡1 mod 4, so A has a strict two-shortcut descent. For every fixed u, B is uniform on odd addresses and on ternary units. The failure proportion for both receipts is d(1−ρ). The two dyadic regimes have equal limiting prime mass.

Averaging gives the exact limiting proportion **1405753289/1451188224 ≈ 96.86912185%**. In passing to the limit one may truncate u and bound the limiting discarded mass by its geometric tail. Cases B<25 have zero limiting proportion, since 11q+21=2^u B for a bounded B gives only O(log X) possible q≤X.

The old balanced pair gives two actual meetings on the same positive Collatz graph:

    220 and its aliquot 284 first meet at 71: 8 vs. 2 shortcuts.
    820 and its aliquot 944 first meet at 29: 8 vs. 13 shortcuts.

In the first example 55 goes below itself to 47 in five shortcuts and then 47→71, while 71 itself has no forward receipt in 20 but has that single-step reverse receipt. The aliquot pair is amicable there; the 820 pair is not. Neither shared divisor type nor a common terminal table by itself tells when either path crossed its own starting mark.

## The ghost-five spill at the compiler horizon

On x=8^k m−5 with m=1 mod 8 and k≥7, the first twenty shortcuts stay in the noncrossing part of the (110)^k ascent. The compiler therefore uses its reverse trie alone. The parameter m ranges freely in the ternary register, so the exact compiler coverage of these roots is 247889/531441, not the unconditioned 98.61%. On the prime-triple subset x=p²qr, the same dyadic guard remains independent of prime ternary addresses and the reverse fraction is ρ. Meanwhile s(x) is 1 mod 4 and has an immediate forward receipt. That does not rule out longer incoming joins at the spill; it locates exactly which register the fixed compiler is using and which seeds still need a different join.

The old [signed 8→9 equifibers](https://github.com/eliottcassidy2000/math/blob/5c7c02f80604e60d0145f623c6cc757cc2cddd8a/05-knowledge/results/simplex_tournament_mod18_20261205/SIGNED-COLLATZ-70-EQUIFIBRES.md) use a different mark, x+1 at the signed −1 return. Here the literal −5,−7,−10 return fixes x+5 and produces 9^k from 8^k with *one* specified history, not binomially many sign-swapped histories. The [square-sum 8–9 endpoint clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) similarly selects endpoint-compatible pairs, but its 343-site orbit labels are separate from the two compiler address banks. The [signed twin aliquot contacts](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/twin_aliquot_signed_contacts_chair44_20261208.md) supply another instance where dropping the mod-3 branch changes the target classification.
