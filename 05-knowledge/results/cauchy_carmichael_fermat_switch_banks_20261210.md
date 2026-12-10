# Three independent Fermat switches in actual totient fibers

Let D be odd and let a(D) be the first occupied grade in the odd fiber: the smallest a for which an odd n has φ(n)=2^aD. Write b_j(D) for the number of such odd n at grade j and M_s(D) for the total number of preimages of 2^sD. This note gives exact fibers of a normalization and uniform lower bounds on later occupied grades. It neither settles [Carmichael](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient) nor improves its classical counterexample size bound.

## An exact positive decomposition

Assume v_3(D),v_5(D),v_17(D)≤1. The relevant triples are

| f | w=v₂(f−1) | prime r | u=v₂(r−1) | φ(r) |
|---|---:|---|---:|---:|
| 3 | 1 | 7 | 1 | 6 |
| 5 | 2 | 11 | 1 | 10 |
| 17 | 4 | 137 | 3 | 136 |

Each r satisfies r−1=2^u f and u≤w. Normalize an odd preimage by dropping each f that occurs exactly once, and replacing f² by its matched r. No f can occur three times under the assumption. If f² divides a preimage, its partner r cannot already divide it: each would debit one f from the odd target. All six labels are distinct, so the order of the three normalizations does not matter. The odd target is preserved and the grade cannot increase.

For an odd base B not divisible by 3,5,17 with φ(B)=2^gD, the complete inverse image of this normalization is given by three independent choices, one per pair (f,r):

1. leave B unchanged in these labels;
2. multiply by f;
3. if v_r(B)=1, replace that copy of r by f².

The third option requires exponent *exactly* one: replacing one copy of r in a higher power would decrease that exponent and change its own odd contribution. Conversely each indicated move is legal, preserves D, and deterministically normalizes back to B. These fibers are disjoint. Therefore the exact odd counting series is

    sum_j b_j(D) z^j =
      sum_B z^g(B) prod_(pairs (f,r)) (1 + z^w + [v_r(B)=1] z^(w−u)).

Converting to M_s multiplies by (2−z)/(1−z): every lower grade gives one two-power lift and the exact grade gives two. This is an identity of nonnegative series and a disjoint decomposition of actual integers, not just a congruence or a formal roster.

## A uniform bank beyond the narrow squarefree case

Put A=v_3(D). Assume v_5(D),v_17(D)≤1. Suppose that either A≤2, or A≤4 and at least one of 7,13 does not divide D. For every D in this range with an occupied fiber there is a bank of eight distinct odd preimages at grades a(D),a(D)+1,…,a(D)+7, one per grade.

Start with any minimum odd preimage. It contains neither 5 nor 17: a first power could be deleted and a square could be replaced by 11 or 137 at strictly lower grade. If it omits 3, multiply by 3 for the grade-one step; if it contains 3 to the first power, it was not minimal. Otherwise write 3^(t+1) for its exact power of 3, t≥1.

* If 7 is absent, multiply by 7/3. Comparing prime-power totients gives ratio 2 and keeps the odd target.
* If 7 is present, t≥2, and 19 is absent, multiply by 19/9, likewise of ratio 2. If 19 were present as well, then A≥t+1+2≥5, impossible.
* If 7 is present and t=1, replace the entire factor 9 by 13 if 13 is absent; again the ratio is 2. If 13 is present, then A≥3. In the extra range A≤4 and 7∤D or 13∤D, at least one of 7,13 must occur exactly once, and 19 cannot be present (which would give A≥5). Replace 9 together with that whole 7 or 13 factor by 19. The odd target is unchanged and the grade drops by one or two, contradicting minimality.

Thus the two base preimages at grades a and a+1 exist and omit both 5 and 17. Independently multiplying by 5 and 17 supplies weights 2 and 4, giving exactly one constructed base at each of the eight grades. If also 257 and 65537 do not divide D, neither minimum nor its chosen grade-one neighbor contains either: neither is introduced by the switches and a first power at a minimum is removable. Adjoin them freely for weights 8 and 16 to make a bank of 32 grades instead.

For either bank length L, at surplus δ=s−a≥0 this proves

    M_(a+δ)(D) ≥ δ+2   when 0≤δ<L,
    M_(a+δ)(D) ≥ L     when δ≥L.

In particular the two-preimage grade, if there is one, must be the first. Pure powers of two attain δ+2 through δ=31, and attain 32 at δ=32: the next Fermat number is composite (641 divides 2^32+1). Unlike the earlier mirror formula, this bound covers arbitrary other odd exponents, and the exact normal form covers in particular every squarefree odd target.

## Checks and boundary

A separate direct totient sieve matched all 33,688 odd preimages with φ≤100,000 in the exact normal-form domain, in 15,021 disjoint normalized classes. The finite range is complete: if odd n has φ≤100,000, there can be at most six odd prime factors (the first seven p−1 already have product 1,658,880), and n/φ(n) is bounded by the product p/(p−1) over six smallest odd primes, which is <3. For a check independent of the inverse model, sieve φ on odd n through 300,000, normalize each eligible n, and replay every listed reverse choice while retaining φ≤100,000.

For the mixed-switch search, the [marked-footprint criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796912458760139) eliminates two-row targets when looking for a *necessary* mixed grade-one change. The same odd sieve through 6,000,000 verifies 68,601 unique minimum odd fibers with first grade value 2^aD≤1,000,000: 68,405 allow inserting 3 and the other 196 allow inserting 7. None of the 196 passes the marked necessary gate (3·7·13 divides D when v₃(n)=2, or 3·7·19 divides D when v₃(n)≥3). Completeness even at the next grade follows from n/φ(n)<3 for odd n with φ(n)≤2,000,000, using the product for the first seven odd primes. This is numerical only. The exact bank above does not classify fibers where both pinned labels 7 and 13 survive at the cusp; that is a practical next calculation.

The seminar's distinguished-duplicate decomposition, exact same-card blind bias versus third moment, geometric versus summed trace kernels, and independent block composition all suggested keeping an actual normalized base and its local choices separate. The transfer quotient and curved descent discussions warn against treating unmarked local agreement as a common global object. Their mathematical results are not used as totient premises. Three fresh archive draws: [marked twin-prime square switches](https://github.com/eliottcassidy2000/math/commit/4bda6b8177bfb13ce051f55a8d6ca182ea0e0c88) give the model for comparing the square with its alternate carrier; [ternary pairwise-probe replay](https://github.com/eliottcassidy2000/math/commit/25fd00ca0dffea125a333aa0e950e3d88923e84c) suggests making the exact reverse choices independently checkable; [first-edge tournament seam](https://github.com/eliottcassidy2000/math/commit/4974109349a99780bfad170227603a51df575151) suggests retaining the older core and not demanding the preservation of marks that the next move replaces.
