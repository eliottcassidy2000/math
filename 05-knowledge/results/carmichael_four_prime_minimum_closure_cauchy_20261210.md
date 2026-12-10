# Carmichael: four-prime minima cannot be insertion-isolated

December 10, 2026. A local result on the [open Carmichael target](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient), extending the [one-prime insertion test](carmichael_minimum_toggle_obstructions_cauchy_20261210.md).

**Theorem.** For a fixed odd part D, if the global minimum odd support is unique and uses at most four primes, it admits a single-prime insertion of cost one. In particular, writing b for its cost, the next occupied support level is b+1. More generally, a unique global minimum with no insertion must contain 3², 7² and 43² in its odd representative and at least two other distinct primes. Exponents and the term “minimum” here refer to the odd representative and the cost v₂(φ), not the size of that representative.

## Exchange test

Write f(p)=(p−1)/2^v₂(p−1), S=supp(u), and R=u/rad(u). Then D=R∏_{p∈S} f(p). To remove A⊆S and add B disjoint from S, form

    R' = R · ∏_{p∈A} f(p) / ∏_{q∈B} f(q).

This is a valid support change exactly when R' is an integer and all its prime factors lie in (S∖A)∪B. Indeed u'=R'∏_{p∈(S∖A)∪B}p is then its unique odd representative. Its change in cost is the sum of v₂(q−1) over B minus the corresponding sum over A. In particular, a present prime with exponent one is deletable if its odd factors f(p) are all in the retained support. The exchange test allows a carry from a removed prime's Euler factor to a retained prime's exponent, rather than requiring prime-power factors to match individually.

## Proof

Assume the global minimum is unique and no unit insertion is possible. Missing 3 can be inserted without odd demand. If present at exponent one, it can be deleted, so it supplies a residual 3. This forces 7, and deletion forces 7's exponent to be at least two. The residual product 3·7 now forces 43 directly (f(43)=3·7); deletion forces 43's exponent to be at least two. Denote the exponents of 7 and 43 by e₇ and e₄₃.

* **e₄₃≥3.** The residual 3·7·43² forces 77659. If the support has at most four primes then it is exactly {3,7,43,77659}, so 5419 is absent. When e₇=2, exchange 7 for 5419, whose odd demand is 3²·7·43. The refund is f(7)=3. This uses the one residual 7 exactly, at least one residual 3 and one residual 43, so the resulting reservoir contains no 7; the cost is unchanged. When e₇≥3, insert 543607, with odd demand 3·7²·43². It is absent in the proposed four-prime support. Either case contradicts the assumptions.
* **e₄₃=2.** If 5419 were absent, exchange 43 for 5419: the refund is f(43)=3·7 and the remaining spend is 3·43, which consumes the unique residual 43. This is again cost-neutral. Thus the only proposed support of size at most four is {3,7,43,5419}. If e₇≥5, insert 14407 with demand 3·7⁴. For e₇=2,3,4, remove both 7 and 43 and add respectively 8429, 58997, 1238917. All three entering primes have cost two; their odd demands are respectively 7²·43, 7³·43, 3·7⁴·43. The refund is 3²·7. Including it, the removed 7 and 43 rows have exactly the needed exponents e₇ and 1. There is enough 3, even in the last case. Thus the two-for-one switch preserves cost and contradicts uniqueness.

The initial squares also occur in the classical Carmichael–Klee argument (see [Ford, The Distribution of Totients, §7.3](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38)). Here the hypothesis is different: we forbid a second support at the minimum and a single insertion at cost +1, but **do not forbid other ways of reaching cost +1**. This does not improve Ford’s lower bound on a Carmichael counterexample or prove global insertion. For the full cost-gap problem, a separate simple switch is available: if 3 has exponent two and 13 is absent, replacing 3 by 13 consumes its one residual 3 and increases cost by one. A counterexample to the gap problem must therefore have 13 in that branch, even though the insertion-only hypothesis does not force it.

## Replay of the finite prime identities

```js
const checks = [
 [3,2,1], [7,2,3], [43,2,3*7], [5419,2,3**2*7*43],
 [77659,2,3*7*43**2], [543607,2,3*7**2*43**2],
 [8429,4,7**2*43], [58997,4,7**3*43], [1238917,4,3*7**4*43],
 [14407,2,3*7**4], [13,4,3]
];
for (const [q, twopart, oddpart] of checks) {
 if (!(oddpart%2) || q!==1+twopart*oddpart) throw Error("factorization: "+q);
 for (let j=2; j*j<=q; j++) if (q%j===0) throw Error("composite: "+q);
}
```

Next question: are any of the five-prime insertion-isolated patterns genuinely globally minimal? A local reservoir that only generates primes already in S does not certify global minimality. The exchange test gives a way to enumerate bounded-exponent repair rows first, then certify the remaining candidate minima against the full inverse-support calculation.
