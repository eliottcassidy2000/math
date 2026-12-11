# Moving expensive tail for actual Artin failures

Let p be uniform among primes in [X,2X] congruent to 5 mod 8, and let

    B(p)=sum_(q odd prime, q|I(p)) log(q)/q,
    I(p)=(p−1)/ord_p(2).

This marks actual failures of the [fixed interval bank](https://github.com/eliottcassidy2000/math/commit/35db743d6f858ac74a80f213d4836c5bbc165469), not all eligible gates. Unconditionally, if u→∞ with e^u=o(log log X), then

    −log P(B(p)≥u) ~ 2C e^u,       C=5.361023272… .

The constant is the one in the [limiting failure law](https://github.com/eliottcassidy2000/math/commit/6b47b8560c65f0f7fe69534264f766f402d06ce7). This uses a small Kummer Chebotarev range for the leading moment, an intermediate Brun–Titchmarsh majorant for eligibility only, and a deterministic divisor estimate in the final range. The eligibility bound by itself would give only the one-shore coefficient C, rather than 2C.

## Uniform small Kummer estimate

For odd squarefree d≤D=(log X)^(1/100) uniformly,

    P(d | I(p)) = (1+o(1))/(d φ(d)).

Use the Galois field L_d=Q(ζ_(8d),2^(1/d)), of degree 4dφ(d), with log |disc L_d|=O(d² log(2d)). The latter follows from the cyclotomic discriminant and the relative discriminant dividing the discriminant of x^d−2. The Frobenius condition is a singleton: it fixes the splitting field of x^d−2 and restricts to exponent 5 on ζ_8. Their fields are disjoint by the valuation degree argument in the fixed-interval proof. The singleton is central because its two restrictions are invariant under conjugation.

In the [Lagarias–Odlyzko theorem](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf#page=5), the condition log X≫n(log |disc|)² holds comfortably in this range and the exponential error is smaller than the main term uniformly. The potential exceptional zero comes from a quadratic subfield (Stark's normal-field theorem, also quoted there). The odd-order Kummer kernel is killed by every quadratic character, so such a subfield lies in Q(ζ_(8d)) and has conductor ≤8d. Siegel's bound, even with the fixed exponent 1, makes Li((2X)^β) negligible uniformly here. The argument is unconditional; constants need not be effective. Apply the estimate at X and 2X and normalize by the usual prime count in the fixed class. The case d=1 is exact as a conditional statement.

## Positive moment expansion, three ranges

Put Y=(log X)^2. The weight of omitted divisors q>Y is at most log(2X)/Y, since their log sum is at most log(p−1). Write w_q=log(q)/q, a_q=exp(t w_q)−1, and a_d=product_(q|d)a_q for squarefree d built from odd q≤Y. The truncated exponential moment is exactly

    sum_d a_d P(d | I(p)).

1. On d≤D, the small Kummer estimate bounds this by 1+o(1) times the full independent model moment exp(K(t)), with K(t)=t(log(t/2)−log C−1+o(1)).
2. On D<d≤X^(1/3), use eligibility p≡1 mod d and Brun–Titchmarsh, giving O(1/φ(d)). Rankin with exponent 1/4 gives the upper bound

       O(D^(−1/4) product_(q≤Y)(1+a_q q^(1/4)/(q−1))).

   The logarithm of the product is at most t log t+O(t): up to 4t each summand is at most t w_q (the extra multiplier is at most one), and above 4t use a_q≤t w_q q^(1/4) to get O(sqrt(t) log t) by summing over integers. Hence this whole range divided by exp(K(t)) is O(exp(−log D/4+O(t)))=o(1) for t=o(log log X). Comparing to the main moment, rather than bounding the middle as an absolute error, is what permits this range.
3. On d>X^(1/3), discard probability altogether. Rankin with exponent 1/(2 log Y) bounds the contributions by exp(−log X/(6 log Y)+O(t log Y)), since q^(1/(2 log Y))≤exp(1/2) and log(1+c a)≤c log(1+a) for c≥1. This is negligible.

Take t=2C e^u in Chernoff and restore the discarded weight, which costs only O(t/log X)=o(1) in the exponent. This proves the lower bound on negative log probability.

## Matching witnessed lower bound

For fixed η>0 put z=C exp(u+η) and d=product_(3≤q≤z) q. This fits d≤D because log d~z=o(log log X). The event d|I(p) forces B(p)>u eventually, and the small Kummer estimate gives its conditional negative log probability log(dφ(d))+o(1)~2z. Let η↓0. This lower witness forces actual power residues, not just a progression.

The theorem rules out neither an escape of very large failed gates on the empty fibre nor Artin exceptions. It applies to a large **positive** budget, where many small failures can be deliberately forced.
