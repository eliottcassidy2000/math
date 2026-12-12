# The full divisor coupon law at any polynomially sublinear flip radius

2026-12-12. Extends [the two-cut square-root argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797058021239449) and the [uniform all-length coupon formula](https://github.com/eliottcassidy2000/math/commit/bde391ee38b2aba10cd89540b2b35cde133fa5f5). The log-divisor and Dickman corrections hold at every radius **1≤r≤m^(1−ε)** for any fixed ε>0. The method splits the nearby orbits by the *number* of truly short shifts, not by a single cutoff on their gcds.

Use the same conventions: twisted words of length m, ball size V_r, primitive-orbit counts N_d, and Poisson center Λ=(2^(m−1)/(m V_r))(log N_m+x), x fixed. At that center the coverage probability is

    (1+o(1)) exp(−e^(−x)) ∏_(d proper|m,m/d odd)(1−2^(−d))^N_d,

uniformly across m, including when the product tends to zero. It holds also with fixed-size draws.

## Higher falling moments make all but finitely short pairs cheap

Fix an integer J>1/ε with J≥2. Two Hamming balls at distinct centers intersect in at most O(r/m) of one ball. If the center distance is j≥2J−1, their intersection fraction is at most C_J (r/m)^J. Indeed:
* A point at least J shells below the boundary has this cost from the ball-volume ratios.
* At deficit l<J from the boundary, the shell fraction is O_J((r/m)^l). The point must flip at least ceil((j−l)/2) disagreement coordinates to reach the other ball. This threshold is at least J−l and is at least j/4. Apply the (J−l)-th falling moment of the hypergeometric number of disagreement flips. The ratio of its expectation to the falling moment at the threshold is bounded by C_J(r/m)^(J−l): the ratio of the corresponding binomial coefficients in j and the threshold is bounded in terms of J. Multiplying the two costs proves the claim.

For a primitive orbit of size 2d, let b be the number of shifts with center distance at most 2J−2, including the identity. The total row of pair overlaps is at most

    C_J [b r/m + d (r/m)^J] V_r.

The last term is o(V_r), since d≤m and J>1/ε. Consequently for b bounded, the union of balls has volume 2d V_r(1−o(1)). In general Cauchy–Schwarz gives at least 2d V_r/(2+C_J b r/m).

## Many very short shifts imply enough rarity to pay for their overlap

If b exceeds a sufficiently large fixed B_J, project these b shifts to fractions mod d, then divide by d. They are distinct: opposite lifts have distance m, and cannot both be this close to the original. Some adjacent circular gap is at most 1/b. Its difference gives a shift of physical distance at most 4J−4 and gcd at most d/b. Describing the at most 4J−4 errors and one bit per permutation cycle bounds the number of seed words with this property by m^O_J(1) 2^(d/b), for each b,d. Also d≥m/(2J−2) for a nonidentity shift in the original very-short bank, since primitive differences repeat m/d times.

At the coupon center, the ball-volume lower bound gives miss exponent at least c d/(2+C_J b r/m), with an absolute c>0. Dividing the denominator by b gives ≤2/B_J+C_J r/m, which for suitable B_J and large m is small enough that this exponent beats the count term (log 2)d/b by at least half the miss exponent. This margin is Ω_J(m/r) because d is linear in m and b≤2d. It dominates the polynomial census and divisor factors. Thus all orbits with b>B_J are covered with probability 1−exp(−Ω_J(m/r)), allowing polynomial prefactors.

In the other orbits union volume is (1−o(1)) of full. A nontrivial shift at physical distance ≤4r uses at most 4rd/m failed coordinates in the primitive block and forces d≥m/(4r). If its monodromy is even, gcd≤d/3; if odd, each cycle must have an error and gcd≤4rd/m=o(d). Thus the number of remaining near-shift words is at most

    2^(d/3) exp(O((rd/m) log(m/r)+log m)) = 2^(d/3+o(d)).

Their miss probabilities 2^(−(1−o(1))d) beat that census, uniformly for d≥m/(4r)≥m^ε/4. We can therefore discard every remaining orbit with a nontrivial near-shift. Every retained orbit has genuinely disjoint balls.

## Divisor and full-period estimates

Use the new short cutoff R=m^(ε/2) (one may reduce ε to be ≤1/2). Distinct short-period words have distance at least m/max(d,d') by the ordinary-period rectangular grid after removal of the common dyadic twist. This is much greater than 2r; their coverage events are mutually independent in the Poissonized bank. Intermediate proper periods d>R that were retained have exact volume 2d V_r. Their expected misses sum to o(m^(−c_ε)) for some c_ε>0: for R<d≤sqrt m, bound the summand by O(1/d) because m^(d/m)=1+o(1); for sqrt m<d≤m/3 bound it by O(m^(1/3)/sqrt m). Multiply by τ(m)=m^o(1). Very-short-period and near-shift exceptions above have smaller errors.

Only 2^R exp(O(r log m))=exp(o(m)) full orbits can touch any short ball. Remove these from the good full bank with exponentially small total miss probability. Good full orbits have each phase ball meeting at most one ball of another good orbit, and only exp(O(r log m)) neighbors total. In every fixed factorial moment, overlap contributes at most exp(O_t(r)) to an otherwise N_m^(-t) miss probability, and there are exponentially fewer neighboring tuples. This gives the same Poisson(e^(−x)) bulk, independent of the short bank. The short divisor product is m^(−o(1)), so all dropped polynomial/exponential errors are negligible relative to it. Poisson squeezing as before works because V_r=exp(o(m)). The same proof above the coupon center transfers the fixed-core hard-edge powers and primorial Dickman crossover after division of bank time by V_r.

This leaves the subpolynomial gap to truly linear tolerances, where the finite falling-moment cutoff and the rare near-shift census no longer have the same costs.
