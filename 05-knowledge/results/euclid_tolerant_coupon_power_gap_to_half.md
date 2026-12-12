# Divisor-corrected coupon coverage at a power gap from half radius

The fixed-fraction [coupon proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797058601485309) can be made quantitative as θ approaches 1/2. Using [Shannon's exact periodic-core lemma](https://github.com/eliottcassidy2000/math/commit/d5aee6d9c9c5b663446531e1a075af6388cf35e8), the same full relative law holds uniformly for
```
r ≤ m/2 − m^(99/100).
```
This is far from the [Poisson bank-count obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797058618492849) near a central-limit gap; the exponent 99/100 is a sufficient bound, not a proposed threshold. Both fixed-size and Poissonized banks have the unchanged center and divisor product. The new steps are an exact near-shift count that includes the identity, an adaptive logarithmic distance cutoff at each primitive period, and a miss-weighted short/bulk independence comparison.

Let v=V_r/2^m, with V_r the radius-r ball volume, and set Λ=(log N_m+x)/(2mv). Use the existing [small linear radius theorem](https://github.com/eliottcassidy2000/math/commit/b9bb9cdcbb2f30b00cdd7d945b966c95e9ec93d9) below a fixed radius fraction, so in this proof θ=r/m is bounded below by a positive absolute constant. Put η=1/2−θ≥m^(−1/100), λ=2sqrt(θ(1−θ)), and R=m^(1/4). All logarithms are natural unless indicated.

## Overlap with exact constants at the sparse boundary

The maximum intersection ratio for two distinct centers is at distance one, and is 2 V_(r−1)^(m−1)/V_r^(m) = 2E[W]/m ≤ 1−2η, for W the weight of a uniform ball point. To see monotonicity, pass from separation j to j+1 by turning a common bit into a differing bit. The intersection size decreases by the number of points on both outer shells of radius r in the remaining m−1 coordinates. Thus no bounded-angle approximation or asymptotic error enters this near bound.

At arbitrary distance j, write deficit ℓ=r−W. Its tail is bounded by a geometric progression of ratio at most θ/(1−θ). At that shell the overlap test needs (j−ℓ)/2 hits on the disagreements. The factorial-moment bound for a uniform W-subset gives the binomial exponential-moment upper bound at density θ. Tilting at log((1−θ)/θ) yields at most λ^j ((1−θ)/θ)^(ℓ/2) conditionally. Summing the deficit bound gives Cη^(−1) λ^j uniformly. Also |log λ| is comparable to η² in our range.

## Sparse or dense close shifts, at their own period scale

For each half-period d>R, set L_d=ceil(3 log d/(2|log λ|)). Let K be the number of *nonidentity* shifts within physical distance L_d. The remaining shifts have total intersection ratio O(η^(−1)d^(−1/2))=o(η). Hence Cauchy–Schwarz bounds the orbit volume from below by fraction 1/(1+(1−2η)K+o(η)) of 2dV_r.

If K≥1, project the K+1 shifts **including identity** onto the circle mod d. Those projections are distinct because a complementary pair is too far to be close. The closest pair gives a nontrivial signed difference of distance ≤2L_d with gcd at most d/(K+1). A signed word is determined by its disagreement mask for that shift and one bit per permutation cycle, so the count at this exact K is at most
```
2^(d/(K+1)) · exp(O(L_d log m)).
```
The forcing exponent from the volume is larger than (log 2)d/(K+1) by Ω(η d/(K+1)), uniformly. This follows directly from subtracting the two denominators: the numerator is 2ηK−o(η). For K≤dη³/(B log²m), a sufficiently large fixed B makes that surplus pay the O(L_d log m) mask cost and every polynomial union bound. In this range the actual loss probability from all such classes is polynomially small.

For K>dη³/(B log²m), use the exact-core lemma on the length-d primitive word, with radius floor(L_d d/m) (physical disagreements are repeated m/d times). Its strict threshold holds since dη^11≫log^6 m. The core has half-period e=d/(K+1)=O(η^(−3)log²m)<R. Its physical distance to the original word is h≤L_d/2. A hit on that core has a typical flip mask containing a Bernoulli subset of parameter θ−cη, with failure exp(−Ω(η²m)); here c>0 is an absolute sufficiently small constant. In one disjoint translate of an h-defect support the chance of at least half flips is at least c_1 (λ')^h/sqrt(h+1), by the central binomial term, where λ'=2sqrt((θ−cη)(1−θ+cη)). Choose c with |log λ'|/|log λ|≤16/15 throughout the relevant interval. Then (λ')^h ≥ c_2 m^(−4/5). Half the defect support suffices for the translated descendant to be at distance ≤r from the same root.

There are at least (m/e)/h² disjoint translates in the physical core stabilizer. The expected number of Bernoulli successes is at least m^(1/5)η^8/polylog(m), which under η≥m^(−1/100) dominates m^(0.11) for sufficiently large m. This pays for *all* possible cores and O(η^(−2)log m)-defect supports, whose total count has log O(η^(−3)log² m). Thus, except for a stretched-exponentially small probability, any actual short core hit simultaneously repairs its assigned dense descendants. This step uses the physical m/e translations, even when the original defective class had proper period.

## Good intermediate periods and factorial moments

When K=0 the volume fraction is 1−o(1). Discard also classes with any nonidentity internal shift within L'_d=ceil(20 log d/|log λ|). Their broad mask census costs 2^(d/3)exp(O(L'_d log m)): even monodromy forces order at least three, while odd monodromy needs a defect on every cycle. The volume exponent pays it easily. The remaining good classes have internal union volume (1+O(η^(−1)d^(−19)))·2dV_r. The intermediate d<m miss sum is polynomially small by the usual exact-volume bound O(m^(d/m)/d) per divisor. In full period the number left is (1−o(1))N_m, since every internal close class already belongs to the broad census.

Join full classes when any centers lie within L'_m/2. The degree of this proximity graph is exp(O(η^(−2)log² m)). One ball can be this close to at most one center from a second good class, by their internal separation. Thus a pair of classes has union volume at least (1+2η−o(η)) class units. All far-pair intersections are negligible even after multiplication by m in the Poisson exponent. A fixed t-tuple with g near components and a nonsingleton component has count at most N_m^g exp(O_t(η^(−2)log²m)); keep one orbit per component and two from one nonsingleton component in the union bound on miss probability. Its extra exponent Ω(η m) beats the neighbor count. Fully apart tuples give the unchanged Poisson(e^(−x)) factorial moments.

## Short/bulk independence without an exponential union bound over sites

Short centers are exp(O(R)) in number, separated by at least m/R², so their total shared Poisson intensity is exp(O(R)−Ω(η²m/R²))=exp(−m^Ω(1)). Trim and restore their volume by independent increments to get the short product, of size m^(−o(1)). For full good classes remove the exp(o(m)) classes coming within sqrt(m) of a short center; these miss with exponentially small total probability.

For each remaining full class, now delete its overlap with the *original* short union. The deleted intensity w_i is at most O(m)exp(O(R)−Ω(η² sqrt(m)))=exp(−m^Ω(1)), uniformly in i. One must **not** sum the overlapping-site intensities over all exponentially many full classes. Rather, the deletion changes a full-class miss indicator only if that class has no points outside the short union and at least one point in the overlap. Under Poissonization those two counts are independent. The probability is at most O(N_m^(−1))w_i; summing this over the whole bulk costs only exp(−m^Ω(1)). The deleted bulk is exactly independent of the short bank. Its volumes and factorial moment estimates change by o(1) in their Poisson exponents.

Combine with dense repair on the short coverage event, discard the polynomial errors relative to its size, and convert the short factors at the exact center to (1−2^(−d))^N_d as before. Finally v≤exp(−2mη²) and mη²≥m^(98/100), so Poisson means at x±exp(−m^c) for a small c>0 differ by much more than their count standard deviations. Standard monotone bracketing gives the same relative law at fixed sample size. This proof concerns twisted coupon coverage only, not adaptive rectangles, a sharp central-window threshold, or physical single-seed randomness.
