# The divisor coupon law at every fixed radius fraction below one half

2026-12-12. Completes the sparse-shift step left in [Euler's dense-band argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797058557292579), using [Shannon's exact periodic core theorem](https://github.com/eliottcassidy2000/math/commit/d5aee6d9c9c5b663446531e1a075af6388cf35e8), the [log-distance clustering](https://github.com/eliottcassidy2000/math/commit/7b59f8bff6662f59d085828343400e221bb961d7), and the [short-bank coupling](https://github.com/eliottcassidy2000/math/commit/f6cc6d52b18c0a06d7c48211ec90361b42a17f23).

**Theorem.** Fix 0<α<1/2 and r=floor(αm). For iid uniform length-m root words, at bank size
    Λ = [2^(m−1)/(m V_r)] (log N_m+x),
full coverage of the twisted classes within radius r has probability
    (1+o(1)) exp(−e^(−x)) ∏_(d proper|m,m/d odd)(1−2^(−d))^N_d.
This is uniform in the integer length m at fixed α,x, for either Poissonized or fixed-size draws. In particular it does not require bounded odd part or α small. V_r is ordinary Hamming ball volume; N_d counts primitive twisted orbits of size 2d.

## 1. Two separate overlap bounds

Let ρ be any fixed number strictly between 2α and one. The ratio of intersection of two distinct radius-r balls to V_r is at most ρ for large m. Indeed that ratio decreases with center distance: change one differing coordinate into a common coordinate and, with all other bits fixed, the number of allowed choices for the remaining bit does not decrease. If the two other-coordinate distances both equal r, that change goes from zero to one allowed choice; all other counts are unchanged. At distance one the ratio is V_(r−1)/V_r plus the outer-shell fraction times r/m, tending to α/(1−α)+(1−α/(1−α))α=2α. This is a strict gap even close to half radius.

Let λ=2 sqrt(α(1−α))<1. For distance u the same intersection ratio is also ≤C_α λ^u. For a uniform first-ball flip set of size W, with deficit J=r−W, intersection requires at least (u−J)/2 hits in the disagreement set. The conditional hypergeometric moment is dominated by Bernoulli(α). At tilt log((1−α)/α) this costs λ^u times exp(J log((1−α)/α)/2). The latter has bounded mean by the geometric shell ratio ≤α/(1−α). These are exactly the distinct roles of the two bounds: strict deficit at small distances and summability at large distances.

## 2. A sparse shift inequality without a small-α constant

Set R=m^(5/12) and consider a nonshort type-d word with d>R. Let K_j count shifts of physical distance ≤2j, including identity. Choose λ²<a<λ, J_max=C_α log m sufficiently large, and a fixed band index j_0 sufficiently large (depending on α). Define

    K_* = max(K_(j_0), max_(j_0<j≤J_max) K_j a^j).

If S is the sum of all nonidentity ball-overlap ratios in a row of this orbit, then

    S ≤ ρ(K_(j_0)−1) + η K_* + O(m^(−3)),

where η can be made arbitrarily small by increasing j_0. Indeed for short bands use only the bound ρ, while after j_0 sum the geometric majorant C_α Σ_(j>j_0) K_j λ^(2j), and above J_max use 2m times the direct geometric bound. Choose η<(1−ρ)/8. If K_*≥2, this gives

    1+S ≤ (1−δ_α) K_*

for some δ_α>0, because 1−ρ is at most (1−ρ)K_*/2. This comparison—not an estimate of the form C a^j<1 in *every* band—removes the small-α requirement.

Call a band dense when K_j>d/(C j a^j log m), with C a sufficiently large constant depending on α. Suppose for now that no band is dense. If K_*≥2, choose a winning band j, interpreting j=j_0 if the first term wins. The K_j fractions modulo d are distinct (opposite words cannot both be this close), so two have circular gap ≤1/K_j. Their difference has gcd ≤d/K_j and at most 4j physical discrepancies. Specifying this shift, its errors and one bit per permutation cycle gives at most 2^(d/K_j) exp(O(j log m)) words. On the other hand Cauchy–Schwarz gives neighborhood volume at least 2d V_r/(1+S). The negative log miss probability therefore exceeds (log2)d/K_* by a fixed multiplicative factor. This beats (log2)d/K_j since K_j≥K_*, and the remaining margin beats the error census by the not-dense bound: d/K_*≥C j log m for a far winner, and at least C a^(j_0) j_0 log m for the first winner. Increase C to pay polynomially for all choices of d,j,K_j. These misses are negligible even relative to the short-period product.

If K_*<2 then K_(j_0)=1 and 1+S≤1+2η+o(1). Any nonshort word with a shift within distance O(log m) lies in the primitive-block census 2^(d/3+o(d)): either the signed permutation has positive monodromy and its number of cycles is ≤d/3, or its negative cycles each require a defect and there are only O(log m) of them. The miss exponent for this nearly full-volume orbit beats that census. After these exceptions are removed, all retained internal phase distances exceed C'_α log m with C'_α as large as necessary (set the near threshold below 2J_max). Each retained orbit has volume (1−O(m^(−3)))2dV_r.

## 3. Dense bands use the already-paid short coupon

If K_j>d/(C j a^j log m), then K_j≥d/O_α(log m). The physical distance bound compresses to at most floor(2jd/m) errors on the primitive block. For d>R this K_j exceeds the polynomial threshold in Shannon's exact-core theorem. The close shifts are the stabilizer of a core whose primitive period is at most d/K_j=O_α(log m), and the physical defect support has size h≤j.

Given one radius-r hit on the core, the error set stochastically contains iid Bernoulli p sites except with exponentially small probability, for any fixed p<α sufficiently close to α. This follows by the shell-volume ratio and coupling both subsets by a uniform permutation. Choose p with λ_p=2sqrt(p(1−p))>a. The stabilizer permits at least K_j/h² disjoint translates of the defect support (a fixed support excludes at most h² other translates). Each trial hits at least half its positions with probability ≳_p λ_p^h/sqrt(h+1), by the central binomial mass. Such a hit repairs the descendant at the same radius. Because h≤j, expected successes among the disjoint trials are ≥d/polylog(m) from λ_p>a and the dense-band threshold. Failure is stretched exponential. There are only exp(O_α(log²m)) marked short cores and logarithmic-defect patterns involved. At the coupon time the expected number of bad Poisson hits or fixed-bank hits among all these pairs is still stretched-exponentially small. Thus, when the short coupons are covered, the dense exceptions are covered as well except for a negligible probability.

## 4. Assemble short, intermediate, and bulk classes

For all periods d≤R, distinct physical short lifts are at distance ≥m/R by the common-twist period grid. The exponential ball-overlap bound lets one delete and independently refill all their shared Poisson sites at total probability cost exp(O(R)−Ω(m/R)). Thus the short periods have the exact-hit occupancy factor with bank size divided by V_r, to a negligible relative error. Its replacement by ∏(1−2^(−d))^N_d over all proper d uses the known reciprocal-divisor estimate; it is m^(−o(1)). Ordinary retained intermediate periods d>R have negligible total misses by the same divisor tail and nearly full volume.

For retained full orbits, use the close graph on classes where some pair of centers has distance at most L=C''_α log m, choosing the internal separation threshold above 2L. There is at most one close partner per ball in another orbit. Thus any close pair of full neighborhoods overlaps by at most ρ+o(1) of one full volume; pairs beyond the graph have exponentially small in L overlap. Cluster fixed factorial-moment tuples by the close graph. Its degree is exp(O(log²m)). A nonsingleton component increases the miss exponent beyond its one-anchor cost by a fixed positive fraction of m, since it supplies two neighborhoods with overlap fraction bounded below one. Different components have negligible overlap. Tuples with singleton components alone give the independent Poisson(e^(−x)) factorial moments; all clustered tuples vanish.

To condition correctly on short coverage, discard retained full classes with a center within sqrt(m) of a short center. There are only exp(o(m)) such classes and their individual miss rate is exp(−Ω(m)), so none affects the result. For any fixed tuple of the remaining full classes, its union of neighborhoods B intersects the short-ball region in Poisson intensity exp(O(R)−Ω(sqrt(m))). Conditional on the tuple being missed, the short process is simply the original short process with B deleted. Its coverage probability changes by at most that intensity, negligible even relative to the short product. Hence the same factorial moments hold conditional on short coverage. Dense repairs and the sparse exceptions already have negligible errors. Fixed-size banks follow by a Poisson squeeze because λ is exponential in m at any fixed α<1/2, and its √λ noise is much smaller than the coupon window λ/m.
