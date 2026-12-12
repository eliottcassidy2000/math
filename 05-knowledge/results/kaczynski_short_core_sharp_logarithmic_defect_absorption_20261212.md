# A short-period hit absorbs a sharp logarithmic defect fan at linear radius

2026-12-12. Quantifies the one-hit mechanism behind [Shannon's single-flip repair](https://github.com/eliottcassidy2000/math/commit/fa6776d0caaddf15c179bcea62530e8ba431c91c) and [Euler's ancestor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797058394103069). Here the number of allowed defect bits has an exact leading threshold, with a Bernoulli relative-entropy constant rather than the cost of requiring the entire defect pattern to appear.

Fix 0<α<1/2, r=floor(αm), and a core word x of primitive half-period d in the length-m twisted cube, with M=m/d≥m^δ for a fixed δ>0 (so M is odd). Draw Y uniformly from the physical Hamming ball B_r(x), and put

    I_α = D(1/2 || α) = −(1/2) log(4α(1−α)).

For any fixed ε>0, with probability 1−o(1) this *one* Y is within twisted distance r of **every** defect of x on at most (1−ε)log M/I_α coordinates. Conversely, for any prescribed defect pattern of size e∼c log M with c>1/I_α, the probability that this one hit covers its class tends to zero. The converse includes all twisted alignments, not only stabilizer shifts. Thus the leading logarithmic boundary is sharp for one-hit absorption.

## The simultaneous lower-radius fan

The stabilizer of x has order M, acts freely on the physical positions, and translates any defect support A of size e. At least M/e² of these translates are disjoint, greedily: one selected translate excludes at most e² choices, one for each pair of intersecting coordinates. Let E be the flip set taking x to Y and q=|E|≤r. A translated defect is covered as soon as |E∩A'|≥ceil(e/2), because its distance becomes q+e−2|E∩A'|.

With exponentially high probability q≥(α−δ')m for any fixed δ'>0, by consecutive shell-volume ratios. Given such q, couple its uniform q-subset from below with iid Bernoulli p sites, where p<α−δ' is fixed and close to α. Indeed take a uniform permutation and use its initial Bin(m,p) positions; this random initial segment is the Bernoulli set, and fails containment with exponentially small probability. Among the disjoint translates each test then independently succeeds with probability at least c_p(e+1)^(-1) exp(−I_p e), by the binomial mass at ceil(e/2). Choose p sufficiently close to α that I_p(1−ε)<I_α. Thus for any e in the specified range the failure is exp(−M^η/polylog(m)) for some η>0, plus exponential errors. A union bound over at most m^O(log m) defect supports proves simultaneous coverage.

## Sharpness for a prescribed larger defect

Let Y again be uniform in B_r(x). With probability 1−o(1) its radius deficit r−q is at most sqrt(log M), by the geometric shell tail. For any fixed support transform under the stabilizer, overlap of its e coordinates with a uniform q-set is hypergeometric. The chance of reaching (e−(r−q))/2 is at most exp(−I_α e+o(e)): the exponential moment of sampling without replacement is bounded by the corresponding Bernoulli one, and the requested proportion tends to 1/2 while q/m≤α. Union over at most M translates; because c I_α>1 this chance vanishes.

For a twisted shift outside the stabilizer, the shifted core is at distance at least M from x, since its primitive discrepancy repeats M times. Its perturbed center is therefore at distance at least M−e. Uniformly at radius r=floor(αm), two balls whose centers have distance j have overlap ratio O_α(exp(−c_α j)). To prove the bound for any fixed α<1/2, take a small θ>0 with (1−θ)/2>α. At a radius deficit ≥θj use the geometric shell bound. Otherwise membership in the second ball requires hitting at least (1−θ)j/2 disagreement coordinates; the hypergeometric Chernoff bound is exponential in j. Thus the aggregate probability of a hit via any of the other ≤2m alignments is negligible when M≥m^δ.

## Consequence for the short-period part of the coupon bank

Fix β<1/2 and take all cores with d≤m^β. If c I_α<1−2β, their entire c log m defect fans are covered with the same probability as the cores themselves, up to a stretched-exponentially small additive error, for banks at the bounded coarse coupon times Λ=O(2^m/V_r). Indeed the preceding disjoint-translate argument has failure exp(−m^(1−β−c I_p+o(1))) per defect, and choose p close enough to keep this exponent larger than β. There are at most exp(O(m^β)) marked short centers and m^O(log m) candidate defects per center. The mean count of bad hits in the Poisson bank is therefore negligible; the same union estimate holds for fixed sample size. A hit can be taken at any lift of a core since shifting the entire situation preserves the argument.

Base neighborhoods have negligible shared intensity even at linear r: distinct short words have distances at least m^(1−β) by the period grid bound, and the exponential overlap estimate beats the exp(O(m^β)) census. Their Poisson occupancy thus decouples just as in the sublinear proof. This isolates and measures exactly the portion of a near-periodic exception bank that is already paid by shorter marked cores; it does not by itself describe all primitive exceptions or the largest linear tolerance for the full coupon law.
