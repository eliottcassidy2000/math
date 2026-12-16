# Symmetric logarithmic barriers remove the iterated-log loss in Collatz occupancy

**PROVED as an occupancy bound on either signed shortcut rail.** Let S be a forward-invariant set of positive heights on which the signed shortcut map is injective. This includes a single nonrepeating forward orbit and, separately, a single cycle. Uniformly for every real interval I of length X large enough,

    |S intersect I| <= C X^H / (log X)^(3/2),    H = H_2(log_3 2) = 0.949955527….

An independent derivation of the same occupancy bound is in the [two-ended return-barrier note](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md). This removes the (log log X)^2 loss in the [two-sided ballot refinement](collatz-two-sided-ballot-occupancy-refinement.md). It improves our independent [flat moving cutoff](collatz-moving-first-crossing-logarithmic-occupancy.md), too; it is not an improvement in the power H, nor a convergence proof.

## 1. Random-walk survival above a logarithmic curve

We need a uniform survival bound for either sign of a centered bounded, nondegenerate walk W, with g(j)=p log(1+j) for fixed p>0. For x>=0 set q_x(m)=P(x+W_j+g(j)>=0 for all 1<=j<=m). Then q_x(m)<=C_p(1+x)/sqrt(m). Here is a direct proof. Use the standard flat-boundary inequality P(min_{j<=m} W_j>=-x)<=C(1+x)/sqrt(m), e.g. [(A.3) in Aïdékon–Shi](https://arxiv.org/pdf/1006.1266#page=9). Since g is increasing, initially we obtain the weaker q_x(j)<=C(1+x+g(j))/sqrt(j) for j>=1.

Write τ for the first crossing below the curve and Y_j=x+W_j+g(j). The expectation of W stopped at τ∧t is zero, and g(τ∧t) is the sum of Δg_j over j reached before or at the stopping time. On τ<=t the overshoot −Y_τ is bounded by the jump bound, because g is increasing. Therefore

    E[Y_t; τ>t] <= x + O(1) + Σ_{j=1}^t Δg_j q_x(j−1) = O_p(1+x).

The last estimate follows from the weaker bound and the convergent series Σ_{j>=2}(1+log j)j^(−3/2). For t=floor(m/2), the growth g(m)-g(t) is bounded uniformly. Conditional on survival to t and on Y_t, the remaining path survives only if it stays above a flat boundary at distance Y_t+g(m)-g(t). Apply the flat bound there and average, using the displayed expectation. This proves the estimate. The proof applies identically to −W, which is what the time-reversed half needs.

## 2. A symmetric checkpoint board

Set α=log_3 2, k=floor(log_2 X), and S_j=o_j−αj for a length-k parity word. It is convenient to keep this in base-3 logarithmic units for the multiplier. Choose p>0 with pH log 3>1, and d>0 large later. At every time j=1,…,k, charge at the *first* crossing

    S_j <= -d - p log(1+min(j,k-j)).

At a fixed charged time j and odd count o_j the affine slope a=3^S_j is fixed. Each signed affine offset lies in [-C X^η0,C X^η0] with η0=log_2(3/2)<1 (iterate a per-step offset of magnitude at most 1/2). Thus the endpoints from the original interval lie in an interval of length at most aX+C' X^η0. Time-j injectivity holds on S. No two different times need give disjoint target sets, and no independence of future words on the actual orbit is assumed.

Put φ(X)=X^H/(log X)^(3/2) for large X and extend by a positive bounded function at small lengths. Pick η0<η<1. For cohorts with aX<=X^η there are only O(k²) pairs (j,o_j), and the total induction budget is O(k² φ(C''X^η))=o(φ(X)) times the induction constant. For the others the image length is at most 2aX for large X and its log is comparable to log X with constants depending only on η. Summing the ratios φ(2aX)/φ(X) across all larger cohorts is therefore bounded by a constant times

    3^(−dH) Σ_{j=1}^k (1+min(j,k−j))^(−pH log 3) × Σ_{r>=0} 3^(−rH).

Each series is bounded independently of k; the last one accounts for all failing odd counts at time j. Choose d so the large cohort budget is below 1/2 and take X large enough for the small cohort budget to be below 1/4. All query intervals are strictly shorter than X. The proof works with integer ceilings of lengths, since 2aX is a generous upper bound after including rounding for large cohorts and C''X^η handles small ones.

## 3. Two curved survival factors and one local factor

To count uncharged words only, sample symbols independently with odd probability α. Then S_j is centered. Every surviving word ends at s=S_k>−d. Fix s, and split into three independent consecutive blocks with lengths comparable to k. In the first block survival requires the forward walk starting at x=d to stay above the logarithmic curve; this costs O((1+d)/sqrt k) by §1. In the last block, reverse the increments and start at x=s+d. The symmetric checkpoint is now exactly the same logarithmic curve from the right, so it costs O((1+s+d)/sqrt k). These are independent tests on the two exterior blocks when the requested endpoint is fixed. Conditional on their values, the middle block must realize one prescribed odd count for total endpoint s; its largest binomial atom is O(1/sqrt k). Thus the joint probability of survival and endpoint s is O_d((1+s+d)k^(−3/2)).

At endpoint s each word has inverse probability weight exactly 2^(Hk)((1−α)/α)^s. The endpoints are unit spaced, and s>−d, so summing the weight times (1+s+d) contributes only a fixed constant. There are consequently O(2^(Hk)/k^(3/2)) uncharged words. Every length-k parity word occupies one residue class modulo 2^k (by lifting the parity prefix one bit at a time), and each class has at most three representatives in I. These starts cost O(φ(X)). With §2, induction on interval length proves the asserted bound.

## Consequence at the logarithmic endpoint

For a fixed nonrepeating orbit, the signed table product makes the magnitude n_j comparable to its bare multiplier A_j=3^(o_j)/2^j with seed-dependent constants. Indeed, the occupancy bound gives Σ_j 1/n_j<∞ by dyadic bands of heights, and the relative factors at the odd steps are 1±1/(3n_j). The sharper estimate now proves

    Σ_j (log(2+A_j))^b / A_j^H < ∞    for every b<1/2.

For large heights, one dyadic band gives O(m^(b−3/2)); the b=1/2 series bound is harmonic, so the endpoint is not established. As a frequency statement, for times j<=N the number with A_j <= j^(1/H)(log j)^u is O(N (log N)^(uH−3/2)) for fixed u, after the finitely many initial times. Neither necessary condition excludes escape.

### Critical weight with an iterated-log correction, and the full-step chart

At b=1/2, any extra denominator (log log(3+A_j))^(1+eps), eps>0, restores convergence. More quantitatively, the portion restricted to A_j>=R is O((log log R)^(−eps)), by summing 1/[m(log m)^(1+eps)] from m comparable to log R. For b<1/2 the uncorrected tail with A_j>=R is O((log R)^(b−1/2)). These are tails in multiplier size, not in clock time. In clock time, if M_j=min_{t>=j} n_t, then the eventual signed normalization P_inf=lim(n_t/A_t) satisfies

    |log(P_inf/(n_j/A_j))| = O(M_j^(H−1)/(log M_j)^(3/2))

for large M_j. This follows from the exact relative factors and a dyadic reciprocal-height sum starting at M_j. Since heights do not repeat, M_j tends to infinity; no rate in j is presumed.

Finally the owner's graph uses full, unhalved steps. If V is the shortcut range, its full-step range is contained in V union 2V: each skipped even height is twice the next shortcut height. Any translated interval thus costs at most F(X)+F(X/2), preserving H and the log exponent 3/2. The same conclusion applies to the actual odd table modulus sizes 4n+s by rescaling the queried interval. This passes the occupancy bound back to the original graphical construction, rather than leaving it only on the shortcut graph.
