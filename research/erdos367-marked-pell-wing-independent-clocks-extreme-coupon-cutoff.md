# The marked Pell wing has independent exponential clocks, extremal polylogarithms and a coupon-collector cutoff

Extend [Shannon's varying-ratio marked Pell first-hit moment transfer](./shannon-erdos367-marked-pell-first-hit-unbounded-moment-transfer.md), [Hardy's critical moment window](./hardy-erdos367-pell-menu-critical-moment-window.md), and the [crowded menu profile](./nemenyi-erdos367-crowded-menu-limit-profile.md). This remains a theorem about the marked Pell search in the Erdős #367 program, not an upper bound for its powerful-part conjecture.

Fix the menu {0,j^(−β):j≥1}, β>0, and choose the arithmetic ratio λ uniformly on a compact positive interval. Use H,C(λ),θ_e as in the marked search notes. In the unscaled coordinate X=H(x−θ_e), the individually resolved wing interval for label j has radius 1/8 and center C(λ)j^(−β). Its circle length is exactly **1/(4H)**. Every fixed label is eventually resolved because C(λ)→∞ uniformly. Write J_j for the first marked Pell hit in that specific wing interval.

## 1. Independent labelled clocks all the way to a growing menu

For any fixed finite list of distinct labels, the joint vector (J_j/(4H)) converges to independent Exp(1) variables. More strongly, choose a deterministic m_e→∞ with m_e≤min_λ(h(C(λ))−1), where h is the merging index in Hardy's note; for example half the minimum asymptotic merging index, rounded down. On the time horizon 4H·(log m_e+u) with fixed u, the m_e resolved label **hit counts** jointly couple in total variation to independent Poisson(log m_e+u) counts. This holds under the varying-ratio measure, not just frozen stationarity.

Indeed use the same dyadic cells of length 2^−L, L=ceil(2log₂ H), and independent blocks of B=floor√H separated by L discarded ticks as Shannon. The target set is now the union of m_e individually resolved bands, with length p=m_e/(4H). Because m_e is polynomial in e and n=O(H log e), the discarded-tick hit probability is O(nLp/B+Bp)=poly(e)/√H. The short-return pair estimate for the full target bounds the total multi-hit discrepancy over the blocks by O(n B p_full²+n k p_full e/H), where p_full is the full target length and k=O(e). This is again poly(e)/√H. The resolved subset cannot have more multi-hits than the full target.

Round the selected intervals inward to labelled cells and keep that label. The total label rounding error over n ticks is O(n m_e/H²). For a block, compare its actual distribution to a categorical no-hit/one-hit distribution with label j intensity B times the rounded interval length. Stationarity gives the exact expected count for each label; the summed total-variation error is at most a constant times the block's expected hit pairs. Replace that categorical distribution by independent Poisson counts for each label with the same intensities. The discrepancy is O((B p)^2) per block (the probability of at least two independent Poisson arrivals), hence negligible in total. The independent blocks combine by independent Poisson addition. Replacing all rounded label lengths with 1/(4H), and restoring the discarded tick counts, costs o(1) in joint total variation since their total mean difference is bounded by the preceding rounding and discarded-tick estimates.

For varying λ, freeze on H^−1 bins, using Shannon's discrepancy bound O(e²/H²) per tick for the union of marked strips. Over O(H log e) ticks this is poly(e)/H. The early positive-Pell and initial equidistribution corrections are also negligible. All the estimates are uniform on the parameter bins, and the limit label intensities do not depend on λ. The very same block coupling on a finite collection of disjoint time windows proves the independent labelled Poisson clock assertion, and hence the fixed-label joint Exp(1) first-arrival law.

## 2. Coupon-collector cutoff of the first m resolved marks

Let L_e=max_{j≤m_e} J_j. The preceding joint coupling gives exactly
[
 \Pr(L_e/(4H)-\log m_e\le u)
 =(1-e^{-u}/m_e)^{m_e}+o(1)\longrightarrow \exp(-e^{-u}).
]
Thus covering the named wing marks has a Gumbel cutoff at 4H log m_e, whereas the very first full-menu hit is on the much faster scale H/C^s, s=1/(1+β). The scale separation is not captured by the scalar total count.

## 3. Extreme mark law and the second zeta crossover

Fix t>0 and take the largest positive X/C among all marked hits during the first floor(4Ht) ticks, declaring it zero if none. Call this M_e(t). Every isolated label j has mark j^(−β)+O(1/C); the crowded core is O(C^s/C)=o(1). For any fixed j, the largest mark is selected by the smallest wing label hit. Independence of the first fixed labels gives
[
 M_e(t)\Rightarrow J^{-β},\qquad
 \Pr(J=j)=(1-e^{-t})e^{-t(j-1)},\quad j=1,2,\ldots.
]
To justify the truncation, the probability that none of labels 1,...,m appeared by t tends to e^{-mt}, which vanishes as m→∞; all later labels have mark bounded by (m+1)^−β+o(1). Since the maximum is uniformly bounded by 1+O(1/C), every fixed positive moment converges:
[
 E[M_e(t)^r]\to (e^t-1)\operatorname{Li}_{βr}(e^{-t}).
]
This gives a different analytic realization of the same three moment regimes as Hardy's first-hit law, now from extreme rather than typical marks. As t↓0 the limiting moment is asymptotic to Γ(1−βr)t^{βr} if βr<1, to t log(1/t) if βr=1, and to ζ(βr)t if βr>1. These follow from the elementary Riemann-sum approximation of the exponential power series, or the harmonic and convergent sums at and above the boundary. The order of limits here is first e→∞ at fixed t, then t↓0.

Three archive mechanisms meet here: the [coarse Ferrers menu profile](./nemenyi-erdos367-crowded-menu-limit-profile.md) determines the individual band width exactly; the dyadic marked-block clock retains the physical label rather than just hit count; and the [critical zeta crossover](./hardy-erdos367-pell-menu-critical-moment-window.md) reappears in the extreme order statistic. None of the metric/averaged claims implies a bound for one fixed arithmetic ratio or the unresolved weak bound of Erdős #367.
