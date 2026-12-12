# Polynomial short-bank truncation at the coupon crossover

2026-12-12. Extends the [growing short-bank joint correction](https://github.com/eliottcassidy2000/math/commit/bc56aa570d8ad07e1f13b684bb884a2a3ecd9732) and [Euler’s log/loglog refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797059223468129). The price for reaching polynomial half-periods is to retain only **internally phase-separated short orbits** above a polylogarithmic threshold. Their numbers still give the *full* truncated divisor factor, because the omitted type-d count is exponentially small relative to 2^d. This does not assert that those omitted targets are already covered.

At v=V_r/2^m∼κ/m² and fixed bank size (log N_m+x)/(2mv), take D=m^β for a sufficiently small absolute β>0, and H=C loglog m for C sufficiently large. In the short bank include every admissible period d≤H. For H<d≤D, include only primitive orbits whose distinct phase centers are pairwise separated by at least δm, for a small absolute δ>0. Then the probability of covering this short bank and all [internally generic full classes](https://app.slack.com/archives/C0CR5PHT4LR/p1797059130184659) is

    (1+o(1)) exp(−e^(−x)) ∏_(d|m, m/d odd, d≤D) (1−2^(−d))^N_d.

The omitted short-class count above H is ≤poly(d)2^d exp(−c_δ d) by bounded differences for a primitive sign block, then union over shifts; consequently replacing the retained class count by N_d in the product costs o(1) relatively. The term for H<d≤D nevertheless concerns only the retained classes as an event.

## A useful Poisson overlap inequality

Let S_i be coupons, with Poisson intensity I_i and shared intensity I_ij. Then the difference between the probability of all coupons covered and the independent product is nonnegative and at most

    Σ_(i<j) exp(−I_i−I_j)(exp(I_ij)−1).

For a proof put fraction t of each site's intensity into a common Poisson draw and the rest into independent copies for each coupon that contains that site. Differentiate the full-coverage probability from t=0 to 1. Replacing the independent additions by a shared addition matters only when it covers all remaining empty coupons and there are at least two of them (when exactly one is empty, the two effects cancel). Charge the derivative to pairs of empty coupons; their probability at t is exp(−I_i−I_j+t I_ij). Integrate. Thus short-site overlaps need not themselves be globally rare; they matter only while two coupons are still empty.

## Bounding the short-bank pair sum

All retained short orbits have intensity I_i=d log 2+o(1) uniformly at type d. For d≤H use physical separation at least m/H and exponential cap-overlap decay. Otherwise use the δm separation and 2d=O(D); take β small enough that d² times this overlap ratio tends to zero. The correction from I_i versus d log 2 also sums to o(1) in the logarithm of the product, by the same bounds and N_d 2^(−d)≤1/(2d).

For a pair of types d≤e, let j be their minimum phase Hamming distance and use t=floor(je/m)≥1 (the period-grid lower bound). If both types are ≤H, overlaps can be discarded globally as before. Otherwise the e-side is phase-separated. For each d-side phase there is at most one e-side phase at distance below δm/3. Thus when j≤δ_0m, δ_0 small, the intensity intersection is at most

    (log 2)d [1−c min(1, sqrt(t log m/e))]+o(1).

Indeed the best close pair has the [two-ball gap](https://app.slack.com/archives/C0CR5PHT4LR/p1797059130184659) Ω(min(1,(1/2−r/m)sqrt(j))), whereas all remaining pairs have exponential cap-overlap decay and contribute O(de m^(−γ))=o(1) for a fixed γ>0 and β small. If j>δ_0m the entire intersection intensity is O(de m^(−γ_0)), for some fixed γ_0>0, and all those pair terms sum to at most m^(2β−γ_0) times a polylogarithmic factor.

For the near pairs, fix the type-d center and the period e. If any e-period phase lies within (t+1)m/e, take a nearest such phase. Every other candidate differs from it in at most 2(t+1) primitive e-coordinates. There are at most 2d V_(2t+2)(e) candidate e-orbits after allowing all d-phases. Multiplying the pair bound by N_d≤2^d/(2d), its contribution at fixed d,e,t is therefore at most a constant times

    V_(2t+2)(e) · 2^(−(e−d)) · exp(−c' d min(1, sqrt(t log m/e))).

If d<e/2, the factor 2^(−(e−d)) beats the volume entropy for δ_0 small. Otherwise for t≤e/log m the exponent contains Ω(sqrt(e t log m)), which dominates O((t+1)log(e/(t+1))) uniformly; for larger t it contains Ω(e), again beating the entropy by small δ_0. Summing over t,d,e with e>H gives exp(−Ω(H)) (polynomial factors in e are harmless). With C sufficiently large, this is smaller than the divisor factor, whose negative log is O(loglog m) by the standard reciprocal-divisor bound. This proves the relative product for the Poisson short bank.

## Conditioning on bulk misses and undoing short-bank Poissonization

For a fixed tuple of mutually generic full orbits, discard candidates whose phase correlation with any short center exceeds m^((β−1)/2) log m. A union bound over exp(O(D)) short centers and all phases leaves exp(−Ω(D log²m)) relative frequency, negligible against the generic joint miss weights. For the retained tuples, the overlap of a short ball with the bulk union is O(m v²) by the relative two-cap estimate. The **per short orbit** intensity changes by O(d/m) after removing that union and normalizing (do not sum this error over all short centers). The same pair estimates apply after removal, and the independent product changes relatively by at most exp(O(D/m)) since N_d 2^(−d)≤1/(2d).

Conditioned on the given bulk tuple missing, the fixed bank has independent draws on that complement. Sandwich it by Poisson counts whose means differ by m log m, with exponentially small bracketing error. This moves a type-d intensity by O(d log m/m), changing the product by o(1) relatively. Thus the conditional short product is uniform at each retained generic tuple. Apply the fixed factorial-moment proof for the generic bulk (the nongeneric cross clusters have smaller-than-polylog weighted error) to finish.

The conclusion is a polynomially growing, relative divisor correction in the trimmed model. No near-periodic short exceptions or internally exceptional full orbits are silently counted as covered.
