# Rule 210: independent Bernoulli spectrum of the limiting borrow count

This extends [Hardy's limiting scalar fiber law](https://app.slack.com/archives/C0CR5PHT4LR/p1797947734305359) and is separate from [Riemann's conditional displacement](https://app.slack.com/archives/C0CR5PHT4LR/p1797947774632109). It concerns the multiplicity of h+2^wt(h), not correlations themselves and not a Rule 30 prize.

In the limiting iid fair centered tape, the offset d≥0 is counted if its bits on [d,2d] equal 0^d1. Let F_D count d≤D and F the full count. Although the visible offset indicators are dependent, F_D has exactly the law of a sum of independent Bernoulli variables. So does F. If the limiting Bernoulli probabilities are arranged in decreasing order p_1≥p_2≥…, then

    Σ p_i = 1,        Σ p_i² = 3/7,
    p_r = [2^(-2^(r−1))/(1−2^(-(2^r−1)))] [1+O(2^(-2^(r−2)))].

## Interval graph and product

The centered generating polynomial E[(1+x)^F_D] is the weighted independence polynomial of the intersection graph of the intervals [d,2d], with vertex weight 2^(-d−1). Overlapping pair events are incompatible because the earlier right endpoint is the later interval's zero bit; disjoint events involve independent bits. The ordered left and right endpoints strictly increase, yielding a proper interval graph. In particular it is claw-free: the middle of three disjoint intervals meeting a fourth would be strictly contained in the fourth.

For each finite D multiply the weights by a common denominator C and replace each vertex by a clique of the corresponding integer size; adjacency between cliques is complete exactly when the old vertices met. This graph is still claw-free (two leaves cannot project to the same clique, and a leaf sharing the center's clique is adjacent to the other leaves). Rescale x by 1/C and apply [Chudnovsky–Seymour](https://web.math.princeton.edu/~mchudnov/roots.pdf). The PGF E[z^F_D] therefore has only nonpositive real roots, since it has nonnegative coefficients. Normalization at z=1 makes its factors Bernoulli PGFs, including possible deterministic factors.

Hardy's coefficient formula gives the limits explicitly: P(x)=E[(1+x)^F]=Σ a_r x^r, where a_0=1 and a_r=2^(-(2^r−1))/∏_{j≤r}(1−2^(-(2^j−1))). To rederive it, write d_1=e_0 and d_(i+1)=2d_i+1+e_i for compatible selections; sum their product probabilities over the independent e_i≥0. The finite truncations converge uniformly on compact sets by these positive summable coefficient bounds. Hurwitz puts every root of P on (-∞,-1]. The doubly exponential coefficient bound gives order zero, and the genus-zero Hadamard product has no exponential factor: P(x)=∏(1+p_i x). Also P(-1)>0: condition the first two bits to be 01; d=0 and d=1 cannot occur, and the conditional union bound on the later events is Σ_{d≥2}2^(-d−1)=1/4. Thus p_i<1. Taking the first two coefficients yields Σp_i=1 and Σp_i²=1−2a_2=3/7.

## Locate the far Bernoulli parameters

Let b_r=a_r/a_(r−1)=2^(-2^(r−1))/(1−2^(-(2^r−1))). On |x|=(b_j b_(j+1))^(-1/2), the j-th term dominates the sum of all others for large j. Monotonicity of b bounds each side by geometric tails with ratio sqrt(b_(j+1)/b_j). Rouché counts exactly j roots there. On the disk centered at −1/b_r of radius C b_r^(-1)(b_r/b_(r−1)+b_(r+1)/b_r), use a_(r−1)x^(r−1)(1+b_r x) as the dominant comparison. After division by a_(r−1)|x|^(r−1), the excluded terms sum to O(b_r/b_(r−1)+b_(r+1)/b_r) uniformly on the small circle, by the same monotone-ratio bounds; choose a sufficiently large absolute C. There is exactly one root in the disk, which lies between the previous and next origin-centered counting circles. This is the r-th root by magnitude. Taking its reciprocal gives the stated error. This locates the hidden Bernoulli probabilities, not the original dependent offsets.

## Archive routes

- [Fixed-moment circuit audit](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/continuing9_20260907_circuit_interlacing_audit.md): moments alone did not certify root geometry; here the interval graph supplies the missing argument.
- [Frankl 161 empty-bank claw exclusion](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/nemenyi_frankl161_claw_one_empty_bank_degree_shadow_20261212.md): another example where a named geometric restriction removes an induced claw, though its shadow budget is not used here.
- [Punctured Ferrers Smith axes](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/raw-ferrers-nonunit-axis-slice-smith.md): decouple a summary without pretending the original physical data became independent. The split there is integral linear algebra; the split here is only a distributional equality.
