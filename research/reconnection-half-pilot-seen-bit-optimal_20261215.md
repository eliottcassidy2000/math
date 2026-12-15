# A seen/unseen bit is optimal after a half pilot

**PROVED (leading reinforcement score, not arbitrary adaptive TV).** In the equal-size q-label model with k=q−2 draws, read n exact labels with n/q→α∈(0,1/2]. On each later draw allow any binary partition selected from the exact prefix and the previous binary reports. At leading order, none beats using the same question throughout: was this label seen in the prefix? In particular the optimal limiting score-variance fraction at α=1/2 is 0.6353735… . The [seen-bit critical TV proof](https://github.com/eliottcassidy2000/math/blob/4cef09ddc5fa4893b0e0b4e3af4287a530514a91/research/reconnection-adaptive-seen-set-critical-tv_20261215.md) is for that specific observer and does not establish optimal TV over this larger class.

## 1. Only the pilot direction matters at leading order

Use the centered posterior-vector formula in the [predictable compression theorem](https://github.com/eliottcassidy2000/math/blob/8929a1a5739e5561cd8660f2aed2589c759ff296/research/ramanujan_adaptive_port_pooling_reinforcement_tariff.md). Let S denote the accumulated exact pilot vector and W the later accumulated posterior vectors before a given tail read. The contribution of rank-at-most-one projector P to the score variance is E[(S+W)^T P(S+W)]. Because E‖S‖²=n(q−1)=O(q²) and E‖W‖²≤k−n=O(q), its difference from E[S^T P S] is O(q^(3/2)) uniformly over policies, by Cauchy–Schwarz and ‖P‖≤1. Summing through the tail gives only O(q^(5/2)), negligible against q³. For any realized prefix, this leading term is maximized by picking a binary partition aligned with S; changing it after later reports cannot improve the conditional pointwise maximum.

Let C_i count how often label i occurred in the prefix and let C have the empirical law of the q counts (each label equally weighted). Since S in the centered uniform label space takes value q C_i−n, its variance along a binary partition is q² times the between-bin sample variance of C. The optimal two-bin partition is a threshold on C: minimizing the within-bin squared error gives two centroids, and assigning each count to its nearest centroid does not increase that error. Equal-count ties can be assigned to one side without increasing it; a positive optimum has both sides nonempty. In the degenerate constant case every partition has zero gain.

The bound in this section also works for every fixed α∈(0,1). In conjunction with the [concurrent Poisson threshold comparison](https://github.com/eliottcassidy2000/math/blob/1109bf7f3a1e729352ad40d40cd754729b753136/research/reconnection-optimal-binary-pilot-poisson-switch.md), the same reduction certifies the leading score optimum even against feedback in the tail on either side of their threshold switch. The half-pilot range below has a short independent proof.

## 2. The sample maximum converges to a Poisson threshold maximum

The occupancy of one label converges to Poisson(α), and two specified distinct labels converge jointly to independent Poisson(α), by the multinomial formula. Hence empirical frequencies of any fixed finite set of counts converge in L² to their Poisson probabilities. For a count threshold j the between-bin variance is
```
G_j = [E((C−n/q) 1_{C≥j})]² / [Pr(C≥j) Pr(C<j)].
```
Use zero for an empty bin. For each fixed j≥1 the expression converges in probability to its Poisson analogue. The maximum also converges in expectation: on the event that the unseen fraction is at least exp(−α)/2, every j≥1 has the stated positive lower bound on Pr(C<j), so by Cauchy–Schwarz the large-j terms are bounded by 2 exp(α) E[(C−n/q)² 1_{C≥j}]. Their expected supremum above J is O(1/J) by the uniform third occupancy moment bound. On the complementary event, whose probability tends to zero, the whole maximum is bounded by E[(C−n/q)²] for the empirical law; these empirical second moments are uniformly integrable by Jensen and the uniform fourth occupancy moment bound. Thus no growing threshold can do better in the limit.

## 3. The Poisson winner for α≤1/2

Let λ=α and let p_j be the Poisson probabilities. The centered tail moment is exactly λ p_{j−1} by shifting the Poisson recurrence. For j=1, the gain is λ²/(exp(λ)−1). For j≥2, the two denominator probabilities are at least p_j and p_0+p_1 respectively, so
```
G_j ≤ λ · j p_{j−1}/(p_0+p_1)
    = λ^j j / [(j−1)! (1+λ)]
    ≤ 2 λ²/(1+λ).
```
The final inequality holds because the bounding sequence decreases for j≥2 when λ≤1/2. This is strictly below the j=1 gain: 2(exp(λ)−1)<1+λ throughout (0,1/2] (the difference 3+λ−2exp λ decreases there and is positive at 1/2). Therefore the unique limiting positive threshold optimum separates zero counts from positive counts. Combining with the exact prefix contribution yields the [previous seen-bit formula](https://github.com/eliottcassidy2000/math/blob/9f0dadbd472319de937453a8236ce5d2fe983a52/research/reconnection-adaptive-seen-set-score-budget_20261215.md).

**Boundary / archive:** [Ferrers occupancy memory](https://github.com/eliottcassidy2000/math/blob/b57a88f729dfb1b45f494774cb3c8916bf7c3f0a/research/reconnection-anonymous-collision-ferrers-memory.md) keeps the occupancy partition for prediction. This result singles out one cut of that partition in an information optimization; the reader must still know the named seen set to implement it. [Multiple pilot count bins](https://github.com/eliottcassidy2000/math/blob/db359598395d419ca276085b3ad16ee748211f42/research/reconnection-stateful-collision-reports-and-pilot-information.md) can instead retain every pilot–tail interaction. Unequal masses introduce a calibration direction and are not covered by this optimum.
