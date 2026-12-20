# Completing the high-floor two-read TV curve

[Cauchy's low-TV and low-floor regimes](https://github.com/eliottcassidy2000/math/blob/cc914a0440fe54436483ee57262f8ab9989d4489/research/cauchy-broadcast-pair-tv-positive-floor-joint-envelope.md) leave the region e≥1/4 and δ≥(1−2e)/2 open. In that region the exact maximum two-read feedback gap is **(1−2e)/2**, independent of δ. The floor e is on each binary single-report channel conditional on the fair root. TV is standard joint TV of (root, named pair) from the matched product. Together with the prior regimes this gives the complete curve.

## An upper bound requiring no TV hypothesis

Fix the starter A. For any continuation B write V_0(B), V_1(B) for the two vectors indexed by B's output, each giving the difference of the two root-conditional likelihoods on the corresponding A branch. Let H_i(B)=||V_i(B)||_1/4, the branch contribution to accuracy above random guessing. Since V_0(B)+V_1(B) is exactly the corresponding single-B likelihood difference vector, the reverse triangle inequality gives

    |H_0(B)−H_1(B)| ≤ ||V_0(B)+V_1(B)||_1/4
                     = |P(B=1|R=1)−P(B=1|R=0)|/2.

If the policy reads B on 0 and C on 1, compare directly with the fixed pairs AB and AC, using their Bayes decisions. The gain is at most the smaller of H_1(C)−H_1(B) and H_0(B)−H_0(C). It is thus at most the average of those quantities, or half the sum of the two branch imbalances with their indicated signs. Each imbalance is bounded by (1−2e)/2. This proves the desired upper bound for arbitrary dependent reports, even without a comparison star.

## A three-report witness at the first point of the plateau

Put b=1−2e∈[0,1/2], and make A a fair sign independent of the root. Make B,C conditionally independent given (R,A), with their conditional probabilities of 1 as follows.

| R | A | B | C |
|---:|---:|---:|---:|
| 0 | 0 | e−b/2 | e+b/2 |
| 0 | 1 | e+b/2 | e−b/2 |
| 1 | 0 | 1−e+b/2 | 1−e−b/2 |
| 1 | 1 | 1−e−b/2 | 1−e+b/2 |

They are valid since e≥1/4, and each individual continuation has channel (e,1−e). The two active branches each have contrast 2b; the inactive branches have contrast zero. Thus adaptive accuracy is 1/2+b, while AB or AC gives 1/2+b/2. Under either root the BC covariance is −b²/4, with the same checkerboard change from its independent product, so its root likelihood differences and Bayes accuracy are unchanged from the equal-channel independent pair: 1/2+b/2. AB and AC have standard joint TV b/2 each; BC has joint TV b²/2≤b/2. The same witness therefore works for all larger δ. With this floor a perfect policy attains the plateau only at e=1/4, but the size of the gap is sharp at every e≥1/4.

This calculation isolates the invariant that actually bounds feedback under a strong noise floor: the difference between the information available on the two branches cannot exceed the marginal contrast of the chosen continuation.
