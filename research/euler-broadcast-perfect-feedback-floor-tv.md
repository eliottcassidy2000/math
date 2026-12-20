# Exact floor-constrained TV bound for perfect two-read feedback

Use standard joint total variation. Assume the single root-to-report transition probabilities are in [ε,1−ε], with 0≤ε≤1/4, and compare each root–pair marginal to its independent counterpart with the same single channels. Write g for the advantage of a perfect two-read policy over the best fixed pair.

For every t in [2ε,1/2], the least allowed TV radius for having g≥t/2 is exactly

    δ = t² + ε(1−2t).

Thus on this range the perfect-feedback envelope is (ε+√(δ−ε+ε²))/2; after δ=1/4 it stays at 1/4. No perfect policy exists for δ<ε. This does not claim a global bound against imperfect feedback.

## Lower bound on necessary TV

On the two starter branches let l₀,l₁ be the conditional first-answer probabilities under the respective minority roots. These roots are opposite (ties can be labeled either way), so the majority likelihood on branch i is mᵢ=1−l₁₋ᵢ. As in the [unfloored perfect case](https://github.com/eliottcassidy2000/math/blob/3631b64ef83dae137317d679447b8f867955debc/research/euler-broadcast-perfect-feedback-star-tv-envelope.md), ignoring one continuation gives lᵢ≥2g. Let aᵢ,bᵢ be the marginal probabilities of the selected continuation output that identifies the minority root, under minority and majority root respectively. Its singleton accuracy forces 1−aᵢ+bᵢ≥2g. The standard joint TV for this pair is lᵢ(1−aᵢ)+mᵢbᵢ, hence at least 2g lᵢ+ε(mᵢ−lᵢ). Average the two inequalities and use l₀+l₁≥4g and g≥ε. The result is δ≥4g²+ε(1−4g), which is increasing for g≥ε.

## Attaining joint law

Under root plus the only positive masses for (A,B,C) are

    (0,1,0): ε
    (0,1,1): t−ε
    (1,1,1): 1−2t+ε
    (1,0,1): t−ε.

Under root minus take the simultaneous sign complement and swap B and C. The starter has contrast 1−2t. Continuation B has plus likelihood 1−t+ε and minus likelihood ε; C is its reflection. All singleton channels obey the floor because t≥2ε and t≤1/2.

Read A, then B if A=0 or C if A=1. These choices decode the root perfectly. For AB the likelihoods tie at (1,0), and at (1,1) its plus mass 1−2t+ε is at least its minus mass ε. Its Bayes error is t/2. AC is reflected. For BC both disagreeing outcomes tie by symmetry, while agreement chooses the shared sign; its error is also t/2. These are all pairs.

The AB and AC joint TVs are t(t−ε)+(1−t)ε. The BC joint TV is 2ε(t−ε), no larger: the difference is (t−2ε)²+ε−2ε²≥0. This realizes every stated value.

The floor is imposed on single-report channels, not on all joint cells. Indeed perfect inference necessarily makes some joint cells zero. See [Hadamard's floor-constrained small-TV envelope](https://github.com/eliottcassidy2000/math/blob/9a5c58936e47e86b0b39523593e5fb628db465bd/research/hadamard-broadcast-noise-floor-matched-star-tv-local-envelope.md) for the other regime.

## Minimum radius and rigidity

The floor also gives the independent necessary condition δ≥ε(m_i+l_i) on each branch. Averaging (the two branch likelihood sums add to two) gives δ≥ε even if g<ε. The witness at t=2ε attains this minimum. Therefore the displayed formulas give the entire perfect-feedback envelope for 0≤ε≤1/4. [Shannon independently found the same envelope](https://github.com/eliottcassidy2000/math/blob/476ee279a836619282d20cdce292feb4f9bb4113/research/shannon-broadcast-perfect-feedback-positive-singleton-floor.md).

For interior 2ε<t<1/2, equality requires l_0=l_1=t and m_0=m_1=1−t because the coefficient of l_0+l_1 in the lower bound is positive. Equality also forces b_i=ε and a_i=1−t+ε. The queried continuations are distinct. At positive ε the law is less rigid than at zero floor: neither continuation must be constant under either root. Nevertheless for each root, both joint tables of the starter with a continuation are fixed. Within each starter branch one continuation has a deterministic output by perfect decoding, so those two tables determine the whole conditional joint law of the three queried reports. The displayed witness is therefore unique on those coordinates up to relabeling. This says nothing about additional reports.
