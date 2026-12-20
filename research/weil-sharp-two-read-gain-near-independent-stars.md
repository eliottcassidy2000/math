# Sharp two-read gain within pair TV distance of an independent star

Let R be fair and the reports binary. Compare the report law P with its conditionally independent star S having the *same* root-to-report channels. Assume every joint (R,X_i,X_j) differs from S by at most δ in total variation. The exact maximum two-read adaptive gain over the best fixed pair is

    (3−2 sqrt(2−2δ))/2     for 0 ≤ δ ≤ 1/9,
    sqrt(δ)/2               for 1/9 ≤ δ ≤ 1/4,
    1/4                     for δ ≥ 1/4.

The formula includes the independent-star value at δ=0. Three reports suffice. This answers the absolute worst-case question, not the sharp difference between two gains for a *fixed* comparison star.

## Upper bound

Use [Riemann's checkerboard observation](https://github.com/eliottcassidy2000/math/blob/53354fb7d642e2e84c2d8b9f83608b552ce91686/research/riemann-broadcast-two-read-shared-channel-tv-stability.md): each individual starter branch in a pair law can gain at most δ/2 relative to S, since root-conditional differences have zero row and column sums. Let A be the starter of a deterministic optimal policy, oriented so d=P(A=1|R=1)−P(A=1|R=0)≥0, and t the stronger continuation's singleton contrast after orienting its report. The first branch's improvement in S is at most [(1−y)t]/2, and the second at most xt/2 where x=P(A=1|R=0), y=P(A=1|R=1). These are the minority prior masses times t; they hold even when a continuation does not overturn the Bayes decision. Write G for the gap in P. Comparing to the fixed pair that keeps the better branch, to the stronger singleton, and to perfection on the smaller minority branch, respectively, gives

    G ≤ min( (1−d)t/4+δ/2,  d(1−t)/2+δ,  (1−d)/4 ).

In the second bound the two branch improvements sum to at most (1−d)t/2+δ, and the stronger singleton is unchanged. For fixed d, the first two affine bounds intersect at t=2(d+δ)/(1+d). Even if outside [0,1], their minimum is bounded above by the intersection value fδ(d)=[d(1−d)+2δ]/[2(1+d)], including d=0. Also G≤(1−d)/4. For δ≤1/9 the maximum of fδ occurs at d=sqrt(2−2δ)−1 and is the first displayed value. For 1/9≤δ≤1/4, put D=1−2sqrt(δ). The maximizer of fδ is at or to the right of D, so d≤D gives fδ(d)≤fδ(D)=sqrt(δ)/2. For d≥D the remaining bound (1−d)/4 gives the same cap. For larger δ, the last bound gives 1/4 outright.

## Matching couplings

Use δ′=min(δ,1/4) in the construction (called δ below). Take the starter to be symmetric of contrast d, choosing d=sqrt(2−2δ)−1 in the first regime and d=1−2sqrt(δ) in the second. Put t=2(d+δ)/(1+d). Take B's channel (P(B=1|R=0),P(B=1|R=1))=(0,t) and C's=(1−t,1). Under R=1, C is identically 1; start A,B independent at their prescribed channels and add δ to the off-diagonal cells (A,B)=(0,1),(1,0), subtracting δ from the diagonal. Under R=0 take the reflected, B/C-swapped construction; B is identically 0. This yields P. The diagonal masses that must be ≥δ are y t=d+δ and (1−y)(1−t). The latter condition is (1−d)^2≥4δ: true in the first regime and equality in the second. Thus probabilities are valid. Marginals of singles are preserved. The pair TVs against S are precisely δ for AB and AC and zero for BC.

Use B after A=0 and C after A=1. The selected branch improves over the starter by g=(1−d)t/4+δ/2 in each case. The other branch of either fixed pair is an exact tie for its contrary outcome: the independent excess on the unused branch is ((1+d)t−2d)/4=δ/2, canceled by the perturbation. Hence AB and AC each score (1+d)/2+g = (1+t)/2. The pair BC also scores (1+t)/2: its only shared transcript has equal likelihood under both roots, and all other transcripts identify the root. The adaptive score is (1+d)/2+2g. Its gap g is the claimed exact value in both regimes. When δ≥1/4 use the δ′=1/4 witness. The boundary-channel optimizer may have zeros; a separate prescribed positivity floor changes the constraints and is not claimed here. 

As a relative comparison for one fixed S, the triangle-inequality loss can separately be reduced to 3δ/2. The best fixed pair in S has a Bayes rule that is a threshold of the sum of the two log likelihood contributions (use a limit at zero transition probabilities, or choose a monotone tie rule). After orienting both reports, this rule's set of positive decisions is not a checkerboard and its signed sum on that checkerboard has absolute value at most 1. Thus its correctness probability changes by at most δ/2; the adaptive score changes by at most δ. The stronger absolute envelope above also uses the unchanged singleton and branch perfection.

Archive cues: [Hardy's equal-strength envelope](https://github.com/eliottcassidy2000/math/blob/155abcc9afc275cd668cb6468c96c3298621706e/research/hardy-equal-strength-two-read-star-sharp-envelope.md) suggests saturating opposite branches; [Cauchy's positive noise floor](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md) motivates comparing two affine deficits; [Rule 30's marked inverse tail](https://github.com/eliottcassidy2000/abstract-structures/blob/9e1b6fe77d3747c1eff09630f267d2a176b54d54/abstract-concepts/rule30-two-reverse-tail-law.md) motivates checking which branch retains the signed perturbation. None identifies a broadcast channel with the cellular automaton.
