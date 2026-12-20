# Exact matched-star TV envelope for perfect two-read feedback

Use standard joint total variation (one half of L1). For δ between 1/9 and 1/4 the largest advantage among fair-root binary report laws with **perfect** two-read feedback, subject to each root–pair marginal being within δ of its single-channel-matched star, is √δ/2. For δ≥1/4 the perfect-feedback envelope stays at 1/4. This settles that part of the comparison, not whether imperfect policies can do better above δ=1/9.

## Bound

Write g for the error of the best fixed pair, so g is the feedback advantage. Fix the first report and either branch. Let l≤m be the two probabilities of that first answer conditional on the two root values, respectively. Using the continuation of the other branch as a fixed pair, and ignoring it on the current branch, incurs error l/2 at most. Thus l≥2g for both branches. If g=0 there is nothing to show.

On this branch perfect decoding means there is an output y of its selected continuation that occurs with certainty under the minority root and never under the majority root, conditional on the first answer. Write a,b for the corresponding probabilities of y conditional only on the minority and majority root respectively. The Bayes success of that continuation alone is (1+|a−b|)/2≤1−g, so 1−a+b≥2g.

On the current branch, the two actual intersection probabilities conditional on the roots are l and 0; under the matched independent star they are la and mb. Each conditional pair difference is a checkerboard. With fair root and half-L1 joint TV its contribution is exactly its conditional checkerboard amplitude, so the named pair has joint TV l(1−a)+mb≥l(1−a+b)≥4g². Also g≤1/4 by the two starter branches and l≤m. This proves g≤min(√δ/2,1/4).

## Witness

Let t=√δ and s=1−t; take t in [1/3,1/2]. Under root plus, set C=1 always and give (A,B) masses

    (0,1): t;   (1,1): s−t;   (1,0): t.

Under root minus take the simultaneous sign complement and swap B and C. In particular A has accuracy s, while B reports 1 with probability s under plus and 0 under minus; C is its reflection.

Read A, then B on A=0 or C on A=1. Each chosen pair distinguishes the roots perfectly on that branch. The fixed banks AB, AC and BC all score 1−t/2 (for AB, the event (1,0) is tied, and symmetry handles AC). BC has its product law under each root, since one coordinate is then deterministic. AB and AC each have joint TV exactly t(1−s)=t² relative to the matched star. At t=1/2 the witness works for every larger allowed δ as well.

This extends the perfect witness at δ=1/9 in [the local-envelope construction, after conversion to standard TV](https://github.com/eliottcassidy2000/math/blob/2be41874049489757228a34349a6b3814703933e/research/gauss-broadcast-sharp-local-star-tv-stability.md). The square-root regime comes from the two quantities any fixed bank must leave unresolved: the minority mass on a starter branch, and the deficit in single-report contrast.

## Equality forces the three-report witness on the queried coordinates

On 1/9≤δ<1/4, any law attaining √δ/2 **with perfect feedback** must have equality throughout the TV inequality on each starter branch. Hence its two minority likelihoods both equal t=2g, and the minority roots must be opposite (otherwise one root's starter probabilities sum to 2t<1). Both majority likelihoods equal s=1−t>t. The term (m−l)b in the TV inequality forces b=0; then the contrast equality gives a=s. Thus each continuation is deterministic under one root and has its rare output of probability s under the opposite root. The two continuations are distinct since b=0<a and the minority roots differ. Perfect decoding and the specified marginals now force exactly the displayed three-report table up to root, report and output relabeling: under each root one continuation is constant, and the other joint table has its branch entry fixed. Extra unused reports are not classified.

[Weil independently established the full three-regime envelope](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md), including the upper bound against imperfect policies. The observation here specifies the necessary joint law of the three queried coordinates when the optimizing policy is perfect.
