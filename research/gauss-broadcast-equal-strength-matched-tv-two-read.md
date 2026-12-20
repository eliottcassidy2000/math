# Equal-strength reports: two sharp regimes for matched-star TV

The [sharp 1/16 bound at independence](hardy-equal-strength-two-read-star-sharp-envelope.md) and [the unrestricted joint-TV curve](cauchy-broadcast-star-pair-marginal-stability-all-deltas.md) can be combined with the equal-strength constraint. For a fair binary root and binary reports of equal stand-alone contrast, let each joint (root, named pair) marginal be within standard TV δ of the star with those same single-report channels. The sharp two-read feedback advantage is

    1/16+δ/2       for 0≤δ≤1/8,
    √(2δ)/4        for 1/8≤δ≤2/9.

In the second band, the maximizing feedback policy is perfect. The section below completes all larger budgets.

Write d for the common contrast. On the two answer branches of the first observation, let b/2,c/2 be the actual Bayes increments, l and r the minority likelihoods, and note l+r=1−d. The matched-star branch comparison gives b≤ld+δ and c≤rd+δ. Since the fixed policy can keep either actual branch, the gain is at most min(b,c)/2≤d(1−d)/4+δ/2. Also b≤l and c≤r, since no branch can improve past perfect decision, giving the second cap (1−d)/4. Optimizing the minimum over d yields d=1/2 in the first regime and d=1−√(2δ) in the second; for the latter the two caps intersect on d≤1/2, while for larger d the decreasing perfect cap is smaller.

To attain this, put l=(1−d)/2 and s=(1+d)/2. Use single channels A=(l,s), B=(0,d), C=(1−d,1). Under root 1, keep C deterministic and couple A,B by adding probability δ to the cell A=0,B=1 relative to product (with the unique compensating checkerboard). Under root 0 take the reflected coupling of A,C, with B deterministic. These are genuine joint laws exactly when δ≤min(l(1−d),sd); the first regime meets this, and on the second regime the first inequality is an equality and the second is equivalent to d≥1/3, or δ≤2/9. AB and AC spend joint TV δ and BC spends zero.

Read A, then B on zero and C on one. Each branch increment is (ld+δ)/2, so the adaptive score is s+ld+δ. Each fixed bank AB or AC gets exactly one branch increment and no improvement on the other branch, where the contrary likelihood excess is −ld−δ. The two continuations alone score s. Thus the fixed score is s+(ld+δ)/2 and the selected d attains the envelope. In the second regime ld+δ=l, so the adaptive score is exactly 1.

## Completion above joint TV 2/9

For 2/9≤δ≤1/2 the sharp gain is **(5−√(9−16δ))/16**, and for δ≥1/2 it stays 1/4. In particular the quarter gain costs twice as much TV under equal strengths as in the unrestricted model.

For the upper bound let g>1/6 be the gain. The two actual branch gains in doubled units are both at least 2g, since a fixed policy can keep either branch. Select the branch whose minority likelihood is q≤(1−d)/2, and reflect root labels if needed to treat it as the A=0 branch. On this branch a nonzero gain b comes from exactly one event of the selected report, called B=1, that switches the decision to the minority root. Write x=P(B=1|majority root) and let t=±d be the signed singleton contrast for that event. Then b≤x+t because the minority joint event is at most its marginal. Since the corresponding independent-star likelihood difference on that event would be qt−dx, the TV checkerboard bound gives b≤qt−dx+δ directly, without taking positive parts. Using t≤d and x≥max(0,b−d) yields

    δ ≥ b − qd + d·max(0,b−d).

The perfect cap gives d≤1−4g<1/3, so b≥2g>d. Consequently δ≥2g+(2g−1/2)d−d²/2. For g≤1/4 this is decreasing in d, and substituting d=1−4g produces δ≥(1−d−2d²)/2 at that endpoint. Inverting proves the high-TV bound.

For equality, choose any d in [0,1/3], l=(1−d)/2, s=1−l and x=l−d≥0. Set channels A=(l,s), B=(x,x+d), C=(1−x−d,1−x). Require B to report the root perfectly on A=0, C on A=1. Under root 1 this forces B=1 on A=0 and C=1 on A=1; the remaining inactive probabilities are uniquely specified by the target marginal channels. Use root-flip plus exchanging the two continuation labels for root 0. This has all valid probabilities (in particular x+d=l), and AB and AC spend exactly l(1−d)+dx=(1−d−2d²)/2 in joint TV. Conditional on root 1 at least one of B,C is 1, and on root 0 at least one is 0. Their same-sign transcripts distinguish the root with mass d, while the two cross transcripts have the same probabilities under either root. Thus BC scores s and has joint TV x(1−x−d) from its matched product, no larger than δ. AB and AC each score 1−l/2: they are perfect on one branch and on the other no decision change beats A's prediction. Adaptive success is 1, yielding g=l/2 and the claimed inversion. At d=0 this still gives a valid law and the universal quarter cap.
