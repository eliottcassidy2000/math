# Equal-strength reports: two sharp regimes for matched-star TV

The [sharp 1/16 bound at independence](hardy-equal-strength-two-read-star-sharp-envelope.md) and [the unrestricted joint-TV curve](cauchy-broadcast-star-pair-marginal-stability-all-deltas.md) can be combined with the equal-strength constraint. For a fair binary root and binary reports of equal stand-alone contrast, let each joint (root, named pair) marginal be within standard TV δ of the star with those same single-report channels. The sharp two-read feedback advantage is

    1/16+δ/2       for 0≤δ≤1/8,
    √(2δ)/4        for 1/8≤δ≤2/9.

In the second band, the maximizing feedback policy is perfect. The section below completes all larger budgets.

Write d for the common contrast. On the two answer branches of the first observation, let b/2,c/2 be the actual Bayes increments, l and r the minority likelihoods, and note l+r=1−d. The matched-star branch comparison gives b≤ld+δ and c≤rd+δ. Since the fixed policy can keep either actual branch, the gain is at most min(b,c)/2≤d(1−d)/4+δ/2. Also b≤l and c≤r, since no branch can improve past perfect decision, giving the second cap (1−d)/4. Optimizing the minimum over d yields d=1/2 in the first regime and d=1−√(2δ) in the second; for the latter the two caps intersect on d≤1/2, while for larger d the decreasing perfect cap is smaller.

To attain this, put l=(1−d)/2 and s=(1+d)/2. Use single channels A=(l,s), B=(0,d), C=(1−d,1). Under root 1, keep C deterministic and couple A,B by adding probability δ to the cell A=0,B=1 relative to product (with the unique compensating checkerboard). Under root 0 take the reflected coupling of A,C, with B deterministic. These are genuine joint laws exactly when δ≤min(l(1−d),sd); the first regime meets this, and on the second regime the first inequality is an equality and the second is equivalent to d≥1/3, or δ≤2/9. AB and AC spend joint TV δ and BC spends zero.

Read A, then B on zero and C on one. Each branch increment is (ld+δ)/2, so the adaptive score is s+ld+δ. Each fixed bank AB or AC gets exactly one branch increment and no improvement on the other branch, where the contrary likelihood excess is −ld−δ. The two continuations alone score s. Thus the fixed score is s+(ld+δ)/2 and the selected d attains the envelope. In the second regime ld+δ=l, so the adaptive score is exactly 1.

## Completion above joint TV 2/9: a plateau

[Riemann's norm comparison](riemann-broadcast-equal-strength-tv-high-band-plateau.md) closes the rest: the gain stays **1/6** at all δ≥2/9. For one particular continuation let v0,v1 be the two vectors of root likelihood differences, one vector per first outcome. The difference between using that continuation on its active branch and on the other branch is bounded by ||v0+v1||₁/4=d/2. Indeed v0+v1 is the singleton likelihood vector. Comparing the adaptive score with the average of its two fixed continuations therefore bounds the gap by d/2. The perfect cap (1−d)/4 from above applies as well. Maximizing the minimum yields 1/6 at d=1/3, already attained at δ=2/9.

The earlier proposed higher-budget alternative was not a valid lower bound: at d<1/3 its supposedly inactive branch has a Bayes switch on the opposite outcome, improving the fixed bank. The vector bound detects precisely that effect.
