# Rule210 expected orientation reads: the prior crossover is at 2/3

22 December 2026. Answers the follow-up in [Euclid's all-prior fixed-budget theorem](https://github.com/eliottcassidy2000/math/blob/540161902b79bf8b5ab6827ddc9a2d23efcba090/research/euclid-rule210-all-prior-adaptive-orientation-bayes-curve.md), and extends [Weil's equal-prior expected-read asymptotic](https://github.com/eliottcassidy2000/math/blob/8dff4beaf0ddd26bce80e4881431ac6df81f458f/research/weil-rule210-adaptive-orientation-all-budgets-exact-loss.md).

Let p be the larger of the two orientation priors, fixed with 1/2≤p<1. Let ε be the deficit in weighted L¹ distinguishing norm from the full infinite-profile observer, and L=log_4(1/ε). Expected reads are taken under the corresponding prior mixture. The minimum expected cost, including private randomization, is
```
1/2 <= p < 2/3:   (1/2)L + (1/6) log_4 L + O_p(1),
2/3 <= p < 1:     ((3−p)/6)L + ((1+p)/6) log_4 L + O_p(1).
```
Thus the leading constant drops and the log-log surcharge increases at p=2/3 itself. These are fixed-prior asymptotics; the error term is not uniform as the prior approaches the crossover. For p=1 there is no information deficit with no reads. Using Bayes accuracy rather than the weighted L¹ norm changes only the bounded term.

## Which constant histories need long reads

Use Euclid's signed coefficients in units of 1/6: at right sign + or − the variable-left coefficients are p,3p−2; at left sign + or − the variable-right coefficients are p−1,3p−1. The constant coefficients for ++,+−,−+,−− are 2p−1,p,p−1,0. Actual prior-mixture *constant* masses, including the common mass, are 1/6,p/6,(1−p)/6,0. The coincident constant transcript has follower survival probability q_a on an a-read shore, with q_a≥4^(1−a), equality for consecutive rows.

After both shores open, reaching a variable outcome identifies its signed component (with the opposite sign now known). Thus the only loss is on the four all-agree paths. On a path with positive constant signed mass any opposed variable mass must be reduced to O_p(ε): more quantitatively deficiency is twice the minimum of the total positive and absolute negative masses, and the side containing the constant is bounded below independently of the reads. The same statement with signs reversed holds for the negative constant history. At p=1/2 the ++ constant has signed mass zero, but the two follower components oppose each other, so the longer count must be large. This gives the exact following list of requirements:
```
history    fixed mass      longs when p<2/3       longs when p>=2/3
++         1/6             one                    right
+-         p/6             both                   right
-+         (1−p)/6         both                   both
--         0               none from constants    none
```
In the first column of the table for ++, right is the required one when p>1/2, either when p=1/2. At p=2/3 the variable-left signed coefficient in +− is ZERO, so it does not require a long read; crucially that component still has positive physical probability under the prior mixture.

## Why one required long adds a log-log charge

One can require both shores to be opened initially with only additive cost at most two for proving a lower bound: augment any policy with these probes and let it ignore them entirely when running the original tree. The enlarged transcript never loses information. With private coins fixed, each all-agree sign history then determines its two counts. Repeated physical positions can only worsen the rank lower bound.

On each required long count B, its expected 4^(-B) over private coins is O_p(ε), by the branch loss bound above. Thus Jensen gives E B≥L−O_p(1), and Markov gives P(B<L/2)=O_p(ε^1/2). At a one-long history with constant mass w, let A be the other count (at equal prior, name the longer count B on each coin realization). A physical subpopulation with a follower on the other shore has strictly positive weight for the fixed p; among those, the ones agreeing on all A tested sites follow the same constant transcript. This adds at least c_p(B−1)4^(-A) to the cost, separately from the constant atom's w(A+B−2). It holds even if the variable-short component has signed weight zero. Minimizing wA+c_p(B−1)4^(-A) over A gives at least w log_4 B−O_p(1) for B≥2. The above tail bound on B gives E log_4(max(2,B))≥log_4 L−O_p(1). For two-long histories the two required counts already give 2wL−O_p(1). Summing over the three disjoint constant histories proves the lower bound, including randomized trees.

For the upper bound choose B=L+O_p(1) rounded up on every required long shore. On a one-long history first read the two shores in balance to A=ceil(log_4 L)+O_p(1) each, then concentrate on the required shore. Consecutive reads make every survival probability equal to its q value. Along the balanced phase each varying subpopulation has bounded total expected cost by geometric summation. The remaining short-side survivor mass is O_p(1/L) and hence costs only O_p(1) during the concentration phase. Balance throughout on the two-long histories. The -- branch can be balanced until variation if needed; there is no physical constant component there, so it costs only O_p(1). Variation always terminates the policy. With a fixed additive margin on B this reaches ε. The fixed masses in the table are exactly the coefficients in the claimed expansion.

The discontinuity is therefore a signed/physical distinction: deleting an opposing signed component removes a required long read, but its surviving physical mass now charges the other shore and creates an additional screening term.

Three archive routes: [A4 full-score adaptive cost frontier](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/lagrange-a4-full-score-adaptive-cost-frontier.md) distinguishes an expected price from a fixed read budget; [sparse-suffix majorant](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/heraclitus_gilbreath_sparse_suffix_majorant_ten_million_20261215.md) tracks the thin component that survives an apparent cutoff; [Rule172 critical moving-gap bias](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/fermat-rule172-moving-gap-extremes-critical-bias.md) offers a separate case where crossing a bias threshold changes the active asymptotic bottleneck. This is stationary orientation, not transient Rule210 mixing or the deterministic Rule30 problem.
