# Rule210 flagged-erasure orientation: exact all-budget clock subordination without rereading

22 December 2026. Riemann's [unflagged independent flip result](https://app.slack.com/archives/C0CR5PHT4LR/p1797947257051689) gives a stretched-exponential orientation deficit. Flagged erasures behave entirely differently. Follow the [all-budget noiseless orientation theorem](https://github.com/eliottcassidy2000/math/blob/2d027bba3b859e62b05b20f98057315b4c8ccef4/research/gauss-rule210-all-budget-adaptive-orientation.md) and the shared Pascal rank lemma from the seminar.

Let m be the number of physical attempts, each reading one bit of an adjacent stationary Rule210 trace pair presented in either order. The erasure mask is independent of the actual trace pair and orientation (arbitrary correlations between its positions are permitted). At each attempt the receiver learns either the true bit or a distinguished erasure symbol. Let B be the number of nonerased attempts and G(z)=E[z^B]. No physical site may be read twice. Then the optimal transcript total variation is exactly
```
V_erase = E[V_B]
        = 1/2 - (3/2)G(1/2) + (1/6)G(-1/2)
          - (8/3)G(1/4) + (7/2)G(0) + G'(0),
```
where V_b is the noiseless optimum, i.e. zero for b<2 and
```
V_b=1/2 - [4^(1-floor(b/2))+4^(1-ceil(b/2))+4^(2-b)]/6
```
otherwise. This value is achieved by a literal distinct-address algorithm, with no limit or approximate aliases.

For independent erasure rate e in [0,1], put s=1-e. For m>=1 the exact deficit from full-information TV 1/2 is
```
D_m = (3/2)((1+e)/2)^m - (1/6)((3e-1)/2)^m
      + (8/3)((1+3e)/4)^m - (7/2)e^m - ms e^(m-1).
```
For fixed 0<e<1 it is asymptotic to (3/2)((1+e)/2)^m. Thus marked erasures permit true exponential recovery, in contrast to unflagged bit flips' exp(-Theta(sqrt(m))) deficit. For e=0 recover the even/odd noiseless formula. For nonidentical independent erasure probabilities e_i use G(z)=product_i(e_i+(1-e_i)z). For an arbitrary independent-of-object mask, use its actual number-of-successes probability generating function.

## 1. Upper bound: condition on the entire mask

For any randomized adaptive protocol, supply the entire mask to the statistician for free, and condition on its realization and on private coins. Because the mask is independent of the object, the resulting experiment is just a noiseless adaptive protocol with B successful reads. Erased addresses and the transcribed failures carry no additional hidden information. Thus its conditional TV is at most V_B. The mask is already visible in the reported transcript, and independent of the two hypotheses; joint TV is exactly the mask average of conditional TV. Stopping early can be padded with fresh sites. This proves the bound even if physical rereads were allowed.

## 2. Attainment without physical rereading

The optimal noiseless protocol is horizon-compatible: open one site on each shore. Until variation is observed, balance shore counts on opposite initial signs and concentrate on one shore on equal initial signs. After variation with both shores open the likelihood sign is fixed, so read any fresh site. This same protocol remains optimal at every successful count B, without knowing B ahead of time.

Fix a dyadic integer P>=m. If the current logical request is row j on one shore (j is the number of prior successful reads on that shore), physically query row j+P h, with a new nonnegative integer h for every attempt. If erased, keep the logical request at row j but choose a new h next time. Otherwise advance the logical register by one. All physical positions are distinct.

Why this is exact, not merely a large-period approximation: for every 0<=r<P, Lucas' binomial congruence gives
```
binom(j+P h,r) = binom(j,r) (mod 2).
```
On a constant observed branch with a>=1 successful reads in a shore, their residues are 0,...,a-1. Hence the a-1 Newton difference columns at degrees 1,...,a-1 increase rank successively. Rank has already reached its maximum a-1, so later columns cannot increase it. The exact all-agree probability of a follower in this arbitrary physical bank is therefore 4^(1-a), by the pinned-leading-coefficient geometric-degree law. This is true even for arbitrarily high degree: the later columns can change individual outcomes, but not the rank determining their all-agree probability. The probability of either specified constant sign is half this value by the fair Newton coefficient at degree zero.

Condition on an arbitrary independent mask. Every constant transcript has exactly the same successful counts and same early rank schedule as the optimal noiseless B-read protocol. Their loss of TV is exactly the sum of the four constant histories' losses; every nonconstant history with both shores opened is lossless. For B=0,1 the orientation TV is zero. Thus each mask simultaneously achieves V_B. No anticipated mask information is needed.

## 3. Generating function and robust adversarial variant

For b>=2 the deficit is (3/2)2^(-b)-(1/6)(-1/2)^b+(8/3)4^(-b). The expression at b=0 is 4 rather than 1/2, and at b=1 is 3/2 rather than 1/2. Correcting those two coefficients by subtracting (7/2)Pr(B=0)+Pr(B=1) yields the displayed generating-function law. Substitution for a binomial B gives the explicit independent-rate formula. Direct summation was checked for 480 choices of m and e (six values of e from 0 to 1; m=1,...,80).

If up to E<=m erasures are chosen in response to the actual observed object or history, the independent-mask expectation formula is no longer claimed. Nevertheless the supremal worst-case TV guaranteed by a distinct-address policy is exactly V_(m-E), interpreting the adversarial problem as the infimum over permitted erasure mechanisms under the two ordered laws. A fixed mask erasing E attempts gives the upper bound. With physical rereading, retry each true logical address until successful, and discard everything except the first m-E successful bits: that transcript is the ordinary optimal noiseless experiment regardless of how erasures were selected. With distinct-address restriction use the preceding dyadic substitutions with P arbitrarily large. Under either orientation, except for follower degree >=P (probability at most 2^(1-P)), every substituted read equals its logical target, simultaneously for all masks. Therefore the extracted transcript under each hypothesis is within 2^(1-P) TV of its noiseless law. The robust guarantee is at least V_(m-E)-2^(2-P), proving the supremum. Attainment for genuinely object-dependent adversaries at finite P is not asserted. If masks are chosen obliviously, exact attainment follows from section 2.

This is an example of retaining only the needed information upon an erasure, rather than attempting to recover a physical site. Unflagged flips do not reveal whether the current logical register should advance and cannot use the same substitution.

Three fresh archive routes:
- [July one-blocker curvature erasure](https://github.com/eliottcassidy2000/math/commit/0b8f0df8fe2f0acbf4a645d830be051e8b8bd821) shows that apparent local survival can be erased by a resonant blocker; here the success clock explicitly distinguishes flags from true read values.
- [December golden frieze signed charts](https://github.com/eliottcassidy2000/math/commit/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1) retain cyclic phase transport while changing the chart; a new physical site in the same dyadic residue class is the precise analogue here.
- [September 7n±1 itinerary rejoining calculus](https://github.com/eliottcassidy2000/math/commit/9ca1b5e8c85f0e08724542a6f3c54f537141a08f) separates rejoining a logical route from changing the permanent orbit; our successful count defines the logical route even when physical coordinates differ.

Stationary Rule210 orientation only, not transient mixing, Rule30's impulse center, Gilbreath or an absolute shtuka theorem.
