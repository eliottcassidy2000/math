# Sharp actual-information schedules must split at the entropy scale

The [universal sharp nested bound](https://github.com/eliottcassidy2000/math/blob/92a032d96dd08912a44962a5fbd27d4244cdb6bf/research/gilbreath-nested-output-worst-prior-information-sharp-ratio.md) prices actual worst-prior information loss under interval output quantization. Its equality case forces a split law, not merely a high-loss budget. This is distinct from the [rigidity for cubic input-menu cost](https://github.com/eliottcassidy2000/math/blob/7ca8883b7626122bb518d9e293fae5fa104e7359/research/gilbreath-nested-deadlines-optimality-rigidity.md); optimality for that other objective is not assumed. [Cauchy’s concurrent proof](https://github.com/eliottcassidy2000/math/blob/4a935b5458ce9c356ec5b9975fd706fc560a3869/research/gilbreath-nested-output-quantizer-sharp-worst-prior-loss.md#finite-windows-and-rigidity-for-the-information-criterion) gives initial-segment logarithmic rigidity for the same information criterion and a lower bound on the largest loss in a window. The distinction here is an explicit bound on the frequency of exceptional cuts in each moving window, also for near-optimal schedules.

Normalize the log span to one, keeping L for its original positive length. At budget n split a gap of length u_n in proportions p_n,1−p_n. Write x_n=n u_n, h=log 2, and c=(e/L) limsup n J_n, where J_n is the worst-prior information lost. If c=1/h is sharp, then uniformly over sufficiently late windows [N,M) with log(M/N)→∞,

    x_n → 1/h,      p_n → 1/2

in harmonic density (weight 1/n). In particular one may not concentrate a fixed positive harmonic fraction of small, oversize, or noticeably unbalanced cuts inside arbitrarily long multiplicative windows. This is stronger than density along initial segments but does not forbid sparse exceptions or assert the gaps themselves are equidistributed.

## The window inequality

For any fixed d>c define a nonnegative loss of entropy credit

    D_n(d) = d h − x_n H_2(p_n)   if x_n≤d,
             d h                  if x_n>d,

where H_2 is binary entropy in nats. There are constants B_d and N_d, depending on the schedule and L, such that for all M>N≥N_d,

    Σ_(N≤n<M) D_n(d)/n ≤ (d h−1) log(M/N) + B_d.

First, the single-bin lower bound gives longest normalized gap O(1/n); hence the partition entropy lies between log n−O(1) and log n. The gain at a split is exactly u_n H_2(p_n). Second, the total gain of **all** oversize splits x_n>d, over all sufficiently late times, is finite. To see this choose λ strictly between c and d. The subcollection lower bound used in the [sharp-information proof](https://github.com/eliottcassidy2000/math/blob/92a032d96dd08912a44962a5fbd27d4244cdb6bf/research/gilbreath-nested-output-worst-prior-information-sharp-ratio.md#lower-bound-only-a-summable-entropy-gain-hides-in-exceptional-bins) bounds the number of length≥λ/n gaps by a constant. Choose a fixed geometric block ratio β>1 with d/β>λ. Every oversize split during a block starting at A descends from one of those boundedly many roots at A. Their total length is O(1/A), and refining each into at most O(A) leaves gains O(log A/A) in all. This is summable over blocks and bounds the oversize contribution in *any* window by the same constant. Finally the left side is d h times the harmonic window length less the total actual entropy gain plus the oversize gain. Use H_M−H_N≥log(M/N)−O(1) and the harmonic sum estimate. This proves the claimed finite-window inequality, with no prescription for how to choose the cuts.

## Equality and stability

On small-parent cuts with x_n≤1/h−ε the credit loss is at least εh. On x_n>d it is d h. On |p_n−1/2|≥ε with x_n≤d it is at least 2d ε², because H_2(p)≤log 2−2(p−1/2)². On a noticeably unbalanced oversize cut it is also at least d h. Thus the inequality gives actual bounds on the harmonic fractions by dividing its right side by the corresponding positive credit loss and then by the harmonic window length.

At c=1/h, choose d arbitrarily close above c and below c+ε. The upper bound for each fixed bad-cut fraction tends to zero as d↓c after taking the uniform long-window limit. The single-bin bound gives bounded x_n, so convergence of x_n and p_n also holds in each finite harmonic L^r norm on these windows. When c is only near sharp, the same bound quantitatively controls small-parent and unbalanced cuts and the upper parent threshold c+ε. The constants in the finite-window remainder are not asserted uniform as d↓c.

This is a rigidity statement for worst-prior loss of nested *interval* quantizers in a synthetic model, not for arbitrary encoders and not for prime-gap heights.
