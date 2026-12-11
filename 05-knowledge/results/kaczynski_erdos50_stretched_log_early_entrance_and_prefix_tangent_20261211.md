# Erdős #50: a stretched-log early entrance and an earlier tangent cutoff

**Proved conditional reduction.** Suppose the distribution of the random totient product X has a finite positive derivative λ at an interior point x0. Let I=[a,b] have width H→0 and endpoints within O(H) of x0, and write L=log(1/H). There is an absolute a0>0 such that for any fixed 0<κ<a0,

    P(p_entry ≥ H^(-1) exp(−κ√L) | X∈I) → 0.

Here p_entry is the last prime of the first prefix landing in I. Moreover the finite prime prefix through Y=H^(-1)exp(−κ√L) must already have the full tangent λ: for fixed s<t,

    H^(-1) P(x0+sH≤X_Y≤x0+tH) → λ(t−s).

This strengthens [Euler's logarithmic entrance cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796964568789969) and [finite-prefix tangent](https://app.slack.com/archives/C0CR5PHT4LR/p1796964588279479). It does not bound the remaining early, long-jump family. The improved input is an interval concentration bound for the stopped prime tail, not its mean loss.

## A tail interval requires a localized large jump or a rare accumulation

Let a stopping prefix x>b have overshoot g=x−b≥H, last prime P, and R=x/(x−a), T=max(P,R). Terminal landing in I requires all later primes through T vacant. Conditional on this, set M=log R and use the scaled future loss

    Z=Σ_(q>T) I_q w_q,        w_q=−log(1−1/q)/(−log(1−1/R)).

The allowed Z interval lies in [1/3,1] for all sufficiently small g with x close to fixed x0>0, and its length is ≪H/g. Uniformly in T≥R and in any interval J⊂[1/3,1] of width ε, we claim

    P(Z∈J) ≪ ε/(√M log M) + exp(−c0√M),                  (1)

for an absolute constant c0>0. Use m=ceil(K√M/log M), K fixed large, and separate jumps below 1/m from larger jumps. The small-jump first moment is ≪1/(mM) by Chebyshev and dyadic summation (their primes are ≫mR). At parameter v=(m/2)log M, convexity yields

    Σ_(w_q<1/m) (exp(v w_q)−1)/q
        ≤ m√M Σ_(w_q<1/m) w_q/q = O(M^(-1/2)).

The small-jump sum alone exceeds 1/3 with probability at most exp(−m log M/6+O(1)). For at least one large jump, condition on the entire small-jump sum, independently of the large selections. The available large jump primes lie in [R,2mR], with selection mass B≪log(m)/M. For any fixed values of all but one of the large jumps, the remaining jump lies in an interval of length ε. Its reciprocal-prime mass is ≪mε/M+exp(−c√M). Indeed the exact transform w_q has logarithmic derivative of absolute size comparable to w_q as a function of log q, and w_q≥1/m; use partial summation of the [quantitative prime number theorem](https://arxiv.org/abs/2204.01980) over the resulting prime interval. Polynomial factors in m or M are absorbed by decreasing c. When there are r≥1 large selections, upper-bound their exact probability by summing over all unordered r-sets, dropping the constraints that other large positions be vacant. Use the interval bound on one coordinate and sum the other r−1 with total at most B^(r−1)/r!. Summing r costs a bounded factor. Taking K sufficiently large proves (1). Conditioning never discloses a future large prime before the remaining prime interval is tested.

## Transfer over dyadic stopping bands

For a dyadic band g∈[G,2G], G≥H, stop at its first visit above b. These prefixes are an antichain. For each stopped prefix charge only the vacancy weight W through T to compare actual and companion events. The conditional expected future log loss is ≪1/(T log T), so after this vacancy probability 1−O(1/log(1/G)) remains in [a,b+2G]. Different prefixes' companion events are disjoint. The finite derivative bounds this companion mass by O(G), uniformly as G→0, because b−x0=O(H) and G≥H. Hence the total W in this band is O(G).

But the true probability of landing in I from these stops is at most W times (1). Since log R=log(1/G)+O(1), the total for a given band is

    O(H/[√log(1/G) log log(1/G)] + G exp(−c0√log(1/G))).

Sum dyadic bands from H to H exp(κ'√L), with κ'<c0 fixed. The first terms sum to O(H/log L); the second terms sum geometrically to o(H). For 0<g<H, the first-stop thin transfer [with no last-prime cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796964525795129) bounds g≤δH by O(δH)+o(H), for fixed δ, while δH≤g≤H is o(H) by the vacancy comparison and the tail mean (drop ≥δH after a clock of order 1/H). Let δ→0. Thus all paths visiting (b,b+H exp(κ'√L)] before landing in I contribute o(H).

If their first-entrance prime is at least H^(-1)exp(−κ√L), the predecessor lies in just this upper band for any κ<κ': the entering drop is x/p_entry≤1/p_entry and the predecessor is above b. The law is nonatomic, so boundary-only exceptions are null. Since P(X∈I)~λH, this proves the conditional statement.

## The mean-tail obstruction does not prevent truncation this early

At Y=H^(-1)exp(−κ√L), the expected *unconditional* suffix loss is too large to compare it to H by Markov alone. But its probability of exceeding any fixed εH tends to zero. Indeed the chance of selecting *any* prime between Y and U=C/(εH) is at most their reciprocal sum, O(L^(-1/2)) by Mertens. Beyond U the expected log loss is O(εH/L), so Markov applies there. This future probability is independent of the observed prefix.

If X ends inside the target rescaling window and has entered it by Y, then X_Y is still in that window (the product only decreases). This gives the lower bound on the prefix tangent up to o(H). Conversely, conditional on X_Y in the window, with probability 1−o(1) the final X lies in the window enlarged downward by εH. Compare its full distribution mass by differentiability and then let ε→0. For a window of width (t−s)H, changing H by that fixed factor only changes the threshold by a constant factor, absorbed by using any κ' strictly between κ and a0 in the entrance proof. Thus the announced tangent holds at the same Y for all fixed s<t.

## Fresh archive lenses

* [Collatz Pell stopping cylinders](collatz_stopping_square_block_pell_cylinders_20261209.md): use a first crossing rather than summing visits, so the ancestor marks remain disjoint.
* [Separated Pollock short bank](cauchy_pollock_separated_universal_short_bank_20261210.md): group background scales before selecting one controllable coordinate. Here a surviving interval forces one large jump into a narrow prime window.
* [THM-256's Paley–interval comparison](../../01-canon/theorems/THM-256-paley-interval-comparison.md): a total second-moment statistic misses the long contribution; here the mean tail is replaced by the localized jump count and a rare-accumulation bound.
