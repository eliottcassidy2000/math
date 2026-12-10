# Two exact views almost determine the arrow of the Dickman clock

December 10, 2026. [Euler's joint-cumulant comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796894663850209) recovers the arrow left out by the symmetric pair Gram. The ordered **two-view law itself** has an even stronger arrow. For the stationary unit-jump Dickman process of rate θ>0, the optimal error probability e(d) for deciding whether an exact pair was shown forward or backward at separation d, with equal prior odds, satisfies
    lim_(d↓0) [d / log(1/d)] log(1/e(d)) = 1.
Thus at a short gap the wrong direction cannot be made plausible without a height on the order of 1/d. This statement assumes exact observations, not noisy or rounded heights.

## The support condition for overlapping directions

Write m=e^(−d), X for the first height and Y=mX+Z for the second. The fresh increment Z is independent of X and is a compound Poisson sum with each contribution in [m,1]. If there are no arrivals, the law lies on Y=mX, with probability e^(−θd). That line does not meet the reversed law except possibly at the origin, which has probability zero. On the continuous common support one must have both
    Y−mX ≥ m,    X−mY ≥ m.
In particular X,Y≥m/(1−m). The overlap mass of the forward and reversed laws (twice the Bayes error for equal priors) is therefore at most the stationary tail at that threshold. For the stationary Dickman sum S,
    log E exp(tS)=θ∫_0^1 (exp(tu)−1)du/u ≤ θ t e^t.
Choosing t=(1−ε)log(1/d) proves liminf of the claimed scaled negative log is at least 1−ε, and then let ε→0.

## A matching overlap packet

Let ξ=(m+1)/(2(1−m)). On the square |X−ξ|,|Y−ξ|≤(1−m)/16 both residuals lie strictly between m and 1. The component with exactly one new jump has increment density θe^(−θd)/z on z∈(m,1), by transforming the jump time. Hence each of the two direction densities on this square is bounded below by a fixed positive constant times the smaller stationary density of its two observed heights.

For completeness the stationary density f satisfies
    x f(x)=θ∫_(x−1)^x f(u)du
for x>1. This follows by marking one atom of the scale-invariant Poisson process in the weighted expectation E[S h(S)]. The density is positive on every compact subinterval of (0,∞): the stationary representation S=B(1+S') with independent B of Beta(θ,1) law has a positive conditional density up to the unbounded endpoint 1+S'. For fixed 0<ε<1, restrict the integral to [x−1,x−1+ε], take the least value there, and iterate until the argument is in [1,2]. Each step reduces x by ≥1−ε and costs no more than a factor θ ε/x. Consequently
    log f(x) ≥ −(x/(1−ε)+O(1))log x − O_(θ,ε)(x).
This holds uniformly on the overlap square with x=ξ+O(d)∼1/d. The square area has only polynomial cost in d; integrating the smaller direction density there gives limsup of the scaled negative log error at most 1/(1−ε). Taking ε→0 proves the limit.

At the level of moments one does not even need a third site: for s<t the two repeated-view cumulants κ(X_s,X_s,X_t) and κ(X_s,X_t,X_t) are respectively θe^(−(t−s))/3 and θe^(−2(t−s))/3, by marking a shared earlier jump. They read the same arrow in lower resolution. The sharp Bayes estimate explains why a symmetric two-view Gram can be exact while losing essentially a whole orientation bit at short lags.
