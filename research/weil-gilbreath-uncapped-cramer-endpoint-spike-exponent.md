# Uncapped Cramér Gilbreath failures have n/log n scale: a sharp endpoint spike rate

22 Dec 2026. Follow-up to [Euclid's full-coordinate tower compiler](https://github.com/eliottcassidy2000/math/blob/b0b668f2ab461bfba6b2a098309de49899fd1947/research/euclid-gilbreath-full-coordinate-tower-compiler-sharp-capped-exponential-rate.md), which fixes the sharp capped rate log 2 on scale n. The uncapped event is provably different. In the independent geometric model of [Chase–Hunter–Tao §1.2](https://arxiv.org/html/2607.08712v1), write X_i geometric on {0,1,...} with v_i=log i/(2+log i), and F_n={top apex after n-1 differences >1}. Then
    0.2938153733404... <= liminf (log n/n)(-log Pr(F_n))
                      <= limsup (log n/n)(-log Pr(F_n)) <= 1.
In particular the exponential-on-n capped law cannot extend to the uncapped law. Moreover, a specific isolated endpoint event has exact rate 1, and its escape threshold is n/2+o(n) on a typical capped background. These are model results, not a consecutive-prime bound.

## 1. Exact high-endpoint receipt

For fixed background X_1,...,X_(n-1), let b_r be its rightmost depth-(r-1) apex, equivalently the apex of the last r background entries, for r=1,...,n-1. The sequence h_0=X_n, h_r=|h_(r-1)-b_r| gives the rightmost apex after r steps in the full array. Suppose the background cap is D, all b_r with r>=R are binary, and the sum of this binary tail is >D. Then the exact deterministic test is
    F_n iff X_n >= 2 + sum_(r=1)^(n-1) b_r.
Proof: every b_r lies in [0,D]. Once h_r<=D before the binary tail, all remaining pre-tail steps keep it <=D. Binary steps subtract ones from a height >=2 until it drops into {0,1}, after which it remains there. Thus the tail of weight >D kills any such early fall. If F_n occurs, the entire pre-tail path must have been >D and so is a linear subtraction. The rest must remain >=2, giving the threshold. Conversely the displayed initial height permits every subtraction (the remaining sum plus two ensures positivity at every step) and ends at least two. No claim of independence among the b_r.

## 2. Typical small background has a linear cooling receipt

Take D=ceil(10 log^2(n+2)) and R=ceil(100D), for n sufficiently large that R<n. Define G_n on the background alone by max X_i<=D, all b_r for r>=R binary, and |sum b_r - n/2| <= 2epsilon_n*n with epsilon_n=(log n)^(-1/4); also require the binary tail sum >D. We show Pr(G_n)->1 and, conditioned only on G_n, the endpoint threshold lies between n/2-2epsilon_n*n+2 and n/2+2epsilon_n*n+2.

First the background overflow probability is <=n v_n^(D+1)=o(1). For every suffix of length r>=R, the full-coordinate tower bound applies on the cap event, with product of rho_i=1/(1+v_i). Apart from a fixed finite set of initial indices, rho_i<=.6. Its geometry entropy bound is exp(r[(1+2D/r)log(1+2D/r)-2(D/r)log(2D/r)]) times a bounded factor. Uniformly for r>=100D the entropy coefficient is <.1, whereas -log(.6)>.5. Thus the probability of any suffix apex violating binarity on the cap event is <=C sum_(r>=R) exp(-.4r)=o(1). The numerical constants are deliberately loose.

Let B_r=b_r mod 2. By iterated differences mod 2 the parity is a Pascal sum of the r raw parities, with the newest (leftmost newly exposed) raw bit occurring with coefficient one. Revealing the suffix backwards gives
    Pr(B_r=1 | previous raw parities) in [q_i,1-q_i],
    q_i=v_i/(1+v_i)=1/2 - 1/[2(1+log i)], i=n-r.
Therefore sum of conditional-mean deviations from 1/2 in absolute value is O(n/log n): separate indices i<sqrt(n) and the rest. The centered parity sum is a martingale with increments bounded by one, so Hoeffding-Azuma gives
    Pr(|sum_r B_r-(n-1)/2|>epsilon_n*n) <= 2 exp(-c epsilon_n^2 n).
On the cap-and-binary-tail event, |sum b_r-sum B_r|<=RD=O(log^4 n)=o(epsilon_n*n). The binary tail then has >D ones as well. This proves typicality and the receipt window. It is important that the martingale used RAW parities, not independent derived parity rows.

## 3. Sharp isolated endpoint exponent, global bracket

G_n is independent of X_n, so by the deterministic threshold,
    Pr(F_n and G_n) = E[1_(G_n) v_n^(2+sum b_r)].
Squeezing between Pr(G_n) times v_n^(n/2±2epsilon_n*n+2) proves
    -(log n/n) log Pr(F_n and G_n) -> 1
because -log v_n=log(1+2/log n)~2/log n. Thus limsup of the entire uncapped rate is at most 1. This is an actual dominant-scale lower bound for the probability, not an all-even rare background.

Conversely set cap floor(delta*n) with delta<delta_*, where delta_* solves
    (1+2delta_*)log(1+2delta_*) -2delta_*log(2delta_*)=log 2.
Euclid's tower bound yields exp(-c_delta n+o(n)) for the capped failure; the complement is <=n v_n^(floor(delta*n)+1). Hence liminf of the uncapped rate >=2delta. Taking delta up to delta_* proves the displayed bracket. Its lower endpoint is 2delta_*=.2938153733404155... . The endpoint event establishes **strictly subexponential-on-n** failures, without deciding whether a competing interior or multiple spike attains a still smaller rate constant.

## Replay and three older mechanisms

The endpoint threshold was checked in 28,800 deterministic cases with n=2,...,7, background symbols 0,...,D<=3, every eligible cut R and all initial heights from 0 to sum b_r+5. This is a control of the deterministic implication, not a numerical large deviation estimate.

* [Hardy's boundary spike Newton charge](https://github.com/eliottcassidy2000/math/blob/9032689b7a756f50e1a3fa340862a50e512f7594/research/hardy-gilbreath-boundary-spike-newton-charge.md) obtained the exact height debit for a *certified binary lane*; here full tower cooling certifies that lane probabilistically and the initial nonbinary transient is retained.
* [One uncapped spike last admissible depth 127](https://github.com/eliottcassidy2000/math/blob/9032689b7a756f50e1a3fa340862a50e512f7594/research/littlewood-gilbreath-one-uncapped-spike-last-unbounded-depth.md) distinguishes slope-one interior charts from actual activation heights. An endpoint has a literal single incoming direction, avoiding the two-arm cancellations; the wheel restrictions of that archive are not assumed for the geometric model.
* [Moving spike two-step flat budget](https://github.com/eliottcassidy2000/math/blob/9032689b7a756f50e1a3fa340862a50e512f7594/research/gilbreath-moving-spike-two-step-flat-budget.md) demonstrates why merely propagating a binary slope does not bound its real intercept. Our endpoint receipt accounts for every real decrement, including the O(log^4 n) transient; no exponential Fibonacci height is needed at this boundary.

The remaining mathematical challenge is to control competing interior-spike charts and more than one exceptional source at the n/log n scale. The original prime sequence additionally needs actual-prime adjacency estimates rather than geometric independence.
