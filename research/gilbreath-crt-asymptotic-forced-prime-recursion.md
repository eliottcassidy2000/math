# A short-prime-interval criterion for an infinite forced CRT recursion

[Euler's third forced prime](https://github.com/eliottcassidy2000/math/blob/0be0fb4c83bc20a21fb19d76d6e7d3aa5ffd639e/research/euler-gilbreath-crt-third-forced-prime.md) uses a measured gap to the next prime. There is an all-depth replacement for the gap test: **once the remaining mass is sufficiently small, look two greedy slots ahead, not one.** Baker–Harman–Pintz gives unconditional eventual rigidity, with an unspecified entrance cutoff. This does not certify that the specific third-prime prefix already lies below that cutoff.

## The theorem with its entrance assumptions

In the same length-23 fixed-carrier CRT model, let a strictly winning prefix have total S, intercept U>0, and affine one-slot slope −V, with V bounded below by a fixed constant. Let t=U/V, assume the interval [S,S+t] lies in the interior of [log 2,log 3], assume all weights are at most 1/64, and all primes above the next reciprocal cutoff are still available. Optimize only over extensions of this prefix with mass at most S+t. This last condition is the fractional bound already satisfied by the certified prefix in the original problem.

Uniformly for sufficiently small t, the genuine supremum in this extension problem is the sum of the infinite strict greedy sequence: repeatedly append the largest available prime reciprocal strictly below t and update the prefix. Each fixed initial segment is mandatory for every sufficiently near-optimal winning bank. The optimizing limit is not a finite winning bank.

## Why two lookahead steps suffice

Suppose the largest and the second largest eligible weights are a and b; eligibility means strictly below t. We lose nothing by excluding ineligible weights, by the [one-reversal law](https://github.com/eliottcassidy2000/math/blob/4af5eebc112d51f63267bdb85d82ff6b7aee8771/research/gilbreath-carrier-crt-single-crossing.md). Put α=2−21/40=59/40. The [short-prime-interval theorem of Baker, Harman and Pintz](https://doi.org/10.1112/plms/83.3.532) supplies successive primes at distance O(y^(21/40)) above y for all sufficiently large y. Apply it above y=27+1/t, twice if needed to pass a strict endpoint. Consequently a,b∼t, t−a=O(t^α), and a−b≥c t² by the gap of at least 2 between distinct odd primes. These constants are uniform in the allowed range.

The named leftover cap drops by the exact update

    V_new = V−Wa,   t_new=(U−Va)/(V−Wa),
    W=4P₁−16P₂+16P₄.

Here W<−1/8 by the [pair-transfer bound](https://github.com/eliottcassidy2000/math/blob/6fc83709b7ac838b3dfaa1582f8c4e24e1280a15/research/gilbreath-crt-near-optimum-forced-prime-prefix.md), with the remaining slots being the fixed prefix. Thus V grows, stays bounded away from zero, and r=t_new=O(t^α). The upper budget after a, denoted B_a, is S+a+r, no greater than S+t. Any winning extension containing a has mass at most B_a by majorization with its last mass in one fractional slot. With a omitted and S+a≤X≤S+t, its best cap profile is at most (b,X−S−b). That pair loses at least (a−b)(b−(X−S−a))/8 ≫ t³ against (a,X−S−a), since b∼t and X−S−a=O(t^α). The slope of the latter pair's advantage as X varies is bounded in magnitude by 16. Therefore any omitted-a winner in this range lies at least c₀t³ below B_a; if it lies below S+a it cannot beat the strict finite prefix with a and another positive eligible weight. This uses the earlier capacity envelope and not an independence assumption.

Diffusing r immediately costs O(r²), and 2α=2.95<3: that estimate alone cannot force a. Instead append the next greedy weight a₂, leaving r₂=O(r^α). The loss between the first and second fractional upper budgets is exactly

    B_a − B_aa₂ = (r−a₂)(−W_new a₂)/(V_new−W_new a₂) = O(r r₂).

In the estimate, r−a₂ and r₂ differ by the factor V_new/(V_new−W_new a₂), bounded above and below uniformly. The remaining dispersion now costs only O(r₂²): append a finite set of arbitrarily large primes with very small individual weights, choosing its mass within O(r₂²) of r₂ from below, as in [the finite dispersion argument](https://github.com/eliottcassidy2000/math/blob/9d269a123a7383314cf0025683ee952d6d6eb6c2/research/euler-gilbreath-crt-real-bank-near-relaxed-budget.md). Its positive margin follows by taking a sufficiently large constant in that O(r₂²) undershoot, and then a sufficiently large prime start. The resulting final mass exceeds S+a and gets within

    O(r r₂ + r₂²) = O(t^(α+α²)),   α+α²=3.650625>3,

of B_a. This beats every bank omitting a once t is sufficiently small. In particular a is mandatory on a neighborhood of the supremum, not just for one good witness.

At the next step the reciprocal cutoff has moved far beyond the appended prime since t_new/t→0. All higher primes remain unused; the cap and slope hypotheses persist and the smallness hypothesis improves. Iterate. At every fixed depth the supremum lies between the mass of the new prefix and that mass plus its new t; the first is a strictly winning finite bank and the latter is the fractional upper bound. Since t_new=O(t^α), these bounds meet at the sum of the infinite greedy prime weights. No finite winning bank can attain it, since one can append a sufficiently large fresh prime without consuming a strictly positive advantage.

The cutoff in the prime-interval input and the comparison constants matter for entering the recursion from the concrete certified prefix. This argument supplies an all-depth tail theorem, not a numerical proof of entrance, and not a statement about consecutive prime starts or the unrestricted Gilbreath conjecture.
