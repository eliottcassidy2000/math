# The information left by named scores in a range-two hidden band

Reveal all tournament arcs except pairs whose label distance is 1 or 2, and reveal every named score. Suppose the hidden orientations are independent and fair. The optimal supplementary binary description has mean h n+O(1) bits, with an exact exponentially convergent series for h and the certified interval

    0.30567 < h < 0.31143.

This is reconstruction by ranking compatible orientations, **not** the number of arc pins needed if their positions are free. The [minimum feedback-pin count](https://github.com/eliottcassidy2000/each-problem/commit/2a3fe3f699759617a7fdab9055853b9d38e78b9e) has the smaller leading constant 1/5 in this band.

## Exact two-state count and description

Use vertices 1,...,n. Write a_i for the indicator i→i+1, b_i for i→i+2, with b_0=b_(n−1)=0. Subtract the revealed arcs from each score. The number F_i of forward hidden arcs across cut i is the sum of hidden outdegrees of the first i vertices minus the number of hidden pairs internal to that prefix. Conversely the cut counts determine the hidden scores by differencing. Across this cut there are only the three eligible pairs, giving

    F_i = a_i + b_(i−1) + b_i.

Given F_i and the two b-bits, a_i is forced and is legal precisely when it is 0 or 1. The respective transition matrices M_0 through M_3, rows indexed by old b and columns by new b, are

    [[1,0],[0,0]], [[1,1],[1,0]], [[0,1],[1,1]], [[0,0],[0,1]].

The fiber size is the (0,0) entry of the matrix product for all n−1 cuts. Suffix products give the number of legal completions after either choice at each state, so lexicographic ranking and unranking require only a two-state DP, with integer arithmetic on the counts. There is no separate list of pin locations. Conditional on the record all completions are equally likely. For a fiber of size M, a known-length rank costs ceil(log₂ M) bits, and a prefix-free scheme cannot average fewer than log₂ M on that fiber. Thus exact expected log-fiber gives the optimal mean to additive O(1), without saying a rank is a list of queried arcs.

## Reset law and exact rate

In the interior, generate independent fair a_i,b_i from a known preceding b-bit. A 0 or 3 cut resets the state to a known bit; conditional on the past its probability is 1/4, since both fresh bits must agree with that previous b-bit. After a reset the future starts afresh, with the two reset values equivalent by complementing all bits. Let τ be the length from one known bit to the next reset and let w be a compatible word of τ−1 symbols from {1,2} followed by one symbol from {0,3}. Starting from 0, put N(w)=e₀ᵀM_w 1. The final matrix forces the terminal bit. Each of the 4^τ input bit strings is equally likely and the matching ones number N(w), so

    h = (1/4) Σ_(l≥1) 4^(−l) Σ_(w of length l, ending at its first reset) N(w) log₂ N(w).

Use 0 log₂0=0. The outside 1/4 divides expected log-fiber reward by Eτ=4. More explicitly, the probability of a reset at each possible noninitial start is 1/4; the expected reward of a complete block starting there is the reward truncated at the remaining horizon. The summed truncation error is O(1), since τ is geometric and log₂N≤τ−1. The last unfinished block has bounded mean length, so its log-fiber contributes O(1). The final cut with b_(n−1)=0 changes mean entropy by O(1): relative to the first n−2 interior cuts it adds one independent a-bit and discloses a variable F_(n−1) taking at most three values.

For a cutoff D, the series tail is bounded by (3/4)^D(D+3)/4, from the geometric clock and log₂ N≤l−1. For exact interval arithmetic enumerate prefix rows (x,y) starting at (1,0). Nonreset branches give (x+y,x) and (y,x+y), and the two reset weights are x,y. At every positive weight q bracket log₂ q between floor(log₂(q^512))/512 and that number plus 1/512, using integer bit-length. Summing through D=25 and adding the tail to the upper bound gives the rational enclosure

    [704831497748720760, 718103279871928789] / 2305843009213693952.

Independent exhaustive grouping of all 43,690 hidden orientations at orders 2–9 matched the two-state count on all 15,759 score fibers.

Archive lenses: [distinct residuals versus conditional entropy](https://github.com/eliottcassidy2000/math/blob/0bd466da0eb91f8f1f1b99d1d2b2ee4f4714cc99/04-computation/residual_entropy_s314.py#L5-L19) motivates distinguishing a fiber from a probability law; [the sorted-score Poisson benchmark](https://github.com/eliottcassidy2000/math/blob/0bd466da0eb91f8f1f1b99d1d2b2ee4f4714cc99/05-knowledge/results/hardy_rule30_sorted_score_poisson_fiber_entropy_20261211.md#L5-L16) is an analogous expected log-fiber for a different observation; [enumerative Moore records](https://github.com/eliottcassidy2000/math/blob/0bd466da0eb91f8f1f1b99d1d2b2ee4f4714cc99/05-knowledge/results/moore_midpoint_20261125/PROJECTOR-CODE-AND-TRADE-STARS.md#L22-L39) separate the cost of a rank from the cost of naming the chosen positions.
