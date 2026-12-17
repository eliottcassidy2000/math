# Local named-word frequencies survive a global sparse-edit budget

Combine the [local backward clock](https://github.com/eliottcassidy2000/math/blob/b871d5132c39f7f62d26f7ca2d575494a5d2a64e/research/gilbreath-granville-named-cubes-and-local-sparse-word-normality.md), the [pair-weighted wheel drift](https://github.com/eliottcassidy2000/math/blob/89238e7b047e4b920349ef181dc09ef633bf105f/research/gilbreath-granville-pair-weighted-drift-and-adaptive-edit-rate.md), and the [last-letter discrepancy recurrence](https://github.com/eliottcassidy2000/math/blob/57d7bb6404e7be73ec53349bcdab6cb95409bdd5/research/gilbreath-granville-growing-words-last-letter-recursion.md). The edit budget here is global: an adversary may use it anywhere on the raw tape, even when the named read only uses a short antidiagonal window. This is a theorem about the independently retained sieve model, not consecutive primes.

At dyadic physical scale N, take a retained endpoint of rank n whose physical position lies in [N/2,N]. Let the schedule of starts lie in an interval of length P≥N^η, with η>0 fixed. For arbitrary distinct prescribed offsets numbering at most C log N, any binary pattern, and up to m edited raw gap parities at the endpoint, its count on this schedule differs from the fair count by at most
```
O_(C,η)(P r_N + sqrt(P (log² N + m log(en/m)))),
   r_N=(log log N)^(3/2)/sqrt(log N).
```
The claim is almost sure, eventually, simultaneously over all endpoints, windows and all deterministic schedule families of size exp(O(log² N)) per scale, as well as every choice of the edit mask. To allow all intervals as schedules costs only a polynomial factor. Use zero for the entropy term at m=0. This bound concerns parity; edited raw parity has no accompanying integer-height assumption.

In particular, for schedules of positive density in the interval of length P, even a global budget
```
m = O(P (log log N)^3/(log N)^2)
```
still gives vanishing relative error for every named word of length b≤(1/2)log₂ log N−(3/2)log₂ log₂ log N−ω(N), for arbitrary ω(N) tending to infinity. If P is comparable to n one can use the larger budget already proved by the whole-edge argument. No assertion of sharpness is made for local edits.

## Proof

Use the local bias argument with the improved pair-weighted average B(x)=O(r_N) in each complete wheel period at physical locations ≥N^(η/4), where log of the physical location is comparable to log N. Its incomplete-period loss, summed over dyadic blocks, is N^o(1); the early segment costs O(N^(η/4)). Exactly the exponential Markov argument in the local backward-clock note then gives O(P r_N) sum of B(x) on every interval containing at most P visited retained sites, for all P≥N^η, eventually almost surely. The bias weights are deterministic and bounded before multiplying by the independent retention indicators. The concentration exponent is of order at least P r_N, so the union over physical intervals and integer P is summable.

For a fixed deterministic global edit mask, its image under the binary Pascal transform is deterministic in backwards rank coordinates at a fixed terminal site. Thus on either the raw parity sequence or the antidiagonal parity sequence the edit multiplies the corresponding sign by a deterministic sign. List the named offsets in increasing order. In the last-letter recurrence, the shorter matching prefix is predictable at the last reveal. As scheduled starts vary, the last reveals are distinct and span at most P consecutive ranks: the size of the largest offset does not enlarge that span. The conditional means therefore cost O(P r_N). The martingale part has at most P bounded increments, allowing skipped reveals and stopping at exhaustion, as in the local backward proof. Maximal Azuma at the displayed square-root threshold, with a sufficiently large constant, pays for all deterministic masks of weight at most m, all budgets, physical endpoints, start intervals, offset tuples and patterns. To see the entropy count without conditioning on the rank, use a deterministic upper bound M comparable to N/log N for all ranks in the physical block, on the same eventual event as in the backward proof. The mask count is exp(O(m log(eM/m))), which has the same order in the exponent as the stated entropy term since M and n are comparable. All choices except the masks cost exp(O(log² N)). Thus the union has a summable remainder, including edits chosen after seeing the sample.

Apply the recurrence to the same selected starting positions at every truncation. Each previous discrepancy is multiplied by 1/2, so the bound has no extra b factor. For the relative claim, log(en/m)≤O(log N) when m≥1, making the proposed budget's entropy term O(P r_N²); log² N is negligible compared to P r_N² at polynomial P. Dividing by the expected count, comparable to P 2^(−b), now gives o(1) in the stated range.

The separation remains important: a global entropy budget buys local frequency protection, but finitely many raw flips may still prescribe the first few newest-depth bits. The result does not control an integer fold at those marked depths or establish the signed drift estimate for actual primes.
