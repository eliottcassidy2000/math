# A blue promise is not the same as evaluating on blue inputs

The [blue folding result](https://github.com/eliottcassidy2000/abstract-structures/blob/e15d4967f9e5e01e571caf74c71efbf2a16faf08/marked-tournament-projection/optimal-cut-history-query-cost-by-color.md) assumes the reader is told in advance that its input is blue. If the reader must instead return the exact history on *every* board, then **on every blue board it must query at least n−2 raw chord bits**, even if its cost is scored only on blue boards. Randomized readers with zero error obey the same bound.

Indeed each span-two chord is pivotal on every input. Choose a cut crossed by that chord; at span two it sees either one bit (at an end cut) or two bits. Flipping the chord changes which colors have appeared at that cut at span two: it flips the unique color in the first case, and toggles equal versus unequal in the second. Thus changing an unread chord changes the desired paired history while preserving all answers so far. There are n−2 such chords, and no raw query reads two of them. A blue-promised algorithm need not guard against a one-bit perturbation that breaks reflection; folding reduces its leading budget to c/2, at most 0.815 by the available [ordinary adaptive upper bound](https://github.com/eliottcassidy2000/math/blob/1c345c4974f1482cba00031603fbc117786cdb70/research/tournament_cut_history_span_four_optimal_fixed_order_20261213.md#span-five-and-the-independent-adaptive-span-three-improvement). This is a strict leading-cost separation, not a worst-case or average-case comparison on different input distributions.

## A local model with an exact intermediate cost

Let a cut have b fair remaining chord bits. Its paired reflected cut has b parallel coordinates. Query the two raw banks separately, and return both OR values, with correctness required for all pairs of banks. Evaluate the cost on the hidden-blue distribution in which the second bank is an exact copy of the first. The optimal mean cost is
```
                         3+(b−3)/2^b       (b>=1).
```
Query the first bank to its first 1, then query just its reflected witness in the second bank. If that witness fails off the diagonal, solve the second bank normally. If the first bank is all zero, query the second bank normally too.

For a lower bound, until the first 1, each newly encountered coordinate index carries an independent fair bit, while querying the duplicate of a known zero cannot help find a 1. Any correct reader must encounter every index on the all-zero diagonal input, where it must query all 2b bits. On the event of a first 1 at the j-th newly encountered coordinate (probability 2^(−j), j<=b), at least j raw queries have been made, and at least one further positive witness must be queried for the other bank. Thus the lower bound is sum_{j=1}^b (j+1)2^(−j)+2b·2^(−b)=3+(b−3)2^(−b). The policy attains it.

For b=3 the promised single-bank cost is 7/4, the hidden-copy cost is 3, and the independent-bank mean cost is 7/2. The hidden-copy model can save queries by guessing *where* a witness is, not by treating an unqueried witness as certified. This local computation does not settle the global exact hidden-blue rate with overlapping cut banks.
