# One wrong answer plus one erased answer: exact joint budgets

Combine [the finished one-error banks](https://github.com/eliottcassidy2000/math/blob/29bb2d6e4fa4749b72d4746ff9d20e94285be6bc/research/gilbreath-folded-fault-bank-eight-nine-exact.md) with their [erasure bounds](https://github.com/eliottcassidy2000/math/blob/632061414b783f233e7b78adb09b246769de3793/research/gilbreath-folded-optimal-bank-fault-overhead.md). To correct one unknown wrong and one flagged erased answer jointly, distance four is necessary and sufficient: after puncturing the erased coordinate the remaining distance must be at least three. Append a total XOR to each optimal distance-three bank. The new read is still a fixed XOR of the original physical planes, and every odd Hamming distance increases by one.

This universal upper bound is also exact. A feasible distance-four bank of length n could be punctured at any fixed coordinate to give a length-(n−1) distance-three code on the same actual words, contradicting the established lower bound if n were any smaller. Puncturing preserves admissibility of physical XOR reads and does not assume a linear code on the full ambient input space.

```
depth                  140 145 150 155 160 165
one wrong                11  10   9   8   6   3
one wrong + one erased   12  11  10   9   7   4
```
The argument holds for arbitrary finite feasible languages if the single-error bank is known to be optimal; more generally every optimal distance-(2t+1) binary XOR bank lifts by one to an optimal distance-(2t+2) XOR bank. This adds one unit of erasure tolerance, not one unit of error tolerance. The all-group arithmetic certificate and physical prime-witness cost are separate questions.
