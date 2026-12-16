# Exact adaptive fault cost for ternary Collatz packet checkpoints

In the [buffered packet window model](https://github.com/eliottcassidy2000/math/blob/a7dfb8b51cc5d2f34f0b03321f345b58a98ff65a/research/collatz-ternary-checkpoint-precision-fault-tradeoff.md), fix the precision cap H and let G be the greedy number of consecutive blocks of weight at most H+1. Under e arbitrary wrong replies and s arbitrary erasures, the exact worst-case adaptive cost is
```
(e+1)G+e+s.
```
This holds even for detecting whether any packet bit is one. It is specific to the named checkpoint readout and allows repeated queries to be separately reported.

**Upper bound.** Process the greedy blocks in order and track how many errors are still allowed. If E errors remain, keep querying the current block until some nonerased residue has appeared E+1 times. That residue is necessarily correct, even if the corrupt readings are all distinct. Now count all contradictory nonerased reports in this block and subtract their number from E before moving to the next block. Across the entire run there are at most e actual wrong reports and s erasures. For each block at most e+1 of its reports were correct, so the total is at most (e+1)G+e+s. The algorithm works for full recovery.

**Lower bound, even for detection.** Mark the first packet of each greedy block. No legal query sees two marks. Compare the all-zero input with the G inputs that flip exactly one mark. Follow the truthful all-zero branch. Before any correct strategy can terminate, every mark must have been seen e+1 times; otherwise the corresponding flip is still feasible. Choose the mark that reaches e+1 last and interrupt immediately before its (e+1)-st report. At least (e+1)(G−1)+e queries have occurred, and exactly e of them on the selected mark.

For subsequent queries not seeing the selected mark, give the common truthful reply. For successive queries seeing it, erase the first s, then give the truthful single-flip reply e times. This entire transcript is consistent with the zero input using e wrong answers in the continuation, and with the flip using e wrong answers in the prefix; both use s erasures. The two inputs still cannot be distinguished until at least one further query. Hence the worst case is at least (e+1)(G−1)+e+s+e+1=(e+1)G+e+s.

The exact fixed cost is (2e+s+1)G by the linked theorem. The adaptive saving is (e+s)(G−1). The difference comes from carrying one global fault budget between blocks rather than charging each block its own maximum fault count.
