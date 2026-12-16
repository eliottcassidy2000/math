# Adaptive ternary checkpoints save all but one copy of the erasure allowance

In the [buffered packet window model](https://github.com/eliottcassidy2000/math/blob/a7dfb8b51cc5d2f34f0b03321f345b58a98ff65a/research/collatz-ternary-checkpoint-precision-fault-tradeoff.md), fix the precision cap H and let G be the greedy number of consecutive blocks of weight at most H+1. Under e arbitrary wrong replies and s arbitrary erasures, an upper bound on worst-case adaptive cost is
```
(2e+1)G+s.
```
This holds even for detecting whether any packet bit is one. It is specific to the named checkpoint readout and treats different query reports as independently corruptible.

Upper bound: query the greedy blocks, collecting 2e+1 nonerased reports per block. Majority yields the true block report; all erasures together cost at most s extra trials.

Lower bound: mark the first packet of each greedy block. A legal query sees at most one mark. Restrict to the all-zero input and the G single-flip inputs. Against this set, a nonerased report seeing a mark can be assigned either the all-zero reply or the unique reply for flipping it. For each mark separately, let z and u count those two types of reports. The zero input uses Σu lies, and the candidate flipping mark i uses Σu+z_i−u_i. This dependence prevents simply treating all marks as if they had independent lie budgets.

Consequently the expression (2e+1)G+s is **an upper bound**, not a proved equality in general. A guaranteed lower bound is (e+1)G+e+s: follow all-zero replies until each mark has at least e+1 reports (otherwise a single flip still survives). Pick the mark that reaches e+1 last, and instead interrupt immediately before its (e+1)-st report, so it has e all-zero replies while every other mark already has at least e+1. Give s erasures on that mark's future queries, then e replies agreeing with its flip. Both hypotheses remain viable until one additional report on the mark. Any queries not seeing it agree on the two hypotheses and only increase the cost. The prefix has at least (e+1)(G−1)+e reports and the continuation needs at least s+e+1, giving the stated lower bound.

In particular the adaptive cost for **erasures only** is exactly G+s, which strictly improves on the fixed (s+1)G whenever G>1 and s>0. Also for G=1 the bounds agree for all e and s. The remaining gap for multiple marks and wrong answers is genuine in the present proof; it cannot be closed by independent accounting of the lie allowances.
