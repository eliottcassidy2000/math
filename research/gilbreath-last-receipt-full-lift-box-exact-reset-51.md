# The last Gilbreath receipt resets at exactly 51 for the entire marked lift box

**Finite-exact SAT replay.** At the last selected receipt, prime **1,965,289**, retain the incoming parity edge and every last-height crossing. Under the actual future consecutive-prime half-gaps, **all** integer lifts of those marks give the same full edge by append **51**, at prime **1,965,979**. The [explicit depth-13 single edit](https://github.com/eliottcassidy2000/abstract-structures/blob/8ae1c92e22eac75b1137a16b5438c6a9eb0f48d0/research/gilbreath-last-receipt-exact-reset-51-one-and-two-old-coordinate-changes.md) still differs at append 50, so the reset time is exactly 51. This closes the finite [51,59] bracket, not the prime-2 wall or a general renewal rule.

## Step 1: sound domains, not independent replacements

The [six-carry transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/0a9339b4da23a6ffd5e5ea8cfbc8fd62621cf49f/research/gilbreath-last-prime-receipt-six-strips-reset-by-59.md) gives sound, possibly larger, carry relations. Run it with 51 append columns, in the [parity-compressed marginal generator](https://github.com/eliottcassidy2000/math/blob/9a8ae0bfb9029dfadbd5db894737cdba1ddf32fe/research/replay-gilbreath-last-receipt-six-strip-domains.cpp). At depth d and append t it records every allowed carry in the corresponding window projections. Re-encoding a carry by floor(c/2) is exact because its parity is known throughout the full rectangle. The two overlap passes only discard tuples with no support on the neighboring window; they cannot discard a true advance of a legal lift. Independent coordinate marginals are not treated as a feasible lift by themselves.

The generator reaches a binary frontier at depth **125** (peak strip relation 581,672 tuples). At append 51 there are **28** depth positions within that frontier where the projected domain still admits a difference from the genuine edge. The remainder are already equal. Beyond the frontier, all carry entries there are binary and have the known parity; the ancient input tail is binary beyond 77. Thus equality after 51 need only be tested within the displayed rectangle.

## Step 2: restore every exact fold simultaneously

The [Boolean replay](https://github.com/eliottcassidy2000/math/blob/1a664b0b5ae3e2dd127271d209c9ff38dfbfb552/research/replay-gilbreath-last-receipt-reset-51-sat.py) rebuilds the genuine old edge, the actual prime gaps, and the exact legal old input domains. For each remaining non-singleton carry, create one Boolean name per allowed value and require exactly one. For every append t and depth d impose the actual fold:
```
c(t,d+1) = | c(t,d) − c(t−1,d) |.
```
The row t=0 is the old variable edge and the top row at depth 0 is fixed by the actual gaps. Every allowed input pair implies the unique corresponding output (or is forbidden if that output is outside its sound domain). Redundant inverse two-value clauses improve propagation and are logically implied by the same equality. The final clause asks for a discrepancy at **at least one** of the 28 remaining positions at append 51.

The instance has **16,134 Boolean variables and 315,189 assertion clauses**. The propositional SAT tactic returns **unsat**. This is a finite Boolean refutation by solver replay, not a failed search or a timeout interpreted as equality. The program asserts the counts and the unsatisfiability status. The parity/binary frontier extends this to the whole edge, and the published witness supplies the matching lower bound. Earlier [four-edit enumeration](https://github.com/eliottcassidy2000/math/blob/1d38460d15038904b92114e7ecb179de7dbd8369/research/gilbreath-last-receipt-four-edit-exact-reset-51.md) is consistent but is not needed for the unrestricted upper proof.

## Reproduce

Save the two linked files as `domains.cpp` and `reset.py` and run
```sh
g++ -O3 -std=c++17 domains.cpp -o domains
./domains 6 51
python3 reset.py sat all
```
The Python script uses the system Z3 shared library (tested with 4.13.3) and no network or stored candidate bank. It reads the generated temporary domain masks. The C++ projection is a **proof aid**, not the SAT solver: its alone-possible disagreements are exactly what the second step eliminates. The [marked overlap interface](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath_cap_handoff_composable_boundary_summaries_20261215.md) supplies the distinction between pruning a boundary and constructing its joint lift. These are marked integer lifts on one known prime continuation; no claim is made for arbitrary continuation or all actual prime anchors.

## Independent encoding check

The same sound marginal file also yields [a separate six-bit arithmetic encoding](https://github.com/eliottcassidy2000/math/blob/21c502a9ea604ac15cda04c33ed52b1ce78da51f/research/replay-gilbreath-last-receipt-reset-51-bitvector.py), not one-hot clauses: each fold is an unsigned comparison followed by one of two nonnegative subtractions. All represented inputs are below 64, so the selected subtraction cannot wrap. It has 3,492 word variables and 9,868 assertions, and the QF_BV solver independently returns **unsat**. The propositional and bit-vector encodings share only the sound marginal bounds and the arithmetic instance. Neither result depends on the exploratory eight-strip bound at 52.
