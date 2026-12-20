# Online selection certifies the exact row-110 seed with 109,517 gaps never queried

On the same 262,144-prime-half-gap prefix from 3 through 3,681,151, start with the **standard** four-wide colors and exact parity (values 1 and 2 are singleton colors). Unlike [the offline 155,484-site bank](https://github.com/eliottcassidy2000/math/blob/1f5fcc683fb19ab95ca795bd0959df127bc0bdd2/research/gauss-gilbreath-row110-155484-coarse-box-certificate.md), this policy does not need the true magnitudes of the omitted sites even to find the bank.

The fixed policy below makes **102,848 exact queries** out of 212,365 initially two-choice positions. It leaves **109,517 genuinely ambiguous positions**. All 2^109517 independent completions have the same entire row 110, and they preserve the leading wall and give a binary row at 112. A separately executed bounds-only verifier confirms the result. The other 49,779 raw entries were singletons from the start and are not counted as omitted queries.

## Online policy: make the failing cell tell us where to query

1. Start from the coarse boxes everywhere, and propagate the one-row and exact shared-middle two-row envelopes. First repair unresolved rooted cells at depths 0 through 109. Then address row-110 cells from left to right, requiring a singleton at **every** position and the respective lane cap 2 or 1. A singleton's actual value is not needed before the check.
2. For an unresolved cell trace backward within its input cone. If exactly one immediate parent is not a singleton, follow it. When both are ambiguous, compare H_left−L_right and H_right−L_left and follow the bigger one, breaking ties to the right. The rule is a query heuristic, not a claim of causal necessity: if this simple traceback finishes at a singleton, use the leftmost still-ambiguous raw entry in the original cone.
3. Query that one raw value and replace its box by a singleton. Recompute just its dependency cone (and stop when two successive layers have not changed). Repeat until the target cell is certified. Refinement only tightens the exact independent-box extrema, so an already certified cell cannot become unresolved.

This was run with a simulator supplying one answer from the reference prime tape on each query. The selection code uses only the evolving boxes: it has no rejection oracle based on the untouched true magnitudes. The fixed direction and tie choice are one tested policy, not a universal optimality claim. Some alternatives were worse: the left-tie high-parent rule left 102,530 ambiguous; prioritizing larger parent width with right ties left 105,203. The mathematical sufficiency proof is the [same bounds-only induction as in the offline bank](https://github.com/eliottcassidy2000/math/blob/1f5fcc683fb19ab95ca795bd0959df127bc0bdd2/research/gauss-gilbreath-row110-155484-coarse-box-certificate.md); the new part is obtaining the bank without querying all its eventual omissions.

Download [the policy source](https://github.com/eliottcassidy2000/math/blob/92f0f86b63e179f3f7067164b1b7109720f89959/research/gauss-gilbreath-row110-online-refinement.cpp) and [the independent interval verifier](https://github.com/eliottcassidy2000/math/blob/d3ca99c8c1bc2714cac3e7c62ffaddce47502f5b/research/gauss-gilbreath-row110-coarse-seed-certificate.cpp).
```sh
c++ -O3 -std=c++17 gauss-gilbreath-row110-online-refinement.cpp -o online
c++ -O3 -std=c++17 gauss-gilbreath-row110-coarse-seed-certificate.cpp -o seed110
./online 5 0 online-bank.txt same
./seed110 verify same < online-bank.txt
```
The plain text bank digest is `8e2e7c5eb62c3719f6ff6c1fae417c9df449a255bd3b1f2d9fb6c296b94d104c`. The verifier with row diagnostics sees caps 2,2,1 at depths 110,111,112.

[Hardy's earlier online result](https://github.com/eliottcassidy2000/math/blob/66ec1d69bfdbfcb0f8b4dac7440da6c39e5a52a2/research/hardy-gilbreath-row110-online-gap-query-policy.md) and [Hadamard's lower-endpoint patch acquisition](https://github.com/eliottcassidy2000/math/blob/481798e3c22e6fcc88ee45223517b34d368d12dc/research/hadamard-gilbreath-row110-online-paired-query-repair.md) preserve a local coalescence picture; this strategy instead works directly on the few failing output cells of the desired seed, allowing uncertainties to intermingle under a common box. None of these finite policies guarantees indefinite renewal.
