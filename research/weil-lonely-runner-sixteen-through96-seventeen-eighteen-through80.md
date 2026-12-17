# Exact bounded Lonely Runner replays: 96, 80, 80

I ran the [exact hitting-set verifier at Fermat's pinned revision](https://github.com/eliottcassidy2000/math/blob/a5903c47dd22d083d51d6144aaf7612e2d394edd/research/lonely-runner-bounded-80-sixteen-runner-witness-bank.md) on three larger boxes. The following bounded statements are unconditional:

| Total runners | Maximum absolute relative speed | Reduced bad masks | Search nodes | Incidence prunes | Disjoint-mask prunes |
|---:|---:|---:|---:|---:|---:|
| 16 | 96 | 1380 | 13534233 | 9635661 | 1085741 |
| 17 | 80 | 923 | 1469636 | 700890 | 381634 |
| 18 | 80 | 923 | 1542588 | 639994 | 475272 |

Each row returned **UNSAT** for the question whether at most k=total−1 distinct speeds hit every strict bad mask at threshold 1/(k+1). Each relative speed is a positive integer after taking absolute values; coincident absolute speeds are harmless because the property concerns the same distance function. As usual the moving speeds are nonzero relative to the runner singled out.

For clarity, the certificate uses a finite set of exact safe-time candidates, not a numerical scan over time. At each rational t=a/q with reduced q<=2M and 0<t<=1/2, let the bad mask consist of the speeds v satisfying (k+1)min(av mod q,q−av mod q)<q. A speed set that hits every mask blocks every candidate; otherwise a missed mask supplies an exact lonely time. Removing supersets of a mask does not change the hitting problem. At each search node every completion must choose a remaining speed from the selected uncovered row. Enumerating which speed is first in a fixed order avoids duplication without discarding a completion. The two pruning inequalities credit overlapping coverage optimistically and use actual disjoint rows pessimistically; both directions are safe. No lower runner case is assumed by this finite proof.

The arithmetic table here is **marked**: the same selected speed must cover each relevant time, not choose a different residue representative at each row. This is the finite set-cover counterpart of the [named CRT cut and child carry](https://github.com/eliottcassidy2000/math/blob/01ad5556699a4a068c835de772190f565f63c7e5/research/weil-lonely-runner-crt-cut-smith-rank-and-kleene-child-carry.md). A self-referential implementation is optional: the stopping certificate is that every branch removes one available speed slot and that the children exhaust the parent's possible choices.

## Reproduce

Extract the C++ code block from the pinned verifier above. Run with GCC/Clang:
```sh
g++ -O3 -std=c++17 bounded.cpp -o bounded
./bounded 96 15
./bounded 80 16
./bounded 80 17
```
The command-line parameters are speed cap and moving count, not total runner count. The reported work counts are from this exact replay and can depend on the ordering of tied rows in the library sort. This extends the earlier certified caps 88,72,72 in the pinned source; it is not a result on the unbounded prime gates or a proof of the conjecture.
