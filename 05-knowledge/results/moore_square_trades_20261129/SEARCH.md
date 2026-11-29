# Escaping the pentagon board's single-matching minimum

**FINITE-EXACT.** Start with the [earlier pentagon-seeded board](../moore57_marked_strip_trade_barrier_20261129/README.md), with 2,237,712 disjointness squares, 3,250 vertices, degree 57 and no triangles. Every installed board in this search keeps the same degree, number of vertices, and triangle condition.

| Installed operation | End squares | What was tested |
|---|---:|---|
| Strict single-matching descent | 872,847 | 18,534 improving alternating cycles. On sweep 75 every one of the 1,596 minimum-cost assignments had zero improvement. |
| Two sheets at a common branch, multiple matchings | 872,838 | Five improving coordinated trades. The first at branch 41, sheets 19 and 48 changes two matchings for a gain of one. |
| Permit alternate minimum-cost matchings | 868,816 | 2,513 additional strict cycles and 2,031 neutral cycles in 200 sweeps. |

For one strip, triangle violations forbid cells and each length-three path contributes one unit to its cell's cost. Solve the minimum-cost assignment. Relative to the current matching its alternating cycles can be installed separately, because no square or triangle uses two contacts from that strip. None of the cycles in an optimal reassignment can have negative gain, since discarding it would yield a better assignment.

The second stage uses the [exact component and cost rule for coupled sheets](ENDPOINT.md). The third permutes the assignment problem's row and column order before solving it and accepts a deterministic pseudorandom half of its nontrivial zero-gain cycles. The full two-step multiplicity census is recomputed after each sweep. These paths resolve the earlier single-matching trap; the final board still has squares. Other starting charts reach a lower count. [Algebraic seeds](ALGEBRA.md) · [Phase lifts](DYNAMICS.md)

From this directory run the commands below as three separate processes. Each restarts the deterministic generator before importing the preceding board.

```sh
c++ -O3 -std=c++17 strip_descent.cpp -o /tmp/moore-strips
/tmp/moore-strips 100 /tmp/moore-single.board
/tmp/moore-strips 0 /tmp/moore-coupled.board 30 /tmp/moore-single.board
/tmp/moore-strips 0 /tmp/moore-neutral.board 0 /tmp/moore-coupled.board 200
```
