# 015: Exact processor-round cost of a complete triangular difference board

Scope: [000015-processor-model](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000015-processor-model) is a formal engineering model; directory metadata only. We work on a separate unit-time precedence problem for the user's Rule90/Gilbreath triangular board, not the processor implementation.

Take n raw input cells available at time zero. The n-1 successive active rows have lengths n-1,n-2,...,1; every cell needs the two adjacent cells immediately above it. The task is to compute ALL active cells using at most P unit-time processors per synchronous round, with no dependent computations within the same round. This abstraction applies to absolute differences or XORs with unit cost; it does not assume the two operations have equal physical runtime.

Put m=n-1 and p=min(P,m), for m>=1. Exact optimal number of rounds is
T= p + ceil([m(m+1)-p(p+1)]/(2p)).
Thus for m<=P the critical path m is exact, while for m>P the work term includes a sharply identified thin-tail correction. No approximation factor.

## Lower bound

Every cell in a row of length at least p+1 has a directed descendant path reaching the final apex with at least p further computations, since every cell participates in the row below. Therefore all cells in those wide rows must have finished by time T-p. Their number is W_hi=sum_{r=p+1}^m r=[m(m+1)-p(p+1)]/2. At most p processors are available when p=P. Hence T>=p+ceil(W_hi/p). If p=m<P, W_hi=0 and the path through m rows gives T>=m directly.

## Construction meeting the bound

For the wide rows r>=p+1 process left to right in row order, filling rounds with up to p tasks, crossing a row boundary if necessary. Suppose there are k<p cells left in the current row of length r>=p+1 when the new round starts. The previous r-k cells are complete. We may finish the last k and compute the first p-k cells of the next row in this same round, because the latter's largest required upper index (zero-based) is p-k<r-k. Both parents of every such next-row cell are therefore from the previously finished prefix. The next row has length at least p, so no more than one row boundary is crossed in a round. This packs all W_hi wide cells into ceil(W_hi/p) rounds, possibly leaving a computed prefix of the first thin row of length p. After that compute all outstanding cells of each thin row in a single round, from length p down to1. Every dependency is satisfied because its full preceding row is complete. This takes at most p additional rounds, matching the lower bound. This schedule is combinatorial, not machine code.

A finite replay for n=2..9 and P=1..n found that the greedy earliest-row schedule (processing only currently ready cells) also achieves the same formula in every case. The explicit construction above proves the general bound without relying on that replay.

Examples: n=27,P=3 gives W_hi=351-6=345, T=118. At n=125,P=5, W_hi=7750-15=7735, T=1552. At fixed n and growing P, the exact breakpoint is not the number of raw cells but the largest active row n-1. This is a concrete polygonal-staircase resource identity: the unavoidably serial tail is triangular even when the wide region is packed perfectly.

Three archive roots: [moving Rule90/150 rim](https://github.com/eliottcassidy2000/math/commit/3ceb68bf8435e2beb932f9b74f89ddf4bcee8d57), [March odd-hook staircase](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd), [simplex/cuboid inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf). Exact precedence/scheduling theorem for the triangular recurrence, not a proof of Gilbreath or real processor security/performance.
