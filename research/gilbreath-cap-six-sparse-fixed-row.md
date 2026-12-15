# Seventeen reads certify the six-step handoff to cap six

Use consecutive odd primes from 3 through the last prime below one million. Row 0 consists of their half-gaps; row (j+1) takes adjacent absolute differences. There are 78,496 half-gaps. Exact replay shows row 79 still has maximum 7 and row 80 has maximum 6.

## Supplied entry and exact result

At row 64 supply its parity (equivalently computed from gap parity), a promise that all but seven named cells are at most six, and the seven exceptional values 9, 15, 7, 7, 11, 13, 7, with leftmost-cone primes 370169, 370261, 838093, 838141, 838171, 838249, 840709 respectively. Then *17* exact values at row 74 suffice to certify **all** 78,416 cells at row 80. At rows 75, 76, 77, 78, 79 the corresponding sharp costs are 20, 29, 32, 34, 38 in the specified independent-envelope model (fixed row and successful transcript; not an adaptive lower bound).

Feed the same upper envelope forward ignoring correlations. Just 43 outputs at depth 80 remain unresolved. The row-74 checkpoint consists of the pairs (leftmost-cone prime, exact value):
(370057,2),(370121,1),(370147,4),(370169,5),(370193,1),(370207,1),(370217,1),(370241,9),(370247,0),
(838069,2),(838093,2),(838099,0),(838133,2),(838153,1),(838157,9),(838171,7),(838249,8).

## Why the price is exact for that model

For each cell let its parity be (b), so its least possible value is bounded below by (b). The forward scalar upper envelope satisfies
[
 U'_{i}=max(U_i-b_{i+1},U_{i+1}-b_i), qquad b'_i=b_i\mathbin{\mathrm{xor}}b_{i+1}.
]
Thus every actual row-r cell is in its parity class in the interval [b,U]. Now enlarge that row to the product of these intervals. There is no need to enlarge again between r and 80. An output at depth 80 depends on just 81-r consecutive input cells. Enumerate assignments for each unresolved output's window; for every assignment giving a value above six, record precisely the subset of positions where it disagrees with the genuine row. A certificate hits every such subset. This is necessary in the product model: any local violating assignment extends by genuine entries outside its window. It is sufficient because the upper envelope already resolves the other outputs. A frontier DP stores the last 80-r read decisions; on appending a decision, enforce every constraint in the newly finished window. The replay tested 9,378,236 candidate window assignments at row 74, implements this recurrence exactly and recovers a minimizing witness.

This consumes genuinely missing *magnitudes*, not extra residue bits. It does not prove the row-64 hypothesis beyond this prime prefix, and the lower bound does not constrain certificates that retain cross-cell correlations from row 64. A direct next comparison is a two-row packet that keeps those correlations only inside the 43 active windows, or a raw-data certificate for entering the sparse-hot regime at growing depth.

[Executable replay](https://github.com/eliottcassidy2000/math/blob/468ece7148c033de39c880494c0aaf626d082b92/research/gilbreath-cap-six-sparse-fixed-row-replay.cjs)
