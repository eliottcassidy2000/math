# Exact failure test for two interleaved integer Gilbreath lanes

The [shared-residue wake theorem](https://github.com/eliottcassidy2000/math/blob/56ff2b0b38ad23838a76d0b009e11951505165ca/research/euler-gilbreath-shared-residue-exact-integer-wake-decimation.md) transports full integer heights when one dyadic residue lane is occupied. Two lanes can also evolve independently at the two-step clock. The exact obstruction is a *strictly monotone triple*, not a strict peak, and it is invisible in the Rule 90 quotient.

Let D be adjacent absolute differences and C be separate adjacent absolute differences along both parity lanes, interleaved back onto their old site parity: (Cx)_i=|x_{i+2}−x_i|. Put S_i=min(x_i,x_{i+2}), T_i=max(x_i,x_{i+2}), and
    h_i(x)=max(0,min(x_{i+1}−S_i,T_i−x_{i+1})).
Then the exact nonlinear identity is
    (D²x)_i = (Cx)_i − 2h_i(x).
If the middle input lies outside or on the endpoints of [S_i,T_i], the two first differences subtract to T_i−S_i. If it lies strictly inside, subtracting their absolute magnitudes removes twice the shorter segment. This proves the formula with ties included.

It follows that the complete integer rows D^(2j)x agree with C^j x for every 0≤j≤q if and only if every predicted interleaved row C^j x for j<q has no strictly monotone triple. Necessity follows by applying the identity to each agreed row, and sufficiency by induction. In particular if every triple has the middle value a local maximum or minimum (weakly), a two-step clock works even with both lanes nonzero; the condition must be rechecked at each later interleaved row. One sufficient finite-time condition is that in each predicted interleaved row every live value on one lane is at least every value on the other (the higher lane may change with time). A zero lane is the previous exact special case.

## Quantitative wake error

Let x_j=D^(2j)x and y_j=C^j x. Along a fixed common truncation or on bounded two-sided tapes,
    ||x_q−y_q||∞ ≤ 2 sum_{j=0}^{q−1} 2^(q−1−j) ||h(x_j)||∞.
Indeed compare x_(j+1)=C x_j−2h(x_j) with y_(j+1)=C y_j; C is 2-Lipschitz in the sup norm. This prices the integer defect at the actual rows without multiplying it by the naive four-per-round bound for D². Mod 2 every correction vanishes identically, regardless of its size. Scaling (0,1,2) by any positive integer shows that losing this information can be arbitrarily costly: D² gives zero while C sees the endpoint displacement.

## Genuine prime example, with both lanes moving

The primes 109,113,127,131,137,139,149,151,157 are consecutive by trial division. Their half-gaps are
    (2,7,2,3,1,5,1,3).
Their actual rows after two and four steps are
    (0,4,1,2,0,2),   (1,2,1,0).
Both steps agree exactly with separately differencing the two named parity lanes; before the third two-step advance the row (1,2,1,0) contains the monotone triple (2,1,0). The actual next two-step row is (0,0), whereas independent lanes would give (0,2). Thus even on consecutive primes a correct first pair of decimations, and the full binary trace thereafter, do not certify the next integer fold. The no-monotone-triple test reads order of three named heights, not just their marginals, and is separate from the peak count used to price retagging.

All these assertions concern finite marked blocks or synthetic wakes and do not prove the prime-2 wall.
