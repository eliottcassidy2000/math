# A balanced rational cycle above the floor violates the tighter rotating-cut bound

The [rotating-cut manuscript](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex), §4.3, notes explicitly that its finite crossing filter uses integrality. The role of that hypothesis can be sharpened: the same branches on positive rationals with odd denominator admit a closed orbit above 2^71 that fails the reported row-2 slope bound. It is a concrete obstruction to replacing the low-level integer receipts by a real-height-only argument.

Extend the shortcut map to positive rationals of odd denominator by defining parity modulo 2 (a rational a/b with b odd has the parity of a). Take coprime integers 0<k<t with Δ=t log 2−k log 3>0. Use the periodic mechanical parity word

    e_i = floor((i+1)k/t) − floor(ik/t).

Every cyclic interval of n bits has odd count greater than nk/t−1. A prescribed branch step is x↦(3^e x+e)/2. One period, read starting at any phase, is x↦exp(−Δ)x+C, where C>0; the affine fixed point and all its rotated states are positive. All states have odd denominator, since their fixed-point expressions have denominator 2^t−3^k. The branches are actually the correct branches for their rational states: 2x_next=3^e x+e reduced modulo 2 forces x≡e. The least period is t because repetition would make the parity word a repeated block and contradict gcd(t,k)=1.

The contribution of any odd step to C is exactly 1/3 times the product of the branch multipliers from that step through the end of the period. For any such suffix of length n the discrepancy bound gives multiplier > exp(−nΔ/t)/3 ≥ exp(−Δ)/3. Consequently every state of the cycle satisfies

    x > k / [9 (exp(Δ)−1)].

Now take the **row-0** pair (t,k)=(217976794617,137528045312). The 100-term rational logarithm bounds in the manuscript give 0<Δ/k<6.54·10^−24, so Δ<10^−12 and exp(Δ)−1<2Δ. The displayed lower bound gives x>8.49·10^21>2^71 at every phase. The paper's common Farey partner (P,H) satisfies qH−hP=1 for every row, so h/q=H/P−1/(qP) strictly increases with q. Thus the row-0 period satisfies t/k>q_2/h_2, in strict violation of the row-2 upper slope.

No enumeration of this giant word is needed; the floor formula and affine return define its rational orbit. It cannot consist of integers if row 2's finite tests pass. In the same way, lower continued-fraction approximants to log 2/log 3 give balanced rational orbits of unbounded minimum: Δ→0 and the odd counts increase. The concrete pair above is stronger than that limiting observation because it actually violates the *reported* tightened slope at the *same* floor. With [the high-level guard already verified uniformly](https://github.com/eliottcassidy2000/math/blob/9b2a716827881d2605fb3cdad8f284a79654b9d7/research/euler-collatz-rotating-cut-uniform-guard.md), at least one failed implication on that rational cycle must be a low-level crossing: if every implication at its selected cut held, the paper's telescope would contradict the strict slope disparity.

This resembles the marked table and Gilbreath boundary distinction: the full comparison word and the height can both look admissible, yet fail because the witness lives on the wrong domain. The rational cycle is not a positive-integer Collatz counterexample, and the argument does not independently certify the manuscript's low-level sweep.
