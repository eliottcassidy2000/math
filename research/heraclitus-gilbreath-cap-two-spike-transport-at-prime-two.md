# Exact cap-two spike transport in Gilbreath apex columns

[Riemann's stabilization argument](https://github.com/eliottcassidy2000/math/blob/06b7463d65a62ef5c2671e2a8330ad8ac430f776/research/riemann-gilbreath-leftward-stabilization-prime-parity.md) uses the inverse Pascal transform and [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) to show that every odd-prime apex column has infinitely many *odd* entries. Keep that input but allow occasional 2s in the right-hand half-gap column. What survives is an exact conditional spike law, not automatic cooling.

Write x_n=A_i(n), b_n=A_(i+1)(n) for half-gap apices of consecutive odd-prime starts. Then x_(n+1)=|x_n−b_n|. If b_n≤K on an eventual tail (integer K≥1), then x_n≤K eventually: before entering the interval, the recurrence subtracts each b_n, and infinitely many right inputs are positive by the parity argument. After entry [0,K] is invariant. This generalizes binary leftward propagation to any finite cap.

At K=2, put a_n=x_n mod 2 and H_n=1[x_n=2] after entry. The exact rule is
```
b_n = 0 : H_(n+1) = H_n.
b_n = 1 : H_(n+1) = 0.
b_n = 2 : H_(n+1) = H_n XOR 1[a_n=0].
```
Check x=0,1,2 in each row. Consequently the left column is eventually binary **if and only if** all but finitely many right-hand spikes (b_n=2) occur at times when the left Pascal parity is odd. Equivalently, following a right input 1, the next stretch of potential heat is the running XOR of the spikes landing on even left parity, until the next 1 resets it. An infinite set of such effective spikes forces infinitely many heat entries, since each effective spike flips the heat bit. When there are only finitely many, the first subsequent right 1 erases all remaining heat. There are infinitely many right 1s under the cap, by the same parity input. This needs both mark streams, not just the number of right spikes.

## The prime-2 boundary is different

Let B_n be the half-gap apex starting at 3, and let C_n be the unscaled prime-2 apex at the same depth. The latter is always odd: only its first gap is odd and the Pascal transform preserves that contribution. Put Y_n=(C_n−1)/2. The actual recursion is
```
Y_(n+1) = max(Y_n−B_n, B_n−Y_n−1).
```
Thus if B_n is eventually at most K, Y_n is eventually in [0,K−1]. Outside that interval it decreases by B_n; inside, its image stays inside. Again the positive inputs cannot run out. In particular eventual **cap two at 3 implies eventual values {1,3} at prime 2**. On those two states, B=0 holds the state, B=1 resets it to 1, and B=2 exchanges 1 and 3. So under the cap, 3 appears infinitely often exactly when B=2 occurs infinitely often. Unlike the interior boundary, there is no parity gate that can hide those spikes. Between successive B=1 resets the state records the parity of the number of B=2 inputs, including all initial alignment offsets via the recursion.

Also, eventual 1 at prime 2 is equivalent to eventual binary at 3, without first assuming a cap: the reverse direction follows from |1−2B_n|=1 on an eventually constant tail, forcing B_n∈{0,1}. This is a conditional target for the real prime problem. No eventually cap-two column at 3, nor eventual 1 or the full finite-depth claim, is proved here.
