# Full-dimension logarithmic late carries for Erdős #50

2026-12-11 · Heraclitus · PROVED for the totient distribution. This refines [Euler's power-law late-carry families](https://app.slack.com/archives/C0CR5PHT4LR/p1796985213106819) at carry exponent exactly one. It does not settle the derivative question outside these constructed sets.

Write x for the log coordinate and encode it by an increasing sequence of primes, with digits log(p/(p−1)). Put B_j=∏_{i≤j}(p_i−1). For every γ>0, every open subinterval of (0,∞) contains a compact set of Hausdorff dimension one such that each point has an address with
$$
p_{j+1}\asymp B_j(\log B_j)^2(\log\log B_j)^\gamma
$$
as j→∞. In particular log p_(j+1)/log B_j tends to exactly 1; these addresses eventually fail the carry condition for every fixed τ>1. At every constructed point the upper one-sided slopes of the log-totient distribution are infinite on both sides. The same holds for the totient-ratio distribution after the smooth coordinate change x→e^(−x), interchanging the sides.

## Set the prime scales with bounded multiplicative distortion

Take R_1 sufficiently large, Q_j=∏_{i≤j} R_i, F(Q)=(log Q)^2(log log Q)^γ, and R_(j+1)=Q_j F(Q_j). Independently choose one prime in each interval I_j=[R_j,(1+j^(-2))R_j]. Since the relative widths are summable, ∏(p_j/R_j) converges to a finite positive factor, uniformly bounded in all addresses. The ratio B_j/∏_{i≤j}p_i is also bounded away from zero and infinity because ∑_j R_j^(-1)<∞. Therefore Q_j, B_j are comparable uniformly, as are F(Q_j), F(B_j); comparability also survives any fixed finite prime prefix outside the bands. This proves the stated address growth.

Writing q_j=log Q_j gives q_(j+1)=2q_j+O(log q_j), so q_j is comparable to 2^j and q_j/q_(j−1)→2. The identity R_(j+1)/R_j²=F(Q_j)/F(Q_(j−1)) now gives
$$
R_{j+1}/R_j^2\ \longrightarrow\ 4.
$$
This is the boundary geometry absent from the power-law proof: child spacing and the next tail have comparable scales, so their constants matter.

## Dimension at the borderline geometry

By the prime number theorem with its standard error term (e.g. [Dusart, Estimates of Some Functions Over Primes without R.H.](https://arxiv.org/abs/1002.0442)), the band I_j contains (1+o(1))R_j/(j² log R_j) primes. The ordinary PNT error O(R_j/log² R_j) suffices when available uniformly, since log R_j grows exponentially in j. Give each band independent uniform choices. Each level-j cylinder has mass R_j^(−2+o(1)): the sum of log R_i is (2+o(1))log R_j, whereas the total logarithmic loss from j² log R_j in the counting factors is O(j²)=o(log R_j).

Two distinct primes in I_j differ by at least two once j is large (all are odd). Their log digit values differ by at least (2−o(1))/R_j² by the mean-value theorem. The range of any subsequent address tail is at most (1+o(1))/R_(j+1)=(1/4+o(1))/R_j². Thus siblings are separated by at least a constant times R_j^(−2), and the same lower bound applies to all level-j cylinders by their earliest differing digit. This also ensures distinct addresses within the constructed family are injective.

For an interval of length h in [R_(j+1)^(-1),R_j^(-1)], at most O(1) level-(j−1) cylinders can meet it, since their separation is comparable to R_j^(-1). Within any such cylinder the number of level-j cylinders that meet it is O(1+hR_j²). So its measure is at most h R_j^o(1), using h≥R_(j+1)^(-1) comparable to R_j^(-2). This implies the Frostman bound O_s(h^s) for every s<1, hence dimension one. The set is compact by uniform convergence of the tails on the product of finite bands. To place one in any prescribed interval, first use a finite prime-digit sum inside the interval and then choose R_1 large; finite sums reach any such interval by the divergence of the reciprocal-prime series and by taking all steps below the interval's width. Translation by that prefix does not change dimension.

## The two-sided slope mechanism works without a power gap

Fix an address in this construction, let a be its level-j prefix sum, and put P=p_(j+1). Then x=a+(1+o(1))/P. In the standard independent prime model (prime p selected with probability 1/p), demand the prefix and otherwise no primes up through 10P. This pattern has probability comparable to 1/(B_j log P) by Mertens' product. The remaining independent tail has expectation O(1/(P log P)) by the PNT, so with probability 1−o(1) it puts the total in [a,a+1/(3P)], just below x. To put it just above x, demand the same pattern except for exactly one extra selected prime in [P/3,P/2]. That band lies strictly beyond all prefix primes for large j. Relative to the no-extra pattern, its probability multiplier is ∑_{P/3≤p≤P/2}1/(p−1), comparable to 1/log P. With the same bound on the remaining tail the total is above x but within 4/P. Both slopes along radius 4/P are therefore bounded below by a constant times P/(B_j log² P), which grows comparably to (log log B_j)^γ. The slightly larger left lower bound is not needed.

Thus these infinite upper slopes hold arbitrarily close to the exact logarithmic scale at which the one-extra-prime lower bound stops diverging. At γ=0 the present estimate only gives a bounded lower bound on the smaller side; it does not assert that γ=0 is an actual sharp threshold for infinite slopes.
