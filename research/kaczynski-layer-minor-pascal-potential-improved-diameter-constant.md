# Time-dependent Pascal potential for layered minor reductions

We derive an independent optimization of a general layered-minor method. It is useful whenever the following one-round separation guarantee is available. In a convex layer sequence on n labels, of maximal rank d, keep each label at a level 0..r. For scales h_j=q^j/n, suppose the union complex is epsilon-small on every level in the logarithmic weighted face-partition function. A round returns two interval/link minors, each of length at least the current length divided by K=4P+4. Each positive level j is split into A_j,B_j,Y_j: choosing the left or right minor moves respectively A_j or B_j down one level, leaves all others as they were, and increases the smallness allowance epsilon by at most rho. The named exceptional set satisfies |Y_j|≤4 epsilon n. Here one may take
    ell=ln(4/rho), q=(2 d ell/rho)^(1/r),
    P=256 r T ell q/rho^3
for T rounds with epsilon≤T rho. The starting allowance rho follows from the rank bound on the face-partition function, and the level-zero supported labels at the end number at most 2(T+1)rho n by counting singleton faces. These are the explicit hypotheses of the transfer, not claims of an independently formal-checked general diameter proof.

## 1. Exact finite-horizon potential eliminates the exponential exceptional penalty

Put B_s(j)=Pr[Bin(s,1/2)<j], with B_s(0)=0, for s=0..T. If s rounds remain give the current partition potential
    V_s=∑_{j=1}^r |W_j| B_s(j).
Initially V_T=n B_T(r). At the end V_0 equals the NUMBER of still-positive labels. For each nonexceptional label the average over the two next minors is exactly B_s(j), by the Pascal identity
    B_s(j)=(B_(s−1)(j)+B_(s−1)(j−1))/2.
A label in Y_j stays up in both branches; the extra contribution is
    B_(s−1)(j)−B_s(j)=(1/2)Pr[Bin(s−1,1/2)=j−1].
Therefore the average EXTRA potential from every exceptional set combined is at most
    (1/2)∑ |Y_j| Pr[Bin(s−1,1/2)=j−1] ≤ 2 epsilon n.
The decisive point is that the probabilities appearing at different j form disjoint atoms of the SAME binomial distribution. There is no factor 2^r and not even a factor r on the error bill. Keep the branch with the smaller exact potential. This deterministic procedure loses at most 2 epsilon n in each round.

Taking epsilon=rho,2rho,...,T rho gives after T rounds
    #positive-level labels ≤ n B_T(r)+rho T(T+1)n.
Add the level-zero supported labels. Thus the full support is at most
    n [B_T(r)+rho (T+1)(T+2)].
In particular choose rho=2^(−r)/(64(T+1)^2), and choose T so that B_T(r)≤2^(−r)/4. Then the support is <n/2^r, with room to spare. Unlike a stationary exponential potential this permits rho of order 2^(−r)/poly(r), not order 4^(−r).

The same argument applies to a k-way choice when each ordinary label progresses in at least a fraction pi of the branches. Use B_s(j)=Pr[Bin(s,pi)<j]; the exceptional bill is at most pi max_j |Y_j|, and the adversarial balanced splitting configuration approaches this binomial tail exactly with enough labels. In particular pi=2/3 gives the sharp leading trial count 3r for an ideal 3-way, two-success-per-label reduction. The geometric construction of such a three-window minor is an additional problem, not established here.

## 2. Optimized asymptotic for the two-choice reduction

Let c_* be the unique real c>2 satisfying
    c*(1-H_2(1/c))=1,
where H_2 is binary entropy. Numerically c_*=4.40349787906229... . For every c>c_*, T=ceil(cr) has B_T(r)≤2^(−r)/4 for all sufficiently large r, by the standard binomial Chernoff bound (or Stirling). Conversely if a large balanced label population can be split in half at every positive level, after T rounds every possible branch sequence leaves exactly its binomial tail proportion. Hence c_* is the sharp leading trial count in this abstract two-choice, one-level descent model; it does not claim optimality of the geometry.

With the rho above, log_2(1/rho)=r+O(log r) and T=O(r). The separation parameters give
    log_2 K ≤ 3r+(log_2 d)/r+O(log r).
So T rounds have total cost
    log_2 M ≤ c(3r²+log_2 d)+O(r log r +(log d)/r).
The usual recursion F(d,n)≤M F(d,floor(n/2^r)), where F bounds the length of layer systems, yields
    log_2 F(d,n) ≤ (floor(log_2 n/r)+1) log_2 M.
Take r=round(sqrt((log_2 d)/3)) and fixed c>c_*. Uniformly n≥d as d→∞, division by log_2 n gives at most
    (2√3 c+o(1)) sqrt(log_2 d).
Let c decrease to c_*. Thus whenever the stated separation guarantee is in force, the asymptotic constant in the diameter exponent is **2√3 c_*=15.2541641151...**, rather than the 10√6≈24.4948974 obtained by a stationary potential and allowance 4^(−r). This changes the quantitative bound, not the order sqrt(log d). It does not yield a polynomial diameter bound or a pivot rule.

## 3. Exact rounding check

Using integer binomial sums, the least T with Pr[Bin(T,1/2)<r]≤2^(−r)/4 for selected r is
    r: 1,2,4,8,16,32,64,128,256,512,1024
    T: 3,7,16,33,67,137,277,558,1121,2247,4501.
All comparisons use 4·2^r ∑_{i<r} binom(T,i) ≤ 2^T. The limiting ratio is not fitted to these data; it follows from entropy and the matching balanced adversary.

## Connections
A time-dependent potential is a carried observation budget. It corrects the mismatch between static local defect prices and final global success: all the bad labels are priced through a single distribution, rather than independently charging every weight. See [hard-mark versus soft Gibbs cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hard-mark-soft-gibbs-cost.md), [phase-window common physical witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), and [exact noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md). It is a useful mechanism for genuine multiway tournament/prime comparison reductions, only if the named geometry supplies a valid shared-progress guarantee.