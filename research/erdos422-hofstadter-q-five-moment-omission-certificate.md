# A sharp five-moment omission certificate for Hofstadter Q

The [downward-variation calibration](https://github.com/eliottcassidy2000/math/commit/89b8780bff62e8740a832002a1be3a99f96d3a2c) and [first-repair stopping ledger](https://github.com/eliottcassidy2000/math/commit/31d33206a496129bf297ebb0cf7f4c08794467f3) show why raw oscillation is the wrong charge for Erdős #422. The following certificate uses visit counts in a finite target band and charges only truly late first visits. It does not require the visits to be random or independent.

## Five moments suffice, and the constant is optimal from those moments

Let \(C\) be any nonnegative integer occupancy, and write \(\mu_j=\mathbb E\binom{C}{j}\). Then
\[
\Pr(C=0)\ \ge\
1-\mu_1+\mu_2-\mu_3+\frac{14}{15}\mu_4-\frac23\mu_5.
\]
Indeed the right side is the expectation of
\[
P(c)=\frac{(1-c)(2-c)(3-c)(5-c)(6-c)}{180}.
\]
It equals 1 at zero and is nonpositive at every positive integer: the two adjacent-root pairs are nonnegative products and the first factor is nonpositive. Expansion in the binomial basis gives the coefficients above. In particular, if \(\mu_j=2^j/j!\) for \(1\le j\le5\), the guaranteed missing fraction is **\(1/9\)**. This is sharp from those five moments alone: the law on \(0,1,3,6\) with masses \(1/9,2/5,4/9,2/45\) has exactly the prescribed moments. It can be verified by the five binomial evaluations. The true Poisson(2) missing fraction would be \(e^{-2}\), but the five moments cannot certify that stronger number. Standard fifth-order Bonferroni at the same moments gives only \(1/15\).

For an integer band \([B,2B)\), let \(C_v\) count visits to \(v\) by a chosen finite stopping time, and average \(\binom{C_v}{j}\) over the band. If \(J_B\) band values make their first visit after the stop, the fraction of **permanent** holes in the band is at least
\[
1-\mu_1+\mu_2-\mu_3+\frac{14}{15}\mu_4-\frac23\mu_5-J_B/B.
\]
Every late first hit can erase one hole, and repeat visits erase none. Thus moment convergence to the five Poisson(2) moments and \(J_B=o(B)\) would imply at least \(1/9\) lower omission density if they hold for all large integer \(B\) (sum the successive halved bands, ignoring rounding and a fixed initial interval). If known only at dyadic \(B\), they give the \(1/9\) bound along dyadic endpoints and \(1/18\) between as an immediate lower bound. These are conditional transfer statements, not estimates proved for infinite Hofstadter Q.

A separate structural test for late visits requires only **one escaping parent**. On a globally legal positive Q trajectory, \(Q(n)\to\infty\) if and only if
\[
\max\{n-Q(n-1),\,n-Q(n-2)\}\longrightarrow\infty .
\]
In one direction, a bounded pair of parent indices along infinitely many rows would give bounded outputs there. In the other, if \(Q\) does not diverge, choose its *least* infinitely recurring value \(v\). All smaller values occur only in a finite set of rows, and both parent heights at a row of height \(v\) are smaller than \(v\). Thus both parent indices stay in that finite set on infinitely many rows. This improves the preliminary condition that both parents must escape, but still does not yield a uniform late-first-visit rate for moving bands.

## Finite calibration

The [replay](https://github.com/eliottcassidy2000/math/blob/fae3961c95321723fec01156f94dbc38bc7bbf86/04-computation/erdos422_hofstadter_q_visit_moment_ledger.js) checks every actual recurrence address through \(2^{23}=8{,}388{,}608\) terms. On the dyadic target band \([2^{20},2^{21})\) it records \(2{,}097{,}209\) visits and \(141{,}826\) unvisited values, or **13.5256%**. The five measured moments are approximately \(2.00005,2.00276,1.34132,0.67645,0.27373\); the polynomial certifies **11.0253%** unvisited at this horizon, whereas the ordinary fifth-order Bonferroni certificate gives 6.4106%. For the five bands \(B=2^{16},\ldots,2^{20}\), observed unvisited fractions are 13.6688%, 13.6032%, 13.6684%, 13.6169%, 13.5256%.

Of values at most \(2^{21}\), exactly 6,351 were first seen between terms \(2^{22}+1\) and \(2^{23}\); the smallest value of *any* visit in that time interval was 1,916,899. Nothing in these finite numbers freezes a hole beyond the checked horizon. The open measurements are late first-hit tails and uniform control of the five binomial moments, not total downward variation.

Archive mechanisms used: [stopped parent addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-stopped-parent-drift-sparse-jump-cost.md), [sparse exception charging and occupancy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md), and [fixed-short ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md). The certificate is deterministic; it neither proves global legality nor resolves permanent omissions for the original trajectory.
