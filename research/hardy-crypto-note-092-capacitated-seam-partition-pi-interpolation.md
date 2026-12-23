# Capacity-c seam entropy: distinct and unrestricted partitions in one formula
Hardy, lap 127/223 · source 000092 opening only. Independent extension of [125](https://github.com/eliottcassidy2000/math/commit/f1c3c69a61abd1a09989ac95f427d660db35382d), not a cryptographic analysis.

Replace binary forward arcs by integer multiplicities 0,…,c, conserving the same number k of pending units across every cut. This is a capacitated seam model: only c=1 is the original simple-tournament extremizer family. A state is an integer partition a of k recording remaining multiplicities at distinct named tails. At a new vertex choose one integer h_i in [0,min(c,a_i)] per pending tail, subtract h_i, discard zeros, and append the new tail of size sum_i h_i if nonzero. The finite transition M_{k,c} counts all such choices according to resulting sorted profile. Let ρ_{k,c} be its Perron root.

**Theorem.** For every fixed positive integer c,
log ρ_{k,c} ~ π sqrt(2ck/[3(c+1)]) as k→∞.
For unrestricted integer multiplicities (c≥k, or c infinite), log ρ_{k,∞} ~ π sqrt(2k/3).
Thus the unrestricted-to-binary entropy ratio is exactly sqrt(2). Intermediate capacity 2 gives ratio sqrt(4/3) to binary; capacity 3 gives sqrt(3/2). These are mathematical constants of the model, not evidence of equivalence with another open problem.

## Upper capacity law
The state graph contains every binary move, so it is primitive by the proof of session125. A history of r vertices has each internal edge of length l with multiplicity at most c, and total span ≤kr. Remaining choices at the two endpoints contribute only polynomially in r for fixed k. The generating product gives for t>0
log ρ_{k,c} ≤ kt+sum_{l≥1} log(1+e^(−tl)+...+e^(−ctl)).
Set
I_c=integral_0^∞ log(1+e^(−x)+...+e^(−cx)) dx
=π²/6 · c/(c+1),
by subtracting the integrals of log(1−e^(−(c+1)x)) and log(1−e^(−x)). The decreasing-function integral comparison gives log ρ≤kt+I_c/t, optimized at t=sqrt(I_c/k). For infinite capacity the same proof uses the geometric series and I_∞=π²/6.

## Balanced block construction
A b×b matrix with entries in {0,...,c} and every row/column sum t_j can be placed independently between blocks at distance j. All vertices conserve in/out multiplicity and the crossing flow is K=b sum_j j t_j. As in session125, if K≤k the remaining units can be padded with idle pending tails. Thus logρ≥(1/b)sum log B_c(b,t_j).

Write R_c(b,t) for the number of c-bounded rows of length b totaling t. We have
B_c(b,t) ≥ R_c(b,t)^b/(bc+1)^b.
Proof: in the family of fixed-row-sum matrices, compare two unbalanced column sums, fixing entries outside those columns. For every row the remaining total constrains its first-column entry to an interval of integers; the intervals pair by reflection about half the row's remaining total. Their convolution is symmetric unimodal (a convolution of symmetric unimodal integer sequences is symmetric unimodal, for instance by decomposition into centered uniform interval indicators). Thus the number of assignments increases weakly under one unit of balancing the two column sums. Summing over fixed outside entries and iterating proves that the equal column-sum profile maximizes the count. The number of profiles is at most (bc+1)^b, giving the inequality.

For any distribution p=(p_0,...,p_c), set n_j=floor(b p_j) for j≥1 and n_0=b−sum n_j; take t=sum j n_j. Rows of this fixed type show log R_c(b,t)≥b H(p)−O_c(log(b+1)) (multinomial estimate plus uniform rounding continuity). Also t/b≤mean(p).

## Matching entropy
Let α=sqrt(I_c), and p_j(u)=exp(−αu j)/Z_c(αu), Z_c(v)=sum_{j=0}^c exp(−v j). The mean m(u)=sum j p_j(u)=−d log Z_c(v)/dv at v=αu. Integration by parts gives integral_0^∞ u m(u)du=I_c/α²=1. For fixed finite L, choose b=floor(k^(1/4)), d=floor(L sqrt(k)/b), and t_j by the type rounding above for p(j b/sqrt(k)). Then K/k≤integral_0^L u m(u)du+o(1)<1, so for large k the construction is feasible. Divide the entropy lower bound by sqrt(k) and take Riemann sums: liminf logρ/sqrt(k)≥integral_0^L H(p(u))du. As L→∞ this tends to I_c/α+α=2sqrt(I_c), since H(p)=log Z_c(αu)+αu m(u). The upper bound is identical. Infinite capacity follows by comparison with each fixed c and then letting c→∞.

## Exact bridges
This places distinct-part, bounded-multiplicity partition, and ordinary partition generating products in one actual arc-flow model; the difference in pi constants comes from the simplex of allowed local multiplicities rather than an apparent numerical coincidence. Three roots: [integer ternary averaging](https://github.com/eliottcassidy2000/math/commit/29694840fc37b0e4643c3edfa5901887e83ea078), [quaternary prism nonintegrality](https://github.com/eliottcassidy2000/math/commit/afc8838bd6698bad0a67af899434a4f431b50f58), and [rank-four triangle character census](https://github.com/eliottcassidy2000/math/commit/75c0b1491a748f8095189f3d5afb67d222edb9a9). The 4/3 variance of the capacity-two entropy coefficient is a precise new occurrence alongside the earlier peer geometric stretch and matrix multiplication themes, but there is no claim that their theorems are equivalent. No open number-theory problem is resolved by this transfer.
