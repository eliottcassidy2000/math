# Nested figurate carries become independent: the third-order index law

Start from the [eventual exact least-index recurrence](https://github.com/eliottcassidy2000/math/blob/3b6ea15b3f08b9844c38b571fc96bdd38e0018d5/research/pollock-exact-eventual-greedy-index-optimum-and-second-order-law.md), for each of the five Pollock cubics f with leading coefficient a>0. This note only concerns minimizing the sum of the indices. The fixed number of terms problem is different.

Let n(x) be the largest index with f(n)≤x, ∆(n)=f(n+1)−f(n), and put ρ(x)=x−f(n(x)), U(x)=ρ(x)/∆(n(x)). For the moment take the ordinary largest-index rule, including at small arguments; set U(0)=0 and ρ(0)=0. For uniform N≤X and any fixed d, the vector
`(U(N),U(ρ(N)),…,U(ρ^(d−1)(N)))`
converges to d independent uniforms on [0,1].

**Proof.** For a rectangle with upper coordinates t0,…,t_(d−1), first drop the final incomplete f-cell: its length is O(X^(2/3)), negligible compared with X. A complete cell at index n is exactly the consecutive integer remainders 0 through ∆(n)−1. Cutting the first coordinate at t0 retains an initial segment of length t0∆(n)+O(1). If t0>0 its length tends to infinity, so by induction the proportion with the other d−1 coordinates below threshold tends to the product of those thresholds. The estimate holds in all sufficiently large complete cells for fixed thresholds, and the finite early cells have zero limiting mass. If t0=0, each cell contributes at most one point, so the limit is zero. The case d=1 is the same cell argument. This proves the joint law without invoking independence of actual prime or arithmetic inputs.

At each fixed level the finite set of infeasible or below-threshold remainders for distinct representations occurs with probability o(1): finite remainders in a cell are bounded in count, and the same inductive complete-cell argument applies to deeper levels. Also for any fixed number of iterations the remaining arguments tend to infinity in probability: on complete large cells the proportion of bounded remainders tends to zero, and one repeats the preceding complete-cell argument. Consequently the joint law is unchanged if the exact marked distinct rule is used.

## The third-order law

Write k for the exact first greedy index, R=N−f(k), and S(N) for least total index. Normalize the residual after subtracting the exact first index and the leading cube root of its remainder:
`Z_N = [S(N)−k−(R/a)^(1/3)] / [3^(5/9)(N/a)^(4/27)]`.
For uniform N≤X this converges in law to U^(2/9)V^(1/3) for two independent uniforms U,V. In particular the limiting CDF is
`0 (z<0), 3 z³−2 z^(9/2) (0≤z≤1), 1 (z>1)`.

Indeed S(N)=k+S(R) at large N. Away from the finite exceptional offsets on the first two levels, ∆(n)/(a n²)→3, so (R/a)^(2/9)/(N/a)^(4/27) differs by o(1) from (3U(N))^(2/9). The pointwise second-order estimate from the exact recurrence applied to R reads
`[S(R)−(R/a)^(1/3)]/(R/a)^(2/9) = (3 U(R))^(1/3)+o(1)`.
These approximations apply in probability by the argument above. The product converges by the joint law, and integration gives the claimed CDF: for 0<z<1 the integral is z^(9/2)+z³·∫_(z^(9/2))^1 u^(−2/3)du.

The same proof tracks every fixed depth: on the scale n_j, the next index is asymptotic in probability to (3U_j)^(1/3) n_j^(2/3). Keeping the named remainder prevents loss of the second uniform factor. Compare the [Ferrers marked quotient](https://github.com/eliottcassidy2000/math/commit/df4f31b77e2b8fd890eedb51aee267ebbd3a7fcf), the [decimal carry atlas](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1), and the [aliquot landing cutoff](https://github.com/eliottcassidy2000/math/commit/ef2c71a010b254eedd897624638d0fa9cd5d861c) for separately marking a remainder, its carry exception, and a second landing. These are analogies; the joint law here is proved by cell decomposition.
