# The critical Syracuse delay height is the maximum of a tilted Brownian bridge

2026-12-11. Closes the missing fluctuation regime in the [dense-delay perpetuity law](kaczynski_syracuse_dense_delay_height_perpetuity_20261211.md). This is a fixed-clock address result, not a claim about every Collatz seed.

Let α_*=log_2(3/2), and suppose the integer delay budget satisfies (d−α_* k)/sqrt(k)→b. For the normalized rational-address height H_k of a uniform weak composition,
```
log H_k/sqrt(k)  →  sup_(0≤s≤1) [ σ B(s)+b log(2)s ],
σ²=(log 2)² α_*(1+α_*),
```
where B is a standard Brownian bridge. The limiting CDF is zero below max(0,b log 2), and otherwise
```
1−exp[−2 x(x−b log 2)/σ²].
```
In particular at the exact critical slope b=0 the limit is a scaled one-sided bridge maximum. The order sqrt(k) in the *logarithm* distinguishes this window from both a finite perpetuity and an ordinary exponential escape.

## A uniform composition is two coupled bridges

Generate k independent Exp(1) variables E_i and normalize them to probabilities P_i. Then sample d independent labels with those probabilities. Integrating over the uniform Dirichlet(1,...,1) law of P makes the occupancy vector uniform among weak compositions of d: the multinomial coefficient cancels the product of factorials in the Dirichlet integral, leaving the constant d!(k−1)!/(d+k−1)!. Read slots from the terminal end, and let F_k(s) be the cumulative probability of the first floor(ks) slots in that reading. Donsker's theorem followed by normalizing by the total gives sqrt(k)(F_k(s)−s) converging to a standard Brownian bridge B_1. Independently use d uniform [0,1] samples and their empirical distribution G_d to realize the categorical reads. The terminal occupation is N_floor(ks) = d G_d(F_k(s)). The independent uniform empirical bridge and composition with F_k→identity give
```
(N_floor(ks)−d s)/sqrt(k)  →  α_* B_1(s)+sqrt(α_*) B_2(s),
```
with independent standard bridges. The floor and boundary at s=1 cost o(1), and the limit is continuous, so the convergence allows taking maxima. This representation retains both sources of fluctuation: the random simplex probabilities and the sampling of d labels.

## From the occupation path to the maximum

Write r=2/3. The exact height series is (1−r) sum_(L≥1) r^(L−1)(2^N_L−1), with N_L=d for L≥k. For N_L≥1 the subtraction of one changes the log of the term by a bounded amount. The logarithm of the sum differs from the largest admissible term's log by O(log k) since the tail after k is geometric. Removing the constraint N_L≥1 from the maximum contributes only o_P(sqrt(k)): the first occupied slot index is tight (for a fixed initial number of slots the occupancies approach independent geometrics, whose probability of all zero decays as the number grows), and discarded earlier indices have nonpositive log terms. Thus it suffices to maximize
```
[L log r+N_L log 2]/sqrt(k)
```
over all 0≤L≤k. The critical linear slopes cancel, and the preceding bridge limit gives the maximum displayed above. The CDF is the reflection-principle formula for a Brownian path of variance σ² conditioned to end at b log 2 in time one.
