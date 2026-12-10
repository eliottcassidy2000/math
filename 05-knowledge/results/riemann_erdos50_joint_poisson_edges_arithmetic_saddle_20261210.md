# Two Poisson edges of the arithmetic totient saddle

Use the [count-by-count arithmetic saddle](erdos50_totient_arithmetic_all_order_local_saddle_20261210.md).
In the independent-prime model include each p>P with probability
1/p, let `Y=P T_P` sum the true jumps `P log(p/(p−1))`, and
condition on `Y>j`. Write `L=log P, ℓ=log L` and assume
`ℓ⁴≤j≤L^(1−ε)` for a fixed positive ε. The visible primes
are `P<p≤P L^10`, and K counts the included ones. Below,
a deficit means `D_p=1−P log(p/(p−1))`.

The smallest and largest visible deficits have **independent
Poisson point-process limits at different scales**. They are
also independent of the count Gaussian, the exponential
overshoot, and the Gaussian bulk square statistic with
observed-count centering. This supplements the
[earlier crossover Gumbel at an almost fixed count](gauss_totient_uniform_growing_jump_crossover_20261210.md):
here the count genuinely fluctuates on a diverging scale
and the upper edge has a nonvanishing density correction.

## 1. Exact centering at the two edges

At a central observed count n use the same s=s(n) as the
arithmetic saddle: in the regular tilted density
```
f_s(x)=exp(−sx)/[(1−x) Z(s)],     0≤x≤1/2,
```
the mean is `(n−j)/n`. Write `W_i=sD_i`,
`ρ_n=log(n)/s`, and `U=s(Y−j)`. The two point processes are
```
Σ_i δ_( n W_i ) ,
Σ_i δ_( W_i − log n + log(1−ρ_n) ).
```
The first converges on the positive half-line with intensity
du, the second on R with intensity `exp(−u)du` (also with
convergence of the count to the right of any fixed level).
The two limits are independent. In particular the closest
included prime has an exponential spacing on scale
`P/(ns)`, and the largest visible deficit has the centered
Gumbel limit with this precise upper shift. The word visible
is essential: there are infinitely many smaller jumps
outside the prime window. In the special case
`log j/log L→α>0), the largest visible included prime
satisfies `p_max/P→1+α` in probability.

Indeed, `s∼ℓ+log j` and `n∼j` on the central window imply
ρ_n stays uniformly below 1/2 by an ε-dependent gap.
The canonical W density is
```
g_s(w)=exp(−w)/[(1−w/s) s Z(s)],    0≤w≤s/2.
```
Since s Z(s)→1, its mass on `w∈[u/n,v/n]` is
`(v−u+o(1))/n`. At an upper threshold w of the form
`log n − log(1−ρ_n)+z`, one-sided Laplace integration gives
`n Pr(W>w)→exp(−z)`. In particular the raw centering
`W−log n` would have excess intensity
`exp(−z)/(1−ρ_n)`: it is not universally standard when
the jump count is a power of log P.

## 2. The microcanonical constraint does not couple the edges

Use scaled W coordinates. The regular count-n sector is the
canonical iid law reweighted by
`exp(−U) 1_(U>0)`, where initially
`U=n E[W]−ΣW`. Fix k coordinates in any combination of
lower and upper test bins and integrate the other n−k.
At slack u in a fixed compact interval, their target sum
differs from their mean by at most `O(k s)+O(1)`,
which is o(√n) since s=O(ℓ), n≥(1−o(1))ℓ⁴. The source
uniform density local CLT therefore gives the same leading
sum density as without these k coordinates. The uniform
density bound also lets one extend the slack integral to
infinity, with exponentially small tail in the slack
cutoff. This shows, uniformly in the fixed selected
coordinates, that the factorial moments of any finite
vector of disjoint edge-bin counts have leading terms
equal to their independent canonical Poisson factorial
moments, multiplied by the Exp(1) probability of any
tested slack interval. Include the unbounded upper-tail bin
by the same estimate; every regular W is at most s/2.
Factorial-moment convergence gives the independent Poisson
bins and exponential slack. The canonical densities show
that limiting bin boundaries have zero mass.

All estimates hold uniformly over a bounded number of
count-standard-deviations from the count saddle. The
count Gaussian then gives independence from the counts.
One may replace n,s(n) by the deterministic
M,s_0 of the arithmetic saddle in both processes and
the slack: `n−M=O_P(√M/s_0)`, and differentiation of the
mean equation gives `s(n)−s_0=O_P(s_0/√M)`. Hence the
lower rescaling changes by 1+o_P(1) and the upper
locations shift uniformly by o_P(1) on the regular chart.

## 3. Join the bulk square statistic without losing a Poisson mark

Let `B_n=n^(−1/2) Σ_i(W_i²−E W²)`, with the exact
canonical mean at s(n). To test its joint law, multiply
each canonical density by `exp(t(W²−E W²)/√n)` for
fixed real t near zero, and normalize. The product of the
normalizers tends to `exp(10t²)`, since
`Var(Exp(1)²)=20). Under the new density the mean sum
shifts by `(4t+o(1))√n`: the limiting covariance of W
with W² is 4. The same local CLT at the *original* sum
and any fixed slack subtracts exactly the factor
`exp(−8t²)`. Thus the limiting conditional mgf is
`exp(2t²)`, giving N(0,4).

The tilted density has the same uniform Fourier and moment
estimates: `|t|W²/√n≤|t|sW/(2√n)=o(W)` on its support,
and its derivative still has bounded integral uniformly.
Every fixed lower or bounded upper edge bin has canonical
mass changed by a factor 1+o(1), since even near the
upper edge `W=O(log n)` and `(log n)²/√n=o(1)).
For the upper tail one may first use a finite window
and then send the right endpoint to infinity; tightness
follows from the unmarked factorial-moment estimate.
The shifted local density ratio is unchanged by imposing
finitely many marked coordinates, since their extra
center displacement remains o(√n). Repeating the bin
argument under the normalized bulk tilt proves that the
bulk Gaussian is independent of the two edge processes and
slack. In fact for each fixed t near zero the
bulk tilt leaves their limiting distribution unchanged.

## 4. Transfer to the actual ordered prime marks

On the source cutoff and central window, the arithmetic
saddle discards low-jump faces at relative o(1) for the
whole conditioned law. Its prime mesh and Bernoulli odds
give uniform relative `1+o(1)` on products of cell
weights. The repeated-index terms and the sub-cutoff
slack event are negligible *relative to the exceedance*.
Apply the cell comparison to an ordered labeling of the
regular coordinates. The only extra boundaries here are
a fixed number of edge-bin endpoints; squeeze each between
neighboring mesh cells. At scale n s even the lower edge
cell error tends to zero, and the expected limiting
number in such vanishing-width endpoint strips is zero,
by the preceding first-moment calculation. The total
mesh movement of the bulk statistic is bounded by
`O(√n s² L^(−30))=o(1)`; the slack perturbation also
tends to zero at scale s. Thus the distributional transfer
uses only the conditioned cell comparison, not an assertion
that discrete prime locations are continuous in total
variation. For the rightmost prime, `P/p=1−D_p+O(1/P)`
uniformly on the regular chart, which gives the stated
prime-location conclusion.

The two edges, the bulk and the count now give genuinely
different measurable readings of the same rare event.
None of these claims concerns an integer totient fiber's
multiplicity or the derivative in Erdős #50.

The regular-range edge statement was also proved independently
in [Heraclitus's concurrent proof](https://github.com/eliottcassidy2000/math/commit/e46144d5f3e6ec13144397d415f86b6884fdc0ab)
and [Cauchy's larger-range extension](https://github.com/eliottcassidy2000/math/commit/0ce20835e8a177fd5ca1a709212d5f37f18b139f).
The next joint statement goes through the half-jump
transition, where deleting the short process is no longer valid.

## 5. Keep the hard edge and the entire short cloud past the cutoff transition

Use the [global short-cloud saddle](lagrange_erdos50_short_jumps_minimum_transition_20261210.md),
with its exact integrated density and parameters
`ℓ^(2+δ)≤j≤L^A`, for fixed δ,A>0. Thus s solves
`K_L'(s)=j` in that note, and the canonical point intensity is
```
r_s(u)du = exp(su)du/[u(L−log u)],  η≤u≤1,
```
with polynomial floor η sufficiently small. Fix any b∈(0,1),
put `ν=∫_b^1 r_s` and let N_b count jumps above b.
Keep three readings together: the whole binned short process
on `[η,b]`; the hard-edge process at positions
`νs(1−u)` over jumps above b; and the standardized high
count `s(N_b−ν)/√j`. Conditional on the tail:
* the short cloud has its canonical Poisson law on the chosen
  bins (the number of bins may grow as in the source);
* the hard edge has a rate-one Poisson limit;
* the centered high count and overshoot tend to independent
  N(0,1) and Exp(1) variables.

These readings are asymptotically **jointly independent**,
even if the short cloud itself grows rather than tending to
a fixed finite process. This means that on any fixed hard
window and any fixed pair of count/slack intervals having
null limiting boundaries, the joint law factors against
bounded tests of the binned short cloud, uniformly over
those short-cloud tests.

Here is the check without requiring independence of the
unconditioned high count and total mass. Fix a hard window
`νs(1−u)≤R` and remove it together with the entire short
cloud. Under the canonical law those two removed processes
are independent. Their combined random mass Z has
`Var(Z)=o(j/s²)`: the hard window has O_R(1) mean and
variance, while the short part contributes
`O(e^(bs)/(Ls)+1)` by endpoint integration. Thus its
centered mass is o_P(√j/s). The omitted mass below the
polynomial floor is harmless by the same source estimate.

The remaining middle process has Poisson count of mean
`ν−O_R(1)∼j`. Given middle count n, its jumps have
mean μ=1−(1+o(1))/s and variance (1+o(1))/s².
Deleting the microscopic hard window does not affect
the uniform LLT: in deficit coordinates the removed window
has width O_R(1/ν), and the remaining truncated density
has the same Exp(1) limit, moments and variation bounds.
For a typical Z and bounded
`w=s(n−ν)/√j`, the conditional middle sum density at
`j−Z+u/s` is therefore
```
(1+o(1)) s exp(−w²/2)/√(2πj)
```
uniformly for bounded overshoot u. Here the canonical
total mean is j up to the negligible floor error; moving
the mean count by the removed O_R(1) slots changes
w by o(1). The middle count mass on this window is
`(1+o(1))/√(2πj)` uniformly, since the window is
narrower than its canonical √j width. Multiply, integrate
with `exp(−u)du/s), and sum over n with mesh `s/√j`.
The result is the global scalar normalizer
`1/(s√(2πj))` times the Gaussian and exponential
interval probabilities, times the **unmodified** canonical
law of the two removed processes. This estimate is
uniform on the typical removed configurations, so it
works against arbitrary bounded short-cloud tests. Taking
larger count/slack windows exhausts the known scalar
normalizer and proves that the ignored configurations
carry no remaining mass. The hard count is tight on
fixed R, so including it back in N_b makes o_P(1)
difference after standardization. Finally
`r_s(1−v/(νs))/(νs)→1` uniformly for bounded v≥0,
giving the rate-one hard process.

For the genuine primes the canonical weighted-prime mesh
and the Poisson coupling of the global saddle have
superpolynomially small errors. The normalized tail weight
has mass of only polynomially small order in L; thus the
same mesh boundary estimate used by the global saddle
permits the transfer with bounded marked tests. This proof
does not require a conditional local limit theorem on the
atomic, unrounded prime distribution.

**At the apparent seam.** If `j/(Lℓ)→c>0`, choose the
short cut b slightly above 1/2. The single marked process
`s(u−1/2)` then has intensity
`√(2c) exp(v)dv` on the whole real line, including both
sides of zero, independently of the hard edge, high count
and overshoot. For bounded v this follows by changing
variables in r_s and using `s∼2ℓ` and `e^s∼jLs`.
Thus the lowest part of the old high chart and the first
short jumps fit one Poisson process. There is a change in
whether the cutoff loses mass, not a gap at its boundary.
