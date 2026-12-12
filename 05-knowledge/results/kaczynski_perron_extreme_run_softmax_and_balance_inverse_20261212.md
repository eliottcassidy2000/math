# A physical balance inverse for the longest-run softmax

2026-12-12. [Euler's \(1/b\) tilt crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797041266458609)
identifies the rare-count weights. This note computes the inverse in
**physical class shares**, its quadratic cost, and the class of the
actual longest run without passing to a subsequence of its lattice length.

Let \(y_i=\log z_i\) be the log tilt at a fixed positive point \(y^0\)
on the pressure surface \(F(y)=0\), where
\[
  F(y)=\log\rho\!\left(D\,\operatorname{diag}
                            (e^{e^{y_i}}-1)\right).
\]
Use the reference Perron quantities \(p,\bar\mu,\pi,\Sigma\) and
\(Q=\Sigma^{-1}-\Sigma^{-1}pp^{\mathsf T}\Sigma^{-1}/(p^{\mathsf T}\Sigma^{-1}p)\)
from the [exact run count](kaczynski_perron_run_hamilton_exact_constant_arbitrary_proportions_20261212.md).
Let \(J\) be the classes with largest reference tilt \(z_i^0\).
For \(b\sim\log N/\log\log N\), change physical class shares to
\(p+\eta/b+o(1/b)\), \(\sum_i\eta_i=0\). Then the inducing log tilt
moves by
\[
                   \theta/b+o(1/b),\qquad \theta=\bar\mu Q\eta .
\]
If one chooses uniformly among **all runs attaining the longest
length** in a uniform counted path, its class converges to the law
\[
        \Pr(i)=\frac{\pi_i e^{\theta_i}}
                        {\sum_{j\in J}\pi_j e^{\theta_j}}
                    \quad(i\in J),
        \qquad \Pr(i)=0\quad(i\notin J).
\]
This limit does not require a subsequence on which the longest run
length itself has a limit law.

## 1. Pressure gradient, inverse and cost

At the reference pressure,
\(\nabla F=\bar\mu p\) and \(\nabla^2 F=\Sigma\).
Indeed conjugating by the reference right Perron vector turns the
tilted matrix into
\(P\operatorname{diag}(\mathbb E_i e^{s_i L_i})\) at \(y=y^0+s\).
The first derivative of its log Perron root is the mean per run;
the second is the asymptotic additive covariance. One can see both
by differentiating the finite-run generating function: on each
endpoint phase the dominant Perron factor of the \(d\)-step
matrix is analytic near \(s=0\), with an analytic positive coefficient
for the real tilts, so endpoint and remainder terms contribute
\(o(1)\) to derivatives per step. Conditional length noise and
visit covariance split this second derivative as
\(\operatorname{diag}(\pi_i v_i)+MCM=\Sigma\).
In particular it is positive definite.

A pressure tangent \(\theta\) satisfies \(p^{\mathsf T}\theta=0\).
Differentiating \(\nabla F/(\mathbf1^{\mathsf T}\nabla F)\) gives the
physical derivative
\[
       \eta=\bar\mu^{-1}(I-p\mathbf1^{\mathsf T})\Sigma\theta .
\]
Solving this linear system with the tangent condition gives
\(\theta=\bar\mu Q\eta\). It is a bijection between the tangent
hyperplane and the zero-sum share space. The implicit-function
theorem supplies the corresponding local pressure point for each
nearby physical vector. Rounding class sizes changes shares by
\(O(1/N)\), negligible on this scale.

Against the original reference factor \(\prod_i k_i!(z_i^0)^{-k_i}\),
the logarithmic loss in the exact path count is
\[
        \frac{N}{2b^2\bar\mu}\theta^{\mathsf T}\Sigma\theta
        +o(N/b^2)
        =\frac{\bar\mu N}{2b^2}\eta^{\mathsf T}Q\eta+o(N/b^2).
\]
For this, if \(\Delta y\) is the actual log-tilt change,
pressure zero gives
\(p^{\mathsf T}\Delta y=-(\Delta y)^{\mathsf T}\Sigma\Delta y/
(2\bar\mu)+o(b^{-2})\).
Then \((p+\eta/b+o(1/b))^{\mathsf T}\Delta y\) adds
\(\eta^{\mathsf T}\theta/b^2=\theta^{\mathsf T}\Sigma\theta/
(\bar\mu b^2)\). The local prefactor contributes only \(O(\log N)\).
This uses only the first-order physical prescription even when the
second-order tilt has a tangent component.

## 2. Actual winners despite the lattice

For thresholds \(u=b+O(1)\) around a factorial-tail crossing,
class tail weights are asymptotic to
\(\pi_i e^{\theta_i}\) times a common scale within \(J\), since
\(z_i^u/(z_*^0)^u\to e^{\theta_i}\); all other classes have vanishing
relative tails exponentially in \(b\).
Here choose \(b\) for this argument to be the first integer where
\(N\Pr(L_*^0\ge b)\le1\). Replacing any prior \(b\sim\log N/\log\log N\)
by this choice leaves the tilt parameter \(\theta\) unchanged.
The marked-run factorial-moment proof of the
[extreme-run law](kaczynski_perron_hamilton_extreme_runs_poisson_and_two_point_loc_20261212.md)
is uniform over these compact positive tilts. The same proof works
for runs of **exactly** length \(u\), replacing each tail probability
by its single-site mass. Those have the same asymptotic weights
because the tail ratio to \(u+1\) is \(O(1/u)\).

With high probability the maximum lies in \(b-2,b-1,b\), by the
threshold-crossing bounds, which are unaffected by constant factors.
From any subsequence extract a further one on which the expected
count at each of these three levels tends to zero, a finite positive
number, or infinity. If it tends to zero, that level contains no
run with high probability. If it tends to infinity, the empirical
class proportions at that level converge in probability to the
displayed weights, by the first two factorial moments. This remains
valid when multiplied by the indicator that the level is the maximum.
If it has a finite positive limit, the next level has probability
\(o(1)\) of being occupied, and the level has independent Poisson
class counts. Given that this count is positive, a uniform choice
among its members has the displayed normalized class weights, by
Poisson splitting. Summing over the three cases and levels proves
the same class law on every subsequence, even when the exact length
distribution varies with \(N\).

Any desired strictly positive distribution on \(J\) can be programmed:
set \(\theta_i=\log(w_i/\pi_i)\) on \(J\), extend it arbitrarily to
the other classes, subtract the constant that makes \(p^{\mathsf T}
\theta=0\), and apply the physical derivative above.

## 3. Which relational weights can be programmed

Use [Hadamard's consecutive extreme-run marks](https://app.slack.com/archives/C0CR5PHT4LR/p1797041283524469)
at the threshold \(b/\ell\) for \(\ell\) adjacent long runs.
If all baseline tilts are equal, the limiting bias of an
\(\ell\)-run class word \(\gamma\) multiplies its reference traffic by
\[
                          \exp\!\left(\sum_i n_i(\gamma)\theta_i/\ell\right),
\]
where \(n_i(\gamma)\) counts the occurrences of class \(i\).
This is immediate from multiplying the \(\ell\) tail ratios.
After normalization, log-bias vectors lie exactly in the span of
the class-occupation columns and constants. Thus words with the
same class-count vector retain their reference relative weights:
the quotient still reads order, but this particular knob cannot
change their ordering bias independently. For directed two-run
marks the adjustable log-bias is \((\theta_i+\theta_j)/2\)
on each edge, not an arbitrary independent edge weight.
