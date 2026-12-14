# Exact fractional divisor bills for finite diffuse prime packets

The [exact integral pair guard theorem](https://github.com/eliottcassidy2000/math/commit/e32d60672014b4431d29d5dfafeaf78719715e63) identifies a partition problem, while the [Turán transfer](https://github.com/eliottcassidy2000/math/commit/dc161c7154121b23691e92b390dda336ad144f64) gives both leading terms. Here the fractional bill has **no** max-weight error once the packet is sufficiently diffuse: for every k>r≥1 there is an explicit constant c_(k,r)>0 such that, if ρ=max w_p/Σw_p≤c_(k,r), then
```
minimum fractional reciprocal cost = e_r(w)/binom(k,r).
```
Only this model's fractional bill is evaluated; the unrestricted #25 density problem is different.

Put s=Σ w_p≤1 and x_p=w_p/s. As in the integral problem, cheaper r-extensions can replace any shorter guard, now with each extension inheriting the original fractional purchase amount. The constant purchase 1/binom(k,r) on each r-set is feasible. To certify equality, it is enough to construct nonnegative prices y_T for k-sets such that Σ_(T containing A) y_T=∏_(p in A) w_p on every r-set A. This is exact dual saturation, not a limiting approximation.

**Invert a conditional averaging operator.** For symmetric g on ordered r-tuples, let g_j be its j-argument marginal obtained by filling the remaining entries independently from x. Define a symmetric function of k arguments
```
R g(v_1,…,v_k)
  = Σ_(j=0)^r a_j Σ_(|J|=j) g_j(v_J),
a_j=(-1)^(r−j) binom(k−j−1,r−j).
```
If the first r entries are fixed and the rest sampled independently, the conditional expectation of Rg is exactly g on the fixed entries. Indeed the coefficient of g_h on any h chosen fixed entries is Σ_(j≥h) a_j binom(k−r,j−h)=1 if h=r and 0 otherwise, by the power-series inverse of (1+z)^(k−r). The sup norm of R is at most K=Σ_j |a_j| binom(k,j).

Now on fixed distinct r-tuples let T be that conditional average with colliding k-tuples set to zero. Extend any target on distinct r-tuples by zero on repeats before applying R. A collision contributes error at most Cρ, where C=r(k−r)+binom(k−r,2). So TR=I−E on distinct tuples with norm of E at most KCρ. To saturate, set f=1+R g with g=(I−E)^−1(1−T1). The correction has norm at most KCρ/(1−KCρ). In particular f≥0 and Tf=1 whenever ρ≤1/(2KC). The inverse is the convergent Neumann series of a finite matrix; one can instead solve the rational linear system if the weights are rational.

Finally set y_T=(k−r)! s^(-(k−r))·∏_(p in T)w_p·f(T). The factorial corrects ordered completions. The equality Tf=1 is exactly the desired price saturation. Summing it counts each y_T binom(k,r) times and proves equality of the dual and the constant primal plan.

For pair guards on triple packets the generic bound from this calculation gives ρ≤1/28 (take the simpler right inverse g(i,j)+g(i,l)+g(j,l)−g_1(i)−g_1(j)−g_1(l)+g_0 of norm ≤7, and C=2). This is sufficient, not claimed optimal. The exact fractional price there is e_2/3, which can now be compared with the finite integral bank-partition optimum using the actual reciprocals rather than asymptotic weights.
