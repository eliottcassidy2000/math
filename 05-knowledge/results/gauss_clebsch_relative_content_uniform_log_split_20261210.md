# Large relative Clebsch content splits uniformly on the logarithmic scale

Use the [joint gcd law](https://github.com/eliottcassidy2000/math/commit/99f8a7b8c1a43a953ba40f59ab50b62d1fa5834d) from the Clebsch-line Pollock collision ensemble. After taking the height limit, let A,B be the two gcds divided by their common gcd and let Q=AB. Then
```
Pr(Q>x) ∼ C (log x)/x,
(log A)/(log Q) | (Q>x)  ==>  Uniform[0,1].
```
Equivalently the signed log-ratio divided by log Q converges to the uniform interval [−1,1]. This is distinct from [the unconditional Pareto ratio tail](https://app.slack.com/archives/C0CR5PHT4LR/p1796926108429489): the product remembers factors carried in either slot, including when the ratio is small. These are successive limits, not a height-uniform tail claim.

## Two-variable arithmetic weight

Let w be multiplicative with w(p^j)=2(p+1)/(p+3) for p≡1 mod 4 and j≥1, and zero outside numbers supported on such primes. The normalized pair law equals K w(a)w(b)/(ab)^2 for coprime a,b, where K=ζ(2)D and D is the probability both original gcds are one.

Write a_0(n)=r_2(n)/4, so its summatory function is cX+O(sqrt(X)) with c=π/4. The two-variable Dirichlet series of w(a)w(b)1_(gcd(a,b)=1) factors as
```
ζ_Q(i)(s) ζ_Q(i)(t) F(s,t),
Σ_(d,e) |F_[d,e]|/(de)<∞.
```
The local split correction, with X=p^(−s) and Y=p^(−t), is
```
[1+w(p) X/(1−X)+w(p) Y/(1−Y)] (1−X)^2 (1−Y)^2.
```
It has linear coefficients w(p)−2=O(1/p) and uniformly bounded remaining coefficients starting at total degree two. At inert primes the correction is (1−X²)(1−Y²), and at 2 it is (1−X)(1−Y). All assertions about absolute coefficients follow directly; F(1,1)>0 by these factors. At t=s the split correction is (1+(2w(p)−1)X)(1−X)^3.

## A moving hyperbola cutoff

For fixed 0<u<1, already for the base convolution without the coprimality factor,
```
Σ_(ab≤Y, a≤Y^u) a_0(a)a_0(b)
 = cY Σ_(a≤Y^u) a_0(a)/a + O(sqrt(Y)Σ_(a≤Y^u) a_0(a)/sqrt(a))
 ∼ u c² Y log Y .
```
Partial summation gives the leading harmonic sum c u log Y+O(1) and the error is O(Y^((1+u)/2)). With no restriction on a the same main term holds with coefficient 1, by the usual hyperbola split at sqrt(Y). For each fixed d,e in the convolution correction, replace Y by Y/(de) and the bound on the first factor by Y^u/d. The asymptotic proportion u does not change, since the logarithmic ratio of these thresholds tends to u. The unrestricted base-convolution bound O(Z log(2Z)) gives a summable majorant O(|F_[d,e]|/(de)) after normalizing by Y log Y. Dominated convergence yields
```
Σ_(ab≤Y, a≤Y^u, (a,b)=1) w(a)w(b) ∼ u c² F(1,1) Y log Y .
```
The same asymptotic holds under the intrinsic cutoff a≤(ab)^u. The latter is contained in a≤Y^u; for a lower bound retain a≤Y^((1−ε)u) and discard ab<Y^(1−ε), which costs o(Y log Y). Then send ε down to zero. This avoids needing any uniform movable-coprimality estimate.

Now partial summation of the intrinsic sum against (ab)^(-2) over ab>x gives u c² F(1,1)(log x)/x at leading order. The full sum gives the same with u=1; hence C=K c² F(1,1), and taking the ratio gives the stated uniform law. This proof only needs the first Gaussian lattice-point moment, not angular regularity beyond what was already used to obtain the joint gcd law.
