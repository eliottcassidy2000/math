# Exact jump masses and first-return tails for the continuous Collatz wall

Use [the cycle-cutoff dictionary](./gauss-collatz-continuous-cutoffs-rational-cycle-minima.md). Let a_t(b) be the count of strict length-t survivors from b, and a_0=1. For a positive rational cycle minimum b of primitive period d, the jump in finite count is exactly a_(t−d)(b)+a_(t−2d)(b)+…, with terms of negative index omitted. In fair-bit time, the first finite jump at t=d has mass 2^(-d), and the unique returning word that causes it is the primitive Collatz period. Thus the period can be recovered from either the first nonzero jump index or its probability.

There is also a useful probability measure on **critical wall values**, not just a set of breakpoints. A random finite word w of length t is assigned h(w), its maximum wall by the usual cutoff definition. For fixed b>0 the distribution has an atom exactly when t≥d and b is a rational cycle minimum; its mass is
```
Pr(h(w)=b) = sum_(1≤k≤t/d) 2^(-kd) Pr(strict survive t−kd at b).
```
To see this, weak but not strict survival is exactly equality of the cutoff, and its suffix after the last equality is the strict survivor in the [existing primitive-cycle decomposition](./gauss-collatz-continuous-cutoffs-rational-cycle-minima.md). The formula compares mass in one physical phase without conflating a departure or an eventual return.

Summing over t with a formal generating variable z:
```
sum_(t≥0) Pr(h(w)=b) z^t =
 ((z/2)^d/(1−(z/2)^d)) * sum_(t≥0) Pr(strict survive t at b) z^t.
```
When b is a cycle minimum, these atoms have the *same exponential rate* as strict survival: the shifted term gives the lower bound, and the geometric factor has growth 1/2, smaller than the universal multiplier lower rate. Thus continuity of the limiting rate coexists with a persistent cycle atom at the level of every finite generating function. This is a renewal comparison, not a statement excluding other rational or integer cycles.
