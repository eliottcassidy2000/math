# When an all-or-none bias regains a Bernoulli count

Take the [off-core rational-bias chart](https://github.com/eliottcassidy2000/abstract-structures/blob/d74224661bbdfc7e7e8bb7103420e9864cb2420e/concepts/guarded-computation/off-core-crt-rational-bias-logarithmic-matching-gadget.md): initially all m≥2 sites survive with probability q, and otherwise none survive. Freeze the reads. Append every prime above a fixed clean cutoff, with a_p=p-L>m. The [moment thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/bd8dfb241e06918a9f2169fedf9d302df15203fa/concepts/guarded-computation/off-core-crt-rational-bias-clean-tail-thresholds.md) do not, for m≥3, decide full factorization. The exact factorization threshold is the shallowest minimum of one polynomial.

Let
```
H_X(y)=sum_(j=0)^m binom(m,j) K_j(X) y^j,
K_j(X)=product_(p≤X, in tail) [(1-j/a_p)/(1-1/a_p)^j].
```
This is the normalized count polynomial for all m initially live. Write H for its coefficientwise limit. By the [strict infinite-tail theorem](https://github.com/eliottcassidy2000/math/blob/67748395b215192d6ef593e922083770059e6d71/research/gilbreath-clean-tail-repeated-root-boundary-exact.md), H has m simple negative roots. Each negative well has a unique nondegenerate local minimum c_i between adjacent roots; every local maximum is positive. Put
```
W=min_i [-H(c_i)]>0,  q*=1/(1+W),
A=max over i with -H(c_i)=W of [c_i² H''(c_i)/2]>0.
```

**Recovery criterion.** For 0<q≤1, a finite clean bank can give a Poisson-binomial count exactly when q>q*. For q=q*, no finite recovery occurs, although the normalized infinite limit has only real roots. For q=0 the count is identically zero and already factors. At m=2, H=1+2y+K_2 y², so q*=K_2, recovering the pair criterion. At m=3 with L=1 and primes above 11, the threshold is approximately 0.994827.

Proof: the normalized polynomial is 1−q+q H_X(y), a vertical shift after division by q. All roots are real precisely when a horizontal line at height −(1−q)/q hits every negative well; for the infinite polynomial all roots are simple precisely when the line is strictly above the shallowest well. All the real roots remain negative since every coefficient of the shifted polynomial is nonnegative and its constant is positive. The strict infinite-tail theorem now gives the criterion, including equality. At finite cutoff large enough that H_X has simple roots, equality with its own shallowest well is allowed, since repeated Bernoulli parameters still define a Poisson-binomial count. Therefore the least bias parameter accepted at cutoff X is q_X=1/(1+min_i[-H_X(c_i(X))]).

## A rate and an actual complex-root split

Let T(X)=sum_(p>X) a_p^(-2)~1/(X log X), by the prime number theorem and partial summation. The [omitted-prime correction](https://github.com/eliottcassidy2000/math/blob/fe4d17a48de82cf53b9db4cd19dddeb7ca2a5734/research/gilbreath-clean-cohort-first-beyond-all-orders-term.md) applied coefficientwise gives, uniformly on compact y-sets and with derivatives,
```
H_X(y)=H(y)+T(X) y² H''(y)/2+o(T(X)).
```
Each critical point c_i(X) moves by O(T(X)). Since H'(c_i)=0, its critical value differs from H(c_i) by T(X)c_i²H''(c_i)/2+o(T(X)). Deeper wells can be ignored, so the maximum over tied shallow wells gives
```
q_X - q* ~ q*² A/(X log X).
```
All sufficiently large finite prefixes have the same form of admissible interval [q_X,1]. These intervals expand with the prefix by real-root preservation. Thus, as q decreases to q* from above, the first full cutoff X_q satisfies
```
X_q log X_q ~ q*² A/(q-q*).
```
The prime discretization does not change the asymptotic because successive large primes have ratio tending to one.

At the exactly critical q=q*, every tied limiting double root c_i splits into a nonreal conjugate pair at finite sufficiently large X. More precisely,
```
y_(i,±)(X)=c_i ± i |c_i| sqrt(T(X)) + o(sqrt(T(X))).
```
To see this, set y=c_i+sqrt(T(X)) z. Dividing H_X(y)+W by T(X) gives locally uniformly the limiting quadratic H''(c_i)(z²+c_i²)/2. Its two simple zeros give the two displayed finite roots by continuity of the local zeros. The coefficient |c_i| is independent of the curvature: that curvature governs both the perturbation and the quadratic tangency, and cancels.

This is a root transition for a conditional count in CRT, not an estimate for primeruns or a claim that the physical sites become independent.
