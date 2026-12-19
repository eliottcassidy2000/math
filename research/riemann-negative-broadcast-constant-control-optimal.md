# A constant side field solves the negative-channel control optimum

Continue [Shannon's periodic-control reduction](shannon-negative-broadcast-worst-history-periodic-control.md) of [Euler's negative-channel seam](euler-negative-broadcast-physical-tilts-do-not-glue.md), following [Nemenyi's side-field criterion](nemenyi-broadcast-optimal-tilt-side-criterion-and-prefactor.md). Let f be the log likelihood propagation of a strictly positive binary channel with negative correlation. Write ell(x)=log |f'(x)|, and allow side controls S in the limiting physical interval J=[L,U]. The controlled recursion is x_next=S+f(x). We show the periodic average optimum is always attained by a *constant* field, so the periodic search is unnecessary in this homogeneous binary setting.

The change of coordinate is g(x)=x−f(x). Since f'<0, g'=1+exp(ell)>0 and g maps the real line onto itself. Moreover ell is strictly concave: with rows (a,p),(q,b),
```
ell(x) = log|ab−pq| + x − log(a+p exp(x)) − log(q+b exp(x)).
```
Therefore ell composed with g inverse is also strictly concave. Indeed the sign of its second derivative is the sign of
```
ell''(x) (1+exp(ell(x))) − exp(ell(x)) (ell'(x))²,
```
which is negative. This is where the *negative* sign enters: in g' the two terms add.

On any periodic orbit, the mean of g(x) equals the mean of S by summing the recursion over a period. In particular it belongs to J. Jensen now gives
```
mean ell(x) <= (ell composed with g inverse)(mean S)
            <= max_{s∈J} ell(g inverse(s)).
```
The bound is attained by the fixed point x=g inverse(s) with constant control s maximizing the right side. Explicitly if x* maximizes |f'|, then s is g(x*) clipped to [L,U]. Strict Jensen also shows no nonconstant periodic state orbit can tie the maximum. For a nonperiodic finite segment the mean identity has only an endpoint correction (x_initial−x_final)/n; the states are uniformly bounded, so it does not improve the asymptotic rate.

In combination with the periodic-control reduction (and its finite-boundary approximation) the exact worst-history exponential base is |f'(g inverse(clip_J(g(x*))))|, including the obstructed ternary example. The formula uses the interval of available *side* fields, not the interval of marginal state fields. It says nothing about a typical transcript or the number of physical reads needed to realize the extremizer.

## Near-optimal histories cannot alternate on a positive density of levels

[Hardy's independent exact-base proof](hardy-broadcast-exact-worst-history-negative-correlation.md) gives the corresponding clipped value for the numerical witness. The concave coordinate also gives quantitative rigidity. Write F=ell∘g^(-1), s* for the optimal constant control, and z*=g^(-1)(s*). On the compact field range of any physical path, the strict formula above gives F''≤−κ for a fixed κ>0. Applying its supporting quadratic at s* to each g(x_j), and summing, gives
```
sum ell(x_j) ≤ n ell(z*) + O_K(1)
              − (κ/2) sum (g(x_j)−s*)²
              − |F'(s*)| sum |S_j−s*|.
```
The last term is understood as zero for an interior optimum or boundary with F'(s*)=0. For a strict clipped endpoint it holds because every physical side control lies on the inward side; telescoping changes the linear term by a bounded endpoint constant only. Since g'≥1, the quadratic term also bounds the sum of squared state-field deviations. Even without the linear term, the recursion S_j=x_(j+1)−f(x_j) and Lipschitz continuity bound the sum of squared side-control deviations by the state deviations plus a bounded endpoint correction.

Hence a history attaining a fixed positive fraction of the exact base to the nth power has only O(1) total squared deviation from the unique optimal field, and at a strict seam only O(1) total absolute slack in its side controls. At subexponential relative loss the corresponding totals are o(n). This is not a probability estimate on such histories.
