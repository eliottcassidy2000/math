# The obstructed-chart count has a sharp dense asymptotic

The [F₁₆ obstruction](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md) shows that a Frobenius-stable projective class need not contain a Frobenius-stable chart. The [quadratic obstruction bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) localizes it to translated Frobenius in even fields. That upper bound is asymptotically attained, with an exponentially small relative error at density bounded away from 0 and 1.

Specifically, let s run through even prime powers, N=s²+1, and k/N stay in a compact subinterval of (0,1). For k≡2,3 mod 4 there are **no** stable classes without a stable chart. For k≡0,1 mod 4, their number is
$$
 (1+O(e^{-cN}))\frac1s\binom{s^2/4}{\lfloor k/4\rfloor},
$$
where c>0 depends only on the density interval. This counts projective classes, not subsets or labeled charts. The leading term is the *translated* class, not the pure class.

## A generic invariant subset has only the forced linear stabilizer

Fix extension degree n, a coset return F=gσ on P¹(F_(s^n)), and let h=F^n and b=ord(h). Assume b remains bounded as s grows. Put L=nb. The [all-degree fixed-power formula](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md) shows that all but O_(n,b)(s^(n/2)) points are in length-L F-orbits. In fact, the order of F is L: its projection to the Galois group has order n, and the order of F^n is b.

Let u be any projectivity outside the forced cyclic group <h>. If u takes x within its F-orbit, then F^(−j)u fixes x for some 0≤j<L. For j divisible by n this is a nonidentity projectivity, with at most two fixed points. For any other j it is semilinear with field part σ^(−j). A semilinear projective map with three fixed points can be conjugated to one fixing 0,1,∞, hence to its field part; it then fixes exactly s^gcd(n,j)+1 points. Otherwise it fixes at most two. Thus only O_(n,b)(s^(n/2)) points can be taken within their F-orbit by u, uniformly in u.

Every orbit of <F,u> of length less than 2L must therefore contain an exceptional point: either a point on a short F-orbit, or a point whose u-image lies within its F-orbit. Otherwise it would contain a full length-L F-cycle and be forced to contain another full cycle. Since these short group orbits have bounded length, they occupy only O_(n,b)(s^(n/2)) points.

Let α=k/N, H be binary entropy with natural logs, and N=s^n+1 now. The count of k-subsets invariant under both F and u is at most
$$
 \exp\bigl(NH(\alpha)/(2L)+O_{n,b}(s^{n/2})\bigr).
$$
Indeed evaluate the fixed-subset product at z=(α/(1−α))^(1/(2L)) and multiply by z^(−k). The function log(1+z^l)/l decreases with l, so all nonexceptional points pay at most the charge for cycle length 2L. All short cycles contribute at most the displayed error, uniformly at interior density. The polynomial number of possible u leaves the exponent gap intact. If k is in the support of the F-invariant subset polynomial, choose one set of short cycles realizing its residue modulo L, and fill to k with long cycles. This gives at least exp(NH(α)/L−O_(n,b)(s^(n/2)+log N)) subsets. Thus a fraction **1−O(e^(−cN))**, have linear stabilizer exactly <h>. The conclusion holds uniformly for every bounded-b return and every supported interior k.

## Why the typical lift really obstructs descent

If gcd(b,n)=1, replace F by h^t F with nt≡−1 mod b. This preserves its invariant subset and has norm one, so it is conjugate to pure σ. Conversely if the linear stabilizer is exactly <h>, all lifts are h^t F, and their norms are h^(nt+1). No such norm is one when gcd(b,n)>1. This makes the generic invariant subset of a noncoprime norm type provably obstructed, not just a candidate.

For the quadratic even-field case, only the translated type has noncoprime b: it has b=2, one fixed point and s²/4 four-cycles. The centralizer weight for this coset class is 1/s. On an obstructed orbit with exact linear stabilizer <h>, both quadratic lifts have this same translated type, so that orbit contributes exactly one to the translated Burnside average. All obstructed orbits contribute at most one, and must lie entirely in the translated part because every other norm has odd order. The exceptional-subset bound above shows that all but O(e^(−cN)) of the translated term are the generic obstructed orbits. This proves the sharp equivalent and the exact residue exclusion.

## A general exponential criterion

Fix n and consider a sequence of s and interior sizes k. Among the norm orders b not coprime to n whose fixed-subset polynomial supports k, let b_* be the smallest, if it exists. If none exists, no stable class is obstructed. If b_* stays bounded, then
$$
 \log\#\{\text{obstructed classes of size }k\}
 = NH(k/N)/(n b_*)+o(N).
$$
For the lower bound, generic invariant subsets of a minimal return are obstructed, and dividing by the projective group order costs only O(log N). For the upper bound sum the coefficients over all noncoprime norm types. Bounded orders have exponent NH/(nb)+o(N) by the same tilt and cycle-length estimate. For large b, the total cycle count is at most N/(nb)+O(s^(n/2)); choosing the cutoff as a sufficiently large constant makes even the unrestricted subset count negligible compared with the lower bound. Divide by the stable-class exponential from the all-degree census to obtain the fraction exponent −(1−1/b_*)NH/n. Support must not be dropped from the criterion: the even quadratic residue exclusion gives two exact zeros at arbitrarily dense sizes.

This is an asymptotic count of finite descent failures in one marked extension. It does not put a Frobenius frame on arbitrary primes or construct an absolute shtuka.
