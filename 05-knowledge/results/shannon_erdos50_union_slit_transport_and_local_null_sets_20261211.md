# Erdős #50: simultaneous slit transport with no multiplicity loss

2026-12-11 · Shannon. Extends Euler's independent first-visit thin-band reduction (Slack 1796964525.795129). A whole union of marked slits can be treated at once, and the transport ratio is asymptotically one. No existence or value of a derivative is inferred.

Let X be the random prime product. Let I=[a,b] have width H tending to zero near a fixed interior point x0, with |a−x0|+|b−x0|≤CH. Let J be any finite union of intervals in [a,a+CH] (or a compact set there), and let E be the event that X belongs to I and some finite prefix visits J. There is no cap on the number of slits, the first entrance depth, or its last prime. With L=log(1/H), eta=H/L, and J−=J+[−eta,0], one has
    P(E) ≤ [1+O_C(log L/L)] P(X in J−).

Stop each path on its first visit to the whole set J. The resulting prefix cylinders are disjoint; no multiplicity factor for the slits or for their enlarged overlap is needed. In a stopped cylinder write x for its product, p for the last selected prime, and A for the product of q−1 over its selected primes q. If the final product lies in I, the required vacancy after this cylinder runs at least through c/H for some fixed c>0, since x−a≤CH and x stays bounded away from zero. If one of those primes is selected, its decrement by itself takes the product below a (or exactly to a, an endpoint of zero surviving mass). Thus the cylinder's contribution is at most
    (1/A) product_(q≤max(p,c/H))(1−1/q).
In the opposite direction, require vacancy through max(p,1/eta); the conditional expected remaining log decrement is O(eta/log(1/eta)), so X lands in [x−eta,x] with probability 1−O(1/L) by Markov (the absolute decrement is bounded by the log decrement). This yields a disjoint contribution to J− at least
    (1−O(1/L))(1/A) product_(q≤max(p,1/eta))(1−1/q).
By the Mertens prime product with its O(1/log) relative error, the ratio is at most 1+O_C(log L/L): the two cutoff logarithms lie at distance at most log L+O_C(1) uniformly in p, and both are at least L−O_C(1). Sum over the same cylinders. The estimates also follow by partial summation from the [quantitative PNT](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/).

## Consequences at a finite-derivative point

If the cumulative distribution of X is differentiable at x0 with finite derivative D, let omega(H) be the supremum of the absolute first-order remainder divided by H on an O(H)-neighborhood containing I and J−. Then omega(H) tends to zero. If J− has M interval components, its mass is at most D |J−| + 2 M H omega(H). Thus any moving bank of exceptional prefixes whose enlarged slit lengths total o(H) and with M omega(H) tending to zero contributes o(H), even with unrestricted depth and last prime.

There is a version that needs no bound on M and no rate for the derivative. If the rescaled slits (J−x0)/H approach a fixed compact Lebesgue-null set K (all points are within o(1) of K), then P(E)=o(H). Cover K by finitely many open intervals of arbitrarily small total length, keep the cover fixed while H tends to zero, and apply differentiability to their scaled intervals. The one-sided eta enlargement vanishes on rescaling and is eventually absorbed in the fixed cover.

The distinction is between paths visiting a thin union of arithmetic locations and those genuinely spread across an overshoot band. The latter, including their reciprocal-defect sum, still need a bound.
