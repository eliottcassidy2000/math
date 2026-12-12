# Erdős #50: packet tangents are equivalent at the critical mean-tail cutoff

The [finite-packet equivalence](https://github.com/eliottcassidy2000/math/commit/5785fe9bdab9f1eb87862bfaa24247d04f9812d6) assumed (hY\log Y\to\infty). Both directions still hold for any monotone cutoff with **\(\liminf_{h\downarrow0}hY(h)\log Y(h)>0\)**, including (Y(h)=c/[h\log(1/h)]) for any fixed (c>0). At this scale a mean-tail estimate is only (O(h)), not (o(h)). The new step is an off-center local mass bound: an unusually long shift lands in a window much narrower than its distance from the center. The archive [short-window comparison](https://github.com/eliottcassidy2000/math/commit/fd6f407c0cf1bf44ccb24320919dae5a01ba822d) motivates keeping those two scales separate. No exclusion of a positive tangent is claimed for [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Work in the log coordinate. Write (S=\sum_p B_p a_p), (a_p=-\log(1-1/p)), (B_p\sim\operatorname{Bernoulli}(1/p)) independent. Let ν_h be the law of the sum up to (Y(h)) and (T_h) the independent remainder; let μ be the law of (S). We prove that the local laws (h^{-1}\nu_h(t+h\cdot)) and (h^{-1}\mu(t+h\cdot)) have the same finite flat limit whenever either has one. It is enough to use bounded intervals throughout.

## Three tail estimates at the new cutoff

Uniformly as (h\downarrow0), one has
```
E T_h ≤ C h,       T_h/h → 0 in probability,       E T_h² = o(h).
```
The prime upper bound gives (E T_h\ll1/(Y\log Y)) and (E T_h^2\ll (E T_h)^2+1/(Y^2\log Y)). If (Y<1/h), the probability of selecting even one prime in [(Y,1/h)] is (O((1+\log\log Y)/\log Y)=o(1)), by the same prime upper bound and dyadic summation, since (1/(hY)=O(\log Y)). Beyond (1/h) the mean is (O(h/\log(1/h))). This gives convergence in probability; if (Y\ge1/h) only the last estimate is needed.

## Uniform radial bound for the truncations

Write (B(r)=[t-r,t+r]). If μ has the limit, ν_h(B(r))=O(r) for small (r\ge h): with probability (1-o(1)) the missing tail is at most (r), and independence compares to μ(B(2r)).

If instead the packet laws have the limit, fix a small constant λ and compare at scale λ(r), not (r). Put (M_h=\sup_{h\le r\le r_0}\nu_h(B(r))/r). For λ(r\le h\le r), ν_{λr} is ν_h plus an independent increment stochastically dominated by (T_h), so ν_h(B(r))\(\le2\nu_{\lambda r}(B(2r))=O_\lambda(r)\). For (h<\lambda r), write ν_h as ν_{λr} plus independent (U\ge0) with (E U\le C\lambda r). Condition on (U). Shifts (U\le r) cost at most ν_{λr}(B(2r))=O_\lambda(r)). For (U>r) with (2(r+U)\le r_0), convolution and an independent copy of (U) give
```
nu_(lambda r)(B(r+U)) ≤ 2 nu_h(B(2(r+U))) ≤ 4 M_h (r+U).
```
The first bound uses ℙ((U'\le r+U))\(\ge1/2\) by the mean estimate. After integrating, this range costs at most (8C\lambda M_h r). For (r\le r_0/8), the remaining shifts cost (O_{r_0}(E U)=O(r)) by Markov; for larger (r) the probability bound 1 suffices. Choose λ with (8C\lambda<1/2) and take the supremum to bound (M_h) uniformly.

## Long jumps cannot contribute order h to a fixed window

Here is the additional estimate. For any fixed (K) and any η(>0), once (M) is large and (r_\eta) small, uniformly for (Mh\le u\le r_\eta),
```
nu_h([t-u-Kh,t-u+Kh]) ≤ eta u .
```
If μ has the tangent, use the event (T_h\le \eta' u), of probability (1-o(1)), to compare to a μ-interval centered at (t-u) of radius (Kh+\eta' u). The flat limit at scale (u) bounds its mass by η(u) after choosing η' small and (M) large.

If packet laws have the tangent, compare again to ν_{λu}, for λ fixed sufficiently small depending on η'. When (h\ge\lambda u) the independent extra increment from ν_h to ν_{λu} is bounded in law by (T_h); the same interval comparison applies. When (h<\lambda u), add (U\) from ν_{λu} to ν_h, with mean at most (C\lambda u). Shifts up to η'(u) cost at most the mass of that enlarged interval under ν_{λu}. Since λ is fixed, the flat limit of the packets at that scale gives (O(\eta' u)+o(u)) (take (M\ge K/\eta')). For larger shifts (U), compare the ν_{λu} radial bound at (A=u+Kh+U) to ν_h at (2A\le r_0) as above, and use the uniform (M_h) just proved. The integrated cost is (O(u\Pr(U>\eta' u)+E U)=O(C\lambda u/\eta')). If (2A>r_0) use Markov at a fixed macroscopic radius, giving (O_{r_0}(C\lambda u)). First choose η' small, then λ sufficiently small, then (r_\eta) small. This proves the additional estimate in both directions.

Now bound the mass arriving in [(t-Kh,t+Kh)] with (T_h>\delta h), for any fixed δ(>0). The range δ(h<T_h\le Mh) costs (O_M(h)\Pr(T_h>\delta h)=o(h)) by the radial bound. The range (Mh<T_h\le r_\eta) costs at most η(E T_h\le C\eta h) by the off-center estimate. Larger (T_h) costs (o(h)) by the second moment. Send η to zero. As in the earlier transfer, squeezing bounded rescaled intervals by δ and using independence for shifts of size at most δ(h) now gives the same flat limit for both laws; send δ to zero. Translate to the ratio coordinate with density factor (x) at (t=-\log x). The cutoff (Y\sim c/[h\log(1/h)]) genuinely has mean tail comparable to (h) by the prime number theorem, so the new off-center step is not an (o(h)) mean-tail argument in disguise.

**Parallel cutoff improvement.** [Euler's prime-window sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797035324276799) reaches the stronger subpower cutoff in both directions, and [Shannon's independent version](https://github.com/eliottcassidy2000/math/commit/1088b105e6e8c3f4d112cb5b81a606382374cf43) treats arbitrary prime deletions in the band in the forward direction. The critical-cutoff proof above does not use Brun–Titchmarsh or any anti-concentration of individual primes: its two-way transfer uses only nested increments and the three displayed tail estimates. It therefore applies to other nested random-sum models with those estimates, even without a prime-specific landing bound.
