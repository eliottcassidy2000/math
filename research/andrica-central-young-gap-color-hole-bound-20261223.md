# A quantitative hole count in the central Young triprime layer

The complete central layer is much stronger than Erdős's [antichain capacity bound](https://github.com/eliottcassidy2000/math/commit/a326eae7d049b77112ab9154f1ad5e4f4f46a6fe). The preceding [minimal AP basis](andrica-central-young-minimal-radius-two-prime-rail-basis-20261223.md) rules out one particular sparse certificate. Here we obtain a *number* of missing triples even when no particular basis is present.

Let v>=28, S=floor(3(v+1)/2), r=P^(1/3), H<=2 sqrt(P)+1, epsilon=log(1+H/P). Let q_1<...<q_v be distinct odd primes in a span D<=sqrt(r)/10, within D+1 of r (the latter follows if some product is actually in (P,P+H]). Mark a distinct-index triple of rank S present precisely when its product is in (P,P+H]. Write M for the number of absent rank-S triples and d_i=q_(i+1)-q_i.

## 1. An integer gap-color test

For increments i,j, put k=S-1-i-j. A valid comparison is one for which k is in [1,v] and the two triples (i+1,j,k),(i,j+1,k) each have three distinct indices. If both triples are present, then |Delta_i-Delta_j|<=epsilon where Delta=log(q_(i+1)/q_i). Since d_i=q_i(exp(Delta_i)-1),
  |d_i-d_j| <= q_v exp(delta)epsilon + D(exp(delta)-1),
  delta=log(q_v/q_1).
This bound is at most .01+o(1) under the thin collar, since q_v epsilon=o(1), D^2/q_1<=.01+o(1). Thus the two integer gaps are literally equal. Unlike a log difference approximation, every admissible pair of **different** gap colors needs a missing product.

Take the consecutive central band I=[ceil(v/4)+1,floor(3v/4)-1] of L increments. Every pair i<j in this band has k in [1,v]. At most 6L unordered pairs are invalid: for each i discard adjacencies j=i±1 and solutions of k=i,i+1,j,j+1 (at most four more). Let f be the maximum frequency of any gap color on I. Each missing triple can spoil at most six comparison pairs: choose its common third index k (3 ways), then orient the two remaining slots (at most 2 different unordered increment pairs). Hence
  M >= [L(L-f)/2 - 6L]/6.
If f>=L/2, the cross-color count is at least f(L-f), improving the L(L-f)/2 term; if f<L/2, the cross-color count is at least L^2/4.

## 2. Prime wheel forces a nontrivial number of other colors
Let d be a most frequent gap. Let ell be the smallest prime not dividing d. Assume q_1>ell, which is automatic for large P in this collar. A run of ell-1 consecutive increments all equal to d gives ell primes forming an AP with nonzero step mod ell, so one would be divisible by ell. Thus runs of d have length at most ell-2. With L-f other gaps between the at most L-f+1 runs,
  f <= (ell-2)(L-f+1),
  L-f >= (L-ell+2)/(ell-1).
Also d f<=D, so the primorial of primes <ell divides d<=D/f. This gives an explicit finite bound on ell, even when the absolute progression never existed across the whole rail.

Together let u=max(0,ceil((L-ell+2)/(ell-1))). If u<=L/2 then cross-color pairs number at least u(L-u), whether f>=L/2 or not. In general use the preceding general quadratic bound. Therefore
  M >= max(0,ceil((u(L-u)-6L)/6))   [when u<=L/2].
In particular, uniformly as P->infinity along v/log P->infinity, the prime number theorem gives ell<=(1/6+o(1))log P from log d<=log D. Then L~v/2 and u>=(6-o(1))L/log P. Using the monotonic increase of u(L-u) on [0,L/2] (or the stronger L^2/4 for f below L/2) proves
  M >= (1/4-o(1)) v^2/log P.
This is a quantitative deficit from completeness, not merely the assertion that one prescribed row must fail. The exact finite wheel bound gets stronger when the dominant gap is small compared to D.

## 3. Replay and crosswalk
At all v=28,...,250, direct enumeration checked 590195 valid comparison pairs. Maximum triple occurrence in pair comparisons was exactly 6, and maximum invalid comparisons / L was <1.976 (the safe analytic bound is 6). This validates the marked accounting, not the prime assumptions.

- [Minimal central Young comparison basis](andrica-central-young-minimal-radius-two-prime-rail-basis-20261223.md): one missing row has bounded effect on the paired read, now charged against many different integer gap colors.
- [Gilbreath sparse edits shared curvature](gilbreath-sparse-edits-shared-curvature-prime-block-bound.md): distinguish actual integer curvatures from binary parity readings and preserve the identity of each gap.
- [Euclid isolated Pascal prime-rail primorial height](euclid-gilbreath-literal-isolated-pair-pascal-prime-rails-primorial-height.md): the prime wheel prices the longest uniform run, here converted to a density cost.
- [Erdős antichain capacity](https://github.com/eliottcassidy2000/math/commit/a326eae7d049b77112ab9154f1ad5e4f4f46a6fe) offers the ambient Young-layer geometry. The deficit above does not yet bound arbitrary antichains away from the middle-layer size.

Scope: this proves a deficit for an actual central layer in a thin cube-root collar, not a universal deficit for every possible rough-factor carrier or a proof of Andrica. A stability theorem linking near-maximal arbitrary antichains to central-layer comparison structure is the next required global step.
