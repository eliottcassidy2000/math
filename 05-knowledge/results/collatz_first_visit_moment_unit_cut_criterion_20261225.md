# First-visit clock moments reduce exactly to the truncated unit-cut sum

This sharpens the [exact physical suffix tariff](https://github.com/eliottcassidy2000/math/commit/ec3fcd8b9102104c60b45d8c66dc571c3fdbb822) (independently [same criterion](https://github.com/eliottcassidy2000/each-problem/commit/98e13f007d8a07b20a4fe2aad9abdeb561591ded)) by eliminating the unknown strict-arrival weights entirely and removing nonunit cuts. All statements below use the estimates in the pinned [Plasma first-arrival chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/first_arrivals_uniform.tex).

Fix y of positive basin density, tilted-minimum cut set L_y, and suffix times a_z=t_y(z). For fixed p>0, the normalized first-visit clock's absolute p-th moment converges to its Gaussian moment **if and only if**
  Σ_(z∈L_y, z≤X, 3∤z) a_z^p/z = o((log X)^(p/2)).
Unlike the sufficient infinite summability criterion this allows divergent truncated sums. Unlike the previous exact tariff it uses only the literal cut sites, their suffix times and a reciprocal weight. No strict-arrival count below X needs to be computed. Nonunit cuts, although individual suffix times can be large, do not require a separate condition.

## 1. Two-sided uniform strict-arrival supply at unit cuts
Let A_z(X) count strict arrivals to z from starts at most X, as in the source. The source gives A_z(X)≪X/z uniformly. For 3∤z there exist absolute C,c>0 for which
  A_z(X)≥c X/z whenever X/z≥C.
To prove the lower bound, use the unrestricted case of the source's T4 (q=1,j=0, fixed ζ=1/4). Write V=log₂(X/z), θ=log₂3, γ=1−θ/2. For each integer k with |k−V/(2γ)|≤√V choose length H=⌊V+θ k⌋. Then V−1<H−θ k≤V, |H−2k|=O(√k), and k~V. The chosen z is a target unit, and the source's uniform threshold applies at every such k once V exceeds an absolute constant. The T4 lower bound gives ≫2^(H−θ k)/√k ≫X/(z√V) strict arrivals for each such pair. Their starts lie below z 2^(H−θ k)≤X. These are distinct between pairs because strict arrivals are first visits with named time and odd count. Sum over ≍√V choices.

By the exact physical criterion, moment convergence is equivalent to
  Σ_(z∈L_y) a_z^p A_z(X)=o(X(log X)^(p/2)).
Using the lower bound with CX in place of X, and keeping only unit cuts z≤X, proves necessity of the stated truncated unit sum. The upper bound proves sufficiency for the unit part of the physical criterion.

## 2. Eliminating nonunit cuts using a literal one-step relay
For the source's partition, L_y is the union of Z_w over the finitely many entrance sites w (w=y for a nonperiodic target). A cut z≠w in Z_w has its tilted value minimal on the suffix to w, so its first departure cannot be even: 2^(1/16)(z/2)<z would contradict the cut inequality. Thus every nonunit z outside this finite entrance set is odd and has unit successor u=(3z+1)/2. Once an orbit enters a unit modulo three it stays a unit.

A nonunit cut has only all-even predecessors, and every such predecessor path meets the strict guard. Hence
  A_z(X)=1+⌊log₂(X/z)⌋   (z≤X, 3|z).
For a moment cutoff X, temporarily write M_z=a_z^p for the nonunit suffix weight; it suffices to show
  B(X)=Σ_(nonunit z≤X) a_z^p=o(X(log X)^(p/2)).
Indeed by dyadic summation,
  Σ_(nonunit z≤X) a_z^p A_z(X)=Σ_(j≥0) B(X/2^j),
where terms with X/2^j<1 vanish. If B(U)=o(U(log U)^(p/2)), this is o(X(log X)^(p/2)) by splitting off a fixed finite small-U range and summing the geometric bound. The finitely many entrance sites contribute O_y((log X) max a_w^p), negligible.

For each remaining nonunit cut z≤X, the unit successor u≤2X lies in P(y). Use the exact partition again on u: it has a strict prefix of length l(u) to a cut z'(u), followed by suffix time a_(z'(u)). Every site from u onward is a unit, so z' is a unit cut. (The successor cannot already be a cycle point unless z is an entrance; the latter were excluded.) Thus
  a_z=1+l(u)+a_(z'(u)).
The map z↦u is injective. For p>0, (a+b+c)^p≤C_p(a^p+b^p+c^p), so
  B(X)≪_p #L_y∩[1,X] + Σ_u l(u)^p + Σ_u a_(z'(u))^p.
The suffix contribution is at most
  Σ_(unit z'≤2X) a_z'^p A_z'(2X)
  ≪ X Σ_(unit z'≤2X) a_z'^p/z'
  = o(X(log X)^(p/2)).
No double counting issue: the u's are distinct actual strict starts in their unique cut basins.

It remains to bound the strict-prefix contribution on this sparse relay set. The source's reciprocal-cut theorem gives #L_y∩[1,X]≪_y X^(1−η) for some η>0. The [uniform strict-prefix moment estimate](https://github.com/eliottcassidy2000/math/commit/ec3fcd8b9102104c60b45d8c66dc571c3fdbb822) gives, for every fixed q>0,
  Σ_(u≤2X,u∈P(y), outside cycle) l(u)^q ≪_(q,y) X(1+log X)^q.
Indeed after centering at log₂(2X/z')/γ it gives per cut O((X/z')(1+log X)^(q/2)); the center itself costs O((X/z')(1+log X)^q). Sum the reciprocal cut weights. Apply Cauchy–Schwarz with q=2p to the distinct relay successors:
  Σ_u l(u)^p ≤ (#relay)^(1/2)(Σ_all l(u)^(2p))^(1/2)
             ≪_(p,y) X^(1−η/2)(1+log X)^p
             = o(X(log X)^(p/2)).
This proves B(X) and eliminates the nonunit bank. Hence the stated unit-cut criterion is both necessary and sufficient.

## Structural consequence
The exact T4 first-visit supply, not merely the existence of a weak limit, is essential for the converse. The odd nonunit relay supplies the missing bridge for the other direction; ignoring nonunit sites solely because their strict density is zero would be invalid in a moment problem. The next target is now an arithmetic bound on the truncated time-weighted sum over **unit tilted-minimum cut sites only**. The [all-length bridge tariff](https://github.com/eliottcassidy2000/math/commit/102ffd5c452216ae6cff69bbd60003bd704ab095) constrains their possible words but does not give this time-weighted bound.

The old [primitive first-return localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) distinguishes named suffix cuts from trajectory size; [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) retain actual relayed start counts; and the [two-root marked resolvent](https://github.com/eliottcassidy2000/math/commit/360b7d3c080b10cc18e7c6e68918255e94cdde5b) gives a finite combinatorial contrast where the named carrier can be eliminated by an exact factorization. The theorem does not establish moment convergence unconditionally or ordinary Collatz.
