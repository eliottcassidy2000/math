# Disjoint low-toll Gilbreath cones at nearby primes: a joint short-window bound

This extends [Kaczynski's one-packet upper bound](https://github.com/eliottcassidy2000/math/blob/1aa1cf3baa0f7b34641500104d3e4b48deb97f5b/research/gilbreath_rare_affordable_origin_quadratic_loglog_20261214.md). For several candidate origins, the independence assumption is unnecessary, provided the complete prime packets have disjoint vertices. Overlapping cones are *not* charged repeatedly.

Let L=log X and ell=log L. Fix a starting half-gap height G≥3, a bill bound T=G−2, and m≥1. Put d=floor(ell/log 2). A marked candidate consists of a raw gap G, a choice of d forward steps and the resulting block of d+2 consecutive primes; the sibling toll over the route is at most T. Let W=exp(γ ell²) for a fixed γ>0. Count ordered m-tuples of these marked packets whose origin primes lie in [X,2X], within physical diameter W, and whose prime supports are pairwise disjoint. Then the count is at most

`(X/L) exp( −[m/(2 log 2)−(m−1)γ] ell² + O_(G,m,γ)(ell log ell) ).`

In particular for γ<1/(2 log 2), the number of origins in an m-fold disjoint cluster satisfies a strictly stronger square-log-log saving than the single-packet bound. The statement also bounds unmarked sets of distinct origins if each has at least one choice of disjoint witness packets. It is a simultaneous *upper bound*, not an independence law or a control of which exceptional origin feeds the wall.

## Count the windows before calling the sieve

The one-packet theorem gives the finite inverse scheme. A step exposes exactly one new extreme top gap. Its skipped sibling is an iterated absolute difference in that new value with all other drivers fixed. At step t each given toll permits at most 2^(t−1) preimages. There are 2^d direction words and binom(T+d,d) toll compositions. Thus the total number of one-packet templates is at most
`2^d binom(T+d,d) 2^(d(d−1)/2)`.
Their physical spans are bounded by 2(d+1)max(G,T)d!, since one inverse stage increases the preceding maximum by at most a factor t. In particular log(span)=O_G(ell log ell).

Once m templates are named, fix the smallest packet start as the translation variable. The remaining m−1 offsets of packet starts have absolute size at most W+2·span, which is W(1+o(1)). Which packet is first costs at most m, absorbed into the error. Keep only placements with genuinely disjoint vertices. At that point there are u=m(d+2) *distinct* prime positions in a single tuple, with all offset differences at most W+4·span.

Now apply the single-template uniform sieve lemma from the linked one-packet proof to this entire combined tuple. Its proof uses only u=O_m(ell) and log(span)=O_(m,G,γ)(ell²); the packed versus contiguous distinction is immaterial at this stage. For clarity the large-prime collision penalty is still o(1): for r>ell^6 each colliding pair contributes a product of distinct prime divisors of an offset difference, so the sum of divisibility weights is O(u² log(W+4·span)/(ell^6 log ell)). The same cutoff and Mertens estimates yield at most X exp(−u ell+O_m(ell log ell)) translations. We allowed nonconsecutive primes only **after** selecting complete disjoint packets, not after forgetting a subset of their constraints.

Finally, log of the template count for m packets is (m log 2)d²/2+O_(m,G)(ell+log ell); relative positioning costs (m−1)γ ell²+O_m(1). Subtracting u ell and normalizing by X/L gives the claimed bound with d=floor(ell/log 2). If supports overlap, the u-term is wrong and this proof no longer gives the same exponent. The missing bridge is therefore a way to turn the unique wall candidate into enough disjoint witness material, or to replace disjointness by a count of genuinely new constrained primes.

Archive routes: [orange-forest toll accounting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-orange-forest-exact-height-toll-identity.md) cautions against charging a shared witness twice; [termwise CRT before forming the lcm](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos242-termwise-crt-wide-window-sieve.md) suggests retaining exactly the constraints in the combined packet; [borrowed half-spokes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/borrowed-witness-half-spokes-and-cut-conflict-cycles.md) motivates separating disjoint and shared-resource contributions.

## Shared endpoints buy position but consume sieve weight

For the same ordered m-packet problem, suppose the overlap graph (an edge means a shared prime) has c connected components, and there are J identifications, counted as m(d+2) minus the number of distinct primes in the union. Then the more precise bound is

`(X/L) exp(−m ell²/(2 log 2)+(c−1)log W+J ell+O_(G,m,γ)(ell log ell)).`

For each component select a spanning tree of its overlap graph and specify one shared prime at each tree edge. In the two packet templates at each edge there are at most (d+2)² choices of those slots. The equality then fixes the relative displacement of the two starts. Hence only c−1 displacements between components cost W; selecting the labeled forest and its index pairs costs only O_m(log d) in the exponent. Sieve over the distinct union, not over repeated labels: its u drops by J, which increases the upper bound by exp(J ell) at leading order. Since u≤m(d+2) and the same span bound holds, the earlier sieve error stays uniform. A packet cluster meeting only at shared endpoints therefore keeps the leading m-fold sieve gain and, when connected, no longer pays a W-factor at all. A cluster sharing a positive fraction of its steps can lose that gain; the displayed J-term quantifies exactly what this method loses without imposing independence.

In particular the endpoint overlaps in [Gauss's anchored signature transfer](https://github.com/eliottcassidy2000/math/blob/d7d9985dc47be4cce281cf94b7c33840e6ecdc14/research/gilbreath_height_five_anchored_signature_sieve_transfer_20261214.md) need not be interpreted as fresh prime conditions. The formula concerns physical diameter of the witness origins, not distance between wall-depth indices; that latter-to-former conversion would need a separate theorem.
