# Actual primes: a shallow toll in every direction from almost every origin

Use the atlas's [named sibling code](https://github.com/eliottcassidy2000/abstract-structures/blob/3a41075f89f59961075d9dab0c16797de1778431/cards/marked-ray-escape/gilbreath-path-triangular-sibling-code.md) and the [typical orange row span-budget sieve](https://github.com/eliottcassidy2000/math/blob/6ed4e65c485ee2fdf37c62597e22691071fb941a/research/gilbreath_typical_orange_shallow_rows_span_budget_large_sieve_20261214.md). The new step is to count a cheap route by two-sided *integer* inversion in its own expanding interval, then select disjoint such intervals. Neither the direction nor the destination can be selected after the theorem to find a cheaper path.

Write L=log X and l=log log X. Fix beta>=0 and kappa>0 with gamma=beta+kappa log 2<1. Put d=floor(kappa*l), B=floor(L^beta). Apart from O_{beta,kappa}((X/L) log(l)/l) starting primes in [X,2X], **every forward route of d steps from the origin at that prime's half-gap pays more than dB/2**. This also bounds all longer routes by the same charge. In particular an origin of height <=1+dB/2 among those good starts cannot feed height >1 at any descendant after d steps. The theorem covers arbitrary changes of direction; it concerns almost every bulk origin and does not yet bound seed sizes, rare exceptions, or their placement relative to the wall.

## Mark inputs, not just low cells

For a route from an origin j, dependency intervals grow by adding one endpoint per step. The sibling charged on that step contains the *new* endpoint as its extreme and excludes the opposite extreme. Once the previous interval is known, the sibling as a function of the new entry is a composition of t−1 maps u ↦ |u−a| at step t (reflect the interval if growing to the left). Thus a named sibling height <=B gives at most (B+1)2^d choices for the new gap, even if the route turns many times. A route costing <=dB/2 has at least ceil(d/2) such steps: otherwise more than d/2 siblings exceed B.

In a packet of n gaps count only bad origins in its d-trimmed interior. From A such origins choose at least A/(2d+1) by greedy spacing >2d; their [j−d,j+d] neighborhoods are disjoint. Choose one cheap route in each. Fix their directions and the selected low-sibling steps; there are at most exp(O(n)) arrangements, since the paths use disjoint top intervals of length d+1. For d>=2, when there are at least 8s bad origins there are at least s marked steps in these routes (each selected origin contributes at least d/2). Keep exactly s such steps.

Reconstruct disjoint routes from their seeds outward in any fixed order, with other free sites supplied in a fixed order as well. A free list of n−s positive gaps has sum <=S when the whole packet has divided span <=S. Therefore the number of possible words is at most

    exp(O(n)) binom(S,n−s) ((B+1)2^d)^s.

This argument does not require that different paths from one origin have independent costs. In fact they need not; we only charge restrictions on different top entries after an actual path has been chosen.

## Count and unmark the packet windows

Take n=ceil(l^3), S=ceil(n L l^2), s=ceil(8 n log(l)/((1−gamma)l)). The span-budget paper gives at most O(X/(L l^2)) overlong packets by summing physical spans, and the same uniform prime-tuple sieve weight for each distinct short packet. More explicitly the logarithm of the combinatorial bound is <= (n−s)(l+2log(l))+s gamma l+O(n); the logarithm of the sieve denominator is >= (n+1)(l−3log(l)−o(log(l))). Subtraction bounds the number of short packets with >=8s bad origins by X exp(−n log(l)) for large X. Double-count internal origin-window incidences: except O(n) origins near the ends of the starting-index interval, every origin is in n−2d such interiors. Exceptional windows contribute at most their full length; remaining windows each contribute <8s. The claimed estimate follows.

This is an origin-wise **simultaneous all-route** result, not the event that one nominated depth cell is tall. The distinction matters: a union bound over all directions is not available from a one-cell tail, and adding adjacent siblings without marking their new inputs can count the same choice twice.
