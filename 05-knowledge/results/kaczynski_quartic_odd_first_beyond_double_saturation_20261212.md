# One edit beyond double saturation in odd order

This completes the odd counterpart to [the even calculation](./kaczynski_quartic_even_first_beyond_double_saturation_20261212.md) at s=2h+1, building on [the parity split at s=2h](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7). Let n=2h+1 with h≥400 and consider comparison classes of minimum edit size s=2h+1 modulo switching and reversal. Set B=s(n−3)(n−s−1)=−(2h+1)(2h−2). The exact minimum quartic sign distance is

    B + 4h (h²+h−8).

The extremizers have a saturated h-edge star and a residual (h−1)-edge star with **two adjacent extra edges among the residual star's leaves**. The entire residual lies either within the first star's h leaves, or wholly outside them and off the first hub. In the inside case the two original hubs are adjacent and share all h−1 other leaves. In the outside case the hubs are nonadjacent and have different degrees. Both placements attain the same distance.

## Gauge and forced degrees

A graph with s edges is minimum if and only if Δ≤h and there are no two nonadjacent degree-h vertices. A singleton cut gives the first condition. For a pair u,v the cut has size 4h−2 and its support count is d_u+d_v−2 1_(uv∈E), which violates minimality exactly for a nonadjacent saturated pair. Larger cuts have size at least 3(n−3)≥2s and complemented cuts have even more. This uses the same marked-cut logic as [Euler's next-threshold certificate](https://github.com/eliottcassidy2000/abstract-structures/commit/1bc5491434e0dde122824a9f7e8d7f00d8683134), but the distance minimization is separate.

Normalize distance beyond B by 2(n−1)=4h. The proposed target is (h+1)(h−2)+2(h−3)=h²+h−8. Let D be the maximum degree. For D≤2h/3 the identical fractional lower estimate in the even proof gives U>h²+3h. The normalized contribution (1−2/h)U is then above h²+h−6, sufficient. For 2h/3<D<h put x=h−D and r=h+1+x. The first-hub deficit is x(x+3), as in the even proof. The estimates for E≤h/2 and at the residual concave endpoint E=h/2 give, after the multiplier 1−2/h, more than x(x+3)+2h for all h≥400: use x<h/3, the bounds h²/5 and h²/4−h, and x(x+3)+2h<h²/9+3h. At the other endpoint E=D the net cost for x≥2 is at least the even-proof estimate (h−11)x+2h/3−4>2h. For x=1 use the exact endpoint: (1−2/h)·3(h−3)−4>2h−6. Concavity excludes every unsaturated first hub.

Now D=h and H has h+1 edges. If E≤h/2 the fractional estimate gives U_H≥h²/5. If h/2≤E≤h−2 the same residual concavity gives endpoint lower bounds h²/4−h and 3(h−4). After the multiplier these exceed 2(h−3). Finally E=h would give a second original degree-h vertex not adjacent to the first (adjacency would make its degree h+1), which fails the two-vertex gauge. Thus E=h−1 is forced.

## The two-edge cap and its placement

The [hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f) applied inside H now leaves exactly two edges after the residual star. The internal base term for those is 2(h−3) in normalized units because the residual degree is h−1. All extra terms are nonnegative. Both crossing and exterior edge penalties relative to its leaf set are strictly positive because h−1<h, while a disjoint pair incurs its own positive disjoint-pair penalty. So equality holds internally exactly when the two cap edges meet and both lie in its leaf set. Such a cap has no three-edge path or four-cycle of its own, leaving no other internal term.

At the outer hub the crossing penalty remains strictly positive, the exterior edge penalty is zero in odd order, and precisely those two marked placements give zero mixed path term. More explicitly, the capped residual is connected, so vanishing crossing term forces it wholly inside or wholly outside. Each side has exactly h vertices and the residual star uses exactly h, making both placements feasible. The inside placement has adjacent saturated hubs; the outside one has degrees h and h−1 at its hubs, with all other degrees at most three within their own star and at most four overall. Both satisfy the exact minimum-representative certificate.

The gluing lesson is now visible at the first two saturated radii: in the odd branch one cannot just reuse the even support and change the placement penalty. The two-vertex cut actually removes an apparent degree pattern from the feasible set, and the smallest legal correction changes the residual edge count and its optimum cap.
