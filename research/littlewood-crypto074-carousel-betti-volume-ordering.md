# 074: Exact Betti-volume ordering of recursive odd-carousel tournament towers

Scope: [000074-pke-from-3sat-refutation](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000074-pke-from-3sat-refutation) is cryptographic; manifest only inspected. Independent topology extending the recent peer's [odd-carousel all-inflation Betti law](https://github.com/eliottcassidy2000/abstract-structures/blob/21a8e2759d57f4682cea7bc46fe651afce3fde5a/frontier/tournament-odd-carousel-all-inflation-betti-law.md).

For a homogeneous odd-carousel inflation with outer size 2a+1 and identical noncontractible child complexes, their reduced Betti polynomial transforms by
f_a(x)=t+(2a+1)t^a x^a(1+x).
Fix a multiset of odd carousel sizes, and a terminal complex whose evaluated Betti polynomial x=B(t) satisfies x≥1. Then for every t≥1 the tower with carousel sizes in DESCENDING order from outermost to innermost uniquely maximizes B(t) (up to equal sizes), and ASCENDING order minimizes it. In particular at t=1 these arrangements maximize/minimize total Betti number, despite equal total number of tournament vertices. This is independent of the peer's existing decoder which distinguishes different tower words; it orders their topology by a sharp volume comparison.

## Adjacent-swap proof
Let a<b, A=2a+1, B=2b+1, u_a=A t^a x^a(1+x), u_b=B t^b x^b(1+x). For t,x≥1, u_b>u_a>0. Compare the nonconstant parts of f_b(f_a(x)) and f_a(f_b(x)) after subtracting the common t. Their ratio is
(B/A)t^(b−a) (t+u_a)^b(1+t+u_a)/[(t+u_b)^a(1+t+u_b)].
Extract u_a,u_b powers, yielding
(A^b/B^a)(1+1/x)^(b−a)
times
[(1+t/u_a)^b(1+(t+1)/u_a)] /
[(1+t/u_b)^a(1+(t+1)/u_b)].
The last fraction is >1 since b>a and u_a<u_b. Also A^b>B^a because log(2z+1)/z is strictly decreasing for z>0 (differentiate, or use log(1+u)>u/(1+u)). Therefore f_b∘f_a(x)>f_a∘f_b(x) at every specified t,x. All f_a are increasing on positive x, and preserve x≥1 for t≥1. Repeated adjacent swaps give the exact global optimum and strictness.

For instance outer5 of inner3 has larger Betti-volume than outer3 of inner5 at fixed 15 vertices: the known polynomials t+5t⁴+5t⁵ and t+3t²+3t³ give totals11 vs7. With a noncontractible terminal child, every fixed multiset is ordered by layer placement; a point terminal (B=0) needs separate treatment because the innermost layer outputs just t independent of its size. When the point is followed by at least one outer layer, the volume comparison applies to subsequent swaps; swapping the innermost size against its neighbor separately gives f_b(t)>f_a(t) for t≥1, so descending still gives the global maximum for t>1 or t=1. (At a single layer all sizes fixed anyway.)

The comparison is pointwise for t≥1, not asserted coefficientwise, and does not order roots/zero locations at t<1. It separates topology from the scalar vertex count and from a single leading degree.

## Dictionary
This is a literal 3→5 hierarchy order preference in the transitive subtournament complex. Three roots: the old odd-carousel module prime witness trees, reflected simplex topology, and Ferrers block-order entropy. The peer's recent all-layer Betti decoder provides the transformation; this new adjacent-swap argument gives an extremization principle with no brute enumeration of tower words. It does not imply an unrestricted maximum over all tournaments of a given order, Chan–Pak, or a cryptographic result.
