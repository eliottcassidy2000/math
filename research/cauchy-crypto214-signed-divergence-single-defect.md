# Two-list signed divergence separation and the single-defect tournament landscape

Ordered cycle 32/223, source 000214 README at a9d52cd52f439085d5bcb306a8c318cd258878e9. Inspired by the List 1-2-3 adjacent-sum problem, but the signed divergence model is genuinely different.

Fix arbitrary reference orientations of a finite simple graph. For each edge e choose a real weight x_e from its own finite list of at least two distinct numbers. Let s=B x be the signed vertex divergence (B has +1 at the tail and −1 at the head). Write b for the divergence of the vector of list midpoints, and w_e=(max list−min list)/2>0.

**Signed two-list theorem.** There is a choice with |s_u−s_v|>=2w_e for every edge e=uv, using only list endpoints. In fact EVERY single-edge local maximum of E=||s||² on the endpoint cube has this property. If e currently contributes +w_e at u and −w_e at v on top of b, reversing this choice changes E by −4 w_e(s_u−s_v)+8 w_e². At a local maximum this is <=0, hence s_u−s_v>=2w_e. A finite cube has a global maximum, proving existence. This also shows that effective endpoint orientations at every local maximum are acyclic, even on an incomplete graph. The usual UNSIGNED 1-2-3 sum changes both endpoint scores in the same direction, so this proof does not apply to it.

## Complete graph exact rigidity

For K_n every single-edge local maximum determines one strict total order by decreasing s. Every effective edge must point down that order, so there are at most n! local maxima. All n! occur iff all widths w_e are equal and b is identically zero. For adjacent u,v in an order, subtract the direct contribution 2w_uv from s_u−s_v. The remainder C is b_u−b_v plus the signed sum over third vertices of w_ux−w_vx, with sign fixed by whether x follows or precedes the pair. If both orders with u,v exchanged are stable, the respective remainders C and −C must be nonnegative, so C=0. If every order is stable, independently placing each third vertex before or after forces w_ux=w_vx for all distinct triples and b_u=b_v. Symmetry then gives all widths equal; sum b=0 gives b=0. Conversely constant width and zero baseline give arithmetic-progression scores along every total order with adjacent gap 2w. This includes n=2.

## One anomalous edge (zero baseline)

Take w_e=1 except w_ab=t>0. At t=1 all n! orders are stable. At t<1 exactly the orders with a,b consecutive are stable, hence 2(n−1)!. At t>1 exactly those with a,b at opposite extremes are stable, hence 2(n−2)!.

Proof: let a precede b, without loss. Starting from the equal-width arithmetic scores, s_a is shifted by t−1, s_b by −(t−1). If t>1 and there is any ordinary vertex preceding a, the consecutive pair ending at a has gap 2−(t−1)<2, impossible. Likewise any ordinary vertex following b is impossible. If a,b are extremes, all ordinary-edge gaps are >=2 and the defective gap is 2(n−2)+2t>=2t. If t<1 and there is an ordinary vertex between a,b, the pair beginning at a has gap 2+(t−1)<2. If they are adjacent, their special gap is 2t, all other gaps for ordinary edges remain >=2 (ordinary nonadjacent partners crossing just one of the special vertices differ by at least 4−(1−t)>2; those outside retain original gaps). The n=2 case is immediate.

All these local maxima are global. For an order with a preceding b at distance d>=1, the energy is

E = n(n²−1)/3 + 4(t−1)d + 2(t−1)².

Among the total orders it is maximized precisely by maximizing d when t>1 and minimizing d when t<1. Since every global maximum is one of the stable orders, the listed maxima are all global. Thus arbitrarily small width perturbations split the previously full n! family discontinuously, with exact left/right cardinalities. For n=5 the counts are 48 on the light side, 120 at equality, 12 on the heavy side. For n=6 they are 240,720,48.

Exact finite replay: 169,330 endpoint assignments for n=2..6 with all ordinary widths 2 and exceptional width 1,2,3,4,7 (integer-scaled equivalent). Stable counts match all 25 cases. The proof covers every real positive width.

## Three historical roots and a peer crosswalk
- March [permutohedron as the tournament score zonotope](https://github.com/eliottcassidy2000/math/commit/72d1d8dd7075da097c53ddac812f1ed423956242): our signed edge bank is exactly a translated weighted graphical zonotope; the local gap constraint is stronger than merely being a zonotope vertex.
- March [H=37 local maxima at n=6](https://github.com/eliottcassidy2000/math/commit/c9c0c07eb5f4818aac4f9f2790094cb10af9d1d7): Hamilton-path landscape has false peaks while the one-defect divergence-energy landscape provably does not. Do not conflate the objectives.
- March [binary coefficient sign rule and score strata](https://github.com/eliottcassidy2000/math/commit/a9fb7cd1fc67b079c7816b3848fd126ed5d6eacb): the six-vertex score strata already conceal path-count differences; our weighted score energy resolves an independent signed adjacency constraint.
- Peer [marked skew tournament port gluing](https://github.com/eliottcassidy2000/math/commit/947930db77aadb8035c8ad925eabdd829c880526): named arc directions matter for physical reversals, as our one-defect perturbation shows even at arbitrarily small widths. Not a transfer of its rank formula.

This solves the signed two-list analogue and a one-edge-width perturbation landscape, not the unsigned List 1-2-3 theorem, arbitrary weighted landscape, Chan–Pak inequality or A000568 enumeration.
