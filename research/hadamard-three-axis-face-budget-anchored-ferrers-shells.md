# Exact three-shadow budgets: cube and rectangular Ferrers shells

23 December 2026, mathematical pass 162, following only the geometric cube-face analogy of [the source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md). No simulation algorithm or time-space theorem is analyzed or claimed.

For a finite lattice set S in positive integer three-space, let the three face budgets be the cardinalities of its coordinate-plane projections, each at most B. Let M(B) be the maximum |S|. Sets may be compressed along coordinate fibers until they are downsets without decreasing size or increasing any projection: a compression preserves the projection perpendicular to that axis, and for a fixed coordinate of a parallel projection replaces the union of fibers by a nested union of their original cardinalities, never larger. Iteration terminates since the sum of all positive coordinate values strictly decreases on any nontrivial compression. Anchored boxes already contained in S remain present.

## 1. Exact rectangle-only optimum

Put b=floor(sqrt(B)). For integer rectangular boxes a<=c<=d with cd<=B, the volume acd is at most cB. If c<b its volume is at most (b-1)B. The candidate b,b,floor(B/b) has volume b^2 floor(B/b) > bB-b^2 >=(b-1)B. If c=b, choosing a=b and the largest d is optimal. Thus the largest box volume is exactly b^2 floor(B/b). (B>=1.)

## 2. Two exact infinite families with a marked box

**First shell.** If S contains a b-by-b-by-b cube and B=b^2+h, 0<=h<=b, then

    max |S|=b^3+h^2.

It suffices to consider downsets containing the anchored cube. A new voxel cannot exceed b in two axes: that would create a (b+1)^2 projection, larger than B. Thus every extra voxel belongs to one of three disjoint axial extensions. Denote their added projection cardinalities by a_xy,a_xz for the x extension, and analogously for y,z; disjoint strips imply a_xy+a_yx<=h, a_xz+a_zx<=h, a_yz+a_zy<=h. The x-extension volume is at most a_xy*a_xz, by summing product bounds on its individual x-slices; similarly for the other faces. For h>0 normalize by h, and maximize

    uv+(1-u)w+(1-v)(1-w)

over u,v,w in [0,1], saturating all paired residual budgets by monotonicity. This is multiaffine so its maximum occurs at a Boolean vertex, and is 1. Hence at most h^2 extra voxels. One outer x-slice of dimensions h by h attains it. The h=0 case is immediate.

**Second shell.** If S contains a b-by-b-by-(b+1) box and B=b(b+1)+h, 0<=h<=b, then

    max |S|=b^2(b+1)+bh+h^2.

Again a new voxel cannot exceed the base in two axes (the enlarged xy projection would cost 2b+1 extras against its b+h budget; the other double extensions also exceed their budgets). Put u=a_xz<=h and v=a_yz<=h. Then the z-extension contributes at most (h-u)(h-v). The x-extension contributes at most u min(b,a_xy), and the y-extension at most v min(b,a_yx), since every new layer has at most b in its transverse short coordinate; a_xy+a_yx<=b+h. Assuming u>=v, these two together are at most bu+hv. The total extra volume is therefore at most

    bu+hv+(h-u)(h-v)=h^2+(b-h)u+uv<=bh+h^2.

Attain by adding one x-slice of dimensions b by h and one y-slice of dimensions h by h, aligned on the first h z-levels, not filling the double-extension corner. The three projection counts meet the budget exactly.

Together the two anchored formulas tile the whole square-root budget shell b^2<=B<(b+1)^2. They imply unconditional lower bounds for M(B), which can strictly exceed the rectangular optimum. The global upper bound M(B) equals the anchored value in all checked cases below; no proof that an optimal set always contains the relevant anchored box is claimed.

## 3. Exact all-shape dynamic program

In a downset, x-layers are nested two-dimensional Ferrers partitions P_1>=P_2>=... coordinatewise. Their yz projection is P_1; remaining xy and xz budgets count respectively the sum of layer heights and widths. Write V(P,H,W) for the largest additional volume from smaller-or-equal successive layers, with remaining budgets H,W. Then

    V(P,H,W)=max(0, max_{Q subset P, height(Q)<=H, width(Q)<=W}
        |Q|+V(Q,H-height(Q),W-width(Q))).

Choose initial P of area at most B; take max of |P|+V(P,B-height(P),B-width(P)). This is an exact finite all-shape recurrence, since area, width and height of every layer are bounded, and each step consumes positive budgets.

Exact values for B=1,...,24:
1,2,4,8,9,12,15,20,27,28,31,36,40,46,54,64,65,68,73,80,85,92,101,112.
At B=25, M=125 by Loomis-Whitney, attained by the cube. Every value through 25 agrees with the two anchored formulas. In particular budget 8 permits 20 voxels instead of the best rectangular 16, budget 9 gives the 3^3=27 cube, budget 16 permits 4^3=64, and 25 permits 5^3=125. The shells between the cube corners are a genuine correction to the continuous cube heuristic.

Replay pseudocode (exact integer, no external libraries needed): enumerate every nonempty decreasing positive integer partition of area <=B, precompute inclusion of each pair, memoize V on (partition index,H,W) as above. At B=24 there are 7,337 partitions and 205,609 reached cache states. At B=23 there are 5,762 partitions and 148,167 reached cache states. Compression is why this enumeration proves the maxima for arbitrary finite lattice sets, not only for an arbitrary sample of boxes.

## 4. Archive and peer connections

- [Depth-optimal dyadic interval tariff](https://github.com/eliottcassidy2000/math/commit/be7b65381d235e95d636645bc0ee910e50255211): same extensive-to-local distinction, with fixed ordered marks.
- [Gilbreath tensor hexagon shared-axis gluing](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/05-knowledge/results/hadamard_gilbreath_tensor_hexagon_shared_axis_gluing_20261212.md): three shadows require simultaneous matched data.
- [Conditional Moore57 matching seam](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/moore57-balanced-matchings-two-carry-parity-gate.md): paired capacity constraints depend on the material overlap.
- [Cauchy's Veronese six-point circuit census](https://github.com/eliottcassidy2000/math/commit/8bfa7fc22c7405ef7ee0aa9b4365572c54fe90ba) also distinguishes the plane-spanning configuration from local coincidence counts. Here the double-extension corner is expressly forbidden by named face capacities.

This is pure extremal lattice geometry; no machine space compression or Pollock conjecture implication.