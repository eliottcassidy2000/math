# Repeated converse guards need only m-3 sites per block

Let delta be the ordinary tournament edit metric on isomorphism classes and delta_fold its converse quotient. Fix m>=3, q>=1, and arbitrary extra padding d>=0. Put r=m-3 and i=ceil(q/2). Define P(A) for any m-site tournament A by taking q consecutive ordinal copies of (A+T_r), except extending the guard after copy i to T_(r+d). Then for any A,B,

    delta_fold(P(A),P(B)) = q delta(A,B).

This puts the [higher contact K3,3 banks](https://github.com/eliottcassidy2000/each-problem/commit/778593044ba4ca73a05e5002f9aa68a8b127b5af) into the folded graph at every order N>=q(2m-3), at every threshold qk <= h < q(k+1) where (m,k) is a base bank. It improves the order floor 2qm from the [same-size guard construction](https://github.com/eliottcassidy2000/each-problem/commit/d7322987bf2788c54f5d5b4b86131657e6fd6961). Thus the (m,k)=(6,2) bank requires only 9q sites and the (7,3),(7,4) banks only 11q sites. No optimal-order claim for individual banks is made.

## Window placement

In the ordinary comparison the corresponding ordinal partitions coincide, so the distance is q delta(A,B) by the equal-block additivity of the unmerged metric. For the opposite comparison use only the inversion inequality behind that lemma: in an optimum, no two sites from different source blocks have images in two different target blocks in reversed order. Align source and target in a common positional order refining both partitions.

For d=0, divide positions into q intervals of length m+r. Each interval contains one A block starting at its left end, and one B^op block ending at its right end. Only they meet, and their overlap has size exactly m-r=3. In the source the extra padding is placed after A_i and before A_(i+1) (or at the end); in the reversed target it is placed before B^op_(q+1-i) in positional order. If q is even, q+1-i=i+1, so both insertions lengthen the same inter-window gap and preserve all overlaps. If q is odd, q+1-i=i, so one insertion is after the middle A and the other before the middle B^op. This reduces just that middle overlap from 3 to max(0,3-d). No other block overlaps change and no unmatched block intersection is created: the adjacent left and right window boundaries remain aligned. Consequently every source block meets at most its paired target block and on at most three sites.

## Price each overlap

Outside the overlaps, each arc can be internal to at most one nontransitive block. If it is internal to neither, it agrees in the common positional order. Otherwise any mismatch is exactly a backward arc of that one block. Thus total opposite cost is the sum of the local block-pair mismatch costs: for each pair count its overlap mismatches plus both backward-arc counts outside the overlap.

Each local cost is at least delta(A,B), by the [three-site overlap argument](https://github.com/eliottcassidy2000/math/commit/6c5c7baf6b61a44f886b5544660cc0c6026a2c0a). In detail, reverse the induced order on B^op to get B, so the overlap sits in a suffix in both layouts. Compare A and B in these layouts. Outside the suffix the sum of backward arcs bounds disagreement. Within it, the optimal mismatch is no greater than the original overlap cost because every tournament on at most three vertices is isomorphic to its converse. Relabeling inside that suffix does not change the outside bounds. This prices each of the q opposite comparisons by delta(A,B). Folding therefore cannot shorten the forward metric.
