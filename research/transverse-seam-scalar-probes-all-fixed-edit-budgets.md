# Sharp scalar probe rate for every fixed transverse edit budget

Extend the [seven-edit rate](https://github.com/eliottcassidy2000/math/blob/2d1279ce8d70a5e9b443794cac149d342ab6a555/research/seven_edit_scalar_probe_rate_residue_rings_20261213.md) to all fixed budgets t>=5. For quotient dimension d>=2 over any residue ring Z/mZ, assume the balanced baseline is known and probes return named scalar edge differences. With q rows the sharp leading fixed probe count to detect every nonempty set of at most t edits is
```
             q [(d+1)/2 − 1/(2T)] + O(1).
```
For T_j=1+d+...+d^j, put
```
             T = T_h                         if t=2h+1,
             T = T_h + d^(h+1)/(d+1)          if t=2h+2.
```
The even case has one shared layer beyond the disjoint root trees. The constant in O(1) can depend on d,m,t. The unchanged transcript means deterministic adaptivity cannot reduce the worst-case detection leading coefficient. This does not concern recovery or zero/nonzero flags.

## Lower bound: grow the balls in the graph of low and circuit stars

Reduce mod a prime dividing m; an invisible assignment over that field lifts into the ring by multiplication by m/p. At each queried star its incident direction vectors must span all d dimensions, or a singleton edit is invisible. Call degree-d stars roots, degree-(d+1) stars circuit stars (their local response space has one relation, not assumed full-support), and the rest high stars. At a high star of degree D=d+1+e the response space has codimension e+1. A subgraph with more edges than the sum of its local codimensions gives an invisible edit: assign one response variable to each edge, put opposite endpoint contributions there and zero outside, and solve the homogeneous local equations. A nonzero response gives nonzero edits.

Delete the high stars. Breadth-first balls of radius h about different roots are disjoint and within each ball the breadth-first paths do not repeat a site. Otherwise a short path between two roots, or a union of two short root paths closing a cycle, has more edges than constraints on at most t sites. In the even case t=2h+2, no edge joins two depth-h vertices, even within one ball, by the same argument. Also an outside circuit star cannot touch two depth-h vertices of the same ball: the two paths extended to that star give a cycle on at most 2h+2 sites reachable from the root, with fewer constraints than edges.

Let l count roots. Grow d children per root and d forward children per circuit star, subtracting incidences lost to high stars. In the odd case count the balls through depth h; a lost branch at distance j from its root would have supplied T_(h−j) sites. In the even case count those balls and then divide the number of their depth-h exit edges by d+1 (the maximum number feeding any additional circuit star). In either case this gives
```
 q >= T·l + (# high stars) − sum_(high contacts at distance j) A_j,

 odd:  A_j=T_(h−j),                          j=1,...,h;
 even: A_j=T_(h−j)+d^(h+1−j)/(d+1),           j=1,...,h+1,
```
where T_(-1)=0. High contacts at distance j are edges from a depth-(j−1) site of one of the counted root balls. Put A=A_1, B=A_2. In both cases T=1+dA, A=1+dB, and the maximum weight of later contacts is at most (B−1)/d (taken as zero after the last layer).

## Charge each high star to its excess degree

We show that the sum of contact weights at a high star, minus one, is at most T e. For routing, the coefficient on a circuit star's edge toward its root must be nonzero: otherwise that edge alone could carry a response from the star, continued toward the root, yielding an invisible path on at most h+1 sites. Prove this from the root outward and use it to route any incoming response toward the root (the residual response is determined by the single relation). Paths can be superposed even if they share a root. Consequently any e+2 chosen arms at a high star give a forbidden pattern if the sum of their lengths from that star to their roots is at most t−1: a nonzero supported high-star response exists by codimension e+1, and routing yields an invisible pattern on at most one plus the sum of the lengths. A nonzero response at the high star survives this superposition.

- If d>=3,e>=2, or d=2,e>=3, even charging all D contacts the maximum A works, since D<=de.
- For e=1, at most two arms have length one. If there are two, no other counted arm is allowed: its length is at most h in the odd case or h+1 in the even case, and the combined three lengths are at most t−1. The charge is then at most 2A−1<=T. If there are none, the charge is at most (d+2)B−1<=T. If there is one and d>=3, the charge is at most A+(d+1)B−1<=T because B=(A−1)/d. If d=2 and there is one, handle t=5 directly with A=3, B=1 and charge at most A+3B−1=5<T=7. For t>=6 at most one other arm has length two (1+2+2<=t−1); the charge is then bounded by A+B+2(B−1)/2−1<=T.
- For d=2,e=2, at most three arms have length one, as four would already cancel. With D=5 the charge is at most 3A+2B−1<=2T.

Thus q>=T(l−sum e), and total degree is (d+1)q−l+sum e. Dividing by two proves the lower bound.

## Construction

Use d coordinate directions and their sum as circuit labels; their relation has unit coefficients over the ring. Begin with one root type for each omitted label. Grow d-ary trees through depth h, filling every outgoing port except the edge toward the root with the corresponding remaining circuit labels.

- Odd t: double the forest and pair vacant leaf ports to their counterparts on the other copy, matching labels. This adds no sites beyond T_h per root.
- Even t: by permutation symmetry of all labels, the numbers of vacant leaf ports of every label are equal. Group one vacant port of each label into each new middle star. This adds d^(h+1)/(d+1) middle sites per root.

Independently lift the colors by translation along each oriented label and use a finite [high-girth voltage lift](https://github.com/eliottcassidy2000/math/blob/e068f4a769bd6c2c9a7c7c6549bd02c6b7e12c0/research/additive-seam-high-girth-sparse-edit-probe-banks.md) avoiding cycles of length at most t. It leaves the root fraction exactly 1/T. A simple path between two roots must go to a leaf and back through the appropriate connections, so its length is at least 2h+1 or 2h+2, respectively (returning along the same lifted edge would backtrack). Any active response on at most t edited rows would be a nonempty forest. Because a circuit relation has unit coefficients, an active circuit star cannot be a leaf. Therefore that forest would need a path between distinct roots of length at most t−1, impossible. Equal color multiplicities allow tiling by fixed packets; a bounded balanced remainder is handled by a complete cross-color query bank.

For d=3, h=3, the eighth-edit rate is 2−1/[(2)(40+81/4)] = 480/241.
