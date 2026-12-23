# Weighted-incidence persistence proves the full root-amplitude Smith law

This is an independent proof of the same linear-time shell recovered in [the weighted laminar elimination](https://github.com/eliottcassidy2000/math/commit/2b763af2d1537a725c1279b5696af967ca0fc983). It extends beyond trees to arbitrary weighted incidence graphs and identifies the mechanism as an exact integral merge barcode.

## 1. General incidence theorem

Let G be a finite graph (multiple edges allowed) with optional grounded vertices, whose generators are set to zero. Assign integer vertex births b_v and integer edge thresholds t_e>=max(b_u,b_v) for the endpoints of e=uv. Fix any integer s>=2. The weighted boundary column is

    s^(t_e-b_v) v - s^(t_e-b_u) u,

with grounded terms omitted. The following algorithm gives ALL nonzero Smith factors over the integers, without prime factorization:

- Identify grounded vertices with a single ground component whose birth is -infinity. Every other vertex initially represents its own component with its birth.
- Process edges in nondecreasing threshold t_e, arbitrarily breaking ties.
- If edge endpoints are in distinct components, merge them; component with smaller representative birth survives, larger birth B dies. Emit s^(t_e-B).
- If endpoints are already in one component, emit no factor (that edge is a redundant column).
- At end, ungrounded surviving components give free generators. Sort emitted exponents, which is a divisibility chain.

Proof: induct using unimodular basis changes. If older representative u has birth <= younger v, replace generator v by v-s^(b_v-b_u)u (or v itself if u is ground). This is integral triangular and diagonalizes the joining column to s^(t_e-b_v) times that new generator. All later columns involving that generator have coefficient divisible by this pivot since their thresholds are >=t_e. Subtract integral column multiples of the pivot. Inductively every later column reduces to the same weighted endpoint-difference form on current representatives; if original endpoint a is represented by u then the coefficient after substitution has exponent t_e-b_u. If both endpoints now represent the same component it vanishes. This proves the integral diagonalization including cycles, signs and grounding. No approximation by a field rank is used.

## 2. Root-amplitude application

Let B be a splitter tree, m vertices, s=r-1, E(v) its eccentricity. The [root-amplitude matrix](https://github.com/eliottcassidy2000/math/commit/3f26ab131d729e4a0535f0df4dee4b344d2c5506) is A_vu=s^(E(u)-dist(u,v)). Write diameter D=2R or 2R+1. Root at the center (even D) or at both sides of the central edge (odd D), let d(u) be depth from that center. Let H(u) be the deepest absolute depth in the rooted branch at u.

Transposing A first, subtract each nonroot row's original parent row. For even diameter E(u)=R+d(u); the result is diag(s^alpha) Z diag(s^beta), up to a factor s^2-1 in each nonroot row. Here Z_uv=1[u ancestor of v], beta_v=R-d(v), alpha_root=0, alpha_u=2d(u)-2 otherwise. Indeed outside u's subtree the two original rows agree; inside their difference is (s^2-1)s^(R-d(v)+2d(u)-2). For odd diameter E(u)=R+1+d(u); the center rows have coefficients [[s,1],[1,s]] on the two halves after stripping beta_v=R-d(v). Their determinant s^2-1 is a unit at p|s, so normalize them to the two half indicators. The same parent subtraction inside each half gives alpha_root=0, alpha_u=2d(u)-1 for nonroot. Thus for every p|s we reduce over Z_p to one or two weighted zeta blocks M.

Use the inverse, not a minor search. Z^-1 is the rooted incidence matrix with column u equal to u-parent(u), the root column grounded. Hence s^L M^-1 is the weighted incidence theorem's matrix, with vertex births beta_v and edge thresholds L-alpha_u, taking L sufficiently large. At p|s its Smith exponents divided by v_p(s) are the merge deaths t_e-B. Those of M are their complements L-(t_e-B)=alpha_u+B, sorted (because a matrix and its scaled inverse have reversed complementary Smith exponents).

As alpha_u is increasing with depth, the incidence process joins deepest child branches first. At a parent v, all child edges have the same threshold. Process a child of largest H first. The parent initially has representative birth R-d(v), and that is killed, emitting the exponent alpha_child+R-d(v) of M. Every other child has representative birth R-H(child), which is killed by merging into the surviving deepest child; emit alpha_child+R-H(child). The final ground edge emits zero since some representative reaches depth R (in each half for odd D). Thus the entire exponent multiset is:

- one zero per center root;
- for each vertex v with children, one exponent R+d(v)+epsilon, where epsilon=0 for even D and 1 for odd D;
- for every child other than one deepest child, exponent R+2d(v)+epsilon-H(child).

One postorder depth-max computation gives these in linear time. The largest exponent is D-1 for m>=2, and zero occurs twice in odd diameter or as many times as there are deepest center branches in even positive diameter (the singleton is just exponent zero). This is the exact prime-power shell, at every prime p|s simultaneously.

For p not dividing s, the previous tree-distance kernel elimination gives one unit followed by m-1 factors with valuations v_p(s^2-1). Hence for sorted shell exponents e_1=0<=...<=e_m the full **integer** Smith list is

    1, (s^2-1)s^e_2, ..., (s^2-1)s^e_m.

It agrees with the determinant and includes any s>=2, even composite. The theorem is about the amplitude matrix, not extra private-leaf or splitter-degree rescalings.

## 3. Exact replay

For 175 seeded random trees through seven vertices, four (s,p) pairs (2,2),(3,3),(4,2),(6,3), enumerate every square row/column minor by Bareiss determinant and compare the minimum p-adic valuation for every size to the sum of the first k predicted shell exponents times v_p(s). 469900 minors, 2800 determinantal divisor comparisons, zero disagreements. In particular this includes nonprime s (the valuation scale can be >1), repeated deepest branches, and single/double centers.

## Three archive translations

- [AS-C03 switching holonomy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/switching-holonomy/archive-notes.md): actual weighted endpoint relations become trivial on redundant cycles after compatible named gauge changes, while torsion remains on merges. This is a precise incidence model, not a general holonomy claim.
- [AS-C05 signed Frobenius edge orbit defect](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/signed-edge-orbit-defect/archive-notes.md): an integral pivot death is distinct from its reduced field rank. Here all local factors follow from the marked merge timeline, not the quotient orbit count.
- [Repunit finite prime-column rail, 27/41/1009](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md): p|s and p|s^2-1 are disjoint local arithmetic channels; the exact global Smith chain recombines them. The actual matrix and integer operations, rather than modular numerical echoes, supply the gluing.

This completes the finite local matrix mechanism and extends it to weighted graphs; the missing arithmetic-geometric representation in absolute shtuka and open prime conjectures is not implied.