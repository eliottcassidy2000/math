# Many close signed shifts are exactly a shorter core's stabilizer

2026-12-12. A deterministic strengthening of the [one-flip core lemma](https://github.com/eliottcassidy2000/math/commit/fa6776d0caaddf15c179bcea62530e8ba431c91c). It complements [Euler's probabilistic ancestor repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797058425360409) and [Euclid's collective shell](https://github.com/eliottcassidy2000/math/commit/20139c1bf64cd5b4cd819b7e45f3a17f7b724585) by identifying *every* close shift, in every distance band.

Let S be the signed shift on a d-bit word w, wrapping with complementation. For integer u>=1 let B={s mod 2d : dist(w,S^s w)<=u}. If |B|>1000(u+1)^4, there is a unique word z at distance <=floor(u/2) from w having stabilizer larger than 1000(u+1)^4, and B=Stab(z). In particular B is a subgroup (and its order is odd and divides d). If w is primitive and |B| is large, z has strictly shorter signed period. No statistical assumptions and no large-d limit are needed here.

## Defect integration on cycles

Write P_s for the unsigned rotation underlying S^s, and D_s=w+S^s w as a binary mismatch vector. The signed shifts commute; their linear parts commute; additions here are in characteristic two. Thus

    (I+P_s) D_t = (I+P_t) D_s.

Choose s in B whose P_s cycles have length L>10(u+1)^2. Such s exists: there are at most two choices per ordinary residue and at most sum_(l<=10(u+1)^2) phi(l) residues of those orders, for a total less than 1000(u+1)^4.

Within each P_s-cycle, connect two points of supp(D_s) when their cyclic separation is <=u. If any component has odd size, then for each t in B some translate by P_t of a defect point must be within cyclic P_s-distance u of a defect point. Otherwise the chosen odd component survives as a component of supp((I+P_t)D_s). But every component of supp((I+P_s)D_t) has even size: run endpoints pair along the run, whose length is <=|D_t|<=u. This is a contradiction. The alignment condition can hold for at most 2u^2(2u+1) values of t: choose the two defect points, a shift along the P_s-cycle of magnitude <=u, and the one of two signed lifts. The hypothesis excludes this case.

Hence all the components are even. Each can be laid in cyclic order with consecutive gaps <=u (the length bound precludes a dense component wrapping all the way around with no gap). Pair adjacent endpoints and flip each connecting interval. The resulting mask e has |e|<=u^2/2 and (I+P_s)e=D_s. Thus z=w+e is fixed by S^s. For every t in B, z and S^t z are both S^s-fixed; their mismatch support is a union of whole P_s-cycles. Their distance is at most 2|e|+u<L, so it is zero. Therefore B is contained in Stab(z).

If |e|>floor(u/2), each t in B must move supp(e) to overlap itself, since z is fixed. At most 2|e|^2 such t exist by matching one point of the original support to one of the translated support, with two signed lifts. This contradicts the stated lower bound on |B|. Thus |e|<=floor(u/2), and conversely every shift fixing z is in B. For any other z' within that distance and with a stabilizer exceeding the threshold, its shifts lie in B as well. Any two words fixed by Stab(z') differ on full coordinate orbits of size |Stab(z')|, since complement is not in a stabilizer. The two candidate cores are both fixed there, because Stab(z') is contained in B, and their distance is at most u. Consequently z=z'.

## Simultaneous coupon repair: one bound for all patterns over the core

Let z have stabilizer of size K, and consider every possible defect support of size h<=u/2. Each has at least K/h^2 disjoint translates under the stabilizer, by greedy packing (a given translate meets at most h^2 shifted supports including itself, counting shift indices). For uniform weight v flip masks, couple from below with independent Bernoulli p=v/(2d) flips. For every h, the probability that some support of size h has no translate contained in the flip mask is bounded by

    exp(-c v) + binom(d,h) exp(-K p^h/h^2).

Indeed the independent mask exceeds v with probability exp(-c v); otherwise extend it uniformly to size v, a coupling shared by all patterns. The disjoint translates are independent tests before extension, and only the support family is union-bounded. Conditional on a radius-r hit on z, whenever its weight-v mismatch mask contains a translate of the defect support, the same physical sample hits that descendant in radius r (it pays v-h). For a physical word periodically lifting the primitive block, use the actual repeated support size in p^h and the number of distinct primitive rotations in the packing; the same proof applies.

Thus the repair size is at most half the observed close-shift radius, with no loss from a Cayley graph diameter or average displacement. It also gives a deterministic dichotomy: either there are polynomially many close shifts in the cutoff, or they form the entire stabilizer of one explicit core. This can replace the ancestor-identification step of the universal small-linear-radius argument and narrows which core families must be tested at larger fractions. It does not by itself give a sharp linear tolerance constant.

Three archive sparks: [Golomb–Rice context adaptation](https://github.com/eliottcassidy2000/math/commit/ca2504b29812f3d8f001503dbd8c0c2c6211eee4) suggested encoding defects before assigning global bounds; [pseudoforest holonomy certificates](https://github.com/eliottcassidy2000/math/commit/5ddc9cd86da8a5234451b57bc3f0a590fecf72e4) suggested treating a cycle as a boundary-integrability problem; [Davenport–Erdos / Skolem–Mahler–Lech archive](https://github.com/eliottcassidy2000/math/commit/11eca93ecafab68ecc97f970ecd0472d117be8ec) suggested separating exact periodic carriers from thin exceptions. These are heuristics for the search, not imported assertions.
