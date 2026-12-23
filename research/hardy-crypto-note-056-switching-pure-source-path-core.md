# 000056 — Round characterization by minimum Nash-switch length and exact switching-path core census

Source encounter: [pinned 000056](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000056-decoding-to-lwe), opening scope only. Independent switching-class game geometry and enumeration, no cryptographic decoding analysis.

For a named switching class [T] on n>=3, let T_v be its unique representative with v universal source (equilibrium {v}). Define a partial successor f(v) if switching v in T_v gives another pure-source representative; set f(v)=w in that case. Equivalently, for any skew sign matrix A in the class,
f(v)=w iff A_vw A_wu A_uv=−1 for every u distinct from v,w.
(The triple product is unchanged by switching.) This is the criterion that w beats every remaining vertex in T_v−v.

**Theorem.** A switching class has every one-vertex switch moving its Nash support by Hamming distance exactly two if and only if it is the transitive/round switching class. For a nonround class, the pure-source f-graph consists of disjoint directed paths; at least four paths survive, and collapsing these paths yields a unique irreducible switching-class kernel with no f-edges. Conversely every such kernel inflated by nonempty transitive paths gives precisely that decomposition.

Proof: f is a partial function, and injective where defined: if two different v,u led to w, T_w would have both v and u universal sinks, impossible. If f has a cycle of distinct vertices, composing the corresponding singleton switches returns the original labeled tournament, so exactly all n vertices must have been switched; a nonempty proper cut cannot fix a tournament. That cycle therefore visits all vertices. In its order v_1,...,v_n, the original T_(v_1) has all edges forward, since at step i only previous vertices were switched and v_i is source before any later vertex changes. Conversely in a transitive reference the pure-source clock is the cyclic successor. The antiperiodic derivative law of [000055](https://github.com/eliottcassidy2000/math/commit/8c1cd02b1d5828749074e8cebfc16bad396b433b) shows every single switch moves support by exactly2. If the class is nonround, f has an undefined vertex v. Switching it in T_v makes it sink and leaves a game on n−1 vertices with no source; its unique support has odd size at least3, disjoint from v, so the Hamming jump is at least4. This proves the characterization, including the pure-source sufficient test.

## The path kernel
For consecutive vertices v,w on an f-path the triple condition implies A_vu=A_vw A_wu on every other u. Choose signs recursively along each path so each consecutive arc points forward and all path vertices have the same adjacency to every outside vertex. This is one simultaneous switch, since paths are disjoint and the sign equations along each are independent. Within each path the same consecutive condition forces every arc forward by induction, hence paths are transitive tournament modules in that representative.

Contract them to vertices. Residual switching class is independent of the free common sign chosen per path. If contracted path a were successor to b, then in the original the tail vertex of a and head vertex of b satisfy the original signed triple condition: for outside paths this is the quotient condition, and for any earlier vertex of a or later vertex of b transitive internal order and uniform cross adjacency give product −1. They would be consecutive in f, a contradiction. Thus no residual f-edges. A residual class of size 2 or3 always has a cyclic successor (2 vertices vacuously; every three-vertex class is a switch of transitive order), and a single path containing all vertices would make the original round. Hence residual size >=4. Conversely inflate a no-edge kernel by ordered transitive paths: inside each path the consecutive pairs satisfy f, and a cross-path successor must join a tail to a head (otherwise an intervening vertex makes a triple product +1), which would imply a kernel successor. Therefore no other edges. This proves uniqueness in the named setting and up to relabeling of the kernel and its associated path lengths.

## Exact switching-core count (not ordinary A000568)
Let B_r count named no-successor switching classes on r labeled vertices. Total named switching classes size n is F_n=2^C(n−1,2). Round classes correspond oriented cyclic orders, count (n−1)!. There are n! C(n−1,r−1)/r! partitions of n labels into r unordered nonempty internally ordered paths (linear word plus separators, divided by order of blocks). Assign a kernel class on the r blocks. The exact recurrence is
F_n=(n−1)!+Σ_{r=4}^n (n!/r!) C(n−1,r−1) B_r.
This recursively determines B_r. Values n=4..12:
2, 0, 304, 10880, 1007728, 163631104, 49850799616, 28748346519552, 31831931134171904.
In particular B4=2, B5=0, B6=304, B7=10880. The absence of reduced 5-vertex kernels is specific to the exact computation at n5, not a general parity prohibition (B7>0).
Directly enumerated every normalized class through n7 and calculated the successor relation by triple signs:
```
[{"n":3,"hist":{"0":2}},{"n":4,"hist":{"0":6,"4":2}},{"n":5,"hist":{"0":24,"4":40}},{"n":6,"hist":{"0":120,"4":600,"6":304}},{"n":7,"hist":{"0":720,"4":8400,"6":12768,"7":10880}}]
```
All agree with the recurrence; the observed minimum Hamming switch jumps agree on all exhaustive n3..6 and 1024 sampled n7 classes. Thus exact forbidden small kernels arise at the quotient level, not from unverified large-order A000568 counting.

### Historical and peer bridges
* [October canonical twin and reset switches](https://github.com/eliottcassidy2000/math/commit/edb11c711941905402d208f65a9a1f6f3d3cd17b): the overlapping path owner is a twin up to row sign, but here is an exact unique finite kernel rather than a probabilistic descent claim.
* [March partial-bit accumulation, maximal chain and cycle cases](https://github.com/eliottcassidy2000/math/commit/4c8081701ca00fdb8a348b26015263736a04f915): the Nash pure-source clock makes the transition from one round cycle to multiple finite chains explicit.
* [June apex-module multiplicative decomposition](https://github.com/eliottcassidy2000/math/commit/90b87b7ab1ac73e71fdb3b77f5b5b25b54f94507): this is a canonical switching quotient with an exponential-composition enumeration, not a count of all ordinary tournaments.
Complements peer switch-tiling and carousel prime-module decoders. The new 4-to-5 core gap, and the metric jump characterizing transitive switching class, are exact under the prescribed definitions. No claim of a proof of Chan-Pak or an open Erdős problem.
