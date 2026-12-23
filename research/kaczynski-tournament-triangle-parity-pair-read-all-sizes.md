# Complete all-size physical pair-read tariff for triangle parity

This closes the finite packing reduction in [the spectral-cut triangle parity theorem](https://github.com/eliottcassidy2000/math/commit/2f72b2d63c307355ca330ab31a85a295099fe515). Let E=binom(n,2). The exact minimum number of binary singleton/pair-XOR linear reads determining the parity of directed cyclic triangles is:

    n=1,2: 0;
    n=4: 3;
    odd n≥3: E−floor(E/3);
    even n≥6: E−1−floor(n(n−2)/6).

Recall the proof of the reduction: the kernel of singleton/pair reads is spanned by disjoint unpinned variable-block indicators. The quadratic triangle parity is invariant exactly on radical edge sets: every vertex even, or when n is even every vertex odd. Thus the optimum equals E minus the largest number of disjoint nonempty radical blocks.

For n odd every radical block has at least 3 edges, so their count is at most floor(E/3). Use the classical maximum triangle packing of K_n (Steiner triple system if n≡1,3 mod6, and triangles plus a four-cycle leave if n≡5 mod6). The triangle block packing, including the four-cycle itself when present, attains floor(E/3).

For even n≥6, if every chosen block is even then the unused edges must be all-odd and contain ≥n/2, so the number of blocks is bounded by floor((E−n/2)/3). If there are k≥1 all-odd blocks, each has ≥n/2 edges. Every even block has ≥3. Hence the number is at most k+floor((E−kn/2)/3), which for n≥6 is nonincreasing in k and at most 1+floor((E−n/2)/3). To attain it, use the maximum triangle packing on K_(n+1) from the odd case. If a four-cycle leave exists select a vertex outside it; such a vertex exists because n+1≥7. Remove this vertex. The triangles through it supply disjoint edges forming a perfect matching on the n remaining vertices. All other triangles and the possible four-cycle partition the remaining edges, and on these edges their count is floor((E−n/2)/3). This realizes the upper bound with one all-odd matching block. At n=4 the three perfect matchings are the optimum, and at n≤2 the function is constant.

The only external existence input is the classical maximum packing leave classification, explicitly stated e.g. in [Two Doyen–Wilson theorems for maximum packings with triples](https://scholar.nycu.edu.tw/en/publications/two-doyen-wilson-theorems-for-maximum-packings-with-triples/): empty leave at orders 1,3 modulo6, a four-cycle at order5 modulo6. The surrounding source concerns maximum packing embeddings; no new design-existence theorem is asserted here.

This provides the exact physical pair-versus-arbitrary-linear contrast on all tournament sizes. The arbitrary-linear read cost is n−1 (odd n), n−2 (even n); pair/singleton costs are asymptotic to two thirds of E, with an even-order matching saving. The exceptional tetrahedron n=4 is precisely where perfect matching blocks are smaller than triangle blocks. The odd/even split therefore arises literally from the two types of allowed radical support, not a numerical heuristic.