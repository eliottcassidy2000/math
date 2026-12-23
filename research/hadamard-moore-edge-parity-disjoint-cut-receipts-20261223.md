# Exact disjoint edge-parity recovery receipts on Moore graphs

Circular pass 43, directory 000205. Read source abstract only. Pure finite graph linear geometry; no general local-correctability result.

Let G be a connected simple graph and assume all vertex boundary parities of an edge-bit labelling are known. For edge e=uv, a set of other edges determines its bit (for every compatible labelling) iff it contains C\{e} for some cut C separating u and v. Proof: the difference space is the binary cycle space, so any universally determined linear bit must annihilate the cycles avoiding the queried edges. Equivalently if the remaining graph contains a cycle through e, flipping that cycle preserves every read but changes e. If no such cycle exists, e is a bridge of the remaining graph and a separating cut has every other edge queried. Thus no nonlinear decision rule improves a fixed bank.

For nonbridge e the maximum number of pairwise disjoint such recovery banks is dist_(G-e)(u,v). Upper bound: every separating cut, with e removed, meets each u-v path in G-e; disjoint banks must hit distinct edges on a shortest path. Lower bound: the breadth-first distance levels from u in G-e give disjoint layer cuts for each distance up to v. This is exact; it does not price how many bits are in each bank.

**Moore diameter-two girth-five specialization.** Suppose G is k-regular on k²+1 sites of diameter two and girth five (k=2 or k odd in the cases of interest). Removing uv leaves distance 4. Its levels from u are:
```
0: u
1: A=N(u)\{v}, size k-1
2: C, size (k-1)^2
3: B=N(v)\{u}, size k-1
4: v
```
Every a in A has k-1 distinct neighbors in C (no triangles or 4-cycles); analogously each b in B connects k-1 to C. Each c has exactly one neighbor in A and one in B, by unique two-step paths to u and v, and every c lies on a shortest u-v path. There are k-1, (k-1)^2, (k-1)^2, k-1 actual edges between successive levels, and no other edges between different levels in G-e. The four disjoint receipts therefore have at least 2k(k-1) total bits: to see this for ANY family of four cuts, label each vertex by its four shore bits, u=0000,v=1111. Every edge of G-e can flip at most one bit. Along any shortest path of length 4 each step must flip a new bit, so Hamming weight at a vertex equals its level (every vertex lies on such a path). Every successive-level edge must thus be read once. Conversely the four breadth-first cuts attain exactly the stated total.

**Exact balanced four-receipt cost.** For k odd the minimum possible maximum size among four disjoint recovery banks is k(k-1)/2. The lower bound is the total divided by four. To attain it label all C vertices by 1100, divide A equally between 1000 and 0100, divide B equally between 1110 and 1101, and label endpoints 0000 and 1111. All edges change at most one bit (same-level C edges change none; A and B independent by girth). Each coordinate gives a cut through e. The first coordinate reads (k-1)/2 endpoint edges plus (k-1)^2/2 middle edges, and similarly for all others. For k=2 the original cycle gives four single-edge receipts, also matching k(k-1)/2. Thus degree 3,7,57 hypothetical Moore graphs have exact optimal four-bank maximum sizes 3,21,1596. The degree-57 claim is conditional on existence and not a proof of it. For contrast K_n has G-e distance 2 and exactly two disjoint recovery sets, both endpoint stars with n-2 bits.

Archive: complementary-bit punctured apex (missing mark retained via complementary windows), restricted-fault cross-sheet transport (physical bank matters), density-one local pools (stationary named constraints). Shannon's score-cycle minimax theorem prices the coverage of cuts for tests; here actual edge recovery and the maximum number of disjoint receipts are determined by replacement paths, with a sharp Moore-degree budget.
