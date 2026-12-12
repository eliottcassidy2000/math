# Adaptive opposite-observer calibration with any fixed number of lies

For the opposite observer, a legal quartet reads the XOR of two cells in a common row or column of an \(m\times n\) binary cross-cut, \(m,n\ge2\). The object is the matrix modulo the global complement. Write \(N=mn\). Let \(Q_{e,s}(m,n)\) be the deterministic worst-case adaptive number of quartet queries for at most \(e\) lies and at most \(s\) flagged erasures. Repeated quartet queries are allowed. For every fixed \(e\ge1\), uniformly over rectangle shapes,
\[
s+\left\lceil\frac{(e+1)N}{2}\right\rceil
\ \le Q_{e,s}(m,n) \le\
s+\left\lceil\frac{(e+1)N}{2}\right\rceil+O_e(\sqrt N).
\]
In particular two lies cost \((3/2+o(1))N\) adaptively rather than \((5/2+o(1))N\) for a fixed bank. The sharper \(N+\log_2N+O(1)\) for one lie remains [Euler's result](https://github.com/eliottcassidy2000/math/commit/ffc4ee2cdc918ae027368bfa8fb88bbaf3cf6726).

## Lower bound on a truthful branch

Force the first s queries to be erased, then return entirely truthful reports. For each cell v, compare this transcript to one from the matrix with only v flipped. This is a genuinely different input even after quotienting by complement. The two inputs differ in a report exactly when the query touches v. If the nonerased transcript touched v at most e times, the second input could imitate it with at most e lies at those places. It would also generate the same questions, by induction on the received transcript. Hence each cell has degree at least e+1 in the nonerased read multigraph, and each query pays for two degrees. This proves the stated bound for arbitrary adaptivity, including interleaved repair and rerouted queries.

## Upper bound: detect everywhere, correct only damaged strips

Transpose so \(m\le n\). Split the columns into groups of width \(w=\min(n,\max(2,\lceil\sqrt N/m\rceil))\), folding a final singleton column into the preceding group. The h resulting rectangles each have at least two rows and columns; \(h=O(\sqrt N)\), and the size \(L\) of the biggest tile is \(O(\sqrt N)\), uniformly in aspect ratio.

1. **Detection.** Use Euler's fixed rook multigraph construction on each tile with distance \(e+1\). The total initial cost is at most \((e+1)N/2+2h\), allowing the small \(2\times2\) exception and ceiling. A tile passes exactly when its report vector is a legitimate cut-code word, testable by integrating the XORs along a spanning tree and checking the remaining edges. If an initial report vector with any lie were a legitimate codeword, it would differ from the true codeword in at least \(e+1\) positions. This is impossible. Thus every accepted local reconstruction is already correct, and every rejected tile consumed at least one of the e lies.
2. **Repair.** At most e tiles reject. Reread each rejected tile along a spanning tree, using \(2e+1\) fresh copies of each edge and majority. This costs at most \((2e+1)e(L-1)\), regardless of whether the adversary saved any lies.
3. **Glue.** Every tile is now correct relative to its anchor cell. Choose the anchors in the same row and connect them by a tree there, again taking \(2e+1\) copies. This costs \((2e+1)(h-1)\) and leaves exactly the one unavoidable global complement bit.

An erased report can be retried immediately; this incurs at most s additional queries. All readouts and checks are literal quartet operations, and the detector/repair algorithm does not require subset or list search.

The improvement comes from separating a global detection budget from a local repair budget. It does not assume an erroneous block can be uniquely decoded from its initial observations. A single cell flip proves that the global detection term cannot be reduced even by general adaptive querying. This leaves the finer additive error term open for \(e\ge2\).

A literal \(2\times12\) control used four triangular-prism tiles. All 20,608 combinations of four test inputs and zero, one, or two ordered lie positions within the 101-query worst-case horizon recovered every relative cell label. This is a correctness control, not a claim of a saving on that small board.
