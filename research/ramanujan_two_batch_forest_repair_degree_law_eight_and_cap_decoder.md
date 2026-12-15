# Two batches at the eight-tree cutoff: the budget is max(4, Δ)

After a bad syndrome names a 3-tree and an 8-tree, the lie is spent. The [parallel Prüfer census](https://github.com/eliottcassidy2000/math/blob/7f08745bd65568624efe683d6a2f8843a2216577/research/bott-complete-tree-product-round-additivity-and-three-eight-census_20261215.md) gives 255,920 eight-trees achieving six total repair reads. Here is a proof without enumeration, the full budget distribution, and the next failure of the degree-only rule.

Use the [all-batch elimination and product law](https://github.com/eliottcassidy2000/math/blob/745762728fa0042e06c6625f4b78ce4962a78fa3/research/ramanujan_forest_repair_point_tests_never_help_any_feedback_budget.md). For the complete product the 3-tree contributes exactly two. For a single tree T, write B(T) for its two-batch cost and Δ its maximum vertex degree. Any incident edge is the only cut that distinguishes its two endpoints; thus the transcript at a degree-Δ vertex needs at least Δ reads even with full feedback. For 8 vertices at least four reads are needed, because splitting an available total of three between two rounds creates at most 6 leaves (the factors are q_i+1).

If Δ≤4, take a centroid of the 8-tree. Each branch has size at most 4. A branch of size 4 permits the partition 4+4 with one cut. Otherwise the unordered branch sizes partition 7 into at most four positive parts each at most 3: the only lists are (3,3,1), (3,2,2), (3,2,1,1), and (2,2,2,1). The first three permit 3+3+2 by detaching the indicated largest two branches; the last permits four pairs by detaching the three size-two branches. In all cases the initial cuts plus the full edge set of the largest part cost four. At a degree-five vertex the branches are either (3,1,1,1,1) or (2,2,1,1,1); detach the nonsingletons, paying five with the largest-part finish. At degree six detach the single size-two branch; at degree seven the graph is a star. This proves B(T)=max(4,Δ) at order eight.

The Prüfer word has length six. Each label occurs degree minus one times; hence degrees 5,6,7 (necessarily unique) give counts 8·binom(6,4)·7²=5,880, 8·6·7=336, and 8 respectively. The other 255,920 cost four. Therefore the 3+8 repair distribution is exactly

    total reads:  6        7      8    9
    labeled 8-tree counts: 255920   5880   336  8.

The independently enumerated full-feedback threshold 80,640 concerns recursive equal bisection and is not a condition for the six-read two-batch optimum.

## Exact cap decoder for arbitrary omission trees

Let c_T(b) be the fewest edges to cut so every component has at most b vertices. Then

    B(T)=min_{1≤b≤|T|} (c_T(b)+b−1).

The cap-partition subproblem is classical; see the [primary tree partition paper](https://www.cs.utexas.edu/~misra/scannedPdf.dir/TreePartition.pdf). A direct lexicographic implementation stores, at each rooted vertex, the minimum number of cuts below it and the smallest size of the root component achieving that number. Sum the child cut counts; add the children in order of increasing retained size while the cap permits, cutting the rest. Why this is exact: if any child uses extra internal cuts, use that child's minimum-cut partition instead and detach it from the parent if it was not already detached. This spends no more and weakly decreases the retained size at the parent. Children already at their minimum can be replaced by their smallest-root representatives. Among these normalized options, keeping the smallest children retains as many as possible and minimizes the parent's residual for that count. Thus one postorder pass computes c_T(b) in O(n log n) by ordinary sorting, returning actual cut edges. Scanning b gives an exact polynomial decoder for the two-batch optimum. For the full-product endpoint problem run it independently on both named trees.

The degree-only shortcut fails already at nine vertices. Take edges 01,02,13,04,45,46,67,48. This has degree four, like many trees with the path lower bound four, but its c_T(b) for b=1 through 9 is (8,4,3,2,1,1,1,1,0), hence B(T)=5. In particular the degree-bound profile is special to the first 3+8 cutoff, not a general substitute for shape.

Replay used all 262,144 Prüfer words at order eight and brute-forced all cut masks for a deterministic subsample (every 997th word). It matched the analytic distribution. These are counts of marked omission trees after the syndrome, not read bounds for arbitrary first panels or prime parity comparisons.
