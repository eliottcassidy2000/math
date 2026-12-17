# An odd cycle fixes the missing determinant of a bundled frieze

The [two-anchor higher-digit reads](https://github.com/eliottcassidy2000/abstract-structures/blob/b497f3e92c9b447cea23b84ace821bab0adde0ee/concepts/guarded-computation/frieze-higher-digit-nonlinear-chord-fibers-and-deep-anchor.md) keep a marked internal anchor. This variant does not read any internal bracket at first. It sees only cross-brackets of neighboring bundles. A connected bipartite observation graph leaves one entire unit scale, and **one odd cycle fixes it**. This extends the rank-two simplex problem in the [chirotope archive](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md), with a different emphasis from the generic [rank-two algebraic matroid](https://repository.lib.ncsu.edu/server/api/core/bitstreams/676f7586-2981-43f8-8bcb-86e80f6c9a81/content#page=61): exact fibres over a residue ring and a named, invertible comparison frame.

## Two named columns per bundle

Work over a commutative ring R. In a connected graph of bundles with at least one edge, choose two named columns per bundle as its ordered anchor pair. On every graph edge ij all cross-brackets are observed, and their 2×2 anchor block C_ij is invertible. Let J=[[0,1],[-1,0]]. For two frames A_i,A_j (whose columns are the anchor vectors), the required equality is

    A_i^T J A_j = C_ij.

Invertibility of a cross block forces both anchor matrices to be invertible in any realization. If one realization is given and another has frame A_i'=B_i A_i, then on each edge B_i^T J B_j=J, or **B_j=(det B_i)^(-1) B_i**. Applying this operation twice gives B_i back. In a bipartite component one arbitrary B in GL₂(R) acts on one shore and its determinant-corrected counterpart on the other. Modding out by a *single common* SL₂ motion leaves exactly d=det B in R^×: internal brackets on opposite shores are multiplied by d and d^(-1). In a component with an odd cycle propagation requires B=d^(-1) B. Since B is invertible this forces d=1, not merely d²=1. Every bundle then shares a single SL₂ motion. This works in characteristic two as well and also for a pentagon with no smaller odd cycle.

Keeping an internal anchor bracket, which is a unit, fixes d in a bipartite component. Keeping only an internal bracket of valuation a over Z/p^e fixes d up to the p^a units in 1+p^(e−a)R if that bracket is nonzero. Several consistent internal brackets leave the ambiguity of the shallowest one; a zero reading alone imposes no restriction. This is not the p^a per-vertex completion of a fixed nonunit pivot: it is a *single* multiplicative scale for the entire component.

## Existence test without a supplied solution

Pick a root and any spanning tree. Let ε_i be depth parity; put M_root=I. For a tree step i→j compute

    M_j = M_i J^(-1) C_ij / det(M_i).

Then every candidate anchor solution has A_i=A_root M_i/d^(ε_i) with d=det A_root. This follows from A_i^T J A_i=(det A_i)J and the cross constraint. A non-tree edge imposes exactly

    C_ij = d^(1−ε_i−ε_j) M_i^T J M_j.

At opposite parities this is a plain matrix test. At equal parities it demands that two invertible matrices differ by one prescribed unit scalar (d or d^(-1)); multiply by the inverse of one matrix to test that it is a scalar matrix. All such constraints must prescribe the same d. If none prescribe d, it is free. Any allowed unit is realized by choosing A_root=diag(d,1). Thus opposite-parity closure and equal-parity calibration test different things. An odd cycle fixes a determinant only if its actual matrix closure works; its presence does not turn incompatible comparisons into a realization.

For additional columns, compute the coefficient vector of each column in its own anchor pair simply by using its two cross-brackets to any neighbor's anchors and inverting the corresponding C block. These coefficient readings must agree between neighbors. Test every remaining cross-bracket by multiplying its two coefficient vectors with C_ij. This exactly characterizes the existence of the full frame, because the constructed anchor solution and these coefficients then reproduce all recorded edges. In particular, a full cross-bank can be *replayed* from four anchor entries per graph edge plus two extra reads per nonanchor column, as long as the omitted readings agree with that reconstruction. The tree calculation tests both geometry and marked leads; uniform ranks or a count of paths alone do not.

## Small witness

Over Z/9 set every observed anchor block on a four-cycle, in the edge directions, equal to J. Taking alternating frames diag(d,1) and diag(1,d^(-1)) gives the entire unit ambiguity. For d=2 the same cross-bank has internal anchor brackets 2 and 5, depending on the shore. Add a diagonal between two even-depth bundles, reading C=J there. The resulting odd cycle forces d=1 and removes the ambiguity. Replacing the diagonal's reading by a nonscalar multiple of J instead gives no realization at all.

This is an exact inverse/determinant transport for signed frieze labels. It is not a construction of an equal-area Mondrian port, and it neither interprets a rank-three cut objective as the runner M3c nor solves a general sparse completion problem without the marked invertible blocks.
