# Adaptive Rule 30 fibers realize every allowed geometry-versus-measure dimension split

2026-12-11. Extends Euler's example of a full-dimensional report fiber with an atomic conditional measure. Adaptivity is universal at the level of pruned binary trees, and the possible dimensions can be prescribed independently up to the obvious inequalities.

Work in Gauss's triangular clock representation: at a marked level the next report bit determines the current clock bit uniquely given earlier clock bits, and otherwise the current bit is free. The policy decides whether to mark before the current bit is inspected. Insert an infinite fixed mandatory set of marked levels of density zero. For every report β, the canonical conditional measure ν_β uses an independent fair bit at each free level and the unique pivot solution at a mark. A consistent clock cylinder of length k has mass 2^(−F(k)), with F counting its free levels; in particular this measure has **full topological support** in its fiber even when it gives mass zero to a full-dimensional subset.

## Universality of the abstract fiber

Start with any pruned rooted subtree of the binary tree (unary or binary at each vertex). At a unary vertex mark the next nonmandatory level and advance in the target tree along its unique edge, without using the forced clock digit in the target-state update. At a binary vertex leave the level free and follow the corresponding target child. At a mandatory level consume a report bit and leave the target tree unchanged. The decisions are predictable and depend only on previously read free digits. For every β the resulting marked tree is the prescribed tree, with a common unary insertion at the mandatory indices; the left/right identity at unary edges is changed by β but is irrelevant to its ultrametric. Its conditional measure is exactly the measure giving each binary child one half and each unary child all the parent mass. In particular fibers for different reports are canonically isometric as marked branching trees for this policy. Zero-density insertions preserve both dimensions.

## Prescribe all four dimensions

Write dim_H(ν) and dim_P(ν) for the infimum respective dimensions of full-measure subsets. Given

    0≤a_H≤a_P≤1,   0≤b_H≤b_P≤1,   a_H≤b_H,   a_P≤b_P,

one policy, common to every β, has

    (dim_H ν_β, dim_P ν_β) = (a_H,a_P),
    (dim_H F_β, dim_P F_β) = (b_H,b_P).

The inequalities are necessary by measure support, Hausdorff versus packing dimension, and the ambient dimension. For sufficiency choose zero-density, infinite, disjoint mandatory and test sets. Maintain a pass state as long as every test returns zero. While passing, the test bits are free and the other free bits follow a deterministic digit schedule with lower and upper free-density b_H,b_P. Such a schedule exists for every interval of desired densities: alternate long one and zero runs approaching the two endpoints, or use regularly rounded density if they agree. Sparse insertions do not change those limits. If a test ever returns one, enter a terminal schedule of free levels with lower and upper density a_H,a_P, ignoring all later tests. The mandatory levels remain marked as before.

The all-pass subset has all test bits fixed to zero but otherwise has exactly the passing free-density limits. It is a digit fiber of dimensions b_H,b_P and probability zero. For a fixed first failure location, each of its finitely many compatible initial prefixes starts a digit fiber of dimensions a_H,a_P, with its uniform conditional law. For any deterministic digit schedule these assertions follow by the exact cylinder formula and the Hausdorff/packing mass distributions: local lower/upper exponents equal liminf/limsup free density, and the occupied cylinder counts give matching geometric upper bounds. Thus every full-measure set must include the conditional full-measure dimension from a positive-mass first-failure fiber, and the union of all those fibers is itself full-measure. Countable stability of both geometric dimensions then gives b_H,b_P for the whole fiber, and a_H,a_P for its conditional measure.

In particular a_H=a_P=0 may be made genuinely atomic by using no free levels after failure, or non-atomic by using a zero-density infinite free schedule after failure. Both share the same allowed dimensions and full topological support on the entire report fiber. No assertion is made that an infinite virtual report has a natural-integer time representative.
