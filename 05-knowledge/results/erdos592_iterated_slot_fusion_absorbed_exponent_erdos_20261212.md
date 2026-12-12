# Erdős #592: fuse through concentrated boundary failures

**PROVED sufficient criterion on the actual infinite ordinal; #592 remains open.** This strengthens the thin-boundary fusion by allowing some slots to be completely spoiled, and even allowing a vertex's boundary neighborhood to have full order type in every supply interval. Unlike a finite-template cutoff, the output is one independent set of the requested cofinal order type.

## One point per group, not one point per slot

Let G be any graph on a countable well-order. Take successive pairwise disjoint independent stocks A_j, indexed by an infinite subset of the positive integers. For each j, fix three nonzero countable powers of ω, written σ_j, τ_j and ν_j. Assume A_j has type σ_j·τ_j·ν_j, arranged in ν_j groups, each with τ_j consecutive slots of type σ_j. A vertex v in another stock **spoils** a slot S if otp(N(v)∩S)=σ_j. In every group of A_j require that, for each such v, the set of spoiled slot indices has order type strictly less than τ_j. No bound is required on otp(N(v)∩A_j), and only vertices from the other stocks need be tested.

**Then G has one independent subset of type Σ_j ν_j.** Enumerate all groups of all stocks by natural numbers, in any order (not necessarily their ordinal order). At the current group only finitely many chosen vertices have to be avoided. Its own stock is independent. For every earlier chosen vertex from a different stock, its spoiled slot indices are a small subset of τ_j. A finite union of such subsets cannot have type τ_j, so choose a slot not spoiled by any earlier vertex. In that slot each earlier vertex excludes a small subset of σ_j. A finite union again cannot fill it; take any surviving point. At the end, one point per group, read in the original ambient order, has exactly the asserted type. The finite-union fact follows from the bound by the finite natural sum of the types of the subsets: all leading Cantor exponents of ordinals below ω^ξ are <ξ. The case ω^0=1 uses the empty set as the only small subset.

Equivalently, a boundary is small in an iterated ordinal ideal: most slots in the ordinal sense have small individual intersections. It need not have small aggregate vertex order type. Additional nested menus can be inserted by repeating the same finite-union argument: at each level discard the small index set whose child fails the next-level condition, using one surviving child, then descend.

## At the first open ordinal the extra slot choices cost no exponent

Let α=ω^(ω³) and suppose G is triangle-free. Inside successive intervals I_j of type ω^(ω²·2j), j≥2, the [Erdős–Milner theorem](https://doi.org/10.4153/CMB-1972-088-1) gives independent A_j of type ω^(ω²·j). In the usual corollary apply the exponent 1+ξ·2 with ξ=ω²·j and finite target 2²=4 (already excluded by triangle-freeness). For each j put a=floor(j/2), b=ceil(j/2), and set

    σ_j = ω^(ω²·a),   ν_j = ω^(ω²·b),
    τ_j = ω^δ_j for any δ_j < ω².

The extra choice of slots fits without increasing the required stock:

    σ_j·τ_j·ν_j = ω^(ω²·a + δ_j + ω²·b) = ω^(ω²·j).

For example, set τ_j=ω. A single earlier vertex may spoil finitely many whole slots **in every group**, as long as it does not spoil infinitely many within any one group. With τ_j larger, a vertex may spoil an infinite set of indices of order type <τ_j. If infinitely many such stocks satisfy the boundary test against one another, their surviving groups have cofinally growing exponents ω²·b, and the independent set has type α.

**Strict improvement over testing total boundary size.** As a hostile probe, give an outside vertex v adjacency to the entire first slot of every group of every independent stock, and put no other edges in the graph. This is triangle-free. For τ_j≥ω, v spoils only one slot per group. Nevertheless otp(N(v)∩A_j)=σ_j·ν_j=ω^(ω²·j), the *full* stock type, so a total-neighborhood cutoff at σ_j would reject every one of these stocks. To realize this even with full sized intervals I_j, take the A_j as initial segments inside them and use the stated star. The example separates the tests and is not a counterexample to #592.

**Necessary negative-witness corollary.** For an actual counterexample, in every such cofinal layout at least one of the surviving stocks fails the test against another, even after discarding any finite set of indices. Thus failures occur at infinitely many target ranks. Moreover a single vertex cannot be responsible at unbounded target ranks: a failure entails at least one spoiled slot with type σ_j, and at unbounded j its neighborhood would then have type α and be independent by triangle-freeness. The same holds for any fixed finite set of vertices. A negative construction must continually produce new boundary owners with rank-large concentration. Establishing that this concentration is impossible, or constructing it coherently, is the remaining step.

This result develops the thin-boundary thought in the [ongoing fusion route](erdos592_bounded_context_tower_obstruction_erdos_20261212.md). It is separate from [Darby's marked-word center palette](ramanujan_erdos592_darby_nested_center_palette_barrier_20261212.md): a center of unbounded length does not itself transfer to, or rule out, this rank-local boundary condition. No finite edge-coloring of the actual Darby or Schipperus witness is asserted.
