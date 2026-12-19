# Exact grid-read budget for a finite marginal complex

The [pair-table grid decoder](./absolute-shtuka-finite-pair-grid-lexicographic-joint-reconstruction.md) reads an existing joint pair law, assuming its marginals are known. Here is its exact higher-order analogue when an instrument is allowed to round a positive weighted sum of all the ordered coordinates against one fixed reference. That instrument is an explicit additional hypothesis: the Lean pair source does not supply a common law, or such an instrument, for more than two marks.

Coordinate i has levels 0,…,n_i (or any strictly increasing numerical levels, translated to start at zero). Let F be a downward-closed family of coordinate sets containing all singletons; the named marginal law on each S in F is known. Suppose a joint law exists. The smallest worst-case number of exact energy reads for arbitrary real joint laws is

    Sum over S not in F of product over i in S of n_i.

In particular, with every proper marginal known, exactly the product of the n_i reads suffices. With only the one-coordinate marginals known, the answer is the full table size minus 1 minus the sum of the n_i.

## A fixed bank that attains the dimension

Choose positive mixed-radix weights so the coded sum D of the coordinates strictly orders all cells lexicographically. For uneven alphabets, choose each more significant weight times its minimum level gap larger than the sum of the previous ranges. The mean of D is known from the one-coordinate marginals. A phase-averaged energy at width δ, divided by δ, measures

    E[D] + 2 sum over k≥1 of E[(D−kδ)_+].

Process cells from largest code down. For a cell x, let S(x) be the positions where its level is nonzero. If S(x) belongs to F, use its S(x)-marginal at the named levels. Every other cell contributing to that same marginal has some nonzero coordinate outside S(x), and thus a strictly larger code; subtract those already known masses. If S(x) is not in F, measure once at δ_x strictly between its code and the previous code. Lower cells now contribute zero to all the hinge terms, and the coefficient of x is positive. Subtract the already-known higher cells and divide. Thus no width is chosen using noisy or unknown data, and the number of measured cells is exactly the displayed sum.

On the integer-level mixed-radix chart, the codes are consecutive integers. Because all singletons are known, every measured cell has code at least 2. The choice δ_x=code(x)−1/2 gives coefficient exactly one for the new cell. This is a triangular reconstruction, not a uniform bound on noise amplification in the subsequent substitutions.

For three binary marks with all pair marginals known, only cell 111 needs a measurement. With code x+2y+4z use δ=13/2; beyond the known mean this single read is exactly the mass at 111. The uniform even-parity and uniform odd-parity laws have the same pair marginals but different values of this read.

## Optimality and gluing scope

In each coordinate use a basis consisting of unit mass at zero and the n_i contrasts e_j−e_0. Their tensors split the real table space into blocks indexed by the support S of contrast factors. A marginal onto T kills exactly the blocks with S not contained in T and retains the others in independent coordinates. Downward closure implies that the common kernel of the specified marginals is exactly the direct sum of blocks with S not in F, giving the dimension above.

Take a strictly positive probability table with its marginals. Fewer energy reads leave a nonzero real kernel direction among the unspecified contrast blocks. Perturb a small amount in that direction. All reported values stay fixed, also under adaptive selection, because the exact run at the original table then sees the same answers and chooses the same widths. This is a worst-case sharp lower bound; a boundary table may allow cheaper recovery. For rational read widths and rational coordinate levels the kernel witness can also be chosen rational, but this does not assert a bound for finite tables of fixed denominator under unrestricted analog reads.

This identifies an existing global law from additional observations. It cannot turn incompatible marginals into a global law or supply a simultaneous integral basis. The same distinction appears in [the integral filtration splitting test](./littlewood-absolute-shtuka-integral-boolean-splitting-smith-test.md): an explicitly measured high-order contrast differs from a presumed compatible mark.
