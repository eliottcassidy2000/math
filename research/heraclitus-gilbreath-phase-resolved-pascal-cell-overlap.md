# The three Gilbreath banks must each pay their own late phase budget

**Proved, on the same calibrated ribbon and gap cap.** The [three-view endpoint budget](https://github.com/eliottcassidy2000/math/blob/260b29d740e0812f388db8867b8f2aa3df2aef15/research/gilbreath-prime2-three-selector-xor-sharp-endpoint-budget.md) and [diagonal cell overlap](https://github.com/eliottcassidy2000/math/blob/6f8be6061dc0c46f63b4c2fd7e1a5da20779c12f/research/gilbreath-prime2-diagonal-depth-origin-rank-sharing.md) give total necessary tariffs. A cell that is live in two views may be silent in the third. Keeping the two half-block bits and the wrap test separates the three tariffs and detects routes that meet the total cell count yet cannot meet the rank budget.

## Individual bank targets

Use P=8192, Q=2P, K=2048, and the same fixed prime anchor, physical banks and 735 loss bound as the cited three-view result. In each bank the physical rank is at least P−1 before K high differences, the exterior/costly-turn debit 3·735+4, and the two deleted low columns. Thus each of the even pure, mixed and odd pure free contributions must have rank at least

    (P−1)−K−(3·735+4)−2 = 3932.

This coexists with the 11797 sum bound; the latter is one larger than three times 3932. The cut still uses only ordinary free turns strictly beyond depth 33,554,431.

## Keep a subspace per address and per bank

Write c=Qs+delta P+a, E=Qd+epsilon P+r, with 0<=a,r<P. In cell (s,d) write X=f_(s,d) and Y=f_(s,d−1). Retain U and W, the nonwrapped and wrapped masks of the exact three-view table, cropped as there. The following table lists the generators to keep for U and W separately. A dash means the corresponding mask contributes no high generator. For each bank omit a generator if its mask is zero. A pure/mixed change of low coordinates common to all atoms cannot increase the resulting rank bounds.

    delta epsilon     even (U,W)   mixed (U,W)   odd (U,W)
      0      0         (X,−)         (−,Y)        (X,Y)
      0      1         (−,X)         (X,−)        (X,X)
      1      0         (X,Y)         (Y,Y)        (X+Y,−)
      1      1         (X,X)         (X,Y)        (−,X+Y)

These entries expand the exact outer-product formula of the three-view result. XOR cancellation within a cell can only lower the ranks further. In particular if all free atoms are of phase 00 with a<=r except on M cells, then only those M cells can pay the mixed budget. Therefore M>=1966. The same bound holds for exceptions to phase 01 without wrap (even bank), or phase 11 without wrap (odd bank). No analogous silent bank is claimed for phase 10. More generally a bank using usable dimensions two, one, and zero on respectively n2,n1,n0 cells must have 2n2+n1>=3932 before accounting for any overlap. These are independent tests, not a claim that the exceptional sets are disjoint.

## Exact adjacent-overlap tariff for those subspaces

For a check without constructing the large physical matrices use the Laurent polynomials over F2

    X(s,d)=z^d(1+z^-1)^s,    Y(s,d)=z^-1 X(s,d).

A single common coefficient read takes these Laurent polynomials to the corresponding physical high vectors, followed by each bank's actual cropping. For each bank record the named span L_i at each occupied cell i using the table, with dimension 0, 1, or 2 *before* that read. In chronological order, its physical rank is at most

    sum_i dim L_i − sum_(i>1) dim(L_i ∩ L_(i−1)).

Indeed the intersection of the new span with all previous spans contains its intersection with its predecessor. One may also delete zero-dimensional cells before applying the formula. The intersection is elementary: after canceling the common Laurent factor X(s,d), the old space lies in span{1,z^-1} and the next is its selected subspace of z^b(1+z^-1)^a0 span{1,z^-1}, where (a0,b) is the increment of high addresses. Enumerating the at most three nonzero polynomials on each side computes the intersection exactly. This works also across larger jumps. It reduces to the previous unit-step overlap savings if one indiscriminately keeps both X and Y in every bank, but it does not assign a shared row to a phase that cannot emit it.

For a strict separation in the address-and-phase model, occupy 3932 consecutive unit-diagonal cells, each with one 00 atom and a=r=0. The cell-only test gives N+1+J=3933 and passes. The mixed span is identically zero, so the phase-resolved test rejects. This is a model of the rank tests, not a claim that such a route occurs on the actual prime ribbon.

The tensor analogy is precise only at this level: retain the selector factor of each rank-one contribution before summing and projecting. A bound on the sum of ranks is not a substitute for rank in every specialization. The remaining arithmetic task is to bound the actual supply of nonsilent cells and their overlaps. No unrestricted Gilbreath conclusion follows.
