# Specified Mondrian seams admit exact polynomial-time integer reconstruction

The [fixed-seam uniqueness proof](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md) identifies a strictly convex stationarity condition. Its quantitative form gives an algorithm even when the piece count grows, **provided both seam registers are supplied**. This differs from the [fixed-piece periodicity theorem](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md), which can afford to enumerate registers when the number of pieces is fixed.

**Input.** The square side N is a binary integer. Each rectangle is assigned positive rational area A_i and two named horizontal and two named vertical supporting seams; the two outer seams are pinned in each axis. The question is whether these named incidences have an integer-coordinate realization, with the optional Mondrian requirement that no pair has the same side lengths up to swapping. The following algorithm either returns that realization or rejects, in time polynomial in the bit length of this input. It does not choose the seam registers.

## Quantitative convexity on one axis

Let h∈[0,N]^d be the internal seam heights. Reject a register violating the necessary connectivity to the pinned vertices (each component of its rectangle-incidence graph must meet a pin); also reject empty/inconsistent incidences directly. On the rational domain where each height difference Δ_i from bottom to top is at least 1/2, use the same function
```
F(h)=−Σ A_i log Δ_i.
```
Every valid integer geometry gives an interior stationary point h*, since all Δ_i≥1 and real seam widths balance. We never need to evaluate a logarithm: the entries of the gradient are rational sums of ±A_i/Δ_i.

Take μ=min_i A_i/[N²(d+2)²] and L=8 Σ_i A_i. For the Hessian, the contribution of an edge to any variation q is A_i(q_top−q_bottom)²/Δ_i². Each internal vertex has an undirected path of length at most d+1 to a pin. By Cauchy–Schwarz along these paths, `Σ_i(q_top−q_bottom)² ≥ ||q||²/(d+2)²` for variations with both pins zero. Since Δ_i≤N, this proves the lower bound μ. The norm of each edge incidence vector is ≤√2 and Δ_i≥1/2, giving the upper bound L. Both constants have bit lengths polynomial in the input, including log N.

## Exact central cuts and a rounding certificate

Run the [rational central-cut ellipsoid method, Grötschel–Lovász–Schrijver §3.2](https://www.mpi-inf.mpg.de/fileadmin/inf/d1/ellipsoid-lovasz.pdf#page=24) from a ball containing the box. At a queried center h outside the domain, cut by its violated rational linear constraint, moved to pass through the center. At a center inside, compute g=∇F(h). If `||g||≤ε:=μ/8`, round the internal heights to nearest integers and stop this axis. If a stationary h* belonging to an integer realization exists, strong monotonicity gives `||h−h*||≤||g||/μ≤1/8`, so rounding is exact.

Otherwise cut through h with normal g, keeping the halfspace `g·(z−h)≤0`. Under the same feasibility promise, the distance from h* to that cut is at least
```
μ ||h−h*||² / ||g|| ≥ (μ/L)||h−h*|| ≥ με/L² .
```
The last two steps use ∇F(h*)=0 and the L-Lipschitz gradient. All cuts therefore preserve a fixed ball around any genuine h* of radius `ρ = min(1/8, με/(2L²))`. The domain cuts also preserve it, since an integer realization has slack at least 1/2 in the gap constraints and internal seams lie at least one unit inside the box. Central-cut volume contraction, with rational rounding as in the standard algorithm, reaches volume below that ball in a number of iterations polynomial in the dimension and log((N√(d+1)+1)/ρ). If no small-gradient point has been found by then, there can be no integer realization. Testing the gradient norm uses its square, so every separation query itself is exact rational arithmetic; no unbounded real-number oracle is counted as a unit operation.

Repeat for the other axis (an axis with no internal seam needs no optimization), assemble the four coordinates of each rectangle, and **verify** dimensions, target areas, nonoverlap, coverage, named seams and the optional noncongruence with exact integer tests. A failed final verification rejects. This cannot discard any valid integer solution: in its presence both rounded coordinate vectors have already been proved to recover it. This final check is necessary because the separate axis equations are necessary conditions, not a joint sufficiency theorem.

## What this does and does not transfer

This solves the supplied *discrete frame*, not the search over possible frames. The [published 42-piece witness](https://github.com/skyho0526/perfect-mondrian-partition/blob/main/README.md) remains a fixed construction, not a SAT algorithm. For a reduction aimed at P=NP, the new result rules out using a fixed register's numerical reconstruction as the hard part: either the reduction has an efficient means of finding the correct registers for arbitrary formulas, or the combinatorial search remains. A hardness reduction alone is still not a polynomial search algorithm. The distinction matches the [marked Sudoku joins](https://github.com/eliottcassidy2000/math/blob/ae9ae8918e5037bc79f838022b224c5a9336ba86/research/sudoku-tournament-64-seam-seven-state-and-binary-rank.md): an exact operation once the separator is named does not find the separator.
