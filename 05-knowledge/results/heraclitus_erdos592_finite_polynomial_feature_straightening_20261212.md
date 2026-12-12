# Finite polynomial feature rules cannot give a strong Specker witness

Dec. 12, 2026. Joint session with the strong-Specker workstream. **PROVED extension of [THM-4560](../../01-canon/theorems/THM-4560-translation-invariant-triangle-free-graphs-on-the-grid-have-independent-binary-subgrids.md).** This concerns the lexicographic grid N^n and its ordinary binary subgrids with named levels, not the rank-three ordinal tower from THM-471.

An edge between lexicographically ordered x<y may be decided by an arbitrary table of:
1. arbitrary functions of the gap y−x, including exact gaps and all valuations;
2. signs or zero tests of any *fixed finite* family of real polynomials P(x,y), and finitely many fixed-modulus congruences of integer polynomials;
3. colors assigned by any fixed finite coloring c to the endpoints, however irregular.

If the resulting graph is triangle-free, it has an independent binary subgrid. No such finite feature family supplies a strong Specker witness. In particular, adding any fixed finite collection of polynomial partial-sum comparisons to the characteristic-two valuation seam cannot implement the sought non-gap-dependent escape.

## Generic-ray straightening on a finite grid

By THM-4560 and its König corollary, choose a finite t for which every triangle-free gap-determined graph on [t]^n has an independent binary subgrid. At n=3 the archive gives t=7 as FINITE-EXACT (two solvers and verified genuine clauses, not DRAT); the existence of some t follows from the proved theorem and does not depend on that computation.

If there are endpoint colors, choose N large enough for finite Gallai–Witt so any such coloring of [N]^n has a monochromatic translate of a positive integral dilation of [t]^n; if there are no colors take N=t. For the Gallai–Witt input see [Colouring versus density in integers and Hales–Jewett cubes](https://doi.org/10.1112/jlms.12987). Directly from finite Hales–Jewett, take alphabet [t]^n and color each word by the color of the sum of its letters. A monochromatic line gives a translated copy dilated by its number of wildcard positions.

Fix M a positive common multiple of all congruence moduli. For each P and each possible gap d=M(j−i) from [N]^n, form Q_d(X)=P(X,X+d). Ignore Q_d identically zero, since those tests are constant. Select a common positive integer vector b where the top homogeneous term of every remaining Q_d is nonzero. Such b exists because the product of finitely many nonzero real polynomials cannot vanish on all of the positive integer lattice; this lattice fact follows by univariate induction. For i∈[N]^n,
```
 Q_d(Kb+Mi)=K^deg(Q_d) Q_d^top(b)+O(K^(deg(Q_d)−1)).
```
For constant Q_d the equality of signs is immediate. The error is uniform for all other tests, gaps, and the finitely many i. Hence for all sufficiently large integers K, every polynomial sign on Kb+M[N]^n depends only on the gap d. Fixed-modulus congruences are constant on the entire placement because both endpoints reduce to Kb. The affine placement is order-preserving and preserves the named binary grid levels.

The arbitrary endpoint colors are the only unfrozen part. Take the monochromatic homothetic subgrid given by finite Gallai–Witt and pull back to [t]^n. Its edge rule is now gap-determined since the homothety fixes the conversion between gaps. THM-4560 yields the required independent subgrid. This proof also allows the finite decision table to use joint Boolean combinations of arbitrarily many gap features: all are functions of the same gap on the chosen placement.

## Scope and next fork

The [characteristic-two arity law](../../01-canon/theorems/THM-521-seam-arity-law.md) still gives the algebraic v₂/v₃ asymmetry: odd+odd is never a unit at 2, whereas 1+1 remains a unit at 3. Neither the valuation theorem nor this corollary reaches arbitrary unbounded families of tests, digit-localized endpoint interactions, or pair-dependent valuation of a nonlinear polynomial (unless it is already a function of the gap). They do not rule out an unrestricted strong Specker witness, and do not decide Erdős #592. A genuine tensor proposal must preserve something other than a fixed finite list of polynomial signs, even if that list is joined with arbitrary gap information and finite endpoint colors.
