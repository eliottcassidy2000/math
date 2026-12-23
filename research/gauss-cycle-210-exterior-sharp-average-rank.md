# 210 — Sharp constant two in the average-rank shrink theorem

Dec 23, 2026. Cyclic pass 2/223. Follow [source 210](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse), especially slice.tex (read whole), limits, quadruples exchange, trilinear and cubic integration mechanism. No Lean rerun. This is an exact lower-bound family showing that the source's shrink-subspace constant two cannot be decreased even for a fixed finite field.

## Theorem: binomial exterior matrix spaces

For V=F_q^n and 0≤r<n, let X=Λ^r V, Z=Λ^(r+1)V and M(y):X→Z be exterior multiplication by y. For arbitrary nonnegative shore prices a,b,

    min_{U≤X, W≤Z: M(V)U⊆W} [a codim_X U+b dim W]
      = min(a C(n,r), b C(n,r+1)).

In particular the noncommutative rank of this matrix space is min(C(n,r), C(n,r+1)). Its mean ordinary rank under uniform y is

    (1−q^(−n)) C(n−1,r).

For n=2r+1 the ratio of noncommutative rank to mean ordinary rank is exactly

    (2−1/(r+1))/(1−q^(−2r−1)) → 2.

Thus the source's universal factor two is sharp in every finite characteristic, even with no field-size limit. The obstruction is structural, not a low-field matrix alias.

### Proof

Fix a total lexicographic order on equal-size basis wedges. Put a basis of U in echelon form, and let A be its distinct leading r-subsets, so |A|=dim U. If I∈A and j∉I, wedge the corresponding echelon vector with e_j. The leading (r+1)-subset is I∪{j}: among surviving terms (those not containing j), the order is unchanged on adjoining j. Therefore the leading-subset set of W contains the upper shadow ∂⁺A.

The incidence graph from level r to level r+1 of the Boolean lattice is biregular, with degrees n−r and r+1. Counting incidence edges yields

    dim W ≥ |∂⁺A| ≥ (n−r)/(r+1) dim U = (dim Z)/(dim X) dim U.

Consequently the weighted cost is bounded below by a dim X +(b dim Z−a dim X)·dim U/dim X, at least the smaller endpoint price. Endpoints (U,W)=(0,0) and (X,Z) attain it. Rank on nonzero y follows by choosing y=e_1 in a suitable basis: precisely the exterior basis monomials not containing e_1 survive, each to a distinct wedge.

When n=2r+1 and a=b>0, every *nonempty proper* A has strictly larger upper shadow than its own size, since equality would split the regular incidence graph into disconnected components. The middle-level incidence graph is connected by replacing one r-subset element at a time through a common (r+1)-superset. Hence for n odd and balanced shores the only minimizing pairs (U,W) are the two endpoint pairs (except the trivial n=1 case where these are still the only possibilities).

## Exact weighted median principle for arbitrary linear matrix spaces

The source obtains a common shrinking frame by minimizing average subspace distance to the orbit of graphs and using submodularity. For arbitrary a,b>0 define

    d_(a,b)(H,Γ) = a(dim Γ−dim(H∩Γ)) + b(dim H−dim(H∩Γ)).

For Γ_y the graph of M(y), the precise identity is

    min_H E_y d_(a,b)(H,Γ_y)
      = min_{U,W: M(V)U⊆W} (a codim_X U + b dim W).

Indeed this objective is submodular on the subspace lattice (the intersection terms are supermodular). The sum of all minimizing H is a canonical largest minimizer. It is invariant under shears (x,z)↦(x,z+M(y)x), which permute the graphs and preserve the objective. For any invariant H let U=pr_X H, W=H∩Z, and write H as the graph of h:U→Z/W modulo W. Invariance is exactly M(V)U⊆W. Its distance to Γ_0 is

    a codim_X U + b dim W + (a+b)rank h.

All distances to Γ_y are equal. Thus the optimum is bounded below by the right-hand side. Every admissible pair gives the invariant H=U⊕W, reaching its corresponding price exactly. This proves the identity. Taking H=Γ_0 gives the universal bound (a+b)E rank M(y); comparing endpoint choices gives the trivial a dim X and b dim Z bounds. The middle-level family above asymptotically saturates the factor two when a=b, with no interior common shrinking frame.

## Numeric examples and bridges

At n=3,r=1 the two shores both have dimension 3, ordinary nonzero rank 2. At n=5,r=2 each has dimension 10 and rank 6; at n=7,r=3 dimension 35 and rank 20. These are literal 3→5→7 carriers whose increasing fraction of invisible ordinary directions never admits an equally large common linear shore. The binomial ratio approaches two, not because of a missing sign alone, but because the two middle-level families have a connected biregular overlap.

The earlier [204 exterior six-check theorem](https://github.com/eliottcassidy2000/math/commit/8fcc1e80f168bd90391d80d8ba689385ad91de69) requires a common unvanishing Plücker observer. Here the exterior space instead gives a *shrinking impossibility*: every nontrivial leading frame has an expanding upper shadow. This is a precise complementary use of the exterior dictionary.

Three fresh archive roots:
- [March 22 tournament fiber Wallis/π_thinning](https://github.com/eliottcassidy2000/math/commit/52e362ad58bf8ac12e01db95c39119cbd9797dfd): the middle binomial layers drive that concentration comparison; our exact ratio of consecutive binomial layers drives the shrink bound. No Gaussian approximation needed.
- [March 14 cone ratio aging and Golay dimension](https://github.com/eliottcassidy2000/math/commit/bfb3b4d52955f38093268592f4c5ce115f2bd466): concentration of a scalar H cannot furnish a shared frame; the exterior family maintains a full noncommutative obstruction despite every nonzero ordinary rank being equal.
- [March 13 Heisenberg/frustration/Ramanujan exploration](https://github.com/eliottcassidy2000/math/commit/5da54c5f2b8fa91855385a1c3b7fb8c3e525a346): that exploratory note treats alternating forms as pairwise couplings; our r=1 wedge gives explicit alternating matrix space with no common compression. Not a claim that Paley/Heisenberg analogy proves Ramanujan.

Scope: this does not refute the U⁵ inverse conjecture or prove general tensor linearity stability. It establishes exactly why a constant smaller than two is unavailable in one analytic-to-slice-rank ingredient, and gives a weighted median identity that keeps asymmetric shore costs.
