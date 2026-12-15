# The lowest-weight vertical lane in the binomial Roth graph

The [explicit torsion lift](https://github.com/eliottcassidy2000/math/commit/ba03dedcc831cbde7809dbded8535d49dadeabc6) uses a product of all split-branch linear factors. The [binomial Smith calculation](https://github.com/eliottcassidy2000/math/blob/2177a2341c506a41b99de8dccb944a18f0fffe26/research/roth_binomial_first_witt_graph_exact_smith_matching.md) suggests a much cheaper named lane. Here are its exact weight and axis clearance, including the lowest possible weight of any nonzero vertical torsion class in this quotient.

Work at p>d with F=x^d−y^d, raw heads x,y of weight a>0, and both higher donors u,v of weight pa. The output head z has weight c<da and the next output w has weight pc. Put m=p(d−1), κ=p mod d in {1,…,d−1}; the matching shift of the earlier note was j=d−κ. As in the [first discounted graph](https://github.com/eliottcassidy2000/math/blob/605c974487b1d9083f288b23bc402831c6ab1dd9/research/roth_first_higher_witt_graph_exact_vertical_torsion_20261215.md), the associated graded graph has relations F=0 and G=0. For this binomial the carry term is a multiple of F, so the class of G on the branch x=ρy (ρ^d=1) is
```
G|ρ = d y^m ρ^(−κ) (u−ρ^κ v).
```
This uses the original [first higher graph coordinate](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116), not an altered coefficient lift.

## Match the two donor coefficients before spending output weight

For 0≤b<d, put r_b=(b+κ) mod d and e_b=max(b,r_b). Define
```
H_b = x^b y^(e_b−b)u − x^r_b y^(e_b−r_b)v.
```
Its branch value is y^e_b ρ^b (u−ρ^κ v); all branches divide by their *own* named donor factor. It is therefore vertical torsion and has weight a(p+e_b). More generally in donor degree one and head degree e<d, all branch-divisible forms are the span of y^(e−e_b)H_b with e_b≤e. Indeed a homogeneous head coefficient is the restriction of a polynomial in ρ with powers 0 through e. Multiplying that coefficient by ρ^κ permutes the d Fourier slots, so the coefficients of both donors can be represented exactly when every occupied b obeys b,r_b≤e. This proof does not use a sum over all branch factors.

The smallest e_b is min(κ,d−κ): the two ranges b<d−κ and b≥d−κ give minima κ and d−κ respectively. There is no nonzero donor-free vertical torsion, since on any nonzero branch it would have to be divisible by a nonconstant linear donor polynomial. In total weight below 2pa the only remaining donor degree is one. The displayed minimum is below 2pa (p>d), so **the first nonzero vertical torsion weight is exactly a[p+min(κ,d−κ)]**. At that weight the class is nonzero modulo G since G has weight pda. Freely adjoining the two output variables in the associated graded graph cannot lower the minimum, as their weights are nonnegative and vertical annihilation is termwise in those independent variables.

## Exact clearance of the named lane

For nonnegative s,t the branch quotient of x^s y^t H_b by G is
```
d^-1 y^(s+t+e_b−m) ρ^h,   h=(s+r_b) mod d .
```
The marked branch lattice (in the basis 1,ρ,…,ρ^(d−1)) admits the element exactly when s+t+e_b−m≥h. In the ungraded graph, at this cutoff define K=d^-1 x^h y^(s+t+e_b−m−h). The actual G agrees with the displayed restriction, so x^s y^t H_b−G K=F A for a homogeneous input polynomial A. Hence
```
x^s y^t H_b = w K + z A
```
on the actual graph, and the two terms save p(da−c) and da−c respectively against the input weight. Below the cutoff the initial ideal test precludes any cheaper presentation. In particular the cheapest power of the **y-axis alone** is m if b does not wrap, and m−(d−κ) on the wrapping family. Multiplying by powers of x can change which Fourier slot must be paid, so the two exponents cannot always be traded on the basis of sum alone.

For d=5,p=11 we have κ=1. The lane yu−xv has weight 12a; the wrapping lane x^4u−y^4v has weight 15a but clears with y^40, versus y^44 for the first. The full split-factor product would initially cost 55a. This shows the difference between the cheapest marked direction and the latest torsion stage; neither is by itself a terminal Roth witness. The **next source test** is whether a required two-axis factor x^s y^t and the explicit presentation w K+z A are admissible in the actual stage rows at their available cap. Evaluation also needs the actual higher donor values, not the slice u=v=0, where the entire lane vanishes.
