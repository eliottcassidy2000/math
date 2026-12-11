# The level-11 Frobenius branches have a projective cylinder kernel

2026-12-11. The [marked-square table](riemann_level11_joint_branch_lattice_square_law_20261211.md) reads the two local Frobenius eigenlines at the first digit. Here is their joint law at arbitrary depths. Once the first pair of directions is fixed, the same conditional kernel works in every determinant sector of that table. Distinct first directions have independent uniform tails; a repeated direction has a distance-weighted law rather than two independent tails. This is a law of étale Tate-module eigenlines, not of crystalline Hodge lines.

## Quadratic root kernel over an odd prime l

Put ν for the invariant probability on P¹(Q_l) under PGL₂(Z_l): its l+1 first-residue balls are equally likely, and each subsequent refinement has l equal children. Write d(x,y)=l^(−r(x,y)) for the chordal distance, where r is the number of initial projective digits the two lines share (r=0 for distinct first directions).

Take three Haar coefficients in Z_l of a homogeneous quadratic. Remove their common l-power (this leaves the roots unchanged). Conditional on two distinct rational roots, and ordering those roots by an independent fair coin, the exact density on P¹×P¹ relative to ν² is

    d(x,y)/Z_l,     Z_l=(l²+l+1)/(l+1)².

This is a degree-two projective instance of the root-density approach in [Caruso, *Where are the zeroes of a random p-adic polynomial?*](https://arxiv.org/abs/2110.03942). For completeness, any pair of first directions is contained in a projective chart whose excluded residue is different from both. In that chart the roots x,y lie in Z_l and the leading scalar u is a unit after making the form primitive. The map

    (u,x,y) ↦ (u, −u(x+y), uxy)

has absolute Jacobian |u²(x−y)|_l=|x−y|_l. Haar measure on primitive forms is invariant under integral changes of coordinates; the chart Lebesgue measures on Z_l differ from ν by the same constant factor on each chart. Integrating out the unit u and tossing a coin for the ordering gives density proportional to d. For independent ν points, Pr(r=0)=l/(l+1) and Pr(r=j)=(l−1)/[(l+1)l^j] for j≥1. Summing with the factor l^(−j) gives the displayed normalization. This reasoning also shows that conditional on the first unordered residue pair there is a universal kernel for any ensemble in which the residual primitive coefficients are fixed and the subsequent coefficient digits are Haar. The first residue restriction only changes the number of possible scalar unit residues u, a constant for that pair. If the input coefficient residue is zero and the divided coefficients are Haar, use the unconditional law after division.

For example, conditional on split, the probability of r≥j≥1 is l^(2−2j)/(l²+l+1). Conditional on a repeated first direction, it follows that the probability of j extra shared levels is l^(−2j). The repeated-root locus itself has probability zero here.

## Application to the three level-11 lattices

The exact [level-11 image](https://www.lmfdb.org/EllipticCurve/Q/11/a/3) as used in the marked-square paper gives Haar higher coefficients for the middle quadratic after its specified scaling. For the intermediate and deep sectors its restriction is on the first coefficient digits only. In the deep zero-form case division returns an unrestricted Haar quadratic. In the sector with p not 1 mod 5, divide the off-diagonal coefficients as in the marked-square note: for each fixed unit linear coefficient mod 5, the two other coefficients independently range with Haar higher digits in 5Z₅. This is the same root chart at the simple pair {0,∞}. Accordingly one can take any row of the first-direction table and refine it by the following exact rules:

- Distinct first directions: each root is independent uniform in its own first ball. A marked refinement of r levels on one branch and s on the other costs 5^(−r−s).
- Repeated first direction: give the two roots a random order; within their common first ball use uniform independent tails tilted by 5^(−j), where j is the remaining shared length. Its normalizer is 5/6. For specified disjoint depth-r subballs within the first ball, sharing e<r of those new digits, the ordered joint probability is (6/5)·5^(−2r−e). For a specified single depth-r subball containing **both** roots the probability is 5^(−3r). Summing over every such subball gives the invariant continuation probability 25^(−r).

Thus the chance both branches keep following some shared chain of r further edges in the repeated-direction case is 25^(−r), but the probability of following one particular prescribed chain is 125^(−r) in a fixed frame. For instance, among all good primes the left endpoint contributes 1/1488 of double directions in the marked-square table, and the conjugacy-invariant event “left double direction followed by at least r more shared steps” has density 1/(1488·25^r). The corresponding deep-sector conditional density is 5/(372·25^r). If a refined cylinder is not preserved by the actual image's conjugation action, its framed Haar probability should not be called a prime density. For invariant refinements, finite quotient Chebotarev and the null discriminant-zero locus justify the same limiting densities as in the marked-square note.

## Finite Jacobian cross-check

At modulus l^n, for a pair with v_l(x−y)=d<n/2 the ordered fiber of (x+y,xy) has exactly 2l^d elements. A candidate x' must satisfy (x'−x)(x'−y)=0 mod l^n, so it lies either in x+l^(n−d) or in y+l^(n−d), with the other candidate then determined by the sum. Enumerating all 625² pairs at l=5,n=4 gives 375,000 ordered tests in the indicated valuation range, all with that fiber size. This checks the local l^−d weighting independently of the first-direction table.
