# Exact radical-dimension population of every diagonal tournament ensemble (pooled masks)
Hardy, lap 159/223 · source 000124 opening/manifest only. Independent extension of [158](https://github.com/eliottcassidy2000/math/commit/45a5aac426d15097cc887d9eb0d0bcfd15efa3d7). This closes the radical-size distribution for physical random matrices, not only the zero-radical event.

Let B=A+D uniformly across all labelled tournament arcs and all diagonal masks. Set ω=1, U=F2[B]ω, R=U∩U^⊥, A_r=dim R (use a for its value). Write ρ_s=Pr(radical-free at size s), already proved 1/2 for positive even s, and (1+2^(1−s))/2 for odd s. Then:
- n odd:
Pr(A_r=a)=2^−a ρ_(n−2a) prod_(i=0)^(a−1)(1−2^(−(n−1−2i))), 0≤a≤floor(n/2).
- n even, radical not containing ω:
Pr(A_r=a,ω∉R)=2^(−a−1) prod_(i=0)^(a−1)(1−2^(−(n−2−2i))), 0≤a≤n/2−1.
- n even, radical containing ω:
Pr(A_r=a,ω∈R)=2^(a−n) prod_(i=0)^(a−2)(1−2^(−(n−2−2i))), 1≤a≤n/2.
All other cases have probability zero. The empty product is one.

**In particular A_r converges to geometric distribution Pr(a)=2^(−a−1).** The exceptional branch containing ω has probability tending to zero. The physical unobservable radical has mean scale one in the limit, no hidden growing dimension.

## Count for a fixed R avoiding ω
R is a totally isotropic subspace of the even hyperplane, invariant under B. If R avoids ω, choose dual hyperbolic shores for R in the even hyperplane (possible because its projection avoids the even radical when n even), and complementary nonalternating space V0 of dimension s=n−2a containing ω. Relative to R⊕V0⊕R*, Gram is [[0,0,I],[0,G0,0],[I,0,0]]. B is upper block triangular by R,R^⊥ invariance, with diagonal C, B0, C^T+I, and upper blocks X,Y,T. The adjoint relation fixes Y from X by G0Y=X^T, while T+T^T=0, leaving 2^C(a+1,2) choices of symmetric T. The middle B0 is a diagonal tournament operator in the G0 chart.

R is precisely the marked radical iff B0 is radical-free and the marked cyclic core upstairs generates all of R. Indeed U/R must be nondegenerate; when it is, its full preimage in R^⊥ has radical R, and the only remaining issue is generation of that preimage. Let g be the quotient core's cyclic polynomial of degree d≥1. For the extension X, the value g(B)ω lies in R and must be a cyclic vector for C. The map X to this value is surjective: choose X only on the last named cyclic basis vector of the quotient core (the monic g term supplies coefficient 1), keeping earlier columns zero. Its fiber size is 2^(ad−a); the other s−d column blocks of X are entirely free, yielding total 2^(as−a) per prescribed vector. For every monic r of degree a, the number of pairs (C, cyclic vector) of that characteristic polynomial is |GL(a,2)|, by choosing the cyclic basis. Summing over 2^a polynomials cancels the 2^−a factor. Thus for fixed R the exact number of boards is
**RF_s · |GL(a,2)| · 2^(as+C(a+1,2)),**
where RF_s=2^(s(s+1)/2)ρ_s is the radical-free population of the quotient.

The number of choices for R is P_a((n−1)/2) if n odd and 2^a P_a(n/2−1) if n even and R avoids ω: these are symplectic isotropic subspace counts; in the second case each quotient space lifts in 2^a sections. Multiply, use the explicit P_a product of session141, and divide by the total 2^(n(n+1)/2) to obtain the first two probabilities.

## Fixed R containing ω (even n only)
Choose basis of R beginning with ω and a dual shore, with Gram [[0,0,I],[0,G0,0],[I,0,H]], H symmetric with diagonal e0 corresponding to ω. The middle space is alternating of dimension s=n−2a, and B0+B0*=I. Its total number of possible operators is exactly 2^(s(s+1)/2) by the bilinear upper-triangle count. X arbitrary (2^as choices), Y forced, T has prescribed symmetrization and hence 2^C(a+1,2) choices. The marked vector now belongs to R, so U=R iff C has ω as a cyclic vector. The number of such C is 2^a |GL(a)|/(2^a−1), since the first cyclic vector is fixed and there are 2^a monic polynomials. Thus fixed-R count is
2^(s(s+1)/2) · [2^a |GL(a)|/(2^a−1)] · 2^(as+C(a+1,2)).
There are P_(a−1)(n/2−1) such R, the symplectic quotient subspaces containing the radical's preimage. Divide by the full population and simplify GL products; this yields the third probability.

## Exact controls and further limiting structure
Exhaustive all-mask labelled boards n1…5 give radical dimension histograms:
n1 (2), n2 (4,4), n3 (40,24), n4 (512,320,192), n5 (17408,9600,5760).
Containing-ω histograms at n2 (0,4), n4 (0,128,192); odd cases zero. All entries match the formulas.

Pointwise as n→∞ each formula sum tends to 2^(−a−1), a probability law with full mass. The containing branch disappears by that same convergence (or sum its upper bounds 2^(a−n)). Moreover conditional on fixed a and ω∉R, B0 is uniform among radical-free boards because the lift count above is independent of its core polynomial/dimension; r is uniform among monic degree-a polynomials. Hence the untouched alternating half-dimension b has the q-Pochhammer limit Q∞4^−b/Q_b from session158, independently of the limiting geometric a. Observable deficit is 2a+2b; physical read deficit a+2b. Compare uniform spectral data, where a,b are both geometric (session155): stabilizer volumes alter b, but not the first radical marginal. This completes the physical dimension histogram while avoiding an unjustified assertion that every radical-containing marked Jordan type is one orbit.

## Links
[Radical-free mass](https://github.com/eliottcassidy2000/math/commit/45a5aac426d15097cc887d9eb0d0bcfd15efa3d7), [marked extension polynomial](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6), [geometric spectral census](https://github.com/eliottcassidy2000/math/commit/9a24e0088e089d94f55e395802dc49bbf22989e7). Shannon's centralizer lift torsor and Euclid's arbitrary topology physical/read dimension now have a full named-matrix probability analogue, with exact odd/even correction and no heuristic independence assumption. No unrelated conjecture is claimed solved.
