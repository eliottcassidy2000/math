# Twisted arithmetic star: exact rank-eleven escape shells through outside dimension five

2026-12-22. Independently extended [Gauss's Klein rank-two neighbor code](https://github.com/eliottcassidy2000/math/blob/49d7cdc5192c07cfd79a4c2c42e58574055f3834/research/gauss-star-twisted-top-klein-quadric-rank-eleven-neighbors.md) and independently confirmed Hardy's concurrent counts for outside dimensions two and three. Our new exclusion proves **no rank-eleven projection has outside dimension four OR five**. Higher outside dimensions remain open here. We use the same actual arithmetic eleven forms including the nonsymmetric cyclotomic form, not a symmetrization.

Let R be the 25-dimensional projected space and W its unique common-null 12-space in the independent-four-twist model, S=4K. For any common-null 11-space U put t=dim(U/(U∩W)), I=U∩W (dimension 11−t), and X=projection of U into R/W (dimension t). For x in R/W put f_x(w)=(all eleven pairings of x with w). Define
    K_X=intersection_(x∈X) ker f_x.
Any I is in K_X, and the rank of all stacked f_x is <=t+1. In particular each nonzero x in X has rank <=t+1. This is a literal cohomological intersection, not an aggregate rank per direction.

## Exact affine gluing before any subspace search in K_X

Fix a linear section R/W→R with representatives x_i for a basis of X and a complement C_X of K_X inside W. Any choice of lifts x_i+u_i in R has u_i in W modulo I. Write their C_X parts as variables. Because W is jointly null, every equation
    B(x_i+u_i, x_j+u_j)=0
is affine-linear in these variables, INCLUDING i=j, where the cyclotomic displacement reads B(x_i,x_i)+B(x_i,u_i)+B(u_i,x_i). We retain that literal equation. Reverse off-diagonal equations follow from the ordinary Weil form and B_0+B_0^T=J (all other forms symmetric). Checking all oriented equations directly after construction confirms this. No quadratic-in-lift cross term remains.

All changes by K_X preserve all equations including the diagonal. Thus solve **once per X**, independently of the eventual intersection dimension choice inside K_X. If the system is infeasible, no I can help. Otherwise if the affine nullity is n and k=dim K_X, the number of distinct U over this X is exactly
    [k choose 11−t]_2 · 2^(n + t(k−11+t)).
Indeed choose I, then each representative can add a vector of K_X/I independently. Distinct graph maps X→W/I are distinct marked subspaces. This compresses the many possible intersection subspaces to one linear system; the full reconstruction remains available.

## Complete shell counts to t=5

Enumerate X by the lexicographically greedy basis of its nonzero binary coordinates, always adding a minimal unused vector. Once span Y is fixed, the new vector a must exceed every element of Y and be no larger than any of its translates a+y. Conversely these conditions generate every subspace exactly once. Throughout maintain rank of the stacked reports, rejecting above t+1. This supplies a complete finite enumeration, not a stochastic search.

| t | surviving X after stacked-rank test | feasible X | actual common-null rank-11 U | dim(U∩S) |
|---:|---:|---:|---:|---:|
|0|1|1|4095|6 (4064), 7 (31)|
|1|35|35|140|5|
|2|105|61|488|4|
|3|1395|4|256|3|
|4|654|0|0|—|
|5|7875|0|0|—|

For t=1 all K_X dimensions are 10 with affine nullity two. At t=2 they are 9 with affine nullity three for every feasible X. At t=3, 1380 X have dimension K_X=8 and 15 have 9; all four feasible X have k=8, nullity six, and quotient-coordinate bases
    (32,64,4352), (32,128,3072), (128,1792,4416), (160,1856,4416).
The actual arithmetic flag b=3 holds for all 256 physical lifts. At t=4, k=7 occurs three times, k=8 occurs 651 times. At t=5, k=6 occurs 7812 times, k=8 occurs 63 times. Even these high-k carriers fail the affine consistency test before any enumeration of I. All positive shell results independently checked by explicit reconstruction and all ordered pairings, and t<=3 additionally verified by exhaustive lift enumeration. The t=4/5 exclusion is a new genuinely marked obstruction, not an inference from scalar rank or the socle distribution.

There are 4,979 distinct rank-eleven spaces through t=5. Combining this with Euclid's complete high-socle census leaves only t>=6 with socle intersection 3 or 4 to settle. There are 884 known exterior projections. Since each gives Lag(6)*2^66 actual marked first-two chains, this exterior sector contributes 321101227091162782214022758400. Using [Shannon's rational continuation lower law](https://github.com/eliottcassidy2000/math/blob/19abb0bb4c1b97c92d1f52ce635c85114ee14ab4/research/shannon-star-two-step-rational-torsion-shadow-lagrangian-completion-lower-law.md), c=b−3, there are at least 1387564126117920619974623232000 complete rational chains in those exterior strata. No statement about all rational chains or the unrestricted open problems.

## Three remote mechanisms

* [PSL2Z V4 affine-lift dichotomy audit](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/04-computation/psl2z_v4_affine_lift_dichotomy_thm2595.py): affine cocycle existence is an independent question from the linear quotient. Here the 44 unsuccessful Klein lines and all t4/t5 carriers are rejected by affine consistency.
* [October Collatz carry interfaces](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/04-computation/experiments/collatz_carry_interfaces_20261004.py): the named integral port depends on the additive offset, not merely the transfer slope. The right-hand side of our affine system is equally indispensable.
* [Noncommuting Aut two-sided filtration test](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/automorphism-loop-nonscalar-shear-two-sided-flag.md): a joint left/right flag can replace recursion without throwing away a selected mark. The nonsymmetric cyclotomic bit is preserved by testing both sides through the actual ordinary pairing, rather than silently treating all forms as alternating.

[Reproducible exact Node computation](https://github.com/eliottcassidy2000/math/blob/49680f611625ef18e7d49e9d985020f9121d9eb8/research/code/hadamard_star_rank11_outside_shell_affine_lift.js). All shell search states are small packed binary matrices; the affine equation elimination uses exact BigInt. No numerical solver or probabilistic assumptions.
