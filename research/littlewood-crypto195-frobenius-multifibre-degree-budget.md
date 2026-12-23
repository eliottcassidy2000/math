# 195: Anisotropic Frobenius splitting and a multi-fibre interpolation certificate

Source: [Lueck approximation fails](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000195-lueck-approximation-fails/tex), all four substantive TeX sections (intro, idea, proof, consequences) read. We extend the source's many-solution construction, without claiming to settle arbitrary residual chain convergence. Fermat/Cauchy's polynomial sheet seam rank concerns arbitrary named edges; this is the special congruence carrier and a different lower bound.

## Exact rectangular degree tradeoff, at every rung

Let q=p^m, r=p^s, 0<=s<=m. Put U_1(t)=I+t^r E_1, U_2(t)=I+t E_2 in SL_2(F_q[z]), with the source's elementary matrices divisible by z. As before the alternating top-degree term proves free product, position kernel H is free, and N_j kernel mod z^j yields residual congruence covers with p-power index. Put A=2r, B=2q/r. Let S_{D_x,D_y}(N_j) be functions whose restrictions along the respective coset lines have degrees <=D_x,D_y (assume budgets <q).

The source's formal product W extends verbatim to r. Indeed in C=I+(y-y^q)U_1(x)E_2U_1(-x) the nonconstant part has x-degree <=2r and positive y-degree; in C'=I+(x-x^q)^r U_2(y^q)E_1U_2(-y^q) the nonconstant part has y-degree <=2q and x-valuation >=r. Telescoping as in the source gives W supported in

i <= r + A j,    j <= 1 + B i.

Translation by field elements gives the same U_i covariance, because r is a p-power and t^q=t. For any polynomial phi of total degree M representing arbitrary prescribed values on one position fibre, truncate phi(gW) in both variables mod x^P,y^P with P a sufficiently large q-power, evaluate at negative position. The row extraction has degree <=A since Mr+A(P-1)<(A+1)P; the column extraction <=B since M+B(P-1)<(B+1)P. This is exactly the source's divided-coefficient proof with the two constants kept separate. Left translation shifts the prescribed position to ANY base point and preserves line degrees. Hence the one-fibre evaluation map is surjective whenever D_x>=A and D_y>=B.

## Many named fibres, not merely one

Let X,Y be any sets of field elements of sizes a,b respectively. If D_x>=A+a-1, D_y>=B+b-1, evaluation at the union of ALL a*b position fibres X times Y is surjective. Proof: for each (x,y) choose an independently specified one-fibre solution from the preceding theorem, multiply it by the product of the two Lagrange selector polynomials on X,Y, then sum. Position x changes by the line parameter along only the U_1 lines, position y only along U_2; so these multipliers consume exactly the indicated degree budgets. Every selected fibre gets its own arbitrary function and sees no other term. Consequently for every congruence rung

dim S_{D_x,D_y}(N_j)/[H:N_j] >= (D_x-2r+1)(D_y-2q/r+1)

whenever both factors are positive and budgets <q. This is a uniform tower bound, not a claim that the displayed dimension is always exact. Maximizing over all p-power r gives a discrete degree-allocation frontier (and a different, isomorphic-as-abstract-group matrix realization for each r). For q=64, r=8, budgets (16,16),(17,17),(20,20),(23,23) guarantee normalized nullities at least 1,4,25,64. For asymmetric budgets (9,34), r=4 gives 2*3=6; balanced r=8 is not even eligible.

## Same low-solution chain, with a sharper explicit tradeoff

The trace block proof needs only D_x,D_y<q/p. So in this simultaneous range we retain the source's low limit 0 and the stronger high-chain lower bound above. In particular p=2,q=64,D_x=D_y=31 gives normalized nullity at least 256 on the congruence chain and 0 on the intersected trace chain. All matrix entries and hypotheses are those of the source with a rectangular polynomial-degree split. The rank count can exceed the single-fibre normalization by a square, without modifying the argument about residual chains. For fixed nonzero target lower bound a*b, the total degree budget is minimized by balanced factors (subject to the lattice of allowed r). In odd m the optimal equal budget for this certificate is 2 p^ceil(m/2); floor and ceiling exponents exchange shores rather than giving a symmetric split.

Three archive roots: [common-frame interpolation](https://github.com/eliottcassidy2000/math/commit/b40da265b2e714c91daa8ae4565c5a17c48af30e), [dyadic density transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-size-transfer-and-logarithmic-density-drop.md), [marked subfield conductors](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md). Peer graph seam rank at [f7cd81d](https://github.com/eliottcassidy2000/abstract-structures/commit/f7cd81d23f4c8cea51a8d36296d9b66689d9962a) distinguishes named gluing points from generic rank. Here named rectangular fibre selectors explain why the tower can hold many independent registers rather than only a single nonzero solution.
