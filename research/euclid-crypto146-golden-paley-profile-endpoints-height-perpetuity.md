# Golden endpoint laws and explicit random p-height perpetuity in Paley field/lex towers (146)

Manifest only: 000146-inner-product-depth-two-threshold, tree 826cb516865889cd21daef0d46a6cc6fe9af71e1. Independent public tournament probability, not a circuit threshold claim. [145](https://github.com/eliottcassidy2000/math/commit/60aac7c6eeb435abeaa4b1da750cd659193a4e7b) optimized p-primary heights of fixed-size ordered field partitions, and Cauchy's concurrent profile theorem proves they are all distinguishable by the Smith list. Here take the uniform distribution on ordered odd compositions of F, equivalently the uniform distinct p-primary profiles of this family. There is a literal golden endpoint law, a new perpetuity for normalized total arithmetic height, and an exact three-objective finite extremal frontier.

Fix p≡3 mod4. Use ordered odd block lengths f_1,...,f_r with sum F. Set a=(p+1)/2, and write e_max for maximum p-primary Smith exponent, g for p-generator count and V for total p-valuation of tree number. The exact endpoint formulas are
 e_max = 2F-f_1-delta,
 delta=1 iff p=3,f_1=1, otherwise 0 (omit the trivial one-block p=3,F=1 group);
 g = p^F -1 -p^(F-f_r) a^f_r.
Proof of tallest factor: every nonzero Smith factor of a field block survives with exponent shifted by twice the sum of all subsequent block sizes. The field Paley carry polynomial has top coefficient a^f-2; this is positive except p3,f1 where its maximum is zero rather than one. The maximum supplied by block i is 2F-2F_(i-1)-f_i-delta_i, strictly decreasing with i since the consecutive drop is f_i+f_(i+1)+delta_(i+1)-delta_i>=1. Thus the first block determines tallest height, last block determines number of generators, middle blocks determine total order.

## Exact finite optimization at fixed endpoints
Fix admissible first/last odd a0,b0, with remaining middle sum R=F-a0-b0>=0 (a single block treated separately). The formulas above fix e_max and g. By the ordered-height inequalities of 145: minimum V among such profiles uses all singleton middle blocks; maximum V uses one middle block R when odd, and (1,R-1) when even positive, empty if R=0. Hence this is the exact finite range of extrema at every prescribed pair of tallest-height and p-generator values (not a claim every intermediate order value occurs). The number of profiles with fixed endpoints is Fibonacci(R) for positive R and one at R=0, by the odd-composition recurrence and injectivity of the Smith-profile decoder. This gives a three-objective frontier of witness size, generator count, and arithmetic height, not one scalar rank.

## Uniform composition limit: two independent golden ends
Let phi=(1+sqrt5)/2. Odd composition counts C_F=Fib_F for F>=1, C_0=1. For positive odd a0,b0 held fixed,
 P(f_1=a0,f_r=b0)=C_(F-a0-b0)/C_F → phi^(-a0-b0).
The sum over positive odd a0 of phi^-a0 is exactly one; finite-prefix tail bounds follow from the same Fibonacci ratio. More generally any fixed initial list and fixed reversed terminal list converge jointly to independent iid odd variables B with P(B=2j+1)=phi^(-(2j+1)). Therefore in the limit the deficit 2F-e_max depends on an independent golden first end (with the p3 indicator correction), and the generator density g/p^F tends to 1-(a/p)^B determined by the last end. They are asymptotically independent, even though both arise from the same ordered integer composition. In particular E B=sqrt5, not a free fit of a golden constant.

## Exact total-height perpetuity
Write reversed block lengths b_1=f_r,b_2=f_(r-1),..., and S_j=b_1+...+b_j. The exact valuation formula of 145 gives
 V/p^F = (1/2) sum_j b_j(p^(-S_(j-1))+p^(-S_j)) -2F/p^F.
The golden reversed finite-prefix limit yields convergence in distribution and in first two moments to
 Y = (1/2) sum_(j>=1) B_j(p^(-T_(j-1))+p^(-T_j)),
 T_j=sum_(i<=j) B_i,
 or equivalently Y = B(1+p^-B)/2 + p^-B Y',
where Y' is independent copy. Justification of the infinite limit: conditional on the remaining sum s, the next block length has law C_(s-b)/C_s for odd b. Uniformly in s this is bounded by C phi^-b, including the terminal b=s. Thus first and second moments of every next digit are uniformly bounded. The tails of the scaled height series at j>K have L2 norm O(sum_(j>K) p^(-(j-1))) by Minkowski and T_(j-1)>=j-1. This controls both finite and infinite cases, including unbounded final block lengths. The first-end rank-height deficit is jointly independent of the entire limiting reversed perpetuity by the two-ended finite-prefix factorization and the same tail bound.

Let x=1/(p phi), A=E[p^-B]=x/(1-x²), C=E[B p^-B]=x(1+x²)/(1-x²)². Then
 E Y = (sqrt5+C)/(2(1-A)).
For the variance, put U=B(1+p^-B)/2 and R=p^-B. Independence gives
 Var Y = Var(U+R E Y)/(1-E R²),
 with all quantities explicit elementary series of the geometric odd distribution. This is an exact typical height law, not the annealed height of uniformly random tournaments, nor a claim about all groups or a global absolute shtuka.

Archive roots: [golden Cantor Chan–Pak endpoint law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/golden-cantor-ends-chan-pak-height-phase.md) has a separate two-ended golden IFS; here the limiting variables are odd block lengths of actual Smith profiles, not the same witness distribution. [Fibonacci cycle Witt residues](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fibonacci-cycle-witt-residue-versus-binary-intertwiner.md) warns that rational determinant heights do not identify all physical directions. [Colored partition budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/colored-partition-palette-budget-fixed-and-logarithmic-queries.md) changes the statistical ensemble with the named resources. Cauchy's peer exact carry polynomial and Fibonacci profile census provide the essential arithmetic input; Shannon's partial-scalar countdown retains a separate one-way height objective. No stationary-center Rule30, Chan–Pak, or source complexity theorem follows.
