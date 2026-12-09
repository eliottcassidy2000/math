# A base-five refinement with exact carry ideals and optimal phase cuts

December 9, 2026. Start with Eliott's two four-phase profiles (0,2) and (1,1), and the accompanying phase-cut criterion. This develops them as a phase-constrained DVR model, rather than assuming that all such toys are realized by an absolute arithmetic object. Earlier companion calculations: [Kummer overlaps and integral clocks](absolute_kummer_overlap_integral_clocks_20261209.md), [golden transport](golden_petersen_nemenyi_integral_pentagon_20261209.md), and the [Petersen holonomy detector](golden_petersen_foundations_and_holonomy_20261209.md).

## 1. Cut profile and the exact cumulative excess

At q clock phases, take equal-mass source and target multiplicities a_i,b_i. The entry for sending phase i to phase j is required to be divisible by 5^d on R=Z_5, where d is the least nonnegative clockwise distance. The model prices a step by one 5-adic valuation, not by the valuation of a specified tame extension uniformizer. Let Δ(c) be the prefix sum of a−b over phases 0,...,c−1, measured at the cut just before c. Then

    optimal load at cut c:  ℓ(c)=Δ(c)−min Δ;
    optimal determinant valuation:  W=Σ_c ℓ(c).

Indeed any bijection of phases produces nonnegative cut loads whose consecutive differences are a−b; all such loads differ by a common offset. At a minimizing cut, linearly order the circle from that cut. At each boundary there are enough available source slots for the target demand up to that point. Matching greedily produces the displayed loads and a monomial matrix realizing them. The determinant expansion gives the same lower bound for arbitrary admissible matrices. Extra zero minors or determinant cancellation cannot improve it. Multiplication of comparison matrices stays admissible: clockwise distances obey a triangle inequality.

For a composable path of profiles let Δ_e be each edge prefix imbalance (same cut labels) and let m_e=min Δ_e. Then

    compositional excess valuation = q ( min_c Σ_e Δ_e(c) − Σ_e m_e )
                                   = q min_c Σ_e ℓ_e(c).

The parenthesizations agree because actual matrices compose; arithmetic optimality is separate. A concatenation needs only its normalized cut load vector and accumulated excess. For two such blocks with vectors ℓ and k, take t=min_c(ℓ+k)(c), output ℓ+k−t and add q t to their accumulated excesses. This recursion is associative by direct calculation. It retains the exact determinant budget through an arbitrary tree of merges, not just a yes/no “cuts agree” bit. For four phases it needs four cut integers (one is zero), plus the accumulated wraps.

Four phases need a four-overlap joint check in general. Move a single marked bead clockwise one step at a time, making one full lap. Each edge has cost one and has only one nonoptimal cut, namely the boundary crossed by that step. Any three sets of minimizing cuts intersect; the four sets do not. The end bead equals the start, yet multiplication costs 5^4 and the direct optimum is the identity. This works for q phases, so q is the sharp certificate size for arbitrary families of cut sets in this model. Endpoint parity can hide even repetitions of this lap; integer crossing counts retain them.

## 2. A literal 625-ary base-five refinement

For A=(0,2), B=(1,1), both matchings have individual lengths 1 and 3. With q=4, the ordered cut load (cuts just before phases 0,1,2,3) is (1,2,0,1). One match wraps past the distinguished cut before phase 0. Its total determinant cost is four steps; the load is not a uniform full circuit (the one-bead example above is). The optimal diagonal matching can be represented by D=diag(5,5³) on labeled basis vectors. In phase-adapted arbitrary optimal maps the same Smith factors occur: factor 5 and 5³ out of the two source columns, leaving an invertible matrix. Thus the quotient is Z/5 plus Z/125, not Z/625; the determinant alone gives the order, not the structure.

Write two coordinates in blocks of four base-five digits. In each block, require that the first coordinate is divisible by 5 and the second by 125, reading those divisibilities *within that block*. Each block has 5³·5=625 allowed pairs out of 625². There are exactly 625^r allowed cylinder pairs through r blocks, of relative mass 625^(−r), and the compact limit has Hausdorff dimension 1 in the p-adic max metric. Proof of dimension: the cylinders at level r have radius 625^(−r); the uniform probability on allowed blocks assigns each such cylinder mass exactly its radius, giving both counting cover and mass-distribution bounds, with a bounded factor at intermediate depths. This is a self-similar set with 625 similitudes of ratio 1/625. It is *not* the image of repeatedly applying D to the same two whole p-adic coordinates: that is a nested linear subgroup tower with conditions concentrated at the low end.

This distinguishes a product of independent constraints from observing one constraint again. At a single new scale, write the lifting obstruction as an affine system on the fresh F_5 digits. If consistent and of rank h it keeps exactly 5^(−h); if inconsistent it keeps zero. Through a tower the factors multiply when the fresh conditional rank is fixed on every surviving branch. Equivalently, for linear conditions on a common digit vector one must count the rank of the stacked equations, not their raw number. A repeated rank-one obstruction keeps 1/5 once; new rank-one conditions on fresh digits keep 5^(−r). This is the precise extra hypothesis needed to iterate the user's dynamical one-fifth observation.

Survival density still does not certify individual descent. An explicit opposite case takes a fresh digit condition “digit = 1” at one position in every block: it has the same rank-one retention at each level but rules out every eventually-zero base-five address. Setting that digit to 0 instead allows all-zero tails. If a proposed recursive state compression is finite and exact, existence of a nonnegative-integer survivor is a finite graph question: find an admissible finite prefix reaching a state with an infinite zero-only path (a reachable zero-edge cycle). For positivity the prefix must contain a nonzero digit. The state must capture the actual lifted dynamics, not merely the conditional fraction.

## 3. Tensor refinement: retain only the branchwise carry

Take r tensor copies of the primitive marked comparison. For a binary address with j second choices the tensor comparison is multiplication by 5^(r+2j), with multiplicity binom(r,j). Source phases add modulo four; they are 0 and 2 equally often for r≥1. Every target address has phase r mod 4. Thus the cheapest direct phase exponent on that *same marked branch* is

    ρ_r(j) = (r+2j) mod 4, chosen in {0,1,2,3}.

The tensor comparison factors, branch by branch, into this optimal map followed by the integral carry 5^(4 floor((r+2j)/4)). No permutation of tensor addresses is needed. The element needed on each branch is therefore the least residue and the carry, not the raw layered matrix. The carry obeys the explicit addition rule: add two residues, replace by the remainder mod four, and add the quotient to the sum of the two prior carries. This is compatible with arbitrary brackets; throwing away the quotient is exactly what loses the excess.

| r | Tensor exponents with multiplicities | Cheapest phase exponents | Total valuation: tensor vs cheapest |
|---|---|---|---|
| 1 | 1,3 | 1,3 | 4 vs 4 |
| 2 | 2,4,4,6 | 2,0,0,2 | 16 vs 4 |
| 3 | 3,5 (three),7 (three),9 | four 1, four 3 | 48 vs 16 |

In general the totals are r·2^(r+1) for the tensor, versus 2^r for even r and 2^(r+1) for odd r. Hence depth two already has three extra wraps in its determinant, with branch excess exponents (0,4,4,4) in tensor order. This is an exact model in which apparently inevitable scale costs can be refactored without throwing out the actual excess module. The image fraction mod 5^s of either displayed diagonal comparison with exponents e_i is exactly 5^(−Σ_i min(s,e_i)), so the shallow fine-lift fractions can differ long before the determinant is visible. The digit-independent construction in §2 and tensor refinement here are two different towers; their measures cannot be swapped.

## 4. A scalar Frobenius lift with a nonreduced fiber can survive only by discarding directions

On a finite flat Z_5-domain, a ring endomorphism lifting Frobenius is injective on the generic number field and gives an automorphism of finite order on that field. The endomorphism therefore has finite order on the original ring; its reduction is invertible and Frobenius injectivity forces a reduced special fiber. The same conclusion holds for an injective endomorphism of a finite flat ring with finite étale generic fiber.

Without injectivity one can describe exactly what survives. If S is finite flat with finite étale generic fiber, the generic endomorphism monoid is finite (over an algebraic closure it acts on a finite set). A sufficiently high power e of the lift is idempotent, and may be chosen high enough that its reduction kills the entire nilradical of S/5S. Since S is flat, the idempotence holds integrally. The image eS is a direct summand over Z_5, its mod-5 algebra is the stabilized image of Frobenius and is reduced, and it is finite étale over Z_5. The last fact follows from finite flatness and Nakayama applied to differentials; the special fiber is finite separable. So a lift that exists by collapsing sheets cannot serve as an invertible transport on the full comparison lattice.

Example: the folded-golden order Z_5[H]/(H²−5H) has a Frobenius lift H↦0 (also H↦5), killing the nilpotent direction mod 5. Its generic algebra is a product, not a field. The lift does not preserve the essential rank-two branch operator. This reconciles finite flat domain rigidity with the existence of a Frobenius lift on some reducible models; it is not enough to ask whether a lift exists.

## 5. Next mathematical test on the arithmetic side

In [Scholze's flow proposal](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), geometric characteristic-five Frobenius does not demand a scalar Frobenius lift on a ramified finite domain. For candidate overlaps from actual arithmetic geometry, seek a cut-label comparison on the integral transport and then make two checks independently:

1. At each refinement determine whether a new lifting obstruction is independent, by its rank on the fresh jet space. Count conditional ranks, not repetitions of the coarse defect.
2. Compare accumulated optimal cut loads to the actual composite, keeping the excess as a filtered quotient, not only a valuation. In a genuinely marked diagonal tensor this is exactly the carry ideal above; for general matrices one must still construct compatible sublattices and check holonomy. A determinant cost cannot detect the involution in the Petersen example.

The model yields exact construction and counterexamples to automatic multiplication of defects. It does not provide a global arithmetic comparison, prove a positive orbit descends, or derive a height inequality.
