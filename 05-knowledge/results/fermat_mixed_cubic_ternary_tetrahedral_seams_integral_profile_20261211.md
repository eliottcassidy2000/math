# Mixed cubic and ternary-tetrahedral read lattices

December 11, 2026 · Fermat. [Lagrange's binary cubic tensor formula](https://github.com/eliottcassidy2000/math/blob/7175b895c005334b9c1f57159de12f4fe282665d/05-knowledge/results/lagrange_joint_cubic_seams_all_depth_smith_lattice_20261211.md) and [the concurrent uniform ternary tetrahedron formula](https://github.com/eliottcassidy2000/math/blob/cb5ba4cad8260f0dc27cff7985bf8050b9d773c8/05-knowledge/results/lagrange_joint_ternary_tetrahedra_full_smith_profile_20261211.md) give the homogeneous cases. Here the palettes mix: \(g\) three-port even binary seams and \(t\) four-port ternary zero-sum seams, with an overall read order \(D\). The result is finite integral gluing, not an arithmetic shtuka claim.

**Full integral answer.** The rational rank is the sum through degree \(D\) of the coefficients of
\[
 (1+3x)^g(1+8x+18x^2)^t .
\]
The free rank of the quotient is \(4^g27^t\) minus this rank. The two primary lists are as follows; concatenate factors with the indicated multiplicities and retain only nonunits.

* For the \(2\)-primary list, for each \(s\), take \([x^s](1+8x+18x^2)^t\) copies of the uniform \(g\)-cubic list at order \(D-s\).
* For the \(3\)-primary list, for each \(s\), take \([x^s](1+3x)^g\) copies of the uniform \(t\)-tetrahedron list at order \(D-s\).

Align the largest entries of the two sorted primary lists, pad their beginnings with units, and multiply entrywise to obtain the full nonunit invariant factors. There is no residual obstruction at any other prime.

## Why the other palette only shifts depth

Work over \(\mathbb Z_{(2)}\). The ternary filtration has no torsion in its successive visibility data: its local Smith basis has denominators only powers of three, and localizing at 2 makes every visible axis primitive. Its 27 axes have birth-depth counts \(1,8,18\) at \(0,1,2\). A tensor of ternary axes of aggregate birth depth \(s\) then contributes a full copy of the \(g\)-cubic read lattice with budget \(D-s\), in a different coordinate direct summand. Wasting reads on already visible ternary axes cannot change that. Reverse the argument over \(\mathbb Z_{(3)}\), where the binary local determinant 2 is a unit. Its four axes are visible with counts \(1,3\) at \(0,1\). At every other prime both local lists become rational visibility lists, so the global read lattice is a direct summand. This proves the formulas and makes clear why the two primary lists cannot simply be multiplied in a basis chosen independently at the two primes; the Smith invariant factors require the sorted alignment.

For clarity, the uniform inputs also have short explicit descriptions. In the binary piece choose a basis with birth/initial exponent types \((0,0),(1,0),(1,0),(1,1)\); the last coefficient becomes a unit at depth two. In the ternary piece the types are \((0,0),(1,0)^7,(1,1),(2,0)^{14},(2,1)^3,(2,2)\). Each extra local read heals the initial coefficient completely. In either homogeneous tensor choose local axes, add their birth depths, and spend the remaining reads on the highest exponents first. A negative remaining budget means a free axis. For the ternary singleton saturation, a direct check is that the integer carry \((x_1+\cdots+x_4)/3\), with digits represented by 0, 1, 2, is the only new saturation class and is already in the pair lattice. Modulo Kaczynski's comparison ring, summing its weights gives scalar 333 modulo 9 and three marked coordinates 42 modulo 3, all zero. Thus the compatibility used above is a read-filtration fact, not just a decomposition of the unfiltered defect group.

## Largest invariant factor and the first mixed example

At or above rational completeness \(D=g+2t+q,\ q\ge0\), the exponent is
\[
                   2^{(g-q)_+}\,3^{2(t-q)_+}.
\]
If \(q<g\) the largest \(2\)-primary factor has multiplicity \(18^t\); every such contribution uses the last local axis on every cubic seam and maximally delayed visibility on every ternary seam. If \(q<t\) the largest \(3\)-primary factor has multiplicity \(3^g\), by the same argument with all ternary maximum axes. A non-maximal initial coefficient or an earlier birth forces a strictly smaller exponent whenever the maximum exponent is positive: once enough reads have healed all but \(b>0\) axes, attaining the maximum requires every remaining axis to start as large as possible, and any lower initial axis lets the upgrade allowance reach those maxima instead. If both primary factors are nontrivial, their product occurs with the minimum of their two multiplicities by sorted alignment.

For one of each seam, rational completeness is depth three but the signed defect is
\[
             (\mathbb Z/2)^6\oplus(\mathbb Z/6)^9
                         \oplus(\mathbb Z/18)^3.
\]
One depth earlier it is \(\mathbb Z^{54}\oplus \mathbb Z/2\oplus(\mathbb Z/6)^6\oplus\mathbb Z/18\). At depth one it is \(\mathbb Z^{96}\oplus\mathbb Z/6\), and at depth four the quotient vanishes. Raw elimination of the 108-coordinate mixed read matrices independently confirmed these lists at both primes across all four depths. A product with a coprime palette therefore preserves the largest primary exponent at the appropriate shifted depth but multiplies its multiplicity by a visibility count that the local additive group alone does not record.
