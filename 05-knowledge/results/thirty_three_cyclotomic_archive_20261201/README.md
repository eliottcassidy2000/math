# Thirty-three: a norm-one circle, two quintics, and several unrelated counts

**2026-12-01.** This traces the actual roles of 33 in the repo, and adds an exact bridge between the earlier 32/1024 field thread and the quadratic dynamical field \(\mathbb Q(\sqrt{33})\). The measure of a connection is the map or identity that survives, not the repetition of the numeral.

## 1. The exact bridge: 33 roots, two quintics, one quadratic field

Put \(K=\mathbb F_{32}\) and \(L=\mathbb F_{1024}\). The kernel of \(N_{L/K}\) has order \(33=2^5+1=3\cdot11\). Multiplication on the one-dimensional \(K\)-subspaces of \(L\) makes this cyclic group act regularly on the 33 points of \(\mathbb P^1(K)\): the kernel of the projective multiplication action is \(K^\times\cap\ker N\), which is trivial, and the sizes agree. The map \(u\mapsto u+u^{-1}\) is the trace on this group, since \(u^{32}=u^{-1}\). It identifies only inverse pairs (the roots of \(T^2-(u+u^{-1})T+1\)). Thus one fixed point \(1\) and sixteen inverse pairs give 17 different traces in \(K\).

Here is the exact finite-field split, reproduced by the replay over \(K=\mathbb F_2[t]/(t^5+t^2+1)\) and \(L=K[\omega]/(\omega^2+\omega+1)\):

| Multiplicative order | Number of elements in \(L\) | Distinct traces | Minimal polynomials of the traces over \(\mathbb F_2\) |
|---:|---:|---:|---|
| 1 | 1 | 1 | \(X\) |
| 3 | 2 | 1 | \(X+1\) |
| 11 | 10 | 5 | \(X^5+X^4+X^2+X+1\) |
| 33 | 20 | 10 | \(X^5+X^3+X^2+X+1\), \(X^5+X^4+X^3+X+1\) |

The full primitive roots of orders 11 and 33 first appear in degree ten over \(\mathbb F_2\), whereas their inverse traces first appear in degree five. This is an explicit instance of the repo's [quintic field and marked binary coordinates](../quintic_pollock_29_20261129/FIELD.md), not a claim about the same geometric abscissas. The explanation is \(2^5\equiv-1\bmod33\) and \(\operatorname{ord}_{33}(2)=10\). Similarly \(\operatorname{ord}_{11}(2)=10\).

**Why the two order-33 quintics belong to the field \(\mathbb Q(\sqrt{33})\).** On units modulo 33 define \(\chi(a)=(a/3)(a/11)\). Both factors at 2 are \(-1\), so \(\chi(2)=1\). As \(\varphi(33)=20\) and doubling has order ten, \(\ker\chi=\langle2\rangle\). The fixed quadratic field of this subgroup of \(\operatorname{Gal}(\mathbb Q(\zeta_{33})/\mathbb Q)\) is \(\mathbb Q(\sqrt{33})\). Indeed the Gauss sums for the two prime factors transform by the respective Legendre symbols and square to \(-3,-11\); their product transforms by \(\chi\) and squares to 33. Equivalently the composite quadratic Gauss sum has this sign up to choice of \(\sqrt{33}\).

Put \(\eta=\sum_{\chi(a)=1}\zeta_{33}^a\), summing over units. The two periods sum to \(\mu(33)=1\) and differ by a sign of \(\sqrt{33}\), so \(\eta^2-\eta-8=0\). On primitive inverse pairs the same coset gives five numbers \(\zeta^a+\zeta^{-a}\). Their exact minimal polynomial over this quadratic field is
\[
 F_\eta(X)=X^5-\eta X^4-X^3+(3+3\eta)X^2-(5+2\eta)X+1 .
\]
The other coset gives \(F_{1-\eta}\). To compute these coefficients, multiply the five linear factors in \(\mathbb Z[z]/(\Phi_{33}(z))\), using \(\Phi_{33}(z)=\Phi_{11}(z^3)/\Phi_{11}(z)\), and express each coefficient in the basis \(1,\eta\); the replay does the entire polynomial calculation. The five inverse pairs form a single orbit under \(\ker\chi/\{\pm1\}\), proving irreducibility over the quadratic subfield. Reducing \(\eta^2-\eta-8\) modulo 2 gives two roots \(0,1\); the respective reductions of \(F_\eta\) are **exactly the two finite-field quintics in the last row**. Thus it is the same arithmetic splitting, seen over the two primes above 2, not a matching of two lists by size.

## 2. The earlier \(-71/48\) six-cycle uses that very field

The known [quadratic six-cycle](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5824B91D481A3F10535DBB65EE28F7CD/S1461157000000644a.pdf/div-class-title-rational-6-cycles-under-iteration-of-quadratic-polynomials-div.pdf) for \(x\mapsto x^2-71/48\) has points \((a+b\sqrt{33})/12\), with successive pairs
\[
 (-12,1),\ (-3,-2),\ (-6,1),\ (-12,-1),\ (-3,2),\ (-6,-1).
\]
Direct substitution verifies the period. Quadratic conjugation is the three-step shift and the three rational traces are \(-2,-1/2,-1\). So the field from the old Poonen/Morton and matching-pentagon conversation is exactly the quadratic field mediating the finite-field quintics in §1. But the two operations are different: characteristic-zero conjugation swaps the two primitive period factors, while finite-field inversion exchanges the two members of a pair *inside* a Frobenius orbit. The six-cycle points also have denominators divisible by 2; there is no claimed direct mod-2 reduction of the six-cycle onto the torus.

## 3. Why root eight first occurs at square-sum order 33

The [square-sum circuit session](../quintic_pollock_29_20261129/CIRCUITS.md) finds the first occurrence of root \(k\) at \(n=\lfloor k^2/2\rfloor+1\). This follows by minimizing the larger of two distinct positive sites with sum \(k^2\). Root eight first appears as the edge \(31\!-\!33\), and the actual new hexagon
\[
 33,31,18,7,9,16,33
\]
has square roots \(8,7,5,4,5,7\) around it and therefore parity readout \(e_8+e_4\).

The equality with a projective line order is systematic, not a one-off: the birth order of any dyadic root \(2^j\) is \(2^{2j-1}+1\), the size of a projective line and its regular norm-one group over \(\mathbb F_{2^{2j-1}}\). The first orders for roots 4, 8 and 16 are \(9,33,129\) respectively. This is an exact family of shared thresholds, **not** a graph isomorphism sending square-sum edges to torus translates. The independent finite-field and square-sum computations use different coordinates.

The same [square-circuit/quintic session](../quintic_pollock_29_20261129/README.md) also records a six-vertex tournament height 33 among its circuit-bit outputs. A separate replay gives an explicit six-vertex witness with out-neighbor masks \((48,9,3,5,14,30)\). That 33 is a path count; it is neither a graph order nor a torus cardinality.

## 4. The three Moore roles are different

* **33 available sixth centers.** In the [Lonely Runner-style cap ledger](../lonely_runner_moore_cap_covering_20261201/README.md), fixing five of 58 leaves 53 possible sixth labels, and only \(15+b\le20\) can be blocked by a matching witness. That gives 33 as a lower bound, not as an exact count of choices or an invariant marking.
* **33 forced directions, paired with 22.** The [branch-rank result](../moore57_branch_rank_and_binary_code_20261201/README.md) gives at least \(31\cdot55-1672=33\) negative-eigenvalue directions supported on any 31 branches, and at least \(27\cdot55-1463=22\) positive directions on any 27. These first nonzero guarantees add to 55 because \(31+27=58=57+1\) and \(1672+1463=57\cdot55\). Thus **22 and 33 are complementary rounding deficits of a single branch width**. The fractional crossings are 26.6 and 30.4 branch widths. This does not identify the two kernels on different cuts or make either lower bound an equality.
* **Branch address 33.** The earlier [55–13–33 synchronized repair](../moore57_quadratic_tensors_20261125/55-13-33-SYNCHRONIZED-REPAIRS.md) found a physical three-coordinate obstruction. There 13 and 33 are the two names of missing rows; the result is that all pairwise projections pass while the full triple fails. Unlike the rounding deficits, these address numerals do not survive relabeling.

## 5. Other archive appearances, with their limits

* **Lonely Runner denominators.** The [primitive covering study](https://github.com/eliottcassidy2000/math/commit/4f75802785a8edda442a52c928661392060061b2) records \(4/33\) in its nine-slot table, and the [odd composite clearing session](https://github.com/eliottcassidy2000/math/commit/fc701c20de5b741b18399f98b6fe15a446ad83a3) treats 33 alongside 35 and 39. Here \(3\cdot11\) matters because the composite residue ring has nonunits; \(\varphi(33)=20\) rather than 32. The doubling orbit of size ten and its other coset are exact unit data that can also be used to organize a modular search. No bounded denominator claim or Lonely Runner proof is inferred.
* **Ramanujan periods, 33 parameters.** The [pre-registered CM experiment](https://github.com/eliottcassidy2000/math/commit/91c22f341d213f34cbbe583bf12301213487d09e) reports third-order Lucas-block agreement at every one of 908 tested ordinary prime instances across 33 parameters. That 33 is an indexed parameter count, not a field degree or a theorem for untested primes.
* **Program compression.** The [LEGENDREGAME session](https://github.com/eliottcassidy2000/math/commit/7c3ca7617c90d52d9ed0d633d71683fc1ed9962c) records a 33-fraction FRACTRAN program intended to halt on a counterexample to Legendre's prime-between-squares conjecture. The [control run](https://github.com/eliottcassidy2000/math/commit/910ce37a99b2413237eab0cdc575b7457d882936) distinguishes its corrected test harness from the initial faulty one. Here 33 is a program length, not evidence for the conjecture.
* **A separate exact-target benchmark.** [Booker's sum of three integer cubes equal to 33](https://arxiv.org/abs/1903.04284) is checked by BigInt in the replay. It is a useful comparator for the repo's local-versus-absolute target theme: passing the mod-9 test is cheap, and finding the actual integral witness was another problem. Signed cubes are not Pollock's positive tetrahedral summands.

Run `node replay.js` for the field factors, exact period polynomial, orbit exchange, square-sum hexagon, tournament count, Moore rounding identities and signed cube witness.
