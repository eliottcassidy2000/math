# One-prime ray fields of every cyclic degree escape finite toric twists

The [diagonal inertia obstruction for power-map tori](https://github.com/eliottcassidy2000/math/blob/f9db55656396d2f0f01040b3dc16a96965b85aa2/05-knowledge/results/fermat_lambda_toric_periodic_hilbert12_ramification_obstruction_20261210.md) already gives infinitely many missing quadratic fields. In fact every cyclic degree can be prescribed, with clean single-prime ramification, and the choices are jointly independent.

**Theorem.** Let K≠Q be a number field, L/Q any fixed finite extension containing K, and (m_i) any sequence of integers at least two. There are cyclic extensions E_i/K of degree m_i, each totally and tamely ramified at exactly one finite prime P_i and unramified at every other finite prime. The rational primes under the P_i are distinct and split completely in L. For every finite set J,

    [L·Q^ab·Π_(i∈J)E_i : L·Q^ab] = Π_(i∈J)m_i,

where Π on fields denotes their compositum. In particular the missing abelian Galois group over K^ab∩(L·Q^ab) surjects continuously onto an infinite product of cyclic groups of arbitrarily specified orders. The case of a sequence containing each prime power infinitely often is allowed.

## Construct one single-prime field of degree m

Fix generators of O_K^× (including torsion). Write the ideal class group as a direct product of cyclic groups with generators represented by integral ideals a_j of orders d_j. Choose α_j∈K^× with a_j^(d_j)=(α_j). Take a finite Galois extension of Q containing L, K, μ_m and m-th roots of every unit generator and every α_j. By Chebotarev choose an odd rational prime p splitting completely in this auxiliary extension, avoiding m and the finite supports of the fixed ideals and elements. Choose any P|p of K.

In the finite residue field O_K/P=F_p the units and all α_j are m-th powers, and m|p−1. The cyclic group F_p^× has a quotient of order m which is therefore trivial on both kinds of residues. Use the usual [ray-class exact sequence and class field correspondence](https://www.jmilne.org/math/CourseNotes/cft.html) for the finite modulus P:

    O_K^× → F_p^× → Cl_P(K) → Cl(K) → 1.

The local quotient character descends to the inertia subgroup I=im(F_p^×). It extends to a homomorphism Cl_P(K)→C_m which is zero on the ray classes of a_j. To check this explicitly, these lifts and I generate the ray class group. Any relation in their images in Cl(K) has each generator exponent a multiple of d_j, since the chosen class generators form a direct product. Reducing each d_j-th power replaces it by the local image of α_j (up to conventionally irrelevant inversion); this has trivial character. Thus the prescribed character is well-defined, and it is surjective already on I.

Its class field E/K is cyclic of degree m, with full inertia at P and no other ramified finite prime because the modulus is P. It is tame since p∤m. Using only a finite modulus also introduces no ramification at real places. The augmentation of the splitting field was essential: killing unit residues alone need not allow a local quotient to extend across class-group relations.

## Independence and the toric consequence

Repeat this construction for the chosen orders, selecting distinct p_i. The extensions are linearly disjoint in any finite subset: a nontrivial quotient of the i-th cyclic factor is still ramified at P_i, whereas the compositum of all other factors is unramified there. Consequently the Galois group of a finite compositum over K is the direct product of the cyclic factors.

Every nontrivial Galois subextension of such a compositum is ramified at some P_i, because the images of the factor inertia groups generate the entire quotient. It is unramified at every other prime of K above the same p_i. There is at least one such prime, since p_i splits in K and K≠Q.

After enlarging the original L to a Galois extension over Q, inertia in L·Q^ab is diagonal at all the primes above a rational prime splitting in L, as proved in the original obstruction. Thus no nontrivial subextension just described lies in L·Q^ab. This proves the degree product. Taking inverse limits gives the asserted quotient. Since the statement holds after enlargement of L, it also holds for the original field.

The conclusion strengthens the obstruction for finitely split power-map tori, whose periodic point fields are cyclotomic after the fixed splitting field. It also clarifies what a non-toric construction must supply: independent asymmetric tame inertia of every cyclic order, not just a quadratic asymmetry. It does not obstruct general Λ-schemes or solve the Hilbert-12 catalogue question.
