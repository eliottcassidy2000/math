# The ordinary XOR median gate splits, with two independent defects

Work over any field in the ordinary finite-dimensional subspace model. Assume the median pair dimensions and inclusions of the [XOR gate](https://github.com/eliottcassidy2000/math/blob/3e7bc71a4abd27b8b765367acc1addb169637659/research/absolute-shtuka-source-xor-median-gate-rank-routing.md), normalized by ambient dimension d. Put A_i=U_i∩W and P_i=(U_i+W)/W. Then A_i+A_j=W and P_i∩P_j=0 for i≠j.

## The marked W seam can be split simultaneously

Write K=ker(⊕P_i→ΣP_i). Each coordinate projection K→P_i is injective: a relation supported on just the other two is zero. Choose any three linear lifts P_i→U_i. Summing the lifts on K produces a linear map K→W. Since ΣA_i=W, lift its negative to a map K→⊕A_i. For each i extend that component to all of P_i, using the injection K→P_i. Correct the original lifts by these maps. Their sum now vanishes on K, so they descend to one section of ΣP_i into the ambient space. Extend the section to the full quotient. In the resulting simultaneous decomposition every U_i is A_i⊕P_i and W is the first summand.

Thus even probes with arbitrary numbers of tied repeats and arbitrary coefficient columns split into two ordinary rank calculations, with W active on the entire inner side and zero on the outer side. This is a choice of coordinates, not the classical scalar law ruled out across all thresholds.

## The two losses determine the ordinary median chart

Three subspaces P_i with pairwise zero intersection are classified by their dimensions and the dimension k of K, up to labeled linear isomorphism and the ambient dimension. Indeed choose the three coordinate images of K as summands in the P_i; the single relation identifies them as the three standard directions in a sum of two k-dimensional spaces. Their complements are jointly independent and a remaining ambient complement may be appended. The inside triple has the dual description through the annihilators of A_i in W*. Consequently the two coordinates δ_out and δ_in of the linked gate completely determine the marked ordinary median chart up to isomorphism, hence all its tied probes. The rank-one join vs triangle inclusion-exclusion defect in the unsplit original U_i is exactly δ_out+δ_in.

Every rational pair in [0,1/8]² occurs as ordinary median pair data. In d=8 use W of dimension four. Inside pick three hyperplanes whose three annihilator lines either are independent or span a plane, realizing δ_in=0 or 1/8. Outside pick three distinct lines either independent or spanning a plane, realizing δ_out=0 or 1/8. Take U_i=A_i⊕P_i; all four combinations have identical unary and pair dimensions. Rational direct sums fill the square. This proves independence under just the ordinary median constraints, not under all source thresholds or axioms.
