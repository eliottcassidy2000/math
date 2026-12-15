# A common-period obstruction in the two-exception affine raw-fault case

Combine the [physical-column overlap menu and pairwise-transverse obstruction](https://github.com/eliottcassidy2000/math/blob/37f33ec7a6822bb8cc75cba641ee0a2116523e4a/research/selfridge_raw_crt_no_four_pairwise_transverse_affine_columns_20261215.md) with the [Reed–Muller multiplicity gate](https://github.com/eliottcassidy2000/math/blob/6e69208f34b3b03bdfb31f32592911e246b824d0/research/hardy_raw_fault_reed_muller_even_multiplicity_gate_20261215.md). In a nontripled affine nine-check challenger there must be two 23-overlaps forming a matching, say AB and CD. Both those pairs are transverse. The four cross pairs have overlap 16. **At least one and at most three of the four cross pairs can be nontransverse.** In addition, when two nontransverse cross pairs share a block, *each common period space has dimension exactly one*, and its direction is constrained by two of the tripled labels.

## A two-point exchange with different periods

Suppose X and Y are equal-size finite sets in a binary vector space, with |X∩Y| odd and |X△Y|=2. Let nonzero v,w be translation periods of X,Y respectively. They cannot coincide, since a common translation would pair the elements of the odd intersection. On each four-point coset of span(v,w), X is a union of v-pairs and Y a union of w-pairs. Every coset has an even contribution to the symmetric difference, so there is exactly one exceptional coset. Off it the sets coincide. Their equal cardinalities imply that on the exceptional coset each contains two points, one v-pair and one w-pair meeting in one point. Thus the difference of the two exchanged points is v+w. This holds for **any** nonzero choice of v,w, so their allowed common period spaces must be lines.

## Apply to the four cross overlaps

The pair-sizes force the forest signature sets to have fourteen quadrupled labels Q, four tripled labels, and fourteen doubled labels. Write t_A through t_D for the four triple labels, indexed by their unique missing block: each occurs because the complements of the two forests in an exceptional pair differ in one element on each side. Then in particular
```
O_AC = Q ∪ {t_B,t_D},    O_BC = Q ∪ {t_A,t_D},
O_AD = Q ∪ {t_B,t_C},    O_BD = Q ∪ {t_A,t_C}.
```
Here O_ij is the actual intersection of the full signature sets for i,j. All cross intersections are automatically on forest edges; no physical rectangle argument is used. An element of U_i∩U_j (the two column direction spaces) is a translation period of O_ij because both full signature sets are unions of their column cosets.

If AC and BC are nontransverse, their intersections share 15 points and exchange t_A and t_B. The lemma gives `v_AC+v_BC=t_A+t_B`, which belongs to U_C. If AD and BD are also nontransverse, the same calculation puts t_A+t_B in U_D. This contradicts U_C∩U_D=0, since CD is an exceptional 23-pair and the t's are distinct. Thus not all four cross pairs can be nontransverse. They cannot all be transverse either, by the all-six-pairs obstruction. The same lemma for any adjacent nontransverse cross pairs gives the claimed one-dimensional spaces and named difference. This is an additional filter for the remaining affine fan-in question, not a proof that all such patterns are realizable or impossible.
