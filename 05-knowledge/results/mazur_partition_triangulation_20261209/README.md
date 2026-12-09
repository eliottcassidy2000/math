# Triangulating Mazur’s fifteen: which splits share a mechanism?

**Proved here:** the ten larger marked families have a common modular-index law linking K3 realizability and the actual family counting exponent; this explains, rather than merely notes, their overlap with the archived PPVW heuristic. The 2-primary/odd-primary split is an exact nested table. And two older Petersen marking systems have a sharp common relabeling cost: keep the two arithmetic stars and pentagon, and the odd star must miss one label while the specified E6 cut must miss two. Both minima are attained simultaneously.

Write \(C_j=\mathbb Z/j\), \(D_j=C_2\times C_j\). Here “the fifteen” always means the types in [Mazur’s rational torsion theorem](https://www.numdam.org/item/PMIHES_1977__47__33_0.pdf), not the Ogg primes, geometric Jacobian 2-torsion points, or fifteen group elements.

## 1. Archive map: seven readings that should not be collapsed

| Split | What really defines it | Archive line |
|---|---|---|
| \(11+4\): cyclic/noncyclic | One invariant factor versus two. The small invariant factor divides 2 by the Weil pairing over \(\mathbb Q\); the two genus-zero marked modular families give precisely Mazur’s list. | [Integral torsion and the 3→5 chart](../absolute_mazur_joint_defect_petersen_20261209/README.md) |
| \(5+10\): odd/even | Whether \(E(\mathbb Q)\) has a rational point of order 2. This survives rational isogeny and is the reason the rank question reduces to seeds \(1,C_2\) in the archived rank-preserving reduction. | [Two isogeny seeds](../mazur_rank_seed_hyperelliptic_20261130/README.md) and [classified isogeny-torsion graphs](https://arxiv.org/abs/2001.05616) |
| \(5+6+4\): \(2\)-rank \(0,1,2\) | The two-primary Smith shape refines parity; it distinguishes even cyclic from noncyclic. A nonconstant quadratic twist of a constant curve over \(\mathbb Q(t)\) keeps exactly \(E(\mathbb Q)[2]\), so this reading has an arithmetic meaning separate from the isogeny quotient. | [Iso­geny and twist reduction](../mazur_rank_seed_hyperelliptic_20261130/README.md), [binary five-grid](../moore_nested_torsion_list_codec_20261201/README.md) |
| \(11+4\): complex K3 allowed/excluded | Whether the group occurs as the torsion of a complex elliptic K3 with section. The forbidden four are \(C_9,C_{10},C_{12},D_8\), **not** the four noncyclic groups. Their intersection is only \(D_8\). | [11+4 K3 sidecar](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md), [Shimada](https://arxiv.org/abs/math/0505140) |
| \(2+3+10\): PPVW baskets | The two older threshold labels \(1,C_4\), the triple \(C_2,C_3,D_2\), and the ten remaining types. The last ten refine as \(3+3+4\) by thresholds \(5,3,2\). These are model thresholds, not individual rank caps or current records. | [PPVW partition and square-sum construction](../torsion_thresholds_square_sum_20261129/README.md), [original PPVW](https://ems.press/journals/jems/articles/16228) |
| Nine probe classes: six pairs and three singletons | The archived local supersingular tests read whether \(|T|\mid p+1\); the modulus is even. They forget invariant factors and can forget one factor of 2. | [Ogg probes](../ramanujan_ogg_torsion_flags_20261203/README.md), [physical cube cuts](../cube_ogg_torsion_cut_code_20261203/README.md) |
| Overlapping pentads and a \(9+6\) cut | Small order, K3 exclusion, and noncyclic type, each marked as in the earlier pentads; the E6/E7 cut is instead a genus-two quadratic-refinement model. These are not independent arithmetic partitions on the same unlabeled graph. | [Three arithmetic pentads](../moore_mazur_contacts_20261129/TORSION.md), [E7 and genus-two pairing](../mazur_two_sectors_e7_genus2_20261130/README.md) |

The first two \(11+4\) partitions have joint sizes \(8,3,3,1\) (cyclic/K3-allowed, cyclic/K3-excluded, noncyclic/K3-allowed, noncyclic/K3-excluded). The PPVW \(2+3\) union is exactly the small-order pentad \(\{1,C_2,C_3,C_4,D_2\}\). These are label-level statements; the mechanism for the last PPVW basket is below.

## 2. The actual common invariant: degree of the Hodge line

For the ten types outside the small-order pentad take their modular curves with the group marked, not quotienting to a cyclic-isogeny condition. They are genus-zero curves. Their modular groups are \(\Gamma_1(N)\) for the cyclic types, or \(\Gamma_1(N)\cap\Gamma(2)\) for \(D_N\). Their projective indices \(\mu\) were computed from the cusps in the [genus-boundary note](../absolute_mazur_joint_defect_petersen_20261209/README.md). On these ten markings the universal elliptic surface is semistable and
\[
 \deg\omega = \chi(\mathcal O)=\mu/12 .
\]
Indeed the marked smooth problem is fine and the cusp stabilizer lifts to a positive unipotent of its projective width. For \(N\ge5\) a negative translation in the lift would need \(N\mid4\) (compare the two diagonal entries after conjugation), impossible. The remaining relevant case \(D_4\) rules it out too: the mod-2 condition forces width even, and a negative diagonal congruence mod 4 would then require both primitive first-column entries odd and width \(2\bmod4\); the lower-left entry would be \(2\bmod4\), disallowed. Thus cusp width \(w\) contributes a type \(I_w\) fiber, with Euler number \(w\). Widths sum to the index; Noether’s formula for a minimal elliptic surface yields the displayed identity. Compare [Shioda's modular elliptic surfaces](https://doi.org/10.2969/jmsj/02410020).

| Types | \(\mu\) | \(\deg\omega\) | Degree of map required from a K3 base | Height denominator \(d_T\) | Archived PPVW threshold |
|---|---:|---:|---:|---:|---:|
| \(C_5,C_6,D_4\) | 12 | 1 | 2 | 6 | 5 |
| \(C_7,C_8,D_6\) | 24 | 2 | 1 | 12 | 3 |
| \(C_9,C_{10}\) | 36 | 3 | impossible | 18 | 2 |
| \(C_{12},D_8\) | 48 | 4 | impossible | 24 | 2 |

**K3 interpretation.** A K3 elliptic surface with the indicated global marking must be a generic pullback of the fine universal family along the classifying map from its base \(\mathbb P^1\). A constant map would give a constant elliptic curve over the base function field, because the marking removes automorphisms and hence twists. Thus the map is nonconstant. The minimal regular pullback of semistable fibers multiplies their widths by ramification indices, so its Hodge degree is \(\deg(f)\mu/12\). A K3 needs Hodge degree 2. The required degrees in the table follow, excluding all four last-row types even as subgroups of the generic torsion of a K3.

The first two rows really can occur *with exact torsion*. The universal generic torsion is the invariant subgroup of the two-dimensional divisible lattice under its monodromy. The shears \(T,U_N=\left(\begin{smallmatrix}1&0\\N&1\end{smallmatrix}\right)\), or \(T^2,U_N\) in the second family, force exactly the two indicated invariant factors, and the whole marked group fixes those points. For the degree-two base change in the first row, choose its branch points at smooth fibers. After deleting those points, this is a double cover with a branch loop swapping the two sheets. That loop becomes trivial after filling the deleted smooth point downstairs. Hence the image of the upstairs fundamental group onto the original smooth modular base is surjective: one can adjust the lift of any loop by the branch loop. The monodromy invariants, thus the exact torsion, are unchanged. The pulled-back minimal surface has Hodge degree 2, trivial canonical line and \(q=0\), so is K3. In the second row the universal surface itself does the job. For the remaining small-order pentad use [Shimada’s classification](https://arxiv.org/abs/math/0505140), rather than assuming the fine semistable formula applies there.

**Counting interpretation.** Write \(h=\deg\omega\). The universal Weierstrass coefficients have degrees \(4h,6h\) as homogeneous forms on \(\mathbb P^1\). The semistable family has no simultaneous vanishing of the two coefficients; equivalently no cusp has both \(c_4,c_6=0\). With primitive rational parameter coordinates \((u,v)\), the naive height is therefore comparable to \(\max(|u|,|v|)^{12h}\): compactness gives the real comparison, and a homogeneous resultant identity bounds any common finite scaling factors on primitive parameter pairs. There are on order \(H^{2/(12h)}\) such parameters at naive height \(H\), with bounded multiplicity when forgetting a finite torsion marking. Strictly larger markings give smaller exponents (or none), so these are the denominators \(d_T=6h=\mu/2\) for the indicated exact families; they agree with the [Harron–Snowden table](https://math.hawaii.edu/~rharron/research/Harron-Snowden.pdf#page=4). Thus the **archived** PPVW expression \(1+\lfloor24/d_T\rfloor\) is \(1+\lfloor48/\mu\rfloor\) on precisely these ten types. This gives a reason the same four types land in its lowest basket and outside K3. It proves neither that heuristic nor any bound on ranks. The four split again as degree-\(3\) versus degree-\(4\) Hodge lines, a distinction that PPVW's rounding erases.

## 3. The arithmetic overlap table is a nested coupling, not a Cartesian product

Write a type as its 2-primary group \(A\) and its odd cyclic part \(C_m\). The complete compatibility table is:

| \(A\) | Allowed odd \(m\) |
|---|---|
| trivial | \(1,3,5,7,9\) |
| \(C_2\) | \(1,3,5\) |
| \(C_4\) or \(D_2\) | \(1,3\) |
| \(C_8,D_4,D_8\) | \(1\) |

This is a Ferrers diagram with row lengths \(5,3,2,2,1,1,1\) and column lengths \(7,4,2,1,1\). Those are two genuinely distinct partitions. Repeated rows are precisely the types of \(2\)-primary structure that this particular overlap forgets; \(7\) and \(9\) are the repeated odd columns. The \(0/1\) incidence matrix has rank four over every field: four distinct nested nonempty row supports give independent difference rows with disjoint nonempty supports, and the repeated rows add none. It is lossless to keep the individual primary factors **and** their compatibility node; merely giving all primary factors independently includes forbidden combos.

The subgroup order gives another geometric boundary: the six maximal types under embedding are \(C_7,C_9,C_{10},C_{12},D_6,D_8\). Four are precisely the K3 exclusions; the two compatible maximal types are \(C_7,D_6\), both in the \(\mu=24\) row. Thus K3 compatibility makes a downward-closed subset, but is a stricter test than being a maximal rational type.

For the divisibility probes of the [Ogg atlas](../ramanujan_ogg_torsion_flags_20261203/README.md), \(p+1\) is even, so the readout only depends on \(\operatorname{lcm}(2,|T|)\). The exact groups of labels are:
\[
 (1,C_2),\ (C_3,C_6),\ (C_4,D_2),\ (C_5,C_{10}),\
 (C_8,D_4),\ (C_{12},D_6);\quad C_7,\ C_9,\ D_8 .
\]
The archived prime bank realizes all nine readings. The one bit “even cyclic” splits all six doubletons; a K3 bit alone splits only \(C_5/C_{10}\) and \(C_{12}/D_6\). This explains exactly why the K3, odd/even, and Ogg partitions cannot stand in for each other. Here supersingular probes concern existence in selected local models, not Frobenius returns of one fixed rational curve.

## 4. A sharp cost for merging two historical geometric pictures

Use the earlier [three pentads](../moore_mazur_contacts_20261129/TORSION.md). \(B=\{1,C_9,C_{10},C_{12},D_8\}\) and \(C=\{1,C_2,C_3,C_4,D_2\}\) are the two adjacent stars, and \(A=\{1,D_2,D_4,D_6,D_8\}\) is a pentagon through their common edge. Fix the convenient normal form: \(B,C\) centered at 0,1 and \(A=01,12,23,34,04\). Their uniquely placed labels are \(1=01,\ D_2=12,\ D_8=04\).

The independent [E7/E6 picture](../mazur_two_sectors_e7_genus2_20261130/README.md) asks for the odd five \(O=\{1,C_3,C_5,C_7,C_9\}\) to be a star; its stricter marked cut assigns the nine crossing pairs to \(Q=\{1,C_3,C_9\}\cup\{\text{six even cyclic types}\}\). Define a star error or cut error as the number of desired labels missing from the relevant geometric subset, i.e. half the symmetric difference.

**Lower bounds without enumeration.** The odd pentad intersects both older stars in two labels; any distinct star intersects them in one each. Hence a star error of zero is impossible. For the cut, \(Q\) intersects each old star in four labels, whereas a \(3|3\) cut crosses exactly three edges at each star center. It therefore misses at least one label in each old star. If there were only one error in total, that error would have to be their shared edge 01. Then the three other \(Q\)-labels at each center would cross, leaving both \(04\) and \(12\) noncrossing. Together with 01 noncrossing that would put \(0,1,2,4\) in a single side, impossible for a side of size three. The cut error is therefore at least two.

**Sharp simultaneously.** Use the star at 5 and the cut \(045\mid123\); the latter uses a triple containing the selected star center, as required for the common quadratic-refinement picture. A witness is

| Edge | 01 | 02 | 03 | 04 | 05 | 12 | 13 | 14 | 15 | 23 | 24 | 25 | 34 | 35 | 45 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Label | \(1\) | \(C_{10}\) | \(C_{12}\) | \(D_8\) | \(C_9\) | \(D_2\) | \(C_2\) | \(C_4\) | \(C_3\) | \(D_4\) | \(C_6\) | \(C_5\) | \(D_6\) | \(C_8\) | \(C_7\) |

The star misses only \(1\); the cut misses \(C_9,C_2\). So the exact simultaneous penalty is \(1+2\) missing labels, not a claim the arithmetic tests are inconsistent. The [exhaustive replay](replay.js) checks the \(2!\,3!\,3!\,4!=1728\) named labelings after anchoring the older chart, and all compatible star/cut choices. Exactly 64 such triples (labeling, star center, cut) attain the joint minimum. If the odd pentad is instead merely required to have equal degree parity on the six names, 160 of the labelings work and every such odd pentad is a pentagon, not an odd-degree word. This counts five distinct placements of the odd edge set, with 32 labelings over each.

The useful reconstruction principle is precise: a shared index explains some overlaps (K3 and family growth), the integral primary type explains others (isogeny, twists and Ogg probes), and graph-side simultaneity has an explicit cost when one forces incompatible marks into one frame. Identical basket sizes alone do not select the comparison.
