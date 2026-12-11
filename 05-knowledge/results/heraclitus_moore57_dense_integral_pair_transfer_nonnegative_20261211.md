# Twelve clean pair anchors force nonnegative transfer in the integral branch

This concerns only the six-unit-high, 289-switch profile in the conditional Gewirtz matching-bank model. At [twelve clean pair types](https://github.com/eliottcassidy2000/math/commit/7272957a4afaf8cb866fe648575089c36621e1fd), the high parts are the pairs of a matching M, and the clean types form the cross pairs of K_(2,2,2). The [half-integral alternative](https://github.com/eliottcassidy2000/math/commit/5d1259a090477e1fde4ba79738adee4b8b117eaf) is already excluded. For the remaining transfer T=M, every low row of D=PM−R is nonnegative, even if no high has a clean singleton anchor. Thus each unclean low's missing high-defect units are supported on the matched partners of its actual high neighbors. This is a pruning constraint, not an exclusion of the integral branch or of unrestricted Moore-57.

## A balanced anchor count

Choose one clean anchor y_e for each cross edge e. For a low x let b_x count its neighbors among these twelve anchors, let k_x count its high neighbors and let ℓ_x be its low-defect degree (row sum of F). The clean commutator gives
```
(F L e_(y_ij))_x = D_(x,i)+D_(x,j).
```
Every high belongs to four cross pairs. Summing over the selected anchors and using D1=ℓ gives
```
Σ_z F_xz b_z = 4 ℓ_x.
```
Thus the weighted mean anchor count of the defect neighbors of any unclean x is exactly four.

A clean anchor cannot be adjacent to a low that shares one of its highs; such an edge would have a common high neighbor, contradicting zero low defect. Accordingly a low's b_x is at most the number of cross edges on the complement of its high type. For k_x=1,2,3,≥4 the upper bounds are respectively 8,5,3,1. A low incident to F has k_x≥1 and ℓ_x≤k_x since R1+ℓ=k. All the weights here are nonnegative integers.

## An anchor-free low cannot carry a negative defect transfer

Suppose an unclean x has b_x=0. A defect neighbor z cannot be a singleton: its sole unit would read b_x=0, whereas it needs mean four. If z has k_z=2, then ℓ_z≤2. To achieve mean four despite a zero term it needs ℓ_z=2, F_zx=1, and a second distinct defect neighbor y with F_zy=1 and b_y=8. The latter forces y to be a singleton. For a singleton unclean y, ℓ_y=1, its R row is zero, and D_y is the unit vector at the matched partner of its high. Applying the individual clean commutator at y says that the selected anchor neighbors of z are *exactly the four cross edges containing that partner*. In particular b_z=4.

Every remaining possible defect neighbor of x has k_z≥3, hence b_z≤3. The four-mean identity at x now forces every defect neighbor z to be of the preceding two-high form, with b_z=4 and anchor signature a star at a high. Thus the vector of cross-edge reads of D_x is a nonnegative sum of cross-edge stars. The vertex-to-edge incidence map v↦(v_i+v_j) on K_(2,2,2) is injective (an odd cycle forces its kernel to vanish). Therefore D_x is the corresponding nonnegative sum of unit vectors.

Finally suppose a coordinate D_(x,i)<0. Every high j in the other two matching parts has D_(x,j)≥1 by the individual cross-edge identity. But D_(x,j)≤(PM)_(x,j)≤1, so x sees all four highs in those two parts. The remaining part includes no cross edge and hence b_x=0. A clean x already has D_x=0, and the previous paragraph excludes a negative coordinate in an unclean x. This proves the claim.

## A separate no-singleton consequence

If there are no unclean singleton lows, every defect endpoint has b≤5. If an unclean x had b_x≤2, any defect neighbor z would need ℓ_z≥5−b_x≥3, since its weighted average is four and even all terms not facing x are at most five. Thus k_z≥3 and b_z≤3 for every defect neighbor, contradicting the mean four at x. In this no-singleton subcase, every unclean low therefore has b≥3 and k≤3. A three-high unclean low must have exactly one high in each part and be adjacent to all three selected anchors supported on its complementary highs.
