# A double-inner Gilbreath color has a sparse exact excess spectrum

The [positive Pascal debt test](https://github.com/eliottcassidy2000/math/blob/291446cece953f42497919851aef53f3794936ad/research/gilbreath-known-wall-parity-sharp-pascal-defect.md) gives the minimal two parent defects from fixed first-column marks. The [five-color threshold](https://github.com/eliottcassidy2000/math/blob/b2c6bc1cbafab8067625f03e6c3e7ab985c5db0f/research/gilbreath_pascal_first_column_defect_sharp_five_colors_20261215.md) classifies marks when r=k. Here is a next range with a concrete new obstruction even after satisfying both Pascal inequalities and the parity tests.

## Set the joint first-column color

Use the pinned nonnegative integer-wall model. Set M=2^k−r where r=k+1+d is odd, d>=0, k>=2d+10. The two inverse parents are at column c=k+1 with cap 2^c. Number their paired first-column leaves 0,...,k+1. Require zeros at offsets 1 and k; also at k+1 iff d is odd. Require all other leaves maximal. The minimum half-defect of A is k+1, and that of B is k+1+b, with b=d mod 2. Thus the first-column budget and residue parity both permit this color at a putative total B half-defect r.

**Theorem.** B attains that required defect, with A no smaller than B, iff d belongs to S=union_j S_j, where
    S_2={0,1},     L_j=2^(j-1)−2j+4,
    S_j=S_(j-1) ∪ (L_j−S_(j-1)),  j>=3.
The first excluded excess is **d=5**. The set S has natural density **5/8**, so the two weighted inequalities and parity miss exactly 3/8 asymptotically in this fixed family, when k is chosen large enough for the claimed band and with k≡d mod 2. This is a density of integer model parameters, not of prime windows.

## Why only the right edge can pay the extra

For B the zero leaves occur at its left end, its penultimate place, and possibly its right end. Above the first off-wall column, every inverse minus with positive subtracted parent u adds 2u units of defect times the Pascal multiplicity of its position. Its contribution must fit within the excess 2(d−b), hence at most 2d. The first-column contribution to the defect of any subparent in column j−1 is at most 2j: the extreme leaves have coefficient at most one, and the penultimate leaf in any subcone has coefficient at most j−2 if j>=3. Its excess is at most the total excess 2d, since Pascal weights in the forward lift are positive. Consequently for a minus at a column j>=d+6, the subtracted parent is at least 2^(j−1)−2j−2d>d. Such a minus cannot occur.

For j<=d+5, an interior minus has Pascal multiplicity at least c−j>d/2. A positive subtracted parent is even, so the interior charge exceeds 2d. Hence every nontrivial minus is on one of the two exterior paths and at column at most d+5. The left path starts with zero and therefore reads smaller than the adjacent maximal parent until above that depth (this part of its cone is disjoint from the two low right leaves). A minus is illegal there; by induction it remains a simple plus path with constant defect two. Thus all spendable defect comes from the outer right path. A minus subtracting zero makes no change and is irrelevant.

## Right-edge recursion and density

On the right edge in column j, write D_j for its defect and u_j=(D_j−2(j−1))/2. The term 2(j−1) is the exact Pascal contribution of the penultimate zero. At j=2 the only numerical choice gives u_2=b. For 3<=j<=d+5 the same-row parent has exactly defect two (its own far-right leaf is that penultimate zero), so inverse plus keeps u unchanged. Inverse minus gives u_j=L_j−u_(j−1). It is legal because the right parent has defect >=2(j−2)>=2. Both rules preserve parity; after the active depths, use plus. Conversely any representation of d in S uses no nontrivial step past d+5: the reflected new entries at j>d+5 are at least L_j−L_(j−1)=2^(j−2)−2>d. Follow its parity-b construction along the right edge and keep all other cells plus. The right edge lies outside A, so A retains half-defect k+1, while B reaches k+1+d. This constructs the claimed first ambiguity at the final corner, with all other cells shared.

One has S_4={0,1,2,3,4}; S_5 adds 6,...,10, leaving 5 absent forever. For j>=5 the old copy and reflected copy are disjoint, so |S_j|=5·2^(j−4), with max L_j. The interval missing between those copies has length 2j−9. At their right ends the discrepancy from density 5/8 is O(j). For an arbitrary prefix of a stage, either it stays in the old copy, ends in the gap, or passes into a reversed prefix of the old copy. In the last case subtract one old prefix from its full count; the maximum discrepancy grows by only O(j) per stage. Thus |S∩[0,X]|=(5/8)X+O((log(2+X))²).

The replay constructs each allowed instance for d=0,...,90 at a corresponding admissible k and checks the exact two parent defects. It does not use prime-gap data. Relative to the earlier exterior parity screen, this exhibits precisely where an actual higher comparison mark begins to carry new information.
