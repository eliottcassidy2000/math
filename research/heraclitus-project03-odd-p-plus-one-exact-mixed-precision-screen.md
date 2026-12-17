# Odd p+1 roots: exact mixed-depth precision screen at arbitrary fault distance

This combines the [one-digit precision collar on the p+3 bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/85671765c9ae7598198be02ce12be41d11e7cd2d/sources/project03-odd-prime-noisy-bank-sharp-heterogeneous-precision-collar.md) with the [full-precision odd-prime split-row criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e8af65071f9ffa2953c3811eb094d927a4d1b97/sources/project03-odd-p-plus-one-exact-mixed-fault-residue-screen.md). Take p odd and p+1 distinct integral roots in one nonzero residue class. At target precision t use K=t+D, where D is the maximum inverse denominator depth of the first p+1 samples. Each time may be read at either full precision K or reduced precision K−1. Sample times are distinct, and one wrong value can corrupt either kind of read.

**The survivor screen.** A surviving bank recovers universally if and only if
```
(number of rows occupied by any read) + (number of rows split by full reads) >= p+1.
```
The low digit a of the sampling time n=a+pb mod p² names the row; a full split requires two different high digits b at full precision. Thus a reduced read can still supply a row, but it contributes no split. The same arithmetic root set 1,1+p,...,1+p² witnesses necessity for every failing pattern of time classes and precision labels.

## Where the spare digit goes

Use the shifted moment notation of the cited full-precision result, with a lower-coordinate polynomial g of degree <p. For an indistinguishable vector with a moment of valuation l<=K−2, divide all coordinates by p^l. Full and reduced reads both give their ordinary mod-p row equations. A full split forces the top moment to vanish mod p; hence g vanishes on **all** occupied rows. Only a full split guarantees the derivative equation after dividing differences by p: on such a row g'(a) is a common negative divided top moment. If m rows are missing and there are at least m+1 full splits, the same interpolation proof applies: write g=HR where H vanishes on the occupied rows and Q is the monic polynomial of degree m vanishing on the missing rows, so HQ=X^p−X. The derivative condition at a full split is R(a)=βQ(a). This implies R=βQ and hence β=0 and R=0, contradicting the minimal valuation. At l=K−1 any full split still forces the last moment to disappear mod p^K; all other target digits are protected by the original inverse-column divisibilities.

For necessity use the arithmetic list, for which all lower scaled inverse columns are divisible by p² and the highest column has a unit. If no full row splits, choose a vector of moments divisible by p^(K−1) with a unit-normalized top moment; interpolate its lower polynomial to cancel each occupied full high digit. All reduced reads vanish automatically. Otherwise, with m missing rows and no more than m full splits, choose the lower polynomial g=HR of degree <p by interpolating R(a)=Q(a) at the full splits. Put the lower moments at valuation K−2 with polynomial g and the top moment at p^(K−1). This already cancels every reduced read mod p^(K−1) because g vanishes on the occupied rows. The full split derivative vanishes, so each full row requires just one correction at p^(K−1), again obtainable by interpolation. Every lower coefficient of the scaled inverse is p²-divisible, so the top produces a genuine integral, nonzero target ambiguity. This argument uses time mod p² only.

## Turn the screen into a finite budget

In row i let T_i be the total number of reads, F_i the number of full reads and f_i the largest count of full reads in one high digit. Put g_i=F_i−f_i, the cost of destroying a full split without necessarily removing the row. Let d=2e+h+1 for e wrong values and h flagged erasures. The exact distance of a fixed mixed-depth bank is the least cost of these operations over disjoint row sets:
```
drop m rows (cost T_i on each);
collapse the full splits of p−2m of the remaining rows (cost g_j on each),
0<=m<=(p−1)/2.
```
An adversary dropping m rows may retain at most m full splits; keeping all other reads subject to that rule is optimal. If m>(p−1)/2 it cannot improve on dropping (p−1)/2 rows and collapsing one of the rows it would otherwise drop, since g_i<=T_i. Rows with no reads or no full split already have the corresponding zero costs. The distance is measured on the unequal residue alphabets at the physical sample times, as usual for error-plus-erasure decoding.

Two sharp consequences:

* For p=3 the rule is simply sum_i g_i>=d and T_i+g_j>=d for every i≠j. If a row has sorted high-digit capacities a<=b<=c and needs g<=a+b, its fewest possible full reads is g+max(ceil(g/2),g−a): cap the maximum full high-digit count at m and require min(a,m)+min(b,m)>=g. Thus assigning the precisions of a given ternary bank takes only a three-row integer allocation.
* The full symmetric optimum at distance d=MΔ with Δ=p²−p(p−1)/2−1 uses exactly M reads in every residue class mod p². None of its Mp² reads can lose a digit. Take m=(p−1)/2 and collapse any specified remaining row. The dropped rows cost mMp, so that row must have g_i>=M(p−1), the value reached when all its reads are full. Lowering even one full reading reduces it below that value. In contrast, the p+3 bank away from these symmetric distances can exhibit the nontrivial earlier collar.

This local comparison is not an extra premise of the exact Project 03 Lean proof. Nor does it classify a bank with savings of two or more digits.

## All minimum ternary banks: how many full reads are avoidable?

Use the [complete ternary residue classification](https://github.com/eliottcassidy2000/math/blob/d37fb29d5b92f76f8b6cb32000e019b9bb4c9909/research/heraclitus-project03-ternary-four-root-all-optimal-residue-banks.md). For d=5k+j with k>=1 and j=1,...,5, the maximum number of one-digit savings on a minimum-size bank is exactly (3,1,0,0,0). Indeed the forced row minima are g_j>=d−min_(i≠j)T_i. At residues j=1,...,5 the row minima are respectively (2k,2k,2k), (2k,2k+1,2k+1), (2k+1,2k+1,2k+1), (2k+1,2k+2,2k+2), and (2k+2,2k+2,2k+2), listed in increasing row-total order. They already give sum g>=d. In the first case, rows with cell counts (k,k,k+1) save one using full counts (k,k,k); a row of type (k−1,k+1,k+1) cannot save anything. In the second case, only the low-total row can save one, and only of the first type. In the last three cases the formula for the minimum F_i forces every read to be full. For the small cases d=1,...,5 the savings are (2,1,0,0,0): at d=1 take three occupied rows with exactly one full split, and at d=2 the low-total row is reduced while the two high rows are fully split. In particular a six-read one-wrong bank admits *no* one-digit saving at any position for p=3, but the 12-read distance-six optimum saves three digits.
