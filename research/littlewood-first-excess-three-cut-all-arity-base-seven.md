# The fixed-defect packed optimum extends to every radix b >= 7

This improves the [constant-radix b>=10 cut-polymer proof](https://github.com/eliottcassidy2000/math/commit/2c0f821ec79892ffa3f03d223435113b515fd430). Same domain and conclusion: for central first-excess words at m=2b-1, with D defects of the required parity and width r>=max(5,2D), the unique maximizing cyclic defect distances are 2,...,2,r-2D+2 (D=0,1 trivial). No condition on D. The radix bound is now 7; b=3..6 for arbitrary arity are not addressed.

## 1. Only three cuts
Mark just the FIRST site of each of the at most three blocks taking part in the rejoin. Deleting all polymers meeting these sites separates all surviving block interiors (the removed sites are mandatory zeros), so the removed models have identical Z and cubic T3 in both words. One mark per block suffices; therefore each comparison costs at most six marked sites, not twelve.

The general third coefficient variation is bounded by 6(3L^2+16L+8), retaining the actual degree dependence from the previous proof. The previous general derivative bound gives remainder at most 6x^4(130+119L+36L^2+5L^3). At b=7, L=13,C=1716, these two errors in x^2 units sum to <2.567, whereas eliminating an A11 adjacency gains d(L+1)+d^2 >3.5. Here x=1/C, z=Lx, d=2/(b+1). The ratios decrease with b, since C grows by 2(2b+1)/(b+1) and L increases by 2. This proves the adjacency elimination stage for all b>=7.

## 2. Refined comparison on independent masks
After eliminating A11, every length-three polymer has activity <=Lx^3 (see the exact five-pattern table in the previous proof). Every longer polymer has activity <=L^(l-2)x^l: three consecutive internal stays cannot all match the opening sign, as that would contain two adjacent defects. These inequalities persist while activities are decreased to zero in the cut comparison.

For b>=7 we have z<=1/100. At an interval I of length p,
```
N_I <= x[(p+1)/(1-z)+1/(1-z)^2] <= 1.03(p+2)x.
```
In the Bonferroni formulas of the previous proof the first-order derivative error is now at most (p^2+6p+9)x^2. Indeed the ordered mass sum is at most 1.03x^2[(p+1)(S1+2S0)+(S2+2S1)], with S_j=sum l^j z^(l-1), plus N_I^2/2. At z=1/100 the sums are S0<1.011, S1<1.021, S2<1.042; substitution gives the bound.

For a singleton the error in the full second-order expression before truncating long activities is at most 85x^3: the three Bonferroni terms have bounds 50x^3, 3.09*9.5 x^3, and (3.09)^3 x^3/6. For the first, sum (l+2)(l^2+6l+9)z^(l-1) <50; for the second, sum (l+2)^2 z^(l-1)*1.03 <9.5. These series are maximal at z=1/100.

Discarding length >=3 from the first-order sum loses at most 5Lx^3+7L^2x^4. Discarding long activities from the second-order sums loses at most 42x^2z: the ordered J-long contributions are <17, J-singleton/K-long <3*4.1, and the unordered compatible long-pair contribution <3.09*4.1, in units x^2 z. They sum to <42. Specifically the length-two-and-higher mass at a singleton is <=4.1xz, and sum_(l>=2)1.03(l+2)^2 z^(l-1)<17z. Thus the singleton derivative error in the cubic polynomial is at most (85+47L+7L^2x)x^3.

At a length-two interval the incompatible length-two activities have total <=(3L+2)x^2: there are at most five consecutive starts, and at most three of them have the only high pattern 10. The mass at lengths >=3 is <=6Lx^3+8L^2x^4<x^2. The first-order error is <=25x^2. Consequently its cubic derivative error is <=(3L+28)x^2. Importantly, at a marked site there are only two length-two polymers meeting it, with consecutive starts, so their TOTAL activity is <=(L+1)x^2, not 2Lx^2.

For length three, derivative error <=N_I<=5.15x; the sum of activities meeting one mark is <=3Lx^3. For longer lengths derivative error <=1, and the sum of activities meeting the mark is <=4.1L^2x^4 (sum_(l>=4) l z^(l-4)<4.1). Integrating along the suppression of the marked polymers gives, per marked site,
```
|change(log Z-T3)| <= x^4 [85+63L+7L^2x + (L+1)(3L+28)+4.1L^2].
```
This holds for arbitrarily long blocks and all r in the theorem.

Multiply by six for comparison. At b=7 the cost in x^3 units is <8.866, while the exact step-two contact coefficient d(3L-1+3d)=9.6875. The former decreases as b increases and the latter increases (write it as 12-16/(b+1)+12/(b+1)^2). Therefore the same long-zero block transfer as before strictly increases the fiber whenever more than one gap distance exceeds 2. It finishes the result.

**Status.** Base 7 is proved; the proof does not say base 6 fails. Further refinements might retain exact quartic terms instead of bounding them. This is an optimizer within the fixed-D central sector, not a theorem about decimal normality, nor general Collatz.

## Old threads
* [Signed frieze cut necklaces](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/signed_frieze_cut_necklaces_20261206/README.md): the antiperiodic cut really is a cyclic signed-wall necklace, and rotation plus complement are the correct symmetries.
* [Four-comb toothpick ray](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1127-four-comb-toothpick-self-similarity.md): keep a local core while shifting an arbitrarily long repeated block. Here three cuts rather than the physical length bound the changed interactions.
* [Pollock sign-cube conflict forest](https://github.com/eliottcassidy2000/math/blob/main/research/pollock-three-prime-ferrers-tetrahedron-conflict-forest.md): the independent-set structure itself improves the error budget, just as eliminating adjacent defects sharply limits the actual high polymer stays.
The same named-cut strategy could be used for the peer's [parity-bit optimized Gilbreath erasure blocks](https://github.com/eliottcassidy2000/math/commit/5ee6996e3601bec5a2a0ddc8b06daf6bc5898e99), where common interiors can be held fixed without accidentally claiming their boundary effects vanish universally.
