# Fourteen slots are necessary in the two-star, one-coarse-pair interval architecture

In the [fixed fourteen-slot construction](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md), one reflected pair has the coarse center, one ternary star supplies a fine square norm, and the other ternary star absorbs the remaining square norm. This note proves **both stars need three paired directions** for a cubic-length interval in that architecture.

Fix three integral centers a,b,c. Use one symmetric pair at c, s symmetric pairs at b, and t symmetric pairs at a, where s,t are fixed, and fix the two index moments. Assume all indices are positive, with total sum S. The center choices may change with S and from one fiber to another, but they are fixed over each proposed interval. Write u for the coarse offset, X for the square sum of the s offsets at b, and Y for the square sum of the t offsets at a. The fixed squared moment fixes
```
R=u²+X+Y.
```
The tetrahedral total is exactly
```
C+(c−a)u²+(b−a)X
```
with C fixed. So for a fixed u it is determined either by X or by Y.

If s≤2, the possible X up to S² are contained in a sum-of-two-squares set. By [Landau's two-square asymptotic, as stated in §1 of Moree–Osburn](https://www.math.mcgill.ca/goren/PAPERSpublic/Sums.Squares.pdf), there are O(S²/√log S) such values (including the one-square case for free). For the coarse pair there are O(S) choices of u, giving only O(S³/√log S) possible totals, irrespective of their spacing. If t≤2, count Y instead and get the identical bound. Therefore a single fiber cannot give a consecutive interval of length comparable to S³ unless s,t≥3. Including the moving pair requires at least 2(1+3+3)=14 indices, attained by the construction. Distinctness is not needed in the obstruction.

Together with the [two-center divisor obstruction](https://github.com/eliottcassidy2000/math/blob/84c5b4544d401832798d568b17c608adc6c45d01/research/pollock-two-reflection-centres-cannot-fill-cubic-interval.md), this separates two requirements. Three center *types* are globally necessary for the paired model, even when the centers vary from witness to witness. In the one-coarse-pair and two-fixed-stars architecture, each star must in addition be ternary: the degree-two square norm has too few actual represented radii. This is not a lower bound for other paired architectures with different allocations, several moving pairs, variable centers per target, or unpaired indices. It is not a lower bound for the unrestricted five-term conjecture.
