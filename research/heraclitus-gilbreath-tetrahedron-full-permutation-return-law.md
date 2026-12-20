# The full tetrahedral return law for symmetric-group palettes

The [three-mask closure test](https://github.com/eliottcassidy2000/math/blob/85a9269cab653472b8f1400252b71a2adf6ba549/research/nemenyi-gilbreath-three-mask-holonomy-smith-obstruction.md) measured whether all three Hamiltonian returns were the identity. Keeping their actual **based permutations** gives a much stronger distinction. For the regular S_n palette, at every fixed first and second return the third has total variation distance exactly the proportion of nonsquare permutations from its separate, uniform law. For S_6 this distance is 5/8. It tends to one as n grows. This does not say the three coarser pass bits have the same distance.

Let X,Y,Z be the independent uniform chord permutations after normalizing the star, and orient the three cycles as 01230, 01320, 02130. Their based returns are A=XZ, B=YZ^(-1), C=X^(-1)Y. Fix A=a,B=b. Conditional on these two values, X stays uniform, since each X gives exactly one choice of Y,Z. Writing U=X^(-1) b gives
```
C = U² b^(-1) a,   U uniform in S_n.
```
Indeed Z=X^(-1)a and Y=bX^(-1)a give the identity by substitution. The conditional distribution is thus a translated distribution of the square of a uniformly chosen permutation. For each supported value its probability is at least 1/n!, because at least one permutation contributes to it. Hence the only negative deviations from uniform are precisely the missing values, each of mass 1/n!. Their sum is the total variation distance, independent of a,b. Equivalently the joint distance from three independent uniform returns is the same.

For S_6 the supported cycle types and counts are 1^6:1, 3·1³:40, 3²:40, 5·1:144, 2²·1²:45, totaling 270 of 720. A permutation is a square exactly when the multiplicity of each even cycle length is even: an odd cycle squares within its length, and a pair of even cycles can be obtained from one twice-as-long cycle. Direct enumeration at n=2,…,7 gave support sizes 1,3,12,60,270,1890. In S_6 the identity has 76 preimages among the 720 permutations, but that number alone would not tell us the support size or the conditional distance.

The known [square-permutation asymptotic of Blum](https://www.sciencedirect.com/science/article/pii/0097316574900028), also stated using the [cycle generating function here](https://www.degruyterbrill.com/document/doi/10.1515/jgth-2020-0206/html), gives
```
1 − TV ∼ sqrt(2/(π n)) ∏_(j≥1) cosh(1/(2j)).
```
Thus the identity-only lock has a growing-permutation analogue: almost every third-permutation value permitted by a uniform independent comparison is missing after two based reads. The relative word C a^(-1)b matters; an unmarked conjugacy-class read is not asserted to retain the same information. These are combinatorial counts in S_n on a finite palette, not consecutive-prime adjacency.
