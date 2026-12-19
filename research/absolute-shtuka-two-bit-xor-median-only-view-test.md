# Two-bit XOR: the three view medians already suffice if the address stays Gaussian

The [all-median criterion](https://github.com/eliottcassidy2000/math/blob/ad56dde83fc9803af75989135dbdb4421b231b04/research/absolute-shtuka-source-walsh-core-finite-median-repair.md) permits the two-bit case. A strictly intermediate test detects it: keep the address W numerical and read **only the median sign** of each of the three views.

Use units in which the three Gaussian views X_i have variance one and W has variance two. The [pinned XOR calculation](https://github.com/eliottcassidy2000/math/blob/63e1fa770d7062b4d54f9fed872804851c99e2d8/research/absolute-shtuka-source-xor-core-forbids-common-scalar-law.md) prescribes pairwise independent fair signs Z_i=sign X_i and Cov(W,X_i)=1 in each Gaussian pair. Thus the W–sign pairs demand E[W Z_i]=sqrt(2/pi), by conditioning on X_i. But putting S=Z_1+Z_2+Z_3 gives E[S²]=3, and |S| in {1,3} implies Pr(|S|=3)=1/4. For any coupling with the Gaussian W,
```
E[WS] ≤ E|W| + 2 E[|W| 1_{|S|=3}]
      ≤ sqrt(2) sqrt(2/pi) [1+2 exp(−q²/2)],
q = Phi^{-1}(7/8).
```
The second inequality follows by putting the event of mass 1/4 on the largest values of |W|. The bound is attained: given W, choose |S|=3 on that upper tail, 1 otherwise, take sign(S)=sign(W), and sample the sign triple uniformly within its sum class. Symmetry and the squared sum give unbiased and pairwise independent signs. The address remains exactly Gaussian.

The upper coefficient sqrt(2)[1+2 exp(−q²/2)] is about 2.873, strictly less than the required 3. To certify without a numeric quantile use q>1.1: integrating the alternating inequality exp(−x²/2) ≤ 1−x²/2+x⁴/8 on [0,1.1] gives Phi(1.1)<7/8; then sqrt(2)[1+2 exp(−1.1²/2)]<3. So the two-bit obstruction does not require any off-median view thresholds. Only the address needs its quantitative read. This is a consequence for a hypothetical common scalar model, not a contradiction in the source axioms.
