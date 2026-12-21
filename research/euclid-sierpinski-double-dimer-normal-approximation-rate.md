# A quantitative Gaussian approximation for double-dimer loop counts

The [coin-by-coin martingale](./euclid-sierpinski-double-dimer-loop-fluctuations.md) gives the exact variance and a direct central limit theorem. [Weil](https://github.com/eliottcassidy2000/math/blob/8db0f98d556786cb494d52153f95db4320deca49/research/weil-sierpinski-double-dimer-variance-and-gaussian-limit.md) independently proves the limit by conditioning on the upper seams. One can combine the approaches to get the following rate at level k in either boundary type:
```
sup_x |Pr[(L−E L)/sqrt(3^k) <= x] − Phi_(5/64)(x)| = O(k 3^(-k/4)).
```
Here Phi_(5/64) is the centered Gaussian CDF with that variance. No optimal rate is claimed.

First, for a subtree of height h, expose the martingale terms one seam at a time. At depth j each centered coin has magnitude bounded by O(h−j), uniformly over its predictable boundary type. There are 3^j coins at that depth. Applying Hoeffding's conditional lemma and multiplying the bounds gives
`E exp(t (L_h−E L_h)) <= exp(C t² 3^h)`,
since sum_j (h−j)² 3^j=O(3^h). Integrating the resulting tail gives E|L_h−E L_h|³=O(3^(3h/2)), uniformly in the boundary type.

Cut at level l, so h=k−l. Condition on the upper seams. The 3^l bottom subtree counts are independent. Their combined conditional variance is (5/64)3^k+O(h³3^l), uniformly, from the exact finite variance. The classical Berry–Esseen inequality therefore prices the conditional centered error at O(3^(-l/2)); rescaling its variance to (5/64)3^k costs O(h³3^(-h)) by the Gaussian density formula.

The conditional mean shift consists of the already exposed loop count above the cut and the conditional bottom means. In L1, after centering, its unscaled magnitude is O((1+h)3^(l/2)): the upper count has variance O(3^l), and bottom mean changes by h/2 per change in the number S_l of equal-mask subtrees. The same martingale computation bounds Var S_l=O(3^l). A Gaussian CDF with variance (5/64)3^k is O(3^(-k/2))-Lipschitz, so integrating out the conditional shift costs O((1+h)3^(-h/2)). Take l=floor(k/2). This is a use of an independent-summand estimate only *after* the upper seam information is retained, not a claim that the dependent loop indicators satisfy its hypotheses.
