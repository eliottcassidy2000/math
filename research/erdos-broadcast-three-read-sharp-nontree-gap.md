# Three reads gain exactly 1/12 without the broadcast-tree constraint

[Euler's three-read theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) proves no adaptive gain on a symmetric broadcast tree. The tree condition cannot be replaced by equal leaf strengths and even stronger unconditional leaf independence. Among fair-root, globally sign-flip symmetric experiments in which the observed signs are unconditionally independent and fair and have a common nonnegative root correlation, the maximum three-read adaptive gain is **1/12**. Four available signs suffice to attain it. This is an abstract statistical model, not a tree counterexample.

## Four signs attaining the bound

Take X,Y,Z,W independent fair signs. Given them, let the root R be a sign with conditional mean
```
g = (X+Y+Z+W)/6 + XYZ/2 − XYW/2 + (XZW+YZW)/6.
```
This is a legitimate odd function valued in [−1,1]. For X=1,Y=−1 it is −Z/3+2W/3. For X=Y=1 its four values are 1,1,−1,1/3. The rest follow by global sign flip. Consequently the root is fair, each root correlation is 1/6, and the leaf signs are unconditionally uniform.

Read X,Y; if they agree read Z, otherwise read W, then take the Bayes decision. This has success **5/6**. The best fixed triple has success **3/4**, and both XYZ and XYW attain it. The other two triples have success 7/12. No single leaf or pair can do better than a containing triple.

## Sharpness

First-read sign symmetry lets an optimal adaptive strategy use the same second sign Y on either value of X. The choice of third sign then depends only on agreement or disagreement. Write Z and W for the choices on those two branches, and a for the common root correlation. Coincident choices or genuinely unused branches cannot improve on a fixed triple. In the four-sign marginal, the conditional root mean contains only odd Fourier terms. Let t and v be coefficients of XYZ and XYW. Uniformity makes the likelihood scores for a triple with coefficient d exactly
```
agreement A(d)=max(2a, |a+d|),   disagreement B(d)=|a−d|.
```
The Bayes success is 1/2 + [A+B]/4; the adaptive score uses A(t)+B(v). If it improves on both fixed triples, then A(t)>A(v) and B(v)>B(t). This forces t>a and v<a. Indeed A(t)>2a is needed. The other possibility t<−3a gives B(t)=A(t)+2a, while B(v)≤A(v)+2a, a contradiction. Once t>a, a v≥a either beats A(t) or cannot beat B(t).

Thus the adaptive score is 2a+t−v. Let δ be its improvement in score (four times the improvement in success) over the best fixed triple. Comparing to XYZ gives δ≤2a−t−v. Comparing to XYW gives δ≤t−a. Adding these implications yields
```
t−v ≥ 2(t−a)+δ ≥ 3δ.
```
But t−v≤1. To see it, condition on X=1,Y=−1; the conditional root mean as a function of Z,W is
```
(a−t) Z + (a−v) W + c ZW
```
for some c from the two remaining triple coefficients. Evaluate at the two opposite sign pairs maximizing and minimizing the linear part. The c-term is the same in both, and their difference is 2(t−v). Both conditional means lie in [−1,1], proving the bound. Hence δ≤1/3, or gain ≤1/12. The argument applies to any finite number of available signs, since the four queried names retain the same marginal assumptions.

The structural distinction from a tree is in the third moments: the model can have an agreement-favored positive triple coefficient and a disagreement-favored negative coefficient despite all four marginal strengths being identical. A tree with nonnegative correlations after sign gauging cannot realize that pattern.

## Nonnegative triple coefficients still permit a sharp gain

Even requiring all root-labeled triple moments to be nonnegative does not recover a tree. In the same uniform-observation model the sharp gain with this extra restriction is **1/44**. To get the upper bound, the preceding inequalities give 2δ≤a−v and t≥a+δ. Since v≥0, a≥2δ. At the all-positive observation word the conditional root mean is at least 4a+t+v≥5a+δ≥11δ: the two other triple coefficients are nonnegative. This mean cannot exceed 1.

Equality is attained by g=(2/11)(X+Y+Z+W)+(3/11)XYZ, whose absolute value is at most 1 by the triangle inequality. The best fixed triple has success 7/11; the adaptive policy reading Z on agreement and W otherwise has success 29/44. Scaling either sharp example's conditional mean by any constant below one gives full joint support with gains arbitrarily close to the respective sharp values.
