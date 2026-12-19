# Rule 126 nonlinear outlier recovery when the residual depth grows

The [uniform local plateau](https://github.com/eliottcassidy2000/math/blob/c2745b5fffaa82a6af1437d4ec12ff6de39de39a/research/rule126-outlier-plateau-uniform-finite-depth.md) also gives a sharp leading **nonlinear** minimax error. Let the unknown clean read be f(k)=w+d/(k+b), with d in a fixed nondegenerate positive compact interval and b in a fixed nondegenerate compact interval with upper endpoint b₊. Require every legal depth to obey k+b≥δ>0 throughout the parameter class. Let εr^(−k) be the error limit on good reads, with ε>0 fixed and the same certified r as in the local theorem. Up to e reads are arbitrary. Put M=N−2e and let M→∞, with e≥1 and the number of spare reads unrestricted. Assume the legal range contains the shifted six-read core. Among banks at budget at least 2e+4 the optimal worst-case absolute error is

    (1+O(1/M)) ε r^(−M) M² G(0,1,6).

The six local cores attain this leading value, uniformly even when e grows. This does not assert a classification of exact nonlinear minimizers.

For the upper bound, compare two fitting laws. They share a set after removing at most 2e reads. Their difference is a quadratic P with leading coefficient Δw, divided by (k+b₁)(k+b₂). At common good depths, |P(k)|≤2εr^(−k)(k+b₊)². The uniform local theorem applied to these exact bounds gives a feasible-parameter diameter at most twice the weighted cost at depths M,M−1,M−6, with b=b₊. Taking the midpoint gives the claimed upper bound.

For the lower bound consider *any* bank. Remove its 2e deepest sites for the purpose of constructing a common data set; the remaining depths are at most M. Enlarge the remaining set to all legal depths ≤M. Fix an interior base b,d. The quadratic leading-coefficient maximization with constraints

    |P(k)| ≤ 2ε r^(−k)(k+b)²

on this enlarged set has optimum exactly the cheapest three-point weighted Lagrange cost times 2ε, by the three-support linear programming argument from the one-spare note. For large M the unique best triple is again M,M−1,M−6, by the unrestricted finite suffix comparison. Take an optimizing P. Its three values at those depths are O(M²r^(−M)), so interpolation, in the coordinate k−M, bounds all three coefficients by O(M²r^(−M)); in particular P(−b)=O(M⁴r^(−M)). The constants here and below may depend on the fixed ε and parameter ranges.

Every such small P can be made the **exact** numerator of two nearby clean laws. In the coordinate z=k+b, write it as Az²+Bz+C. Take f₁=w+d/z and f₂=w+A+(d+B−Aδ_b)/(z+δ_b), where δ_b=−C/d. Then f₂−f₁=P(k)/(z(z+δ_b)) exactly. First scale the optimizing polynomial by 1−O(M⁴r^(−M)), choosing the implicit constant large enough that the small change of denominator cannot violate the 2ε envelope at any legal depth (z≥δ). Both laws stay in the fixed compact parameter class because the base lies in its interior. Report their average on the shared depths, and report one law each on disjoint halves of the 2e removed reads. Both laws are feasible with e errors. No estimator can have worst-case error less than half their limit difference, which supplies the matching leading constant. The base b differs from b₊ by a fixed amount and both costs differ from the displayed leading term by relative O(1/M).

This is an adversarial error-envelope theorem for the public Rule 126 contact read model, not a claim about actual orbit errors or a Rule 30 prize.