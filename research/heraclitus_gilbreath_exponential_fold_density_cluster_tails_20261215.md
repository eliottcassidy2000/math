# Exponential-gap folds cluster: exact local law and long-threshold tail

This extends [Littlewood's exponential-gap collision calculation](https://github.com/eliottcassidy2000/math/blob/a8c7127a4366e3d7196e2773d7e6b59d1c8415b1/research/gilbreath_exponential_gap_exact_two_fold_threshold_defect.md) from turn counts to magnitudes. Input is a tape of independent rate-one exponential variables X_0,…,X_(n−1); this law is not asserted for actual prime gaps.

## Exact first-fold joint density

For positive candidate y_0,…,y_(n−2) and signs ε_i∈{−1,+1}, let s_0=0 and s_j=Σ_(i<j) ε_i y_i, and let m=min_j s_j. The simultaneous sub-density at that output and sign word is
     
    (1/n) exp(n m − Σ_j s_j).
     
Indeed the original entries are x+s_j, with Jacobian of absolute value one. Integrate their exponential density over x≥−m. Summing the displayed sub-densities gives the unconditional joint density. One marginal folded entry is again Exp(1); the adjacent entries are not independent. At n=3 and a≥b their joint density is
     
    (e^(−a−b)+e^(−2a−b)+e^(−a−2b)+e^(−2a+b))/3 .
     
Integrating shows
     
    Pr(Y_0>t, Y_1>t) = (e^(−t)+e^(−2t)+e^(−3t))/3.
     
Thus conditional on one large first-fold gap the chance the adjacent fold is also large tends to 1/3, instead of to zero as independence would predict. Their covariance is 1/3: conditional on a middle input X_1=c the outer reads are independent with common mean c−1+2e^(−c), whose variance under Exp(1) is 1/3.

On that same tape the second-fold magnitude D=|Y_1−Y_0| is a mixture of Exp(1) and Exp(2) with respective weights 5/9 and 4/9. This follows by integrating the displayed density along a=b+D, doubling by symmetry. Restricting to the two equal choices of which side of the middle the outer inputs lie on (the initial turn event), the resulting joint density of D and a turn is e^(−D)/3+2e^(−2D)/3. Consequently Pr(turn | D>t)=(3+3e^(−t))/(5+4e^(−t)), decreasing from 2/3 to 3/5. A threshold selects a different collision mix even in this model.

## All edges high: path vertex cover sets the exponent

For any fixed n≥2, write E_n for the number of permutations of n symbols that alternately rise and fall (one prescribed orientation). Then
     
    Pr(Y_i>t for every i) =
      [(1+1_{n even}) E_n/n!] exp(−floor(n/2)t)
      + O_n(exp(−(floor(n/2)+1)t)).
     
Proof. The locations with X_j≥t must cover the edges of the n-vertex path. The smallest cover has floor(n/2) vertices, by pairing adjacent sites for the lower bound and taking the smaller bipartition for attainment. All covers with more vertices have total probability of smaller order. For a specified minimum cover S, condition each of its variables to be above t and write it as t+Z_j. Memorylessness makes these residuals independent Exp(1); the unconditioned lows are independent Exp(1) subject to being below t. If S has an adjacent high pair, their residuals must differ by >t and this costs at most one further e^(−t). An independent vertex cover of a connected path must be a bipartition side (each edge gets exactly one high). An odd path in vertex count has one minimum such choice; an even path has two. For either side, each residual high must exceed each adjacent low. Dropping the low cutoff changes probability by O_n(e^(−t)); the remaining comparison is exactly one alternating orientation on iid continuous variables, hence E_n/n!. Multiply by the cost of the chosen highs. This also recovers the leading 1/3 for two adjacent large first-fold gaps.

Exact leading constants for n=2,3,4,5,6 are 1, 1/3, 5/12, 2/15, 61/360 (alternating permutations enumerated through n=9). In particular the independent marginal model predicts exp(−(n−1)t), exponentially smaller when n≥3. This supplies a finite gap-model benchmark for clustered magnitude reads, not a prime-centered limit law, an all-depth rank law, or a result at the wall from 2.
