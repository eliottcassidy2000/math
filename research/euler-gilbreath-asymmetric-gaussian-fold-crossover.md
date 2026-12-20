# Asymmetric Gaussian folds: exact dependence on the lane weights

For 0<w<1, put v=1−w and define the one-lane likelihood L=e^(−a²/2)(w e^(aZ)+v e^(−aZ)), with Z standard normal. Let S_p=(w^p+v^p)exp(−p(1−p)a²/2) be the sum of the two component p-moments for 0<p<1. Then

    1−E L^p/S_p ∼ [2(wv)^(p/2)/(w^p+v^p)] K(p) exp(−p²a²/2)/a,

where [K(p) is the beta-function coefficient](https://github.com/eliottcassidy2000/math/blob/a40f77ff1c2cf44510a487345c1354e0438c2cfa/research/euler-gilbreath-gaussian-fold-beta-constant.md). The bracketed weight factor is exactly sech((p/2) log(w/v)). For fixed a and p, the *exact normalized defect* is maximized by equal weights.

Indeed write s=(1/2)log(w/v), u=aZ+s, and H_p(u)=e^(pu)+e^(−pu)−(e^u+e^(−u))^p. The normalized defect equals

    exp(−p²a²/2) / [2a sqrt(2π) cosh(ps)]
        × ∫ exp(−(u−s)²/(2a²)) H_p(u) du.

Dominated convergence gives the claimed asymptotic uniformly for bounded s and p in compact subsets of (0,1). For the exact maximum, H_p is positive, even, and decreasing on u>0: its derivative divided by p is A^p−B^p−(A−B)(A+B)^(p−1), where A=e^u and B=e^(−u). This expression is nonpositive because for z=(A−B)/(A+B) in [0,1], ((1+z)/2)^p−((1−z)/2)^p is at most z. The latter function is convex on [0,1] and joins (0,0) to (1,1), as follows by differentiating twice. Convolution with a centered Gaussian preserves evenness and monotone decrease on the positive half-axis (write the decreasing factor as an integral of centered-interval indicators). The factor 1/cosh(ps) also decreases strictly. Thus putting more weight on one orientation never worsens the normalized loss of the p-moment compared with the two weighted separated components.

For Q independent identical lanes, with Q exp(−p²a²/2)/a→τ, the exact-to-separated p-moment ratio tends to exp(−τ K(p) sech(ps)). This is a Gaussian moment comparison, not a testing-overlap claim for unequal weights or a prime estimate.
