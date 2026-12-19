# Critical total uplift for any number of sliding powerful windows

Take m≥2 aligned windows of length k≥2, each tested at T. Between blocks i and i+1 test every intermediate window at c_i T^(1+a_i), where each a_i>0 and Σ_(i=0)^(m−2) a_i=1. Thus this is the exact point where [the tableau volume](https://github.com/eliottcassidy2000/math/blob/bf18224c8e5006e7e44c3a81ffec606b6ad13f04/research/weil-powerful-sliding-windows-total-uplift-tableau-law.md) vanishes. The simultaneous natural density is asymptotic to a positive constant times T^(-m/2), without a logarithm. This extends [the three-block critical calculation](https://github.com/eliottcassidy2000/math/blob/d3f6409f5ea62a7761fe0024faff62695ddb875d/research/weil-powerful-sliding-three-block-critical-uplift.md) and [the two-block Gamma cutoff](https://github.com/eliottcassidy2000/math/blob/e7bde5460d5713d5efccbbc45987925e48226b5e/research/littlewood-powerful-window-critical-sliding-tableau-crossover.md).

Put A_i=∏ of the frozen site powerful parts in aligned block i, M_i=min of the frozen products in all its intermediate windows with block i+1, and D=log[(∏ A_i)(∏ c_i)/(∏ M_i)]. Under the [boundary-face law](https://github.com/eliottcassidy2000/math/blob/5cd54693ea3385c403a5d7b8c4a6888a5763ce2e/research/littlewood-powerful-window-boundary-face-tilted-constant.md), the constant is H_G times the Q expectation of the exact kernel

    sqrt(∏ A_i) / [2^(2m−2) (m−1)! (m−2)!]
      · ∫_(max(0,D))^∞ e^(−s/2) s^(m−1) (s−D)^(m−2) ds.

Here Q is the local square-root tilt from the growing sites G, retaining the frozen marks, and H_G is their normalized Euler factor. The answer is independent of how the strictly positive unit uplift is distributed. The mark pattern changes if some a_i=0, so this statement does not extrapolate to such endpoints. It concerns density limits, not pointwise bounds for Erdős #367/#935.

## Collapse of the macroscopic face

Aligned block constraints force total log share at least m. At total m each block has total one. For each internal prefix length j=1,…,k−1, the prefix sums in successive blocks obey P_(i+1)(j)−P_i(j)≥a_i. Since all prefix sums are in [0,1] and the a_i sum to one, all inequalities must be equalities; hence P_i(j)=Σ_(h<i)a_h, independently of j. This is feasible, proving the optimal face consists of one point. Its first and last sites in each block are the only possible growing sites. Exactly 2m−2 grow: the first site of block 0 and last site of block m−1 are absent, while both ends grow in all interior blocks.

## Two independent simplices at fixed total excess

For each block let x_i,y_i denote the unscaled log deviations of its first and last growing endpoints; use x_0=y_(m−1)=0 for the absent endpoints. The aligned excesses v_i=x_i+y_i+log A_i are nonnegative. Each intermediate window contains exactly y_i and x_(i+1) among the growing coordinates, so the smallest bridge excess is b_i=y_i+x_(i+1)+log M_i−log c_i, also nonnegative. The linear part of the change from the endpoint deviations to (v_0,…,v_(m−1),b_0,…,b_(m−3)) has determinant of absolute value one: solve y_0 from v_0, then x_1 from b_0, then y_1 from v_1, and continue, with x_(m−1) given by v_(m−1). The remaining b_(m−2) satisfies

    Σ_i b_i = Σ_i v_i − D.

The exponential density contributes sqrt(∏ A_i) exp(−Σv_i/2). At fixed s=Σv_i the first simplex volume in these coordinates is s^(m−1)/(m−1)!, and the bridge simplex volume is (s−D)^(m−2)/(m−2)!. This proves the kernel and gives a conditional sampler: given the outer marks and s, the two excess vectors are independent uniform points of the respective simplices.

When every frozen mark and multiplier equals one, D=0 and s has Gamma shape 2m−2 and rate 1/2. The transverse factor after the carrier normalization is then exactly binom(2m−3,m−1): 1, 3, 10, 35, … for m=2,3,4,5,… . This coefficient is for that named frozen configuration, not for averaging it away.
