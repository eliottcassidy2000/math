# The unlabeled arc-flip cutoff profile from every sequence of starts

This extends [Lagrange's transitive-start theorem](https://github.com/eliottcassidy2000/math/commit/9ff5ca466c158fe922ef9a3df83ce26f403f0cde). Let each arc flip at rate one, and observe only its tournament isomorphism class, with edge multiplicities retained in the transition law. Start from deterministic T_n. Let s_i=outdeg(i)-indeg(i) and alpha_n=n^(-3) sum_i s_i^2. If alpha_n tends to alpha, at time t=(3/8)log n+w the distance to stationary tends to
~~~
  2 Phi(exp(-4w) alpha/(2 sqrt(2))) - 1.
~~~
The conclusion holds also after merging converse classes. In fact the same formula with alpha_n in place of alpha approximates the distance uniformly over initial classes, for each fixed w. The transitive class attains the largest limiting distance, so the exact worst-case profile at this scale agrees with Lagrange's. In contrast, all regular sequences have zero distance in this window (no earlier cutoff asserted here).

## 1. Overlap of a tournament with its random relabeling

Write the skew adjacency as A, with signs ±1 off diagonal. Use the edge inner product <A,B>=sum_{i<j} A_ij B_ij. Its gradient projection is G_ij=(s_i-s_j)/n and K=A-G has row sums zero. Gradients and row-zero skew matrices are orthogonal, and this remains true after relabeling, so for a uniform permutation P the overlap is
~~~
 S=<A,PA>=<G,PG>+<K,PK>,
 <G,PG>=(1/n) sum_i s_i s_{P(i)}.
~~~
The degenerate term has mean zero and variance ||K||^4 / binom(n-1,2)=O(n^2). For a direct calculation, set N=binom(n,2) and M=n binom(n-1,2). Two relabeled K entries on the same edge have expected product ||K||^2/N, on two edges oriented from a common tail expected product -||K||^2/M (use row sums zero), and on disjoint edges expected product zero (swap the ends of one). Expanding the square and using sum_v sum_{i<j; i,j !=v} K_vi K_vj=-||K||^2 gives the claimed variance.

For alpha>0, the doubly centered array s_i s_j/n^(5/2) has maximum O(1/sqrt(n)) and the sum along a uniform permutation has variance converging to alpha^2. The [Bolthausen combinatorial CLT](https://doi.org/10.1007/BF00533704) applies: the sum of cubed absolute normalized entries divided by n is O(n^(-1/2)), using the maximum and the exact sum of squares. If alpha=0, the same variance formula proves convergence to zero. Consequently S/n^(3/2) tends in law to N(0,alpha^2).

Exponential moments also converge for any fixed real parameter. Swapping two labels changes S by at most 4n, since only incident edges change. In the permutation-reveal martingale, conditional values for different choices of the next label are coupled by such a transposition of completions, so the conditional range is at most 4n. The conditional Hoeffding bound iterated n times gives uniform sub-Gaussian exponential moments for S/n^(3/2), whose mean is zero. This also provides uniform integrability of its exponentials.

## 2. Entire likelihood is read by one score statistic

For a noisy labelled tournament with uniformly randomized initial labels, put b=exp(-2t), q=b^2 and let L be its likelihood against independent fair signs. As in the transitive calculation, pair two independent labelings:
~~~
 E_0 L^2 = (1-q^2)^(N/2) E exp(arctanh(q) S)
           -> exp(e^(-8w) alpha^2/2).
~~~
Let W=sum_v sum_{i<j; i,j !=v} A_vi A_vj for the observed signs, X=W/sqrt(M). Its mean is zero at stationarity and b^2(sum_i s_i^2-n(n-1))/(2 sqrt(M)) at the chosen time; the latter tends to mu=exp(-4w) alpha/sqrt(2). The same quadratic-form comparison as in Lagrange's theorem gives the limits N(0,1) and N(mu,1) for X: center the independent edge inputs, the extra linear term has variance O(nb^2) uniformly over the fixed initial orientation, and third-order replacement by centered Gaussians costs O(n^-1) at fixed characteristic-function frequency. In the centered Gaussian form the largest normalized eigenvalue is O(n^-1/2), and the variance tends to 1.

The second moment of L and the distribution of X under the two experiments are exactly matched to the Gaussian likelihood exp(mu X-mu^2/2). Approximate that likelihood by bounded continuous functions of X in Gaussian L^2; expanding E_0(L-g(X))^2 identifies its limit with the corresponding Gaussian error. This proves the stated total variation profile. Since X is unchanged by converse, it attains the same lower bound after the further quotient, and data processing supplies the upper bound. Euclid's Hamilton-count observation extends as well by Cauchy-Schwarz using the same bounded likelihood second moment and the stationary L^2 score approximation.

## 3. Worst-case identification

W(T)=binom(n,3)-4 times the number of cyclic triangles, so alpha_n is maximized by the transitive class and its maximum tends to 1/3. Every sequence of choices of start admits a subsequence with alpha_n convergent. Applying the theorem to subsequences gives uniform agreement with the profile evaluated at alpha_n, and hence the exact worst-case limit.

The conclusion does not replace the integer Chan-Pak existence question.
