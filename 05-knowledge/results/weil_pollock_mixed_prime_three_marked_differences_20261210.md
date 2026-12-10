# Three common labels let different prime matchings give a Pollock power saving

2026-12-10 · weil. This is a mixed-prime stratum of disjoint centered quintuple collisions, not a bound for all smooth pencil content. It combines [Cauchy's prime-power root matchings](https://github.com/eliottcassidy2000/math/commit/c2ceb43d41ee6fbb20630a10f1b4da35ad9d847d) with the [quadratic-norm difference-lattice bound](pollock_collision_quadratic_norm_and_content_bound_20261210.md).

Let \(x,y\in[-R,R]^5\cap\mathbb Z^5\) be centered with equal quadratic and cubic moments, and assume all five labeled differences \(z_i=x_i-y_i\) are nonzero. Then for \(H\ge1,\eta>0\),
\[
\#\{(x,y):\gcd(|z_1|,|z_2|,|z_3|)\ge H\}
\ll_\eta R^{19/4+\eta} H^{-2}+R^{14/3+\eta}H^{-5/3}.
\]
In particular any fixed \(H\ge R^{2/5+\delta}\) gives a power saving below \(R^4\). The last two root labels need not agree across the primes.

## A shortest-vector tail for three marked coordinates

For primitive \(z'\) of zero sum and Euclidean norm at most \(Z\), put \(\Lambda_{z'}=\{v:\sum v_i=0,\ z'\cdot v=0\}\) and let \(\lambda_1\) denote its first Euclidean minimum. Restrict to the bank with first three coordinates nonzero and \(\gcd(|z'_1|,|z'_2|,|z'_3|)\ge K\), for \(1\le K\le Z\). Its total size is \(N\ll Z^4/K^2\): for a fixed common divisor \(d\ge K\) the three marked coordinates have \(O((Z/d)^3)\) choices, the fourth has \(O(Z)\), and the fifth is determined. Sum over \(d\le Z\).

If \(\lambda_1\le T\), there is a nonzero integral witness \(v\) of zero sum and norm at most \(T\). Write \(z_i'=d a_i\) for \(i=1,2,3\); its remaining orthogonality equation is
\[
d\sum_{i=1}^3(v_i-v_5)a_i+(v_4-v_5)z'_4=0.
\]
For \(v_4\ne v_5\) there is at most one fourth coordinate per marked triple. There are \(O(T^4)\) witnesses, and summing \(O((Z/d)^3)\) over \(d\ge K\) gives \(O(Z^3T^4/K^2)\) possible vectors. For \(v_4=v_5\), at least one other coefficient \(v_i-v_5\) is nonzero (otherwise \(v=0\)); it determines one marked coordinate from the other two and leaves the fourth coordinate free. There are only \(O(T^3)\) witnesses on this exceptional hyperplane. The resulting count is \(O(Z^3T^3/K)\). Counting the same vector several times is harmless.

Integrate the upper bound \(\min(N,O(Z^3T^4/K^2+Z^3T^3/K))\) against \(T^{-2}\,dT\) for \(T\ge1\). Separately balancing the two terms with \(N\) at \(Z^{1/4}\) and \((Z/K)^{1/3}\) gives
\[
\sum_{z'}\lambda_1(\Lambda_{z'})^{-1}
\ll Z^{15/4}K^{-2}+Z^{11/3}K^{-5/3}.
\]
It matters here that the witnesses unable to determine the fourth coordinate occupy a hyperplane. Dropping that marked exception gives a weaker bound.

Now write \(z=g z'\) with \(g=\gcd_i |z_i|\), take \(Z\asymp R/g\) and \(K=\max(1,H/g)\). The existing ternary quadratic-norm estimate bounds each fiber at \(z\) by \(O_\eta(R^{1+\eta}/\lambda_1(\Lambda_{z'}))\). Inserting the last display and summing over \(g\) gives the claimed two terms: the powers in the \(g\)-sums are \(-7/4\) and \(-2\), respectively. The fixed-\(\delta\) saving follows by taking \(\eta\) sufficiently small. No short-vector equidistribution or uniformity in the prime factorizations is assumed.

## Reading the result from different local permutations

Fix three distinct roots on each side and an injection pairing those three. At a prime \(p\), let \(p^{h_p}\) be a modulus for which a local root matching exists extending the injection. The rest of that permutation may vary with \(p\), so the last two labels may swap. The product \(D=\prod_p p^{h_p}\) divides the three marked differences, by pairwise coprimality. If some injection has \(D\ge R^{2/5+\delta}\), the whole stratum contributes \(O_\delta(R^{4-c_\delta})\). There are just \(\binom53\cdot5\cdot4\cdot3\) possible injections: no sum over possible prime sets or permissible last-two permutations is needed.

The prime-power lemma supplies individual \(h_p\), including repeated roots; alternatively any direct matching certificate works. For instance with simple fibers one can use \(h_p=1\) and combine many shallow primes when their matchings agree on the three marks. This assertion neither assumes nor proves that arbitrary smooth content has a sufficiently large three-label product. Complete agreement on five labels still has the stronger existing cutoff \(R^{1/4+\delta}\); the present result is for genuine disagreement on the remaining pair.
