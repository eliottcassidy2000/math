# A uniform Gaussian law for a randomly signed mirror controller

For any sequence of controller tournaments C_n on n mirror pairs, choose all comparison and seam polarities independently and fairly. Let F_n be the literal number of mirror-fixed Hamilton paths. In contrast to the extreme marked families, a typical marking satisfies an asymptotically Gaussian law around n!, **regardless of the choice of controller**.

Put d_i=d_i^+(C_n), V_n=∑_i [2d_i(d_i−1)+d_i], and σ_n²=V_n/[n(n−1)²]. Then
```
√n (F_n/n!−1)/σ_n  ⇒  N(0,1),
Var(F_n/n!) = V_n/[n²(n−1)²] + O(n^(−2)),
1/2−O(1/n) ≤ σ_n² ≤ 2/3+O(1/n).
```
The variance endpoints are attained asymptotically by regular and transitive controllers, respectively. No assumption of a limiting score distribution is needed; if σ_n² has a limit, it gives the variance of the unstandardized √n fluctuation.

## The deep sign terms are negligible in L²

Use the [exact Walsh spectrum](https://github.com/eliottcassidy2000/math/blob/a6859cdb14beda02d493c19b71a0e03c61741597/research/chan-pak-mirror-controller-exact-walsh-spectrum.md). At level 2k there are at most binom(n,k)·(n²/2)^k choices: choose the k active controllers and their two selected marks each, ignoring all adjacency restrictions. A character has at most k nontrivial forest components, so its squared normalized coefficient is at most
```
4^k / [ n(n−1)···(n−2k+1) ]² .
```
The denominator before squaring is at least (n/e)^(2k): the geometric mean of the largest 2k terms of 1,…,n is at least that of all n terms, and n!≥(n/e)^n by integration of log. Thus the level variance is bounded by (2e^4/n)^k/k!. Summing k≥2 yields O(n^(−2)), uniformly over C_n. This is also the squared L² error after retaining only the quadratic term.

## Independent owner sums

Let S_i be the sum of the d_i ordinary signs controlled by i, and m_i its seam sign. By the degree-two coefficient, the quadratic component of F_n/(n−2)! is
```
sum_i Z_i,       Z_i=d_i−S_i²−m_i S_i .
```
These terms are independent because every mark has exactly one owner. Their means vanish, and their variances are 2d_i(d_i−1)+d_i. Also E[Z_i^4]=O((d_i+1)^4), since a moment of order eight of a sum of fair signs has at most four independently named indices in each surviving monomial. Thus the sum of fourth moments is O(n^5). Meanwhile V_n is of order n³: Cauchy–Schwarz with ∑ d_i=n(n−1)/2 gives the lower variance endpoint, and ∑ binom(d_i,2) is the number of transitive triples, at most binom(n,3), giving the upper endpoint. These inequalities are attained to first order by the stated controllers. Lyapunov's criterion gives the Gaussian law for the owner sum; the O(n^(−2)) remainder in variance vanishes after multiplying F_n/n!−1 by √n. This proves all claims.

The result compares random markings of any fixed controller, not a uniform sample over tournament isomorphism classes. In particular it does not equate full Hamilton counts with mirror-fixed counts or produce a prime-coverage theorem.
