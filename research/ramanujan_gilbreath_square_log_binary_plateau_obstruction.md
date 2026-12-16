# The binary prime-density plateau cannot extend to the square-log scale

Assume RH. Put ell=log X and average integer starts L in [X,2X]. For H an integer let C_H(L)=(ell/H)(pi(L+H)−pi(L)). Uniformly for
```
H/ell^(3/2) -> infinity, with H <= ell^2,
```
there is an absolute c>0 such that
```
||dist(C_H,{0,4})||_2 >= c H/ell^2 .
```
In particular at H=floor(lambda ell²) for any fixed 0<lambda≤1, the binary defect is bounded away from zero. The same conclusion holds on the fixed mod-8 sample. This contrasts with the [upper endpoint plateau criterion](https://github.com/eliottcassidy2000/math/blob/78e4a1276c9d02a6748c7ee86778dfb4816d4ecd/research/gilbreath-phase-rigidity-forces-prime-count-plateaux.md), which asks for binary ordinary counts at each fixed strictly subquadratic exponent. The bound here is decaying at those exponents. It does not by itself improve 12 or prove Gilbreath.

## The incremental cost

Use the same uniform pair upper sieve as in the [localized deficit ledger](https://github.com/eliottcassidy2000/math/blob/6c90fabc9cdc13467c1b4a2d71e406716a4c211d/research/gilbreath-first-moment-localized-pair-sieve-deficit.md), now just with an absolute constant. For any interval of h polylogarithmic offsets, the raw count has second moment O(h/ell+h²/ell²), uniformly under shifts of the offset interval. The diagonal is PNT. Off the diagonal use the sieve and sum its standard singular factor over differences up to h, which is O(h) by the positive divisor expansion (the mean factors sum as a convergent Euler product). For a shift t≤h, C_H(L+t)−C_H(L) consists of two end strips of length at most h. Consequently its L² norm is at most C(h+sqrt(ell h))/H. The same estimates hold when averages of integer starts are shifted by O(ell²): any boundary contribution is negligible since C_H≤ell and the sample has order X starts.

Write J=4·1_{C_H>2} and e=||C_H−J||_2. The key is to count *label changes*, not to sum the L² norm of the increments. At one shift of at most h,
```
Pr(J(L+t)!=J(L)) << e² + h²/H² + ell h/H² .
```
Indeed a label change has squared size 16, so this is the triangle inequality in L² followed by squaring. Subdivide a shift t≤K into at most 1+K/h increments and union-bound their label changes, doing so on the translated start distributions. Hence, for h≤K,
```
sup_(t<=K) Pr(J(L+t)!=J(L))
 << (1+K/h)e² + Kh/H² + K ell/H² + o(1).
```
The boundary o(1) stays negligible even after a polylogarithmic number of increments. The improvement over chaining norms is that the smooth h² cost survives a linear, rather than quadratic, number of increments.

## Compare with averaging at the RH scale

Take K=floor(A ell²), with A an absolute constant large enough below. The average of C_H(L+t) for 0≤t<K is exactly the average of C_K(L+s) for 0≤s<H by interchanging the two sums. The [RH Selberg mean-square estimate](https://doi.org/10.1017/S1446788723000113) bounds its L² distance from one by O(A^(−1/2))+o(1): apply the estimate uniformly to the translated starts and use Minkowski. Standard partial summation (or replacing each prime log weight by ell using PNT on the diagonal and the pair bound above) transfers the estimate to these ordinary counts. Prime powers in the short offset interval contribute o(1) in L²; their total over starts is O(K sqrt(X) log² X), and their maximum normalized value is polylogarithmic. Choose A so this distance is at most 1/4 for large X.

Since |J−1|≥1 pointwise, the same distance is at least 1−e−4 sqrt(sup_t Pr(J(L+t)!=J(L))). Choose h=floor(eta H²/K), with an absolute sufficiently small eta>0. There is no rounding problem because H/ell^(3/2) tends to infinity. Then Kh/H²≤eta and K ell/H²=o(1). If e is less than a sufficiently small constant times H/K, the displayed probability bound is arbitrarily small, contradicting the distance bound. Thus e is at least c H/ell². Passing to the fixed phase uses the chart's usual phase transfer: shifting starts by at most seven changes C_H pointwise by O(ell/H)=o(H/ell²) in this range; distance to {0,4} is 1-Lipschitz.

A sharper connection to the first-moment endpoint would require a quantitative relation between the deficit at 12 and a read whose bandwidth approaches the square-log scale. The fixed-subband criterion does not supply that rate. The new obstruction says precisely where a binary plateau must break, even if it survives through all fixed subquadratic logarithmic exponents.

## A logarithmically thin top band gives a quantitative ledger entry

Put N=floor(ell²/2) and take the contribution of the actual harmonic kernel on [N,2N], normalized to have mean one. Call this read S. Its normalized weights are O(1/N), their interior differences for a shift h are O(h/N²), and truncation creates two end strips. The pair estimate bounds the increment in L² by O(h/N+sqrt(ell h)/N), just as for C_N: the end strips are unchanged in the argument, and the interior difference is bounded by O(h/N) times a normalized count on a band of length O(N). Averaging S over K starts is a positive convex combination of shifted C_K. The preceding proof therefore gives ||dist(S,{0,4})||_2>=c_0>0.

Let alpha be its weight in the full normalized medium-band read B; alpha is comparable to 1/log ell. If D denotes the nonnegative part of the exact two-band ledger
```
D = E[dist(B,{0,4})²] + sum_i alpha_i E[(B_i−B)²],
```
then D>=c_0² alpha/(1+alpha). Indeed dist is 1-Lipschitz, so c_0<=||S−B||_2+||dist(B,{0,4})||_2, and Cauchy–Schwarz gives the claim. Thus the *positive ledger* loses Omega(1/log ell) at a square-log top band. The upper bound on the remaining signed sieve term and all reduction errors would have to be quantitative at that smaller scale to turn this into a numerical deficit for the original first moment; their known o(1) control is not sufficient.
