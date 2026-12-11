# The Hamilton first-contact rook proxy removes both leading collision errors

Let M=m+1, u=1/M, r=1-u, p_t=u r^(t-1) for t>=1, and let xi_(t,j) be independent fair signs. For a sample of actual first-contact times T_j in an iid M-label run stream, put Z=E_T product_j(1+xi_(T_j,j)). [Euclid](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796989674790219) bounds the error of the full independent site product W=product_(t,j)(1+p_t xi_(t,j)), and [Nemenyi](https://github.com/eliottcassidy2000/math/commit/57e8a21eb16649c2363fa13ff23e0249a2e74791) isolates the leading same-site collisions after enforcing one hit per coupon.

Project W onto sign monomials containing at most one site per coupon AND at most one coupon per site. Call the result V. This is the weighted rook sum
```
V = sum over all nonattacking rook sets A of product_((t,j) in A) p_t xi_(t,j).
```
The empty set contributes 1. We prove the sharp next-scale error:
```
M^2 E[(Z-V)^2] -> (491/3072) exp(1/2).
```
Thus forbidding both collision types improves the root mean square error from order M^(-1/2) to order M^(-1). This is a random-mask proxy, not a deterministic Rule 30 assertion or a critical short-spine law.

## Exact coefficient ratio

Fix k distinct coupons, and let a specified rook monomial assign them to times t_1<...<t_k. Let g_j be the number of unmarked time slots before the next marked hit when j of the k specified coupons are still unseen. Its coefficient in Z is u^k times product_j(1-ju)^g_j: outside marked slots no outstanding coupon may be hit, and each marked slot has its prescribed label. Its coefficient in V is product_i p_(t_i). A previously marked hit contributes to the exponent of r for every hit after it. It follows that the ratio R of the two coefficients is
```
R = r^(-k(k-1)/2) product_(j=1)^k [(1-ju)/r^j]^g_j.
```

For squared V-coefficients, each specified k-coupon set induces k independent times with probability mass proportional to p_t^2, restricted to distinct times. The unconstrained times are geometric with parameter 1-r^2. For fixed k their ties vanish as u tends to zero. Their ordered gaps multiplied by u converge to independent E_j of rates 2j, j=k,...,1. Taking logarithms in the ratio,
```
(R-1)/u -> A_k = k(k-1)/2 - (1/2) sum_j j(j-1) E_j.
```
Consequently E[A_k]=3k(k-1)/8 and Var(A_k)=k(k-1)(2k-1)/96.

For justification under the sum, use k at most floor(log(1/u)) for the following bounds. The positive log of R is at most C u k^2 because (1-ju)<=r^j. Also |log R|<=C(u k^2+u^2 k^2 max(t_i)) by Taylor's formula and the sum of the gaps. Hence the squared scaled difference is bounded by C k^4(1+u max(t_i))^2. Uniform geometric moments bound its expectation by a polynomial in k, and for fixed k they give uniform integrability (one can equally use fourth moments). We use the unnormalized expectation with the indicator of distinct times, so no conditioning denominator is needed. The k-coupon weight before the distinctness restriction is binom(m,k)(sum p_t^2)^k <=1/k!, tending to 2^(-k)/k!. Above the logarithmic cutoff, the squared coefficient sum of Z and of V is at most 2/k! (use the actual-stream two-fold tie formula for Z and the unrestricted independent time law for V), so even after division by u^2 the omitted tail vanishes.

By Walsh orthogonality, the limiting constant is sum_k 2^(-k) E[A_k^2]/k!. For K Poisson(1/2), E[K^2(K-1)^2]=17/16 and E[K(K-1)(2K-1)]=1. Hence after removing the exp(1/2) weight the two terms give 153/1024+1/96=491/3072.

## Exact evaluation and numerical control

The k-th terms of E[Z^2], E[ZV] and E[V^2], with the binomial coefficient included, each begin at 1 for k=0. Successive multipliers are respectively
```
(1-ku)/(k(2-ku))
(1-ku)/k * r^(k-1) * ku/[1-(1-ku)r^k]
(1-ku)*u*r^(2(k-1))/(1-r^(2k)).
```
The first is the two-stream tie race. In the middle, conditional on j outstanding specified coupons, the waiting gap to the next one is geometric with success j u; summing its factor r^(j g_j) gives the displayed product. The last multiplier follows from the elementary symmetric sum of the squared weights over distinct times, using their increasing gaps. Summing the three series and taking ZZ+VV-2ZV, then dividing by u^2 exp(1/2), gives 0.15382455 at m=100, 0.15921622 at m=1,000, and 0.15976913 at m=10,000, approaching 0.15983073.

For the full product W, the excluded monomials account for the entire first-order O(1/M) squared error. Under its squared coefficient probability each cell is independently selected with odds p_t^2. The expected number of duplicated coupon pairs tends to u/8 at first order, from m(sum p_t^2)^2/2. The expected number of duplicated site pairs has the same first-order u/8, from binom(m,2) sum p_t^4. Distinct collision pairs occurring together have probability O(u^2) in total: disjoint pairs use the product of their probabilities, and pairs sharing a cell use three selected cells, with sums bounded by the geometric powers and the m index count. Thus the discarded norm squared is exp(1/2)u/4+O(u^2), half from each type. Z has zero coefficient there. The rook estimate identifies, and sharply quantifies, the residual dependence on all the *legal* monomials.
