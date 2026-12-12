# The slower noninteger endpoint sets the coherent approximation rate

**Proved.** Let f be the normalized density
$$
f(x)=C x^{a-1}(1-x)^{b-1}P(x),\qquad a,b>0,
$$
where P is a fixed real polynomial strictly positive on [0,1]. If at least one of a,b is not an integer, set γ equal to the minimum of the **noninteger** parameters (ignore an integer endpoint even if its exponent is smaller). The optimal TV error of an L-auxiliary deterministic deletion-coherent tournament bank is Θ_(a,b,P)(L^(−γ)), uniformly over every active chart size. Thus Beta(1/2,3/2), for example, is limited by the left endpoint, while Beta(1,3/2) is limited by the right and converges at L^(−3/2). This extends [the one-endpoint theorem](https://github.com/eliottcassidy2000/math/commit/44fb7f533ed481ff7a716ef60e7df4ffa77a8148), not the [finite exact moment obstruction](https://github.com/eliottcassidy2000/math/commit/b8e01d4dd4be795c1ba0d141a5704b002373cbc9).

The coherent bank is precisely a nonnegative mixture of normalized degree-(L−1) Bernstein functions and endpoint atoms, with mixture weights in 1/L! steps, by [the marked gap dictionary](https://github.com/eliottcassidy2000/math/commit/75b0e7ab1ae856790c089fff71bd412ff78f470a). The maximum TV over active sizes equals mixing-law TV, since the survivor proportion converges to its shared thinning parameter and the chart law is obtained by a common Markov kernel.

## Positive construction with both endpoints present

At a noninteger left endpoint, write a=m+κ with 0<κ<1 and set
$$
x^{a-1}=x^m\sum_{j\ge0}c_j(1-x)^j,\qquad c_j=(1-\kappa)_j/j!.
$$
At an integer left endpoint retain the exact monomial x^(a−1). At the right endpoint use the same construction with b and x replaced by 1−x; integer right endpoints are again exact. The series are the [generalized binomial expansion](https://dlmf.nist.gov/4.6.E7), with all coefficients nonnegative. Truncate each nontrivial series at J=⌊(L−1−d−m_L−m_R)/2⌋, where m_L,m_R are the displayed fixed monomial exponents and d is a fixed degree at which P has all Bernstein coefficients positive. Such a degree exists: at Bernstein degree d the coefficient at j is P(j/d)+O_P(1/d), uniformly, by the falling-factorial formula. Products of nonnegative Bernstein polynomials have nonnegative Bernstein coefficients, and degree elevation preserves these signs. The construction thus yields an allowable shape of degree at most L−1.

Replacing one series at a time and using positivity, the dropped mass from the left is bounded by
$$
C\,\max(P)\sum_{j>J}c_j B(m+1,b+j)=O(J^{-a}).
$$
Indeed c_j=O(j^(−κ)) and B(m+1,b+j)=O(j^(−m−1)). The right loss is O(J^(−b)) if that side is noninteger, and zero if that side is integer. Renormalize then round the mixture weights with sum one to the factorial grid, at additional TV O(L/L!). This proves the upper bound. If both endpoint parameters are integers, the entire density already has nonnegative coefficients in some fixed degree; when the coefficients of the normalized density are rational the law is then exact for all sufficiently large L by absorbing their fixed denominators into the factorial grid (equivalently apply the marked gap criterion).

## A separate certificate at each noninteger endpoint

At the left use odds w=Lx/(1−x). For each competitor with interior density q the transform
$$
L^{a-1}(1+w/L)^{L-1}q(w/(L+w))
$$
is a polynomial in w with nonnegative coefficients. On compact subintervals of w>0 the target transform converges uniformly to C P(0) w^(a−1)e^w; the right endpoint factor only contributes a multiplier tending to 1. If a is noninteger then the derivative of order ⌊a⌋+1 of this limit is strictly negative in a sufficiently small positive window. A translated average of the corresponding fixed-step forward difference remains strictly negative for all large L, whereas it is nonnegative for the competitor. Changing variables back bounds the transformed test error by O(L^a times mixing TV). The test is supported strictly inside (0,1), so endpoint atoms cannot help. This forces Ω(L^(−a)). Reflect the argument to get Ω(L^(−b)) whenever b is noninteger. Taking the larger of the two error bounds proves the claimed rate. Both certificates are local and do not require the actual finite-chart rule to expose its auxiliary names to the observer.
