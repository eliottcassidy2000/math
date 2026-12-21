# Burns's MRB family has a smooth but nonanalytic corner

Burns's [word-complexity family](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM) is
`C(a)=sum_(n>=1)(-1)^n ((1+a(n-1))^(1/n)-1)`.
Its original complexity interpretation starts at a=1, which gives the usual MRB constant. His [geometry paper](https://marvinrayburns.com/ThegeometryV11.pdf#page=1) interprets those roots as cube edges; [Rationale, Structure, Computation, and Arithmetic](https://www.academia.edu/172013743/The_MRB_Constant_Rationale_Structure_Computation_and_Arithmetic), §3.1, uses Euler differences to accelerate the alternating series. Here only finitely many Euler steps are needed, but the number of steps must depend on the number of parameter derivatives. This is the same structural distinction as the archive's [MRB Euler envelope](https://github.com/eliottcassidy2000/math/commit/d7f4ae6d1bb027a57811ea51e5b47fa44332eca3): cancellation and raw size have different jobs.

**Result.** The extension to a≥0 is right-smooth to all orders at zero, but admits no analytic germ there. Its first expansion is

    C(a) = (log 2 − 1/2)a
         + (3 log 2 − 5/4 − π²/12) a²/2 + O(a³).

The second derivative at zero is about +0.006974508. Consequently the analytic family is strictly convex for small positive a. This does not decide Burns's concavity conjecture on a≥1; it rules out extending such a concavity claim to the whole nonnegative parameter line.

## All right derivatives from the even/odd fold

Put F(a,x)=(1+a(x−1))^(1/x)−1. For integers k≥1 and r≥0, uniformly on 0≤a≤1 and x≥2,

    |∂_x^r ∂_a^k F(a,x)| ≤ C_(k,r) x^(k−1−r).

Indeed, ∂_a^k F is (x−1)^k times the falling factorial (1/x)_k times G=(1+a(x−1))^(1/x−k). The first two factors give x^(k−1) with an extra x^−1 per x-derivative. G is uniformly bounded. The j-th derivatives of log G are O_(k,j)(x^−j) for j≥1: a/(1+a(x−1))≤1/x on this parameter range, and the derivatives landing on 1/x times the logarithm cost only O(log x/x), which is bounded. For k=0, the same calculation gives ∂_x^r F=O_r((1+log x)x^(−1−r)).

Take the forward difference Δb_n=b_n−b_(n+1). On alternating sums starting at n=1 with sign (−1)^n,
`S(b)=−b_1/2+S(Δb)/2`.
For a>0 this holds by telescoping partial sums; iterate R steps. The tail written in terms of Δ^R F and its first k parameter derivatives is absolutely, uniformly convergent also at zero when R>k. This follows by expressing Δ^R as an integral of the R-th x derivative over a unit R-cube. The remaining R boundary terms are finite analytic expressions. This proves right smoothness, to arbitrary fixed order, without interchanging the original series with an unbounded derivative at a=0.

At a=0 the kth derivative equals the Abel value of
`sum_(n>=1)(-1)^n (1/n)_k (n−1)^k`
where (u)_k is falling. To see this, insert r^n, take the corresponding finite Euler identity (its multiplier is r/(1+r) on Δ and −r/(1+r) on the first term), and let r increase to 1 in the absolutely summable Δ^R tail. The differentiated coefficient is a Laurent polynomial in n, so this is a finite recipe from alternating sums of powers and Dirichlet eta values. For k=1 it is the signed Abel sum of 1−1/n; for k=2 it is that of −n+3−3/n+1/n². This yields the displayed coefficients. For example the second is positive using log 2>0.69314 and π<3.14160.

## Why this smooth germ cannot be analytic

The same paired series is normally convergent on compact subsets of the upper a-half-plane using principal logarithms: the difference of successive n-terms is O_K((1+log n)/n²), by differentiating with respect to real n for n large. It is holomorphic there and agrees with the defining real series through any positive real point.

Fix N≥2 and a_N=−1/(N−1). In a small disk at a_N not containing zero or any other a_n, every term except N has a holomorphic continuation from the upper half-disk. For the tail write log(1+a(n−1))=log(n−1)+log(a+1/(n−1)), choosing the local log continued from above; the same paired estimate proves normal convergence on this disk. The isolated N-term is a nonzero multiple of (a−a_N)^(1/N) plus a constant. It cannot be canceled by the holomorphic remainder. Thus every a_N is a genuine branch point as seen from above. They accumulate at zero. Any analytic germ at zero agreeing on a positive interval would agree in its upper half-disk and extend across some a_N, a contradiction.

The old half-address comparison has a precise counterpart: the even/odd fold buys every fixed number of parameter derivatives, but never opens a common analytic disk. Smoothness of these weighted constants is not evidence that the recursive word-complexity layers share one analytic continuation across the periodic endpoint.
