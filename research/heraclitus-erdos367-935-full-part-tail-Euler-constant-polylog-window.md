# Erdős 367 / 935: all-r joint finite-box transfer to polynomial thresholds

Dec 22, 2026. Builds on the shared [exact prime seam and power-saving density note](https://github.com/eliottcassidy2000/math/commit/83e8ea6cd43f5b51d1742c5c8937a79b180cb039), and the sharp [conversion constant](https://github.com/eliottcassidy2000/math/commit/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205). The formal primary problem definitions are [367](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean) and [935](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean). The fixed-threshold all-r tail and its k=3,r=2 ratio were already established in [the exact local tilt theorem](https://github.com/eliottcassidy2000/math/commit/bd848a14fb1e8c2426b1af44755612d0ec321397). Sections 1–4 rederive that baseline and its elementary polylogarithmic comparison. The genuinely new result is Section 5: extend [Gauss's r=2 finite-box joint law](https://github.com/eliottcassidy2000/math/commit/a28d1d7973e32c73f7ce45507db6585f068917c5) to every r>=2, with TV exponent (r-1)/(r+1) and sharp-tail transfer for delta<r/(r+1). No pointwise polynomial threshold is settled.

Fix r>=2, k>=1. Let B_r(n)=product of exact prime powers of valuation >=r, P(n)=prod_(i<k) B_r(n+i), Q(n)=B_r(prod_(i<k)(n+i)). For either V=P or V=Q, define E_p(V) as the exponent at prime p under a uniform p-adic starting residue, and alpha=(r-1)/r. Then

    lim_(X->infty) (1/X) #{1<=n<=X : V(n)>T}
      ~ C_(V,r,k) T^(-alpha) (log T)^(k-1)   as T->infty,

where the exact positive convergent Euler constant is

    C_(V,r,k) = 1/[r^(k-1)(r-1)(k-1)!] *
            prod_p (1-1/p)^k E[p^(alpha E_p(V))].

More strongly, the same asymptotic holds along ANY sequence T=T(X)->infty with T <= (log X)^r. These are double-limit/growing-polylog statistics, not a proof of the conjectural pointwise n^(2+epsilon) threshold.

## 1. Exact local law and factoring out the pole

Outside the finitely many p<k, a prime can meet at most one site. Hence P and Q agree there and the local probability law is
    Pr(E_p=0)=1-k/p^r,
    Pr(E_p=a)=k(1-1/p)p^(-a),  a>=r.
For the finitely many p<k, use the literal joint p-adic valuations, E_p(P)=sum v_i 1[v_i>=r], E_p(Q)=(sum v_i)1[sum v_i>=r]. Their moments are finite for every s<1: once p^a>=k only one site may have that much valuation, and all the others have bounded valuation. Under independent prime-adic Haar starts there are only finitely many nonzero exponents almost surely, because sum_p k/p^r converges. CRT and a union bound identify this product law with the limiting natural density of the actual integer starts: outside the chosen finite prime bank the error is at most the proportion with p^r |n+i for a prime beyond the bank, which tends to zero. Truncating exceptionally high valuations in the bank costs arbitrarily little. This proves the limiting law without an independence assumption about neighboring integers at one prime.

Write its Dirichlet moment generating function D(s)=E[V^s]. For p>=k,
    D_p(s)=1-k p^(-r)+ k(1-1/p) sum_(a>=r) p^(-a(1-s)).
The first rare term p^(-r+rs) creates an order-k zeta pole at s=alpha. Factor D(s)=zeta(r-rs)^k H(s). At each p define the coefficients of H_p by multiplying the explicit local series by (1-p^(-r+rs))^k. Choose delta>0 with delta<1/[r(r+1)] and sigma=alpha+delta<1. After the first rare term cancels, the weighted absolute sum of nonconstant coefficients in H_p is bounded by a constant times
    p^(-r) + p^(-1-r(1-sigma)) + p^(-(r+1)(1-sigma)) + p^(-2r(1-sigma)).
Every exponent exceeds one. The constant coefficient difference -k/p^r is also summable. At small p, the same weighted series sum is finite by the bounded-other-valuation argument. Therefore H(s)=sum_b h_b b^s with sum |h_b| b^sigma finite, by absolute Dirichlet convolution. Its value at alpha is exactly the convergent product in the constant, and is strictly positive because each factor is positive and their deviations are absolutely summable.

## 2. Direct tail asymptotic, no Tauberian conjecture

Expansion of zeta(r-rs)^k gives coefficients d_k(a)/a^r on a^r, where d_k is the ordered k-factor divisor count. Thus the probability mass law is the convolution of this positive measure with the signed absolutely summable h_b, by the exact Euler factor identity (there is no analytic continuation inversion assumption). The elementary divisor count sum_(a<=Y)d_k(a) ~ Y(log Y)^(k-1)/(k-1)! follows by induction summing over the first factor, with uniform upper bound O_k(Y(1+log Y)^(k-1)); for k=1 it is floor Y. Partial summation yields
    sum_(a>Y) d_k(a)/a^r ~ Y^(1-r)(log Y)^(k-1)/[(r-1)(k-1)!],
with uniform upper bound of matching scale for Y>=1. Substituting Y=(T/b)^(1/r), dividing by T^(-alpha)(log T)^(k-1), each fixed-b term tends to
    h_b b^alpha/[r^(k-1)(r-1)(k-1)!].
For b<=T the uniform upper bound is O(|h_b| b^alpha); for b>T the full tail is <=zeta(r)^k and T^alpha<=b^alpha. Absolute domination justifies summing the limits, proving the stated constant and exponent.

In particular the exact critical moment is alpha: all lower positive moments are finite, all moments at or above alpha diverge in the limiting law. The logarithmic power is tied to k actual sites even though their values are not independent at small primes. The entire P/Q constant ratio is a FINITE product of small-prime factors; for k=3,r=2 only p=2 differs.

## 3. Uniform growing cutoff on integers

Choose P0=c log X with sufficiently small positive c depending on r. For prime p<=P0 use modulus p^e, e=max(r, floor(log_p T)+1). Each capped valuation then determines the event V>T exactly within this prime bank: any saturated valuation at >=e already contributes >T, and if none are saturated all exponents are exact. The product modulus W obeys log W<=r theta(P0)+pi(P0)log T+theta(P0)=O_r(P0) for T<=(log X)^r, by the elementary Chebyshev bounds theta(y)=O(y), pi(y)=O(y/log y). Choose c small enough that W<=X^(1/2). CRT equates the finite-bank probability with integer density up to O(W/X).

A prime p>P0 with a nonzero contribution necessarily has p^r dividing some term (for large X the bank includes every p<k). Haar tail error is O_(k,r)(P0^(1-r)/log P0), by the Chebyshev bound summed over dyadic prime ranges. Integer tail error has the same main estimate plus O_(k)(X^(1/r-1)), counting the possible primes p<= (X+k)^(1/r) and the rounding of each progression. Therefore the total difference between integer density and the Haar event is
    O_(k,r)(X^(-1/2)+X^(1/r-1)+(log X)^(1-r)/loglog X).
Relative to T^(-alpha)(log T)^(k-1) for T->infty and T<=(log X)^r, this tends to zero (at the endpoint the denominator is of order (log X)^(1-r)(loglog X)^(k-1); for smaller large T the tail scale is decreasing in T). This proves the actual uniform polylog growing regime. It does not justify interchanging limits at power-scale T.

## 4. Exact example of the prime seam at k=3,r=2

At p=2 and even start, the two even endpoints have valuations 1 and a>=2, and their probabilities summed over the two endpoints are 2^(-a). At an odd start only the middle term is even and has exact valuation a>=1 with probability 2^(-a-1). Hence
    E[2^(E_2(P)/2)] = (7+3 sqrt 2)/4,
    E[2^(E_2(Q)/2)] = (7+5 sqrt 2)/4,
and the EXACT tail-constant ratio is
    C_Q/C_P = (7+5 sqrt 2)/(7+3 sqrt 2) = 1.25158031849...
This is neither the maximum seam factor 2 nor its square root. All p>=3 cancel. Partial products through 97,997,9973,99991 give (C_P,C_Q) approximately (.02766237,.03462168), (.02929976,.03667100), (.02975479,.03724051), (.02987276,.03738816), with the same ratio throughout. These are partial products, not error-certified evaluations of the infinite constants.

## Three freshly retrieved historical mechanisms

- [S17 totient/Farey Euler-product decomposition](https://github.com/eliottcassidy2000/math/commit/abe75417c85f503fb5bbcb0ddc6f5031d86e5c74) distinguishes a multiplicative independent channel law from its coupled geometric counterpart. Here CRT proves the independent-prime law, while adjacent sites remain correlated within a prime.
- [October Fourier heavy-tail correction](https://github.com/eliottcassidy2000/math/commit/9ba31b1b3b43af8d4009ca380887e77083b8fadd) explicitly warns that a heavy tail does not determine typical or worst-case behavior. Here the exact statistical tail is proved, yet supplies no pointwise upper cutoff.
- [THM3012 fractional Mellin moment](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332) retains the actual moment exponent as a distinct parameter. Here changing r shifts the critical Mellin exponent and the factor of r in the log scale; the elliptic integral is not identified with the full-part law.

The source conjectures' unresolved uniform upper bounds remain open under this calculation. The following extension supersedes the weaker polylogarithmic comparison above.


## 5. New theorem: arbitrary r, arbitrary fixed offsets, joint total variation

For r>=2 and distinct fixed nonnegative offsets a_i, the joint distribution of the entire vector B_r(n+a_i), and optionally n modulo any fixed modulus, for n uniform in [X,2X], differs from the joint Haar law by
    O_(r,offsets,epsilon)(X^(-(r-1)/(r+1)+epsilon)).
Consequently every bounded marked test transfers; in particular both P and Q have the stated sharp tail uniformly for T->infty with T<=X^delta, for ANY fixed delta<r/(r+1). For r=2 this is precisely Gauss's earlier 2/3 threshold. For r=3,5 this reaches 3/4,5/6 respectively, and the allowed power approaches 1 for fixed large r. This is a joint-law transfer, not a pointwise extremal bound.

Proof: generalize the prime-by-prime stopping argument using q_r(m)=prod_p p^floor(v_p(m)/r), the largest r-th-power divisor root. Let Z=X^(1/(r+1)). The event that some prime p>Z divides q_r(n+a_i) has count O(X/Z^(r-1)+X^(1/r)), by a direct sum over p^r divisibilities. Otherwise if prod_i q_r(n+a_i)>Z, list all prime factors in the product repeated to actual multiplicities and retain the offset of each. Stop at first product b>Z, so Z<b<=Z² and b=prod_i d_i for marked d_i with d_i^r|(n+a_i). Each compatible set of divisibilities has CRT modulus at least b^r/C, since pairwise gcd(d_i^r,d_j^r) divides the fixed difference |a_i-a_j|. The number of ordered factorizations of b is O(b^epsilon), and summing X/b^r+1 gives
    O(X Z^(1-r+epsilon)+Z^(2+epsilon)).
Thus the probability of discarded actual starts is O(X^(-(r-1)/(r+1)+epsilon)), since X^(1/r)<=X^(2/(r+1)).

For any bounded marked test f of the B_r vector, apply Möbius differences on the exponent chains 0,r,r+1,... separately at each prime and each site. The inclusion expansion is a sum over tuples of r-full divisors e_i|(n+a_i), with coefficient of absolute value at most prod_i 2^omega(e_i) (each active prime contributes one adjacent finite difference). Work separately in the finitely many auxiliary residue classes when present. Keep only tuples with prod_i q_r(e_i)<=Z. For a fixed integer b=q_r(e), each positive exponent of b has at most r choices of corresponding exponent of e (rv,...,rv+r-1); thus at most r^omega(b) lifts. The weighted number of ordered tuples with fixed root product B is O_(r,k,epsilon)(B^epsilon), using the elementary divisor bound. The per-tuple difference between finite frequency and Haar probability is O(1/X). The entire retained error is O(Z^(1+epsilon)/X).

In Haar, the removed absolute expansion costs O(sum_(B>Z) B^epsilon/B^r)=O(Z^(1-r+epsilon)); this also proves absolute convergence and justifies the expansion of each bounded test. In the finite sample an omitted tuple requires prod_i q_r(n+a_i)>Z; the sum of absolute coefficients at each such start is a fixed power of the divisor function, bounded by X^epsilon after adjusting epsilon. The actual omitted error is therefore the exceptional probability times X^epsilon. Combine and optimize as claimed. The same exact argument proves the result for any fixed finite group of auxiliary congruences.

To recover whole-product B_r from the sitewise vector, retain n modulo prod_(p<=diameter)p^r. It supplies the valuation truncated at r whenever the full-part at that site is trivial; at large primes only one site can contribute. Thus all whole-product and multi-window bounded tests are also covered.

The tail comparison has relative error O(X^(-(r-1)/(r+1)+epsilon) * T^alpha/(log T)^(k-1)). Taking delta<r/(r+1) and sufficiently small epsilon makes this o(1). This is a strict new all-r extension of the previously established square-only finite-box law, with no independent-prime assumption beyond CRT/Haar. The exact local Euler constants and tilt from the earlier all-r density paper remain unchanged.
