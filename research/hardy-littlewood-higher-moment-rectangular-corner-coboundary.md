# Higher sieve moments: rectangular sums telescope to the corners

This extends the [one-lag sieve coboundary](https://github.com/eliottcassidy2000/math/blob/d04212fdaec2112f851c7c9bd3428817d0f518aa/research/weil-five-phase-sieve-sliding-variance-coboundary.md) and the [higher spectral denominator calculation](https://github.com/eliottcassidy2000/math/blob/0c28b60e7a69e5008a76714022090cc4ab25ae1b/research/ramanujan-higher-sieve-polyspectra-reduced-denominator-tail.md). The objects below are sieve models of quadratic digit tests and parallel twin starts, not prime correlation functions.

Let \(K_r\) be the centered \(r\)-point moment surface in its \(d=r-1\) lag coordinates, on the product of prime residue spaces, with normalized Haar measure. A box samples each lag on a run with positive step \(s_i\) and length \(H_i\). Let \(P_i\) project onto modes invariant under step \(s_i\) in lag \(i\). Define the mixed part
\[
K_r^\perp=\prod_{i=1}^d(I-P_i)K_r.
\]
For unit steps this is just \(K_r\).

**The unnormalized sum of \(K_r^\perp\) over the box has bounded Haar \(L^2\) norm, uniformly over all lengths and positive steps.** More exactly, the mixed part is a product of \(d\) finite differences of one \(L^2\) function whose norm is bounded in terms of \(r\) only. Therefore the normalized mean has root mean square \(O_r(1/\prod_i H_i)\), with the upper bound uniform in translating the starting phases (Haar averaging is still over all starting phases). This order is attained on infinitely many boxes, already for unit steps.

The stronger conclusion at growing wheel lengths is as follows. If each \(H_i\) is divisible by the product of the allowed primes up to \(Y\), the squared \(L^2\) norm of the *unnormalized* box sum is
\[
O_r\big(Y^{-(r-1)}/\log Y\big)\quad(r\ge3),\qquad
O\big(Y^{-4}/\log Y\big)\quad(r=2).
\]
These are upper bounds; the displayed wheel exponents are not asserted sharp.

## Fourier argument

Use neutral tuples \((\lambda_0,\lambda_1,\ldots,\lambda_d)\) with \(\sum\lambda_i=0\), and take lags at indices \(i\ge1\). The published local Fourier factors are \(a_p(0)=1\) and \(0<a_p(k)\ll p^{-2}\) for nonzero \(k\) at allowed odd primes (parallel twins, or split primes for \(4x^2+1\)). Each surviving centered tuple has every \(\lambda_i\) globally nontrivial. Write \(B(\lambda)=\prod_p\prod_i a_p(k_{i,p})\). Killing \(P_i\) removes exactly those tuples with \(s_i\lambda_i=0\).

On the remaining tuples define the potential by Fourier coefficients
\[
\widehat{U}(\lambda)=\frac{B(\lambda)}
 {\prod_{i=1}^d(1-\exp(2\pi\mathrm i s_i\lambda_i))}.
\]
The reduced denominator \(q_i\) of \(\lambda_i\) is squarefree, and each nonzero divisor in this formula has modulus at least \(4/q_i\). Hence a squared coefficient is at most \(|B(\lambda)|^2\prod q_i^2\). To sum this majorant, drop the global nontriviality constraints and factor by primes. At a fixed prime suppose \(j\) of the \(r\) entries are nonzero, including \(b\) lag entries with \(b\le j\). If the local tuple is not entirely zero, neutrality forces \(j\ge2\). There are at most \(O_r(p^{j-1})\) ways to specify it. Its total contribution at this support is
\[
O_r(p^{j-1}p^{-4j}p^{2b})=O_r(p^{-3j-1+2b})=O_r(p^{-j-1}).
\]
Thus each Euler factor is \(1+O_r(p^{-3})\), giving a convergent bound independent of the stride. For \(r=2\), necessarily \(b=1,j=2\), so the local excess is \(O(p^{-5})\). Telescoping in \(d\) directions gives a signed sum of the \(2^d\) translates of \(U\) at the end corners of the sampled box. This proves the bounded discrepancy. For sharpness in order, fix one allowed prime \(p>r\), choose lag frequencies \(1/p\) and origin \(-d/p\), and take all \(H_i\equiv1\bmod p\) with unit steps. The contribution of this one nonzero coefficient bounds the \(L^2\) norm of the unnormalized box sum from below by a positive constant.

For the growing-wheel bound, a surviving tuple must have at least one prime \(>Y\) in the denominator of **each** lag. Assign one such witness to each lag and group the lags that chose the same witness. For a group of \(k\) lag coordinates, sum its witness factor over the large primes. The preceding local bound is \(O_r(p^{-\max(2,k)-1})\); the resulting prime tail is \(O_r(Y^{-k}/\log Y)\), using the elementary upper bound for the prime counting function. Multiply these estimates for the distinct witness groups, and multiply by the bounded Euler product on the unrestricted primes. Sum over the finitely many partitions of the \(d\) lags. This gives \(Y^{-d}/\log Y\). When \(r=2\) use the improved local exponent 5. The corner multipliers have modulus at most \(2^d\) and only reduce the support.

## Why subtracting only the box mean is not enough on a residue rail

For \(r=3\) and steps \((5,5)\), take \((\lambda_1,\lambda_2)=(1/5,1/13)\) and let the origin close the neutral triple. This is a nonzero Fourier coefficient in **both** sieve models and all three characters are globally nontrivial. The first lag is invariant under step 5, while the second is not. Removing only the fully invariant projection \(P_1P_2\) keeps this term. In the unnormalized box sum its multiplier grows like \(H_1\) along \(H_2\equiv1\bmod13\). Thus the fully mixed projection is essential; the ordinary residue-conditioned mean alone generally does not give a bounded box sum.

This gives a reusable sliding-box check on the higher-order sieve forecast. It does not estimate the observed prime residual.
