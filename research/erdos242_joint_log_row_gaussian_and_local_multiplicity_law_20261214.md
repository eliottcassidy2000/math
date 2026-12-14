# Joint Gaussian rows and the surviving local law of Egyptian multiplicities

Continue [Euler’s fixed-row divisor equidistribution](https://github.com/eliottcassidy2000/abstract-structures/commit/2d81ca97fa9fcbb71a88cb751f98ad9f2bd6eca6). The rows have asymptotically independent **Gaussian logarithmic counts**, but their exact square-factor corrections need not be independent. One can keep both at once, unconditionally.

Fix distinct positive residuals \(r_1,\ldots,r_k\equiv3\pmod4\), and sample uniformly among primes \(P\le x\) in any fixed reduced progression imposing \(P\equiv1\pmod4\). Put \(X_i=(P+r_i)/4\), let \(F_i\) be the full unordered number of decompositions whose smallest denominator is \(X_i\), and write \(L=\log\log x\). Then jointly
\[
 \left(
 \left(\frac{\log\max(F_i,1)-(\log3)L}{(\log3)\sqrt L}\right)_i, \left(\frac{2\phi(r_i)F_i}{3^{1+\omega(X_i)}}\right)_i
 \right)
 \quad\Longrightarrow\quad (G,V).
\]
Here \(G\) has k independent standard Gaussian coordinates and is independent of the entire vector \(V\). The latter is a **joint local product**, not generally an iid vector. None of the claims concerns residuals growing with x.

## The local product, including its atom

For each rational prime ℓ sample independently a Haar-uniform ℓ-adic unit \(\mathcal P_\ell\) subject to the part of the fixed input progression at ℓ. Set \(v_{\ell,i}=v_\ell((\mathcal P_\ell+r_i)/4)\). Define
\[
 g(0)=g(1)=1,\qquad g(a)=(2a+1)/3\quad(a\ge2),\qquad
 V_i=\prod_\ell g(v_{\ell,i}).
\]
Only finitely many terms differ from one, almost surely. Indeed outside the finitely many progression and shift primes, \(\Pr(v_{\ell,i}\ge2)=1/\phi(\ell^2)\). The event that **all** corrections are one is the product of the local no-square factors. Away from the fixed modulus and ℓ=2, the factor is
\[
 1-\frac{\#\{\text{distinct nonzero classes }-r_i\bmod\ell^2\text{ with }\ell\nmid r_i\}}{\phi(\ell^2)}.
\]
The remaining factors are computed within the progression, not by treating the rows independently. If two offsets are distinct modulo ℓ² at a good prime, their local square events are disjoint. For one good coordinate \(\mathbb E g(v_{\ell,i})=1+2/(3(\ell-1)^2)\). For two such distinct offsets the local expectation of the product is one plus the two separate increments, *without* their product. This states a dependence of the limiting law, not a claim about convergence of unbounded empirical moments.

## Why the divisor ratio converges to this product

For all sufficiently large P, \(P\nmid X_i\), so \(\tau((PX_i)^2)=3\tau(X_i^2)\). Euler’s row equidistribution gives \(2\phi(r_i)F_i/\tau((PX_i)^2)\to1\) in probability, for the finite bank at once. One sees this directly on centered divisor characters: each fresh divisor prime read nontrivially by the character contracts its normalized sum by a factor bounded below one, uniformly over positive exponents. Fixed-modulus prime distribution gives arbitrarily many such fresh reads in probability. Hence the second vector differs by a multiplicative \(1+o_P(1)\) from the actual prime-power correction \(\prod_{\ell|X_i}g(v_\ell(X_i))\). In particular a missing row has probability tending to zero.

For any fixed window of ℓ’s the joint valuation vector has the displayed CRT limit. The error from discarding squares beyond Y tends to zero uniformly in the limit x→∞ and then Y→∞. For \(Y<\ell\le x^{1/4}\) sum Brun–Titchmarsh over \(\ell^2\) to bound the probability by \(O(\sum_{\ell>Y}1/\ell^2)\), with the fixed progression absorbed into the constant. For \(\ell>x^{1/4}\) use the integer count \(O(x/\ell^2+1)\) up to \(O(\sqrt x)\); the total \(O(x^{3/4}+\sqrt x)\) is negligible against the prime sample size. Union over the finitely many offsets. This proves tightness and convergence of the correction vector.

## Gaussian part and independence of the two reads

Use the sieve-moment method of [Granville–Soundararajan](https://arxiv.org/abs/math/0606039) with \(z=x^{1/L^{1/3}}\). Ignoring primes above z changes \(\omega(X_i)\) by at most \(O(L^{1/3})=o(\sqrt L)\). Ignore the fixed finite set dividing the progression, shift products, shift differences, or 2. At each remaining ℓ≤z the indicators for the k shifts are **categorical**, not independent across rows: each demands a distinct reduced residue class and has probability \(1/(\ell-1)\) in the CRT model. Different ℓ are independent. The covariance between different rows in that model stays bounded, since each good ℓ contributes \(-1/(\ell-1)^2\); the individual variances are \(L+o(L)\).

For each fixed moment degree b, expand a mixed raw moment of the truncated counts. Each nonzero summand imposes at most b distinct good prime moduli and a single reduced residue class modulo their product times the fixed progression. A given product gets only O_b,k(1) summands after types, repetitions and order are specified. The Bombieri–Vinogradov error sum over these moduli (all \(\ll z^b\)) is smaller than any needed fixed inverse log power after normalizing by the prime count. Centering the raw moments costs at most powers of L. Thus every fixed centered moment agrees asymptotically with the categorical model at the Gaussian scale. The independent-across-primes bounded increments in that model have higher joint cumulants O_b,k(L), and their covariance matrix divided by L tends to the identity. The Gaussian limit follows by moments. The prime-power corrections contribute only O_P(1) to the log count, as proved above, so the first vector has the same limit.

Finally condition on **any fixed finite set of finite-depth valuation reads** of the X_i. They specify a finite union of compatible reduced progressions. Exactly the same moment argument in each progression has the *same* Gaussian limit; ignoring those fixed primes costs O(1). Therefore the Gaussian vector is independent of each such local read in the limit. Increase the depth and then the prime window, using the tightness of the finitely many valuations and the uniform square-tail bound. This proves independence from the full correction vector. The method isolates why a joint Gaussian statement does **not** require treating the local square corrections as independent across rows.
