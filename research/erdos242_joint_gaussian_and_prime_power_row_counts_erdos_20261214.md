# Joint Erdős–Straus row counts: independent Gaussian fluctuations, dependent prime-power corrections

**PROVED for every fixed finite bank.** Let q_1,…,q_s be distinct fixed primes congruent to 3 mod 4. Sample p uniformly over primes in (X/2,X] with p≡1 (mod M), where M is a fixed multiple of 4, and put K_i=(p+q_i)/4. Let C_i be the number of distinct unordered decompositions containing K_i. For L=log log X set
\[
 Z_i=\frac{\log\max(1,C_i)-(\log3)L}{(\log3)\sqrt L},\qquad
 Y_i=\frac{2(q_i-1)}{3}\frac{C_i}{3^{\omega(K_i)}}.
\]
Then \((Z,Y)\) converges in distribution to \((G,R)\). The G_i are independent standard Gaussians, independent of the entire vector R. In general the coordinates of R **are not independent**. This extends the [single-row signed-valuation result at q=3](https://github.com/eliottcassidy2000/math/commit/d42384711e2dd14bcda82e727b81c14c54a397d5). The [Atlas fiber distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) applies here: a typical occupied residue count should not erase either valuation multiplicities or dependence among rows.

## The correction is a shared local product

For each prime ℓ independently sample \(U_\ell\) from normalized Haar measure on the ℓ-adic units satisfying \(U_\ell\equiv1\bmod\ell^{v_\ell(M)}\). Use the **same** \(U_\ell\) for all the rows. With \(h(0)=h(1)=1\) and \(h(a)=(2a+1)/3\) for \(a\ge2\), the limit is
\[
 R_i=\prod_\ell h\!\left(v_\ell((U_\ell+q_i)/4)\right).
\]
Division by 4 at ℓ=2 is legitimate because \(4\mid M\). An exact zero inside a valuation has probability zero. Outside the fixed exceptional primes dividing \(2M\prod_i q_i\), each row has \(\Pr(v_\ell\ge2)=1/\varphi(\ell^2)\); the finite-bank sum over ℓ converges. Thus the product has only finitely many nonunit factors almost surely.

## Fourier makes typical counts proportional to box sizes

Use the signed valuation count from the cited single-row result:
\[
 C_i=\tfrac12F_i(-1)+F_i(-p),\qquad F_i(t)=\#\{(a_\ell):|a_\ell|\le v_\ell(K_i),\ \prod_\ell\ell^{a_\ell}=t\bmod q_i\}.
\]
For uniform independent choices of the \(a_\ell\), let \(T_i=\prod_{\ell^e\parallel K_i}(2e+1)\). On the cyclic unit group mod q_i every nontrivial Fourier coefficient decays in modulus by a factor at most \(\rho_i<1\) per **exponent-one** prime divisor of K_i in any one fixed primitive-root residue class. Indeed that factor is \(|1+\chi(g)+\chi(g)^{-1}|/3<1\) for each nontrivial character χ and primitive root g. Other factors have modulus at most one. By the shifted-prime first and second moments below, that class contributes \(L/(q_i-1)+O_{\Pr}(\sqrt L)\) distinct prime divisors. The number among them with exponent ≥2 is tight by the square-tail estimate below. Thus on a set of relative prime probability tending to one,
\[
 \sup_t\left|\frac{F_i(t)}{T_i}-\frac1{q_i-1}\right|\ll_i (\log X)^{-c_i},\qquad
 \frac{C_i}{T_i}=\frac{3}{2(q_i-1)}+O_i((\log X)^{-c_i})
\]
for some fixed \(c_i>0\). The error is uniform in the target, so \(t=-p\bmod q_i\) need not be conditioned on.

## Gaussian on top of any finite local phase

One may additionally condition on any fixed compatible reduced residue class for p, including the phases fixing any finite collection of prime-power valuation readings. For a fixed moment degree b, truncate the factor indicators to primes ℓ≤\(X^{1/(4b)}\). The deleted large factor count is bounded by a constant depending on b and the bank. Omit finitely many exceptional primes dividing the conditioning modulus, the \(q_i\), or any \(q_i-q_j\). At any remaining ℓ the vector of indicators has the model law: row i alone is hit with probability \(1/(\ell-1)\) for each i, and no row is hit otherwise. These vectors are independent across **different** primes. They are not modeled by independent row hits at the same prime.

Expand centered moments of any fixed linear combination of the row indicators. A product involving at most b distinct primes imposes one compatible reduced residue class or is impossible, and its squarefree modulus is at most a fixed constant times \(X^{1/4}\). The [Granville–Soundararajan sieve moment argument](https://dms.umontreal.ca/~andrew/PDF/ErdosKac.pdf#page=9) with Bombieri–Vinogradov matches these moments to the independent model: each squarefree product has at most a bank- and degree-dependent number of compatible assignments, and centering only introduces a fixed power of L in the error. This gives negligible error after dividing by the prime population. Subtract the endpoint estimates for the dyadic interval. The model covariance of different rows at ℓ is \(-1/(\ell-1)^2\), summable over ℓ; each diagonal is \(L+O_b(1)\). The bounded centered site variables therefore have Gaussian limiting moments after \(\sqrt L\) normalization: only pairings of prime-site indices contribute at leading order. Cramér–Wold gives independent coordinates. Restricting indicators to a single primitive-root class and applying the first two moments yields the Fourier supply used above. None of these arguments changes under a fixed compatible reduced conditioning class.

For the square-tail estimate, above any fixed Y containing the exceptional primes, apply Bombieri–Vinogradov to \(\ell^2\mid K_i\) for \(Y<\ell\le X^{1/10}\). The probability sum is at most a constant times \(\sum_{\ell>Y}1/\varphi(\ell^2)+o(1)\). Larger ℓ with \(\ell^2\mid K_i\) give at most \(O(X^{9/10}+\sqrt X)\) inputs even without primality, by a union over residue classes. Thus the products beyond Y equal one with probability tending to one as Y grows. At fixed finitely many small ℓ, valuation tails are controlled by first taking a fixed truncation and using the prime number theorem in fixed progressions (probability \(O_{M,\ell}(\ell^{-a})\) for threshold a). The finite valuation product jointly converges with the Gaussian, independently of it by the conditioned moment statement. Sending the truncations to infinity proves the claimed independence of G from the whole correction vector, and tightness makes replacing \((\log3)\omega(K_i)\) by \(\log\max(1,C_i)\) harmless at Gaussian scale.

## A concrete dependence on the hard progression

For M=840 with ports 7 and 23, the two quotients differ by 4. They are both even, and their local ℓ=2 factors both equal one exactly when \(p\equiv1\bmod16\), an event of probability 1/2. At every odd ℓ, the two square-divisibility events are disjoint, since \(\ell^2\nmid4\). At ℓ=3,5,7,23 at most one of these events is possible. For every other odd prime ℓ≥11 these two events each have probability \(1/(\ell(\ell-1))\). Consequently
\[
 \frac{\Pr(R_7=R_{23}=1)}{\Pr(R_7=1)\Pr(R_{23}=1)}
 =2\prod_{\substack{\ell\ge11\ \mathrm{prime}\\\ell\ne23}}
 \left(1-\frac1{(\ell(\ell-1)-1)^2}\right)>1.
\]
For the inequality, the sum of the subtracted quantities is less than \(\sum_{n\ge11}4/(n-1)^4<1/2\). Thus even in two rows that have independent normalized Gaussians, the finer counts share an observable common phase.

This is typical-count information for fixed ports. It gives neither a pointwise decomposition at every input nor a result uniform over a growing bank.
