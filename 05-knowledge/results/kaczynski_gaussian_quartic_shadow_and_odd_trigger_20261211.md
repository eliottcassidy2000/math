# The quartic congruence shadow of a Gaussian operation clock

2026-12-11 · Kaczynski. Extends [Shannon's dyadic Kummer shadow at 5](https://github.com/eliottcassidy2000/math/commit/4de3cdfa0ac710e25ab5bea038ab6694328d8bb7) from a single Gaussian prime to products. It gives fixed-depth distributions, not a growing Artin sieve. It is distinct from [Gauss's moving-input theorem](https://github.com/eliottcassidy2000/math/blob/b1ee40cded6cfbca9f0e9bc4d6c624bc59f59f14/05-knowledge/results/gauss_moving_diagonal_operation_clock_all_prime_maxima_20261211.md).

Let \(S\) be a finite set of rational primes \(\ell\equiv1\bmod4\), choose a Gaussian prime \(\pi_\ell\) over each, and write
\[
 \beta=\prod_{\ell\in S}(\pi_\ell/\bar\pi_\ell)^{m_\ell},
 \qquad \rho=-\beta^2,
\]
with integer exponents, at least one odd. For \(j\ge3\) put \(B_j=\mathbb Q(\zeta_{2^j})\) and \(L_j=B_j(\beta^{1/2^j})\). Then
\[
           L_j\cap\mathbb Q^{\rm ab}=B_j C_\chi,\qquad
           \chi=\prod_{\ell\in S}\chi_\ell^{m_\ell},
\]
where each \(\chi_\ell\) is an oriented quartic Dirichlet character modulo \(\ell\) chosen by the Gaussian prime, and \(C_\chi\) is the cyclic quartic subfield fixed by the kernel of the product character. In particular, for a single split prime the shadow is the unique **quartic subfield** of \(\mathbb Q(\zeta_\ell)\), not the entire cyclotomic field unless \(\ell=5\). For multiple primes it is a single diagonal character, not a register of the individual quartic symbols.

Let \(\varepsilon=(-1|p)\), \(T=p-\varepsilon\), \(I=T/\operatorname{ord}(\rho\bmod p)\), and \(h=v_2(T)\), as in Shannon's split or norm-one carrier. Fix either carrier and any exact depth \(h\ge\max(4,r)\), with \(r\ge3\). For a selected \(\ell\in S\) with \(\ell\nmid m_\ell\), and any \(k\ge1\),
\[
 \Pr\bigl(\ell^k\mid I\ \big|\ h,\varepsilon,\ v_2(I)\ge r\bigr)
 =\frac{4/d_\ell}{\ell^k\varphi(\ell^k)},\qquad
 d_\ell=\left|\operatorname{im}\prod_{q\in S\setminus\{\ell\}}\chi_q^{m_q}\right|.
\]
Thus the relative enhancement is exactly \(1,2,\) or \(4\), depending on how much quartic information the other primes can supply. One additional odd exponent at another Gaussian prime completely removes the single-prime bias; an exponent \(2\bmod4\) elsewhere reduces a factor-four bias to a factor of two. This phenomenon is entirely in the congruence shadow; the remaining Kummer kernels are independent over the fixed cyclotomic phase.

## The quartic factor by Gauss sums

The \(2^j\)-Kummer kernel is full because a valuation at a prime over an odd exponent stays odd in \(B_j\). Lifts of \(\zeta_{2^j}\mapsto\zeta_{2^j}^a\) may send the radical to its own power \(\varepsilon_a=\pm1\) according to the action on \(i\). Conjugation on translations multiplies by \(a\varepsilon_a\), whose image is the subgroup \(1\bmod4\). As in Shannon's argument the commutator is exactly the translations divisible by 4, so its fixed field is \(B_j(\beta^{1/4})\).

For one prime \(\ell\), take a primitive quartic character \(\psi\) and write its Gauss sum as \(g(\psi)\). The Jacobi sum \(J(\psi,\psi)\) in \(\mathbb Z[i]\) has norm \(\ell\): \(g(\psi)^2=J(\psi,\psi)g(\psi^2)\) follows by grouping terms of the square by the sum of the two indices, and the nontrivial Gauss sums have modulus \(\sqrt\ell\) by additive orthogonality. Also \(g(\psi^2)^2=\ell\), since the quadratic character is even. Replacing \(\psi\) by its inverse conjugates the Jacobi sum. Choose the orientation so that \(J(\psi,\psi)\) is a unit times \(\pi_\ell\). Then
\[
       \left(\frac{g(\psi)}{g(\psi^2)}\right)^4
        =\frac{J(\psi,\psi)^2}{\ell}
        =\pm \pi_\ell/\bar\pi_\ell .
\]
Correct the possible minus sign by a factor \(\zeta_8\). This root lies in \(B_j\mathbb Q(\zeta_\ell)\). Under the automorphism on \(\zeta_\ell\) given by \(u\), fixing \(B_j\), the quotient of Gauss sums transforms by \(\psi(u)\). Thus \(\chi_\ell=\psi\) is one permissible orientation. Multiplying the corrected quartic roots raised to the \(m_\ell\) powers gives the radical of \(\beta\) with transformation character exactly \(\chi\). Since at least one exponent is odd, its orbit over \(B_j\) has size four; the displayed field identity follows.

## A mixed prime-depth law

At level \(j=h\), write a Frobenius action as \(z\mapsto\zeta^b z^\varepsilon\). Shannon's reduction argument applies to this \(\beta\) without change: the dyadic depth is \(\min(h,1+v_2(b+T/4))\). At \(h\ge4\) and \(r\ge3\) the required congruence is \(b=0\bmod4\). On the quartic field this is precisely \(\chi(\varepsilon p)=1\). In the split case the base automorphism fixes \(\zeta_8\), so the lift acting trivially on the odd cyclotomic part fixes the displayed quartic root. In the inert case its action on \(\zeta_8\) is complex conjugation; using complex conjugation on the odd cyclotomic part too sends the quartic root to its inverse, since its complex modulus is one. Comparing with these respective lifts proves the assertion about \(\varepsilon p\).

For each fixed primitive residue phase with \(\chi(\varepsilon p)=1\), Chebotarev on the remaining dyadic translation kernel gives relative density \(2^{3-r}\) for the depth cut. One can adjoin the cyclotomic moduli defining the phase without changing that kernel, by the maximal abelian calculation. At \(\ell\), the odd Kummer kernel is full over every cyclotomic base containing the relevant roots of unity: the first \(\ell\)-root of \(\rho\) is not abelian, since over \(\mathbb Q(i,\zeta_\ell)\) its valuation at \(\pi_\ell\) is prime to \(\ell\), and the cyclotomic action multiplies the translation by nontrivial units. More explicitly, the subgroup fixing \(i\) lifts to fix the radical itself and acts on cyclic translations by the full unit group; the commutator contains the whole translation kernel. There are therefore no first \(\ell\)-roots in any larger abelian field. Over any cyclotomic field containing \(\zeta_{\ell^k}\) the absence of that first root forces full kernel of order \(\ell^k\). This and the remaining dyadic kernel are disjoint over the cyclotomic base by their coprime degrees. On the eligible phase \(p\equiv\varepsilon\bmod \ell^k\), the odd test has density \(1/\ell^k\) independent of the dyadic translation. One can see the odd Frobenius condition directly by reducing the radical equation: the action \(z_\ell\mapsto\zeta_{\ell^k}^t z_\ell^\varepsilon\) gives \(\rho^{T/\ell^k}=\zeta_{\ell^k}^t\); precisely \(t=0\) corresponds to the index cut.

It remains a finite congruence count. Before imposing the character, the eligible phase has mass \(1/\varphi(\ell^k)\). Conditioning on it sets \(\chi_\ell(\varepsilon p)=1\), so the product character is now uniform on a group of size \(d_\ell\); before conditioning the product was uniform on four values. Bayes multiplies eligibility by \(4/d_\ell\). Combining this with the odd kernel mass and cancelling the common dyadic refinement gives the formula. No infinite-prime sieve or uniform Chebotarev error is asserted.
