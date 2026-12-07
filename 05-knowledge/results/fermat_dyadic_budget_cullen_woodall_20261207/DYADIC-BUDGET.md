# Fermat factors have a forced dyadic carry and a geometric loss

December 7, 2026. The five known Fermat primes remain the only known ones; no exhaustive proof is claimed. This note strengthens the geometric comparison in the [Fermat-five ladder](../fermat_five_pepin_collatz_20261025/FIVE_LADDER.md) using a signed-factor budget. The standard factor-order restriction is classical; see [Keith Conrad's notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf).

Put \(L=2^n\), \(N=F_n=2^L+1\), \(n\ge5\). Suppose \(N\) is composite and write \(N=\prod_{i=1}^r q_i\), with prime factors **including multiplicity**. Set \(q_i-1=2^{t_i}m_i\), \(m_i\) odd. Each \(t_i\ge n+2\): \(2\) has order \(2^{n+1}\) at every \(q_i\), and \(q_i\equiv1\bmod8\) makes 2 a square, so that order divides \((q_i-1)/2\). Also every \(m_i\ge3\): if \(m_i=1\), primality of \(q_i=2^{t_i}+1\) forces \(t_i\) to be a power of two, making \(q_i\) another Fermat prime. Distinct Fermat numbers are coprime by the product identity.

## 1. A global lower bound on the missing quadratic depth

Let \(S=\sum_i t_i\) and \(x_i=q_i-1\). The maximal 2-power subextension of the cyclotomic field \(\mathbb Q(\zeta_N)\) has degree \(2^{v_2\varphi(N)}\le 2^S\); repeated factors do not increase the 2-part of \(\varphi\). This subextension is constructible, since its abelian Galois group is a 2-group. The full field, by contrast, is not constructible. A prime \(N=F_n\) would give degree \(2^L\) entirely in that subextension. For every composite \(F_n\) with \(n\ge5\), the exponent loss satisfies
\[
 L-v_2\varphi(F_n) \;>\; n+2+\log_2(3/n).
\]

To prove this, first \(2^S3^r\le\prod x_i<2^L+1\), so \(L-S\ge r\log_2 3\) and \(S<L\). The part of the product made of proper subsets,
\[
 N-\prod x_i=1+\sum_{\varnothing\ne I\subsetneq[r]}\prod_{i\in I}x_i ,
\]
equals 1 plus a **positive** multiple of \(2^S\), since \(N\equiv1\bmod 2^S\). On the other hand it is \(N(1-\prod_i(1-1/q_i))\le N r/q_{\min}\). Thus
\[
 2^{S-L}< (2^S+1)/(2^L+1)\le r/q_{\min}
 \le r/(3\cdot2^{n+2}+1).
\]
If \(r<n\), this proves the assertion. If \(r\ge n\), the earlier \(r\log_2 3\) bound is stronger for \(n\ge5\). This argument keeps all proper subset terms before passing to a scalar; using only the individual congruences \(q_i=1\bmod2^{n+2}\) misses the carry.

## 2. If there are two factors, at least a third of the depth is lost

\(F_n\) is strictly between two squares, so a semiprime has distinct factors. With \(q_1=1+2^ta\), \(q_2=1+2^ub\), if \(t<u\) then \(v_2(q_1q_2-1)=t\), contradicting \(v_2(F_n-1)=L>u\); similarly \(u<t\) is impossible. For the common \(t\),
\[
 a+b+2^t ab=2^{L-t},\qquad a+b\equiv0\bmod2^t.
\]
Here \(L>2t\) follows already from \((1+2^ta)(1+2^tb)>2^{2t}+1\). Thus \(a,b\) are complementary odd residues modulo \(2^t\), not independently selectable small coefficients. Since \(a,b\ge3\), their product is at least \(3(2^t-3)\), giving \(F_n>2^{3t}+1\) for \(t\ge n+2\). Hence
\[
 3t<L,\qquad v_2\varphi(F_n)=2t<2L/3.
\]
This is a two-factor budget, not a bound of \(2L/3\) for arbitrary factorizations. For Euler's \(F_5=641\cdot6700417\), the shared \(t=7\), and the odd coefficients are \(5,52347\), which add to \(52352=409\cdot128\). The known factorization of \(F_6=274177\cdot67280421310721\) also has \(t=8\) on both factors.

In the sign analogy, actual Cullen and Woodall values are \(X+1,X-1\). The factors in a Fermat semiprime are **both** on the plus side but their *internal odd coefficients* are paired by a negative residue. The two ideas should not be identified: if the prime factors really were the opposite signs at the same center, their product would be \(X^2-1\), whereas \(F_n+1=2^L+2\) has 2-adic valuation 1 and cannot be a square. This is a sharp difference between sign symmetry in a diagram and a factorization of a prescribed integer.

### Geometry and the actual gap

Gauss–Wantzel gives a literal dimension ledger in the cyclotomic field. A new prime \(F_n\) would make the whole polygon constructible by the full tower. A composite \(F_n\) drops the number of quadratic steps of the maximal constructible subfield by the amount above and introduces nontrivial odd extension degree. Moreover no nontrivial divisor of a composite \(F_n\) is a constructible odd side count, because none of its prime factors is a Fermat prime. The loss is a consequence of compositeness, not evidence that every \(F_n\) above the five is composite. Platonic finiteness uses an independent angular-defect inequality; there is no such inequality removing the prime branch here.
