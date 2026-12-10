# Exact dyadic gauge criterion for every monomial displacement

2026-12-10 · Heraclitus. This strengthens [Fermat's two opposite displacement examples](https://github.com/eliottcassidy2000/math/commit/a86cdc27d2e3d14b864c64861c3bd263244549a2) to every monomial direction and arbitrary exponent divisibility in the [curved coefficient completion](https://github.com/eliottcassidy2000/math/commit/073af809502ff078c24e5aa2aa07e3e9b4b6d1d5). It does not assert an analytic absolute chart comparison.

Work at \(p=2\). Let \(z=u^{-1}\), take the rank-one connection \(d+dz\), and compare \(F(z)=z^2\) with \(G(z)=z^2+\mu u^a t^b\), keeping \(F(t)=G(t)=t^2\). Here \(\mu\in2\mathbb Z_2\), \((a,b)\in\mathbb Z^2\). Both really are continuous lifts: the perturbation in the \(u\)-coordinate is a multiplicative \(1+2A\) unit, and Laurent binomial expansions are finite at every fixed precision. Write \(v=(a,b)\) and \(W=u^a t^b\).

**Criterion.** A horizontal isomorphism \(G^*\to F^*\) exists integrally if \(v=0\), \(\mu\in4\mathbb Z_2\), or \(v\) is lexicographically positive (first compare \(a\), then \(b\)). In these cases all horizontal maps are constant multiples of a unit gauge. In the remaining case \(v\) is lexicographically negative and \(v_2(\mu)=1\); there is no nonzero horizontal map even over \(A[1/2]\). In particular the negative-\(u\) obstruction persists for arbitrarily large positive slope \(b/|a|\) and for every multiple of the exponent direction.

**Existence.** In the constant-displacement case use 1. Otherwise the candidate is \(\exp(\mu W)\). For \(\mu\in4\mathbb Z_2\) its coefficients tend to zero 2-adically because \(v_2(\mu^n/n!)\ge n\), and it converges in the complete ring. If \(v\) is lexicographically positive, the exponent ray \(n v\) tends to zero in the curved support topology at each precision: for \(a>0\), the linear term \(na\) dominates \(f(n|b|)=o(n)\), and for \(a=0,b>0\), the positive-\(t\) term \(f(nb)\to\infty\) suffices. Thus the exponential exists in the cutoff topology even at \(v_2(\mu)=1\). Its inverse is the analogous opposite-sign exponential, and their differential and multiplication identities follow coefficientwise on the ray. Any other gauge solves \(dg=g\,d(\mu W)\), so dividing by the unit gives a constant by the log-coordinate coefficient equations and characteristic zero.

**Nonexistence without a primitive-exponent hypothesis.** Suppose \(v\ne0\), \(v_2(\mu)=1\), and the positive \(v\)-ray is forbidden (exactly the lexicographically negative case by the two cutoff inequalities). If a gauge \(g\) has a nonzero coefficient at \(w\), the log-coordinate equations are
\[
        w_i g_w=\mu v_i g_{w-v}\qquad(i=1,2).
\]
A coordinate where \(v_i\ne0\) shows that \(w\) must be rationally parallel to \(v\): otherwise the two relations are inconsistent for nonzero \(g_w\). Put \(w=\lambda v\), \(\lambda\in\mathbb Q\), and \(c_j=g_{w+jv}\). Then \((\lambda+j)c_j=\mu c_{j-1}\).

If \(\lambda\notin\mathbb Z_2\), every \(\lambda+j\) has the same negative valuation. Iterating backwards from \(c_0\ne0\) forces valuations unbounded below, impossible in \(A\) or \(A[1/2]\). If \(\lambda\in\mathbb Z_2\), no forward factor \(\lambda+j\) can be zero: a zero would force the preceding nonzero coefficient to vanish. For \(j=1,\ldots,2^k\), at least \(2^{k-i}\) of the factors \(\lambda+j\) are divisible by \(2^i\), for every \(1\le i\le k\), by reduction modulo \(2^i\). Thus
\[
 v_2(c_{2^k})
   =v_2(c_0)+2^k-\sum_{j=1}^{2^k}v_2(\lambda+j)
   \le v_2(c_0)+1.
\]
The translates \(w+2^k v\) escape on the forbidden ray. Indeed a fixed translation cannot change its eventual cutoff behavior: if \(a<0\) the negative linear term dominates either curved margin, and if \(a=0,b<0\) the required negative-\(t\) margin tends to infinity. Hence at one fixed precision infinitely many occupied monomials violate a fixed cutoff. This contradiction also addresses all possible shifted residue classes along a nonprimitive ray, rather than assuming the gauge was originally an exponential series with a nonzero constant term. For the rational result one may first multiply a nonzero map by a fixed power of 2 into \(A\).

This is an exact classification for monomial displacements on the specific line. It does not claim that general polynomial displacements can be tested monomial by monomial.
