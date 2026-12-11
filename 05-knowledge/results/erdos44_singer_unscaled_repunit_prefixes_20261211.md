# A Singer clock gives unscaled repunit prefixes, including base 27

**Proved.** If \(p=3\) or \(p\equiv2\pmod3\), then for every \(r\ge1\), the ordinary, **unscaled** base-\(p^r\) repunits
\[
                     \frac{p^{rj}-1}{p^r-1}\qquad(j\ge0)
\]
occur as an exact growing prefix of near-optimal integer Sidon sets: for each fixed \(0<\rho<1/2\), there are arbitrarily large prime powers \(q=p^k\) with a Sidon set of size \(q+1\) in \([0,q^2+q]\) having exactly the stated marks up to \(q^\rho\). For \(p\equiv1\pmod3\) the same method gives the explicit dilation \(3^{v_3(p^r-1)}\), again with an exact growing prefix. In particular the base-27 marks \(0,1,28,757,\ldots\) require no factor of two. This is a structured extension result for Erdős #44, not the unrestricted conjecture.

## 1. Change the denominator by changing the chart

The recent [Bose trace-one construction](erdos44_trace_one_repunits_exact_bose_prefix_20261211.md) uses cyclic modulus \(q^2-1\). Replace it by the projective cyclic group
\[
              \mathbb F_{q^3}^{\times}/\mathbb F_q^\times,\qquad
              N=q^2+q+1.
\]
The projective zero-trace line \(L\) has \(q+1\) points. Its logarithms relative to a generator form a [Singer difference set](https://doi.org/10.1090/S0002-9947-1938-1501951-4): two distinct translates of \(L\) meet in one point. They are distinct because \(\operatorname{Tr}(uX)\) is proportional to \(\operatorname{Tr}(X)\) over \(\mathbb F_q\) only for scalar \(u\), by nondegeneracy of the trace pairing. In particular any representatives give an ordinary Sidon set.

For a fixed positive offset \(d=p^v d_0\) with \(p\nmid d_0\), choose a generator \(h\) of the **projective** group with \([h^{d_0}]\in L\). There are \(q^{1-o(1)}\) such choices for large \(q\). To see this, extend a nontrivial projective character \(\chi\) to \(\mathbb F_{q^3}^\times\), so it is trivial on \(\mathbb F_q^\times\). Additive trace orthogonality gives its sum on the projective trace-zero line as \(G(\chi)/q\), where \(G\) is a Gauss sum of magnitude \(q^{3/2}\): the \(q-1\) nonzero additive frequencies have the same term and cancel the normalization by projective scalars. Sum over characters for each subgroup and apply Möbius inversion for exact order \(N/\gcd(N,d_0)\). The result has main term \((q+1)\varphi(N/\gcd(N,d_0))/N\) and error \(O(2^{\omega(N)}\sqrt q)\). With \(d_0\) fixed the main term dominates. Each element of that exact order is a \(d_0\)-th power of a projective generator.

For any fixed \(A\ge1\) coprime to \(N\), the set of \(m\bmod N\) with \([h^{A m+d}]\in L\) is an invertible affine transform of the same Singer set. This is why the modulus matters: \(p^r-1\) is always contaminated by primes of \(p-1\) in \(q^2-1\), but only the prime 3 can be an unavoidable common factor with \(q^2+q+1\).

## 2. Exact signed prefix on the cubic trace chart

Use projective coordinates \([X:Y:Z]=[h:h^q:h^{q^2}]\). Distinct projective group classes give distinct such points, since a projective scalar relating them is fixed by the \(q\)-power map. The selection of \(h\) lies on the projective Fermat curve \(X^{d_0}+Y^{d_0}+Z^{d_0}=0\), smooth and absolutely irreducible since \(p\nmid d_0\). For \(n=A m+d>0\), membership is \(X^n+Y^n+Z^n=0\). If this is an identity on the curve, scaling just \(X\) by every \(d_0\)-th root of unity forces \(d_0\mid n\). After drawing the \(d_0\)-th powers the identity reduces to \(u^e+v^e+(-u-v)^e=0\) for \(e=n/d_0\). At \(v=0\) it requires odd \(e\) if \(p\) is odd; every interior binomial coefficient must vanish. By Lucas this is precisely a power of \(p\), and conversely Frobenius gives the identity. Negative \(n\) cannot give an identity because at a point with \(X=0,\ YZ\ne0\) it has an uncanceled pole. At \(n=0\) the trace of 1 vanishes exactly in characteristic 3.

For a nonidentity test, after clearing denominators its degree is \(O(|n|+1)\), and Bézout excludes only \(O_{A,d}(|m|+1)\) points. Therefore forbidding every incidental test \(|m|\le q^\rho\) costs at most \(O_{A,d}(q^{2\rho})\) projective choices, fewer than the primitive-compatible set. The exact signed prefix is consequently
\[
                 A m+d=d_0p^j\quad(j\ge0),
\]
with the single extra possible identity \(A m+d=0\) in characteristic 3. In the applications with \(d=1\) the extra identity is not an ordinary nonnegative exponent.

## 3. Choose the clock for ordinary repunits

First take \(A=p^r-1,\ d=1\). For a prime \(\ell\ne3\) dividing \(A\), if it divides \(q^2+q+1\) then \(q\) has order three modulo \(\ell\). This is impossible if \(k\) is a multiple of \(3^{v_3(r)}\), which kills every 3-part of those local orders. For \(\ell=3\) there is nothing to check at \(p=3\); for \(p\equiv2\bmod3\) choose \(k\) odd as well, so \(q\equiv-1\bmod3\). These give arbitrarily large \(q\) with \(\gcd(A,N)=1\). The congruence \(A\mid p^j-1\) then holds exactly when \(r\mid j\): the order is \(r\) by size (with \(A=1\) understood as all \(j\)). Hence the exact marks are the unscaled repunits.

For \(p\equiv1\bmod3\), remove the full 3-part of \(p^r-1\) from \(A\). The same choice of \(k\) works. The order of \(p\) modulo the remaining \(A\) is still \(r\). Indeed \(3^{v_3(p^r-1)}\le(p-1)r\) by the elementary lifting identity, so \(A\ge(1+p+\cdots+p^{r-1})/r\). This exceeds \(p^{r/2}-1\) for \(r\ge4,\ p\ge7\), ruling out every proper divisor of \(r\) as the order. For \(r=2,3\) the same lower bound exceeds \(p-1\); \(r=1\) is automatic. The resulting exact marks carry precisely the stated 3-power dilation. The obstruction to using the unscaled affine clock **in this chart** for \(p\equiv1\bmod3\) is simply \(3\mid p^r-1\) and \(3\mid N\) for all \(k\), not an obstruction to Sidon extension by other methods.

The [finite replay](../../04-computation/experiments/singer_unscaled_repunit_prefixes_20261211.js) checks seven cubic fields, exhausts each Singer difference list, and verifies 140 repunit memberships. The primitive sieve and avoidance of all incidental marks in the growing window are proved, not inferred from the small-field replay.
