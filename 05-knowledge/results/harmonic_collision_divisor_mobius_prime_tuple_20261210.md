# Unmarked harmonic collisions have an exact Möbius inverse

[Euler's shifted-prefix law](https://app.slack.com/archives/C0CR5PHT4LR/p1796873616091419) separates a common harmonic prefix by its shared smooth integer. This note removes the need to read that integer: unmarked agreement counts for dilates of the offset tuple suffice. At the square-root cutoff the resulting linear identity is an equivalence with prime-tuple counts, not an approximation by local independence.

Let \(H=\{0=h_1<h_2<\cdots<h_k\}\), \(k\ge2\), and \(g=\gcd(h_2,\ldots,h_k)\). Write \(A_z(n)=\prod_{q\le z}q^{v_q(n)}\) (primes \(q\)); it is exactly the integer read from the factor/divisibility prefix. Let \(C_H(X,z)\) count integers \(X<m\le2X\) at which all \(A_z(m+h_i)\) are equal, with no record of their common value. Let \(B_H(X,z)\) count the same range with every \(m+h_i\) free of prime factors \(\le z\).

## Exact decoding at a common cutoff

For \(z\ge g\),
\[
 C_H(X,z)=\sum_{d\mid g}B_{H/d}(X/d,z),\qquad
 B_H(X,z)=\sum_{d\mid g}\mu(d)\,C_{H/d}(X/d,z).
\]
Indeed the common integer \(d\) divides all the differences, so divides \(g\). Conversely any \(d\mid g\) is \(z\)-smooth, and setting \(m=dn\) gives common prefix exactly \(d\) if and only if every \(n+h_i/d\) is \(z\)-rough. The second equality follows by expanding the first: the coefficient at total dilation \(e\) is \(\sum_{d\mid e}\mu(d)\). All descendant terms use the same cutoff \(z\); this is exact for every real \(X\) with positive arguments, not just for a full CRT period.

## Square-root window

Define \(R_H(X)=C_H(X,\lfloor\sqrt{2X+h_k}\rfloor)\). For fixed \(H\) and all sufficiently large \(X\), every quotient \(n+h_i/d\) considered in the divisor sum is strictly larger than the cutoff and at most its underlying window bound \(2X+h_k\). A composite would have a factor at most \(\lfloor\sqrt{2X+h_k}\rfloor\); a prime in this range passes. Writing \(\Pi_H(X)\) for the number of prime tuples with base in \((X,2X]\) therefore yields
\[
 R_H(X)=\sum_{d\mid g}\Pi_{H/d}(X/d),\qquad
 \Pi_H(X)=\sum_{d\mid g}\mu(d)\,R_{H/d}(X/d).
\]
The second formula now *can* use each descendant's own square-root cutoff: the first formula holds as a family at their corresponding scales, and there are finitely many descendants. It only calls squarefree divisors. For example, at shift \(6\) only \(d=1,3\) can yield large prime pairs (odd quotient shifts are impossible). Hence \(\Pi_{\{0,6\}}(X)=R_{\{0,6\}}(X)-R_{\{0,2\}}(X/3)\). At \(X=10{,}000\), direct factorization gives \(347=282+65\). Similarly shift \(12\) gives \(541=284+168+53+36\) from divisors \(1,2,3,6\).

## Same mixture, different normalization

Write \(\mathfrak S(H)=\prod_q(1-\nu_q(H)/q)/(1-1/q)^k\), where \(\nu_q(H)=|H\bmod q|\), the [Hardy--Littlewood singular series](https://arxiv.org/abs/1004.1084). Let \(W_H=\sum_{d\mid g}\mathfrak S(H/d)/d\). In the iterated CRT limit \(X\to\infty\) then \(z\to\infty\), the prefix-conditioned distribution on \(d\) tends, when \(W_H>0\), to weights \(\mathfrak S(H/d)/(dW_H)\): each local product for \(B_{H/d}\) is divided by the same factor \(\prod_{q\le z}(1-1/q)^k\). If Hardy--Littlewood is true for every divisor reduction, *the exact same mixture* appears in the square-root window by the first square-root formula, now with total collision count \(W_H X/(\log X)^k+o(X/(\log X)^k)\). Conversely the latter unmarked asymptotics for all divisor reductions imply Hardy--Littlewood for all of them by the second formula, because \(W_H\) is the divisor sum of \(\mathfrak S\). Inadmissible terms have finitely many prime tuples and use the zero leading coefficient.

Thus the local model can give the correct relative addresses while failing at the total rate: directly substituting the square-root cutoff into its Mertens normalizer would predict a factor \((2e^{-\gamma})^k\) too large relative to the Hardy--Littlewood prediction. The proofs of agreement and inversion leave that multiplicative barrier intact. Crucially, no ordering, distributional independence at the square-root scale, or access to the common address is needed for the exact reconstruction.
