# A uniform Pell quotient square gap, including many primes 1 mod 16

On the residual twice-prime rail, let j=2^a w with w odd. Suppose ℓ is the **least odd prime divisor** of j. If
$$
5(j/\ell)\ \ge\ \lceil 8\ell/3\rceil+4
\quad\text{and}\quad
\ell\nmid q_{2^{a+2}},
$$
then the squarefree kernel of q_(4j) is not prime. In particular the size condition reaches ℓ≤(√(15j/8)−O(1)). For primes ℓ not 1 mod 16, the coprimality condition is automatic and the result applies to every such divisor, not just the least one. The untreated primes of residue 1 mod 16 are no longer an entire congruence class when testing the least odd divisor: only the finite divisor set of one named dyadic base remains. Powers of two and other unresolved branches are not excluded.

This sharpens the constant in the parallel [uniform multiplier fence](https://github.com/eliottcassidy2000/math/blob/3108f127e9fc7ff6e63e201f447a2a299981a036/research/erdos935-companion-pell-uniform-linear-multiplier-fence.md), and does not replace [Fermat's stronger residue-free power-saving witness theorem](https://github.com/eliottcassidy2000/math/blob/5e5160811e5c3bc8512854d4fc8c1c52cd9af22f/research/erdos935-twice-prime-pell-rail-uniform-roughness-and-factor-budget.md) in its own range.

## The least odd divisor sees only the dyadic base

Write b=j/ℓ, v=q_(4b), and F_ℓ(X)=T_ℓ(X)/X. Then q_(4j)=vF_ℓ(v), with gcd(v,F_ℓ(v)) dividing ℓ. If ℓ divides v, it is split in the Pell quadratic residue algebra by the [order argument](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md). The unit α has order dividing ℓ−1 and satisfying α^(8b)=−1. Its order therefore has 2-adic valuation a+4 and odd part dividing both b and ℓ−1. Since all odd prime factors of b are at least ℓ, the latter part is 1. Hence α^(2^(a+3))=−1, or ℓ|q_(2^(a+2)). The converse follows by raising that equality to the odd power b/2^a. So at the least odd divisor, ℓ|v is equivalent to the displayed exceptional base test. If ℓ∤v the two factors are coprime; v is nonsquare by the [half-companion Pell square theorem](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=2).

## Controlling the whole square-root polynomial at once

For odd ℓ≥3, put m=(ℓ−1)/2, d=floor(m/2). In variable u let A(u)=(1+√(1−u))/2, B(u)=1−A(u). Then
$$
F_\ell(X)=2^{2m} X^{2m}\big(A(X^{-2})^\ell+B(X^{-2})^\ell\big).
$$
Since B(0)=0, the degree-m polynomial part S(X) of the Laurent expansion of √F_ℓ(X) equals 2^m X^m times the truncation through u^d of A(u)^{m+1/2}. Write A=1−U with U=Σ_{i≥1} Catalan_{i−1}u^i/4^i. Its absolute coefficient sum is 1/2. Coefficients of u^i in A^{m+1/2} have denominators dividing 16^i: in a term with h factors of U the denominator from U divides 4^i, and binom(m+1/2,h) has denominator dividing 4^h. Since h≤i, the claim follows. After the leading 2^m factor, an integer common denominator for S is D=2^m, as 4d≤2m. The coefficient norm of A^{m+1/2} is at most 2(3/2)^m: expand A^m√(1−U), noting the norm of the latter is bounded by 1+Σ_{h≥1}|binom(1/2,h)|(1/2)^h<2.

Now set P=DS and R=D²F_ℓ−P². We have deg R<m and R is not zero, because F_ℓ has simple roots. The leading coefficient of P is 2^{2m}. The norm of P is ≤2^{2m+1}(3/2)^m≤2^{(8/3)m+1}; the last step uses (3/2)^3<4. The recurrence implies ||T_ℓ||≤(1+√2)^ℓ<2^{4ℓ/3} in coefficient ℓ¹ norm. Thus
$$
\|R\|_1\le 2^{2m+4\ell/3}+2^{(16/3)m+2}<2^{\lceil8\ell/3\rceil+1}.
$$
For X≥2^{ceil(8ℓ/3)+3}, the leading term of R dominates its tail after division by X^{deg R}, so R(X)≠0. At the same scale P(X)>X^m/2 using its integral positive leading coefficient and its norm bound, while |R(X)|<X^m/4. Consequently 0<|√F_ℓ(X)−P(X)/D|<1/D, forbidding a square. Finally q_(4b)>2^{5b−1} since (1+√2)^4=17+12√2>32. The stated inequality on b supplies the required X=v. Thus v and F_ℓ(v) are nonsquare coprime factors as claimed.

The [dominant-monomial squareclasses atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md) prompted retaining the denominator of the approximating polynomial rather than using just the leading monomial. The June [Hurwitz–Markov–Pell carrier](https://github.com/eliottcassidy2000/math/commit/b6f47c89e5b1fc3dd52141b28659a6c0a7fbeeaf), October [clock/root obstruction](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894), and October [carry audit](https://github.com/eliottcassidy2000/math/commit/cea096cffb996cc8277011da0daea5bbb14f6755) supply the approximation, named base, and prefix-control analogies respectively; the inequalities above are the actual proof.
