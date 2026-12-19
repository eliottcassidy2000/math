# A single odd kernel prime cannot divide its companion Pell index

On the [remaining twice-prime rail](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), n=4P_(2j)^2, n+1=A_(4j), n+2=2A_(2j)^2, where (1+√2)^i=A_i+P_i√2. Suppose the triple has kernel 2p for one odd prime p, thus A_(4j)=p times a square. Then **p∤j**. No lower threshold on j is needed.

If j=pd, let x=A_(4d) and write A_(4j)=T_p(x)=x Q_p(x), where Q_p is even. The Laurent Chebyshev identity and Frobenius give T_p(X)=X^p in F_p[X], so p|x. The constant coefficient of Q_p is ±p. Since Q_p is even, Q_p(x)≡±p mod p² and v_p(Q_p(x))=1. Also every other prime dividing x is coprime to Q_p(x), by its constant coefficient. Thus every exponent of x is even: the p-exponent is one less than the odd exponent in A_(4j), and all other exponents are unchanged from that term. But no A_(4d) with d≥1 is square. As in the [odd-multiplier paper](https://github.com/eliottcassidy2000/math/blob/a73054b4b0e8fe9e59080e0c709e5f00069ec70d/research/erdos935-companion-pell-odd-multiplier-fence.md), otherwise x=z² and (z²−1)(z²+1)=2 P_(4d)². The two factors have gcd 2 and v₂(z²+1)=1, so z²−1 is itself square, impossible.

## The primitive-depth consequence

The same marked-order lemma shows that p splits and the residue order of u=1+√2 is 16·j₀, where j₀ has the same 2-adic valuation as j and j/j₀ is odd. At the selected p-adic embedding put w=−u^(8j₀), so w≡1 mod p. The valuation of A_(4j) is that of 1−w^(j/j₀) and the valuation of A_(4j₀) is that of 1−w. Their quotient factor reduces to j/j₀ mod p and is a unit because p∤j. Consequently v_p(A_(4j))=v_p(A_(4j₀)): ordinary index multiplication can never supply extra p-depth to a single-prime survivor.

For a large fixed-fraction #935(iii) outlier on this rail, the odd exponent v_p(A_(4j)) must be at least three. If it were one, the retained fraction would be exactly 1/p, and the fixed-kernel cutoff excludes bounded primes at arbitrarily large starts. So a survivor must already satisfy u^(8j₀)≡−1 mod p³ at its first eligible index. This necessary condition does not exclude all such primes or prove the pointwise bounds.

Replay: for each odd prime p≤251 and x=p,2p,3p,4p, compute T_p(x) modulo p⁴ by the three-term recurrence. It is divisible by precisely p^(1+v_p(x)), independently confirming the key quotient valuation in all 212 tested cases.
