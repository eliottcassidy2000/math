# The single odd kernel prime cannot get depth by dividing the Pell index

In the [residual twice-prime twist rail](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), n=4P_(2j)^2 and n+1=q_(4j)=p z², with p odd prime. Write α=1+sqrt(2), α^i=q_i+P_i sqrt(2). Unlike [the exclusion of other prime index divisors](https://github.com/eliottcassidy2000/math/blob/25c008ecb66a090f0dc19aa08215fd2e07348330/research/erdos935-pell-index-exclusions-through-251.md), this test concerns the **same** prime p as the unique odd squareclass of the center. It works for all j, including powers of two.

## No index lift at the kernel prime

Since p divides q_(4j), the residue-order argument gives p split and p≡1 mod 2^(v₂(j)+4). Fix either p-adic embedding of α. If p divides j, the order of α modulo p divides p−1 so removing one factor p from j does not remove the equality α^(8j/p)=−1 modulo p: on the residue-field group, raising to the pth power is the identity. Put v=q_(4j/p)>1. The two facts

    gcd(v, q_(4j)/v) divides p,
    v_p(q_(4j))=v_p(v)+1

follow respectively from q_(4j)=T_p(v), whose quotient polynomial T_p(v)/v has constant coefficient ±p, and from odd-prime lifting applied to α^(8j/p)+1. Indeed q_i=(α^i+α^−i)/2 for the even indices in use, so this is a unit multiple of the relevant q_i. Since q_(4j) has odd valuation only at p, every prime other than p has even valuation in v, and v_p(v) is even too. Thus v is a square, contrary to the [classical half-companion square theorem (1.1d)](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=2). Therefore p never divides j.

## A single exponent detector independent of j

Let r be the order of α modulo p in the chosen split embedding. The order divides both p−1 and 16j. The exponents (p−1)/r and 16j/r are prime to p. Since α^(8j)≡−1, both q_(4j) and P_(p−1) therefore have the same valuation as α^r−1:

    v_p(q_(4j)) = v_p(P_(p−1)).

For the first equality of valuations use α^(16j)−1=(α^(8j)−1)(α^(8j)+1), where the minus factor is a unit. For the second use 2 sqrt(2) P_(p−1)=α^(p−1)−α^−(p−1). The same argument also shows compatibility with the conjugate split embedding. Thus an unbounded fixed-fraction exception with this twist actually needs p³ dividing P_(p−1); it cannot manufacture that depth by choosing a larger p-divisible j. This is a necessary condition about a Diophantine Pell sequence, not an excluding bound for all p.

## Exact finite prime screen

Sieved all primes through 2,000,000. Among 18,597 primes p≡1 mod 16, 12,443 give v₂(ord α)≥4, the requirement for any center q_(4j). None of these has p² dividing P_(p−1), hence all have valuation exactly 1 on the entire single-prime kernel rail wherever they occur. In particular any residual start with n+1≤(2,000,000)^3 has kernel prime exponent 1: a higher allowed odd exponent would be ≥3 and would force p≤2,000,000. Its retained powerful fraction is thus 1/p. The screen is finite; it makes no assertion that eligible primes of higher exceptional depth never occur.

Replay: work in (Z/M)[a]/(a²−2), with α=(1,1). Multiply pairs by (a,b)(c,d)=(ac+2bd,ad+bc). For each prime p≡1 mod16 exponentiate at M=p by the odd part of p−1; repeatedly square to the identity to count the order's 2-depth. For depth at least four, use M=p² and exponent p−1, and test if the second coordinate vanishes. Each split component has the same 2-depth when it is at least two because the two components of α are α and −α^−1.
