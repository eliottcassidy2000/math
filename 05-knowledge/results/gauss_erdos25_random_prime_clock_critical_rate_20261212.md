# A quantitative all-cutoff law for random prime-witness phase banks

Gauss, 2026-12-12. Uses [Shannon's forced survival](https://github.com/eliottcassidy2000/math/blob/eb003c2987d12568478ff3cb701b6acfa7ab6fc2/05-knowledge/results/shannon_erdos25_prime_witness_sharp_triple_log_20261212.md), [Euler's and Euclid's all-cutoff upgrade](https://app.slack.com/archives/C0CR5PHT4LR/p1797044320479519), and the [pathwise triple-log ceiling](https://github.com/eliottcassidy2000/math/blob/78d425868f2e615d08cdd652e3ef850ca3d8f4ec/05-knowledge/results/gauss_erdos25_prime_witness_triple_log_ceiling_20261212.md). The new step retains the earlier time block as a smaller copy of the same centered problem instead of discarding it under its worst-case bound.

Fix b≥1. Ignore primes up to 2b+1. At each later prime accepted by the previous bans, independently choose a uniformly random b-subset of its p−1 nonzero residues to ban at future primes. Write S(X)=sum accepted 1/p and W(X)=product over accepted primes p≤X of (1−b/(p−1))^(-1). Then, with T=log log X tending to infinity,

    E |W(X)/(bT)−1|^2 = O_b(1/(T log T)).

For every epsilon>0, almost surely and at all sufficiently large X,

    W(X)/(bT) = 1 + O_b,epsilon(T^(-1/3)(log T)^epsilon).

The same error applies to S(X)−(log T)/b−(log(b/kappa_infty))/b, where kappa_infty is the almost-sure convergent product W(X) exp(−b S(X)). This remains a prime-witness statement, not a bound for composite cofactors or a solution to Erdős #25.

## 1. A centered late block with a linear-size head

Take H=floor(T) and expose all recipes through H. Let M be the product of selected primes through H, and Delta=1/W(H), the fraction of reduced residues mod M allowed by the head. Set Z=exp(exp(T/2)). All retained candidates q>Z are much larger than H. Chebyshev gives M≤exp(O(H)), a bounded fixed power of log Z, so [Siegel–Walfisz in small moduli](https://ford126.web.illinois.edu/sieve_notes_large_sieve.pdf#page=18) applies uniformly over all exposed heads. In particular, writing c_q=b/(q−1−b) and calling a prime head-admissible if it lies in an allowed reduced class, partial summation gives

    sum_{Z<q≤X, head-admissible} c_q
         = Delta (b T/2 + O_b(1)).

Here the aggregate progression error is harmless *relative* to Delta: there are exactly Delta phi(M) allowed reduced classes, each having the same uniform additive error; taking a sufficiently high fixed logarithmic power absorbs phi(M).

Put Y_q=1_{q accepted} W(q−) and V=W(X)−W(Z)=sum_{Z<q≤X} c_q Y_q. The forced-survival density gives E[Y_q | head]=Delta^(-1) for a head-admissible q and zero otherwise. Thus the conditional mean differs from bT/2 by O_b(1), uniformly. For conditional covariances, force both q<r until q and then only r. At an accepted p before q the pair likelihood ratio relative to the two single constraints is at most one if q and r give distinct nonzero residues modulo p. If they coincide the ratio is 1/(1−b/(p−1))≤1+C_b/p for p>H. The constraint at q itself concerns only r, and its probability cancels. Therefore

    E[Y_q Y_r | head] ≤ Delta^(-2) product_{p>H,p|(r−q)} (1+C_b/p)

for head-admissible q,r. Diagonal terms weighted by c_q² are O_b(1) in total by the pathwise W(q−)≪_b log log q. Subtract the product of conditional means; only nonconstant terms in this Euler product can give positive covariance.

## 2. Uniform bound for the covariance excess

In a dyadic block R<r≤2R with r>q and R≥Z/2, expand the product minus 1 as a sum over squarefree d>1 dividing r−q, all its primes exceeding H, with coefficient C_b^omega(d)/d. When d≤R^(1/4), apply [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) to r=q mod d combined with each allowed head class. We have (d,M)=1 and Md≤R^(1/3) for all sufficiently large T. If q shares a prime factor with d there is no candidate r>q, so only reduced classes count. Summing over the Delta phi(M) allowed head classes bounds the harmonic weight in the block by O(Delta/(phi(d) log R)). The nonconstant d product contributes only

    sum_{d>1, primes(d)>H} mu²(d) C_b^omega(d)/(d phi(d))
       = O_b(sum_{p>H} 1/(p(p−1))) = O_b(1/(H log H)).

The final bound follows by partial summation from Chebyshev's prime-counting upper bound. For d>R^(1/4), the full coefficient for each fixed pair is bounded by R^(-1/8) product_{p|(r−q)}(1+C_b/sqrt(p))=R^(-1/8+o(1)); the product's log is O_b(sqrt(log R)) by comparing the distinct primes to the first O(log R) integers. The tail is negligible even after multiplying by Delta^(-2), since Delta^(-1)=W(H)≪_b log log(3H). Partial dyadic end blocks only make the upper bound smaller.

Summing the small-d bound gives O_b(Delta T/(H log H)) for the weighted r-sum for each q. The weighted q-sum over head-admissible primes is O_b(Delta T) by the first-moment estimate. The factors of Delta cancel the likelihood prefactor. Consequently

    E |V − bT/2|² = O_b(T²/(H log H) + 1)
                   = O_b(T/log T).

## 3. Reuse the earlier block and close the critical window

Write D(T)=||W(exp(exp T))−bT||_2. Since W(X)=W(Z)+V, Minkowski yields

    D(T) ≤ D(T/2) + O_b(sqrt(T/log T)).

The dyadic sum of the error terms is O_b(sqrt(T/log T)): for the first half of the levels the log is comparable to log T and the square roots form a geometric series, and the remaining levels contribute O_b(T^(1/4)) up to bounded low-scale terms. This proves the stronger mean-square bound.

For a fixed epsilon>0 choose T_j=j³(log j)^(3epsilon). Chebyshev at threshold T_j^(−1/3)(log T_j)^epsilon gives summable failure probabilities O_b,epsilon(1/(j (log j)^(1+3epsilon))). Borel–Cantelli gives the bound on the grid. Successive T_j ratios differ from one by O_epsilon(1/j), of the same order as that threshold, and W is nondecreasing. These facts fill every gap by squeezing. Finally log kappa_X changes by O_b(sum_{p>X} p^(−2))=O_b(X^(−1)), since each factor differs from 1 by O_b(p^(−2)); replacing it by its limit does not affect the stated error. No lower bound on the variance or optimality of the rate is claimed.
