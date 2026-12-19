# Actual prime and semiprime witnesses alias at the same Goldbach total

This strengthens [the marked parity obstruction](./binary-goldbach-li-shen-marked-parity-gap.md): the two witnesses can be genuine representations of the **same** even N, with identical ordered residue labels and identical Li–Shen integer score. The simulated positive carrier is not being substituted for the prime integers. This result is unconditional, but is a limitation of residue-only reads, not a proof of Goldbach.

For every fixed C>0, all sufficiently large X, every even M<=log^C X and every unit a modulo M, there are ≫ X/(phi(M) log X) distinct even totals N in [X,2X] with
```
N = p + q = p' + r s;     p,q,p',r,s prime; r≠s;
p ≡ q ≡ p' ≡ r s ≡ a (mod M);
q >= N/2, r s >= N/2, and r,s > N^(3/10).
```
Both complements score exactly four in [Li–Shen's integer score](https://arxiv.org/html/2612.02559v2#S2.SS1), but their Möbius signs are opposite. Consequently, for any fixed k>0, infinitely many actual even N admit such an alias simultaneously modulo **every integer m<=k log log N**. One cannot separate prime and semiprime uniformly using just this residue table, the upper-half label, and the score, even on the same total.

## Construction and count

For the specified X,M,a take one prime r congruent to 1 modulo M in [sqrt X,1.1 sqrt X] and one prime s congruent to a in [1.2 sqrt X,1.3 sqrt X]; both exist uniformly by Siegel–Walfisz, since the modulus is only polylogarithmic. Put b=rs. The intervals are disjoint and 1.2X<=b<=1.43X. Independently vary p' congruent to a modulo M in [X/4,X/2], obtaining ≫ X/(phi(M) log X) distinct totals N=b+p'. They are even, lie in [X,2X], and are all 2a modulo M.

Use Lavrik's almost-all theorem for binary Goldbach in two given residue classes, as stated in equation (1.1) of [Bauer–Wang](https://www.impan.pl/shop/publication/transaction/download/product/82349#page=1). For fixed C and any fixed D>1, the number of exceptions up to 2X for this class is O_{C,D}(X/[phi(M) log^D X]). Thus all but a vanishing proportion of these selected totals have a split into two primes each congruent to a modulo M. Name the larger prime q; that relabeling is why the equal residue condition is useful. Then q>=N/2, as is b because p'<=X/2<b. Also r,s are larger than N^(3/10) and distinct. The integer score sees zero small factors and zero square charges for either complement; the counts of large factors are one and two, both giving four. The Möbius signs are respectively minus and plus.

For the simultaneous conclusion take M=lcm(1,...,floor(2k log log X)). The Chebyshev bound log lcm(1,...,y)=O(y) puts M in the allowed polylogarithmic range with some fixed C depending on k. Because N≤2X, every integer up to k log log N divides M once X is large. One actual pair of witnesses therefore supplies the same table at all those moduli; it is not a different pair selected for each modulus.

## Under Dirichlet GRH the common residue range reaches logarithmic size

Equation (1.2) in the same Bauer–Wang paper gives the Liu–Zhan exceptional-set bound O(X^(1−delta_1)/phi(M)) uniformly for M<=X^delta_0, with absolute positive constants delta_0,delta_1. Under Dirichlet GRH the prime number theorem in progressions with error O(sqrt(Y) log²(MY)) gives the same three prime-supply claims above when M<=X^eta for fixed eta<min(delta_0,1/4). The 1/4 accounts for the two intervals at scale sqrt(X). The exceptional fraction is then O(X^(−delta_1) log X), uniformly negligible. Taking M=lcm(1,...,floor(c log X)) for sufficiently small absolute c gives the same-total alias at every modulus up to a positive constant times log N. The unconditional log-log statement is separate.

This does not rule out nonlocal estimates, exact complement-height data, or small correlations with Möbius parity. It says that simply adding finitely many fixed modular perspectives, or the stated growing family of them, cannot turn the 1+2 score into a pointwise parity read.
