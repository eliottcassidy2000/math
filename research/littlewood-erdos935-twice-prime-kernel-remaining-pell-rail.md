# Erdős 935: the twice-prime twist has just one remaining Pell rail

Let D be the squarefree kernel (the product of the primes of odd valuation) of n(n+1)(n+2). This extends the [prime-twist classification](https://github.com/eliottcassidy2000/math/blob/b3f4122e2db761bc7d75c092f0d5c1fc2c5a3bc4/research/littlewood-erdos935-prime-twist-two-pell-rails.md) to D=2p, p odd prime. Let (1+sqrt(2))^j=q_j+P_j sqrt(2). Then, with the one residual rail stated below, the complete list of other starts is

    n       1   2    7   48   98
    D       6   6   14    6   22

## The three exact finite cases

1. **Odd n.** The sites are pairwise coprime and 2 occurs at the center. If p also occurred at the center, the two endpoints would be squares at distance two. Thus the center is twice a square, one endpoint is a square x², and the other p times a square. The marked endpoint obeys x²−2a²=±1, so x=q_j with j≥1 and the remaining endpoint is q_j²−2(−1)^j=q_(j−1)q_(j+1), by the addition law. Those two odd factors are coprime (the recurrence implies gcd of successive q's is 1, and the gap-two gcd divides 2). One is therefore a square. [Ribenboim, (1.1d)](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=2) records that q_i is a square only at i=0,1. This forces j=1,2 and the starts 1,7.

2. **Square center.** Put n+1=x². The kernel is that of x⁴−1, and [Samuel's classification as stated by Ribenboim, (1.5b)](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=3) for x⁴−1=2p times a square gives only x=7,p=3, i.e. n=48. This agrees with the [independent Pell-square proof](https://github.com/eliottcassidy2000/math/blob/eed05b9164b5d73a7960aaf5404d5dbe55cf0a2b/research/weil-erdos935-complete-single-prime-twist-classification.md).

3. **Even n, nonsquare center, square right endpoint.** The center has squareclass p and the even endpoints have squareclasses 2 and 1 in some order, because the total valuation of 2 is odd. If n+2=x², then x²−2a²=2 and n+1=x²−1=p times a square. Write x=2P_j; then a=q_j and j is odd. Since x≡2 or 6 mod 8, x+1 is not a square. The factors x±1 are odd coprime, so x−1=r². This gives 2a²=r⁴+2r²−1. With X=2r²+1 and Y=4ra the equation becomes Y²=X³+X²−9X+7, Cremona 128a2. The [published integral-point x-coordinate table](https://raw.githubusercontent.com/JohnCremona/ecdata/master/intpts/intpts.00000-09999#L418) lists −3,−1,1,2,3,19; requiring X=2r²+1 with r>0 leaves 3,19. Hence r=1,3, x=2,10 and n=2,98. Both kernels check directly.

## Residual case: a square on the left

Now n=x², n+2=2a², n+1=p times a square. Put x=2u so that a²−2u²=1. Then u=P_(2j), a=q_(2j), j≥1. In particular the remaining case is exactly

    n=4P_(2j)^2,   n+1=q_(4j),   q_(4j)=p t².

This has a sharp local restriction. For each prime p dividing q_(4j), put α=1+sqrt(2) in its residue algebra. Because the index ℓ=4j is even, q_ℓ=(α^ℓ+α^(−ℓ))/2. Thus α^(2ℓ)=−1 and the 2-adic valuation of its order is v₂(ℓ)+2=v₂(j)+4. At an inert prime Frobenius sends α to −α^−1, so α^(p+1)=−1 and the valuation of its order is v₂(p+1)+1≤3 (inert primes are 3 or 5 mod 8). This is impossible here. At split primes the order divides p−1, and hence every prime factor of q_(4j) is 1 modulo 2^(v₂(j)+4).

Also 3 and 5 cannot divide j in the one-prime-kernel case. If 3 divides j, set L=4j/3 and v=q_L. Then q_(3L)=v(4v²−3), the factors are coprime since v≡1 or 2 mod 3 for L divisible by 4, and the second lies strictly between (2v−1)² and (2v)². If 5 divides j, set L=4j/5 and v=q_L. Then q_(5L)=v(16v⁴−20v²+5), the factors are coprime since 5 never divides a q-term (use q_L²−2P_L²=±1 modulo 5), and the second lies strictly between (4v²−3)² and (4v²−2)². In either case v>1 is nonsquare by the same Pell theorem, so both coprime factors force different odd primes in the kernel.

On the residual rail p is the only possible odd singleton in the triple product: the two endpoints are a square and twice a square, merging a sufficiently high power of 2; thus the powerful fraction is 1/p if p has valuation one, and 1 otherwise. A sequence of near-saturation outliers on this rail must eventually use p to odd valuation at least 3: if its fractions were bounded below and v_p=1 on an infinite subsequence, p would be bounded, contradicting the effective fixed-twist bound. The remaining question is whether q_(4j) can have prime squarefree kernel with that higher odd valuation at arbitrarily large indices. The squareclass decomposition does not prove the unrestricted conjecture.

Direct scan through n=2,000,000 gives the five finite cases plus residual n=16,576,665856 (p=17,577,665857). This is a replay, not a finiteness theorem for the residual branch.
