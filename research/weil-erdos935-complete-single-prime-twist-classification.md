# Erdős 935: complete classification of single-prime squarefree twists

**Theorem.** For a positive integer n, the squarefree kernel of n(n+1)(n+2) is a prime if and only if n=8 or n=9800. The respective kernels are 5 and 29. It is never 1. In both prime cases the kernel prime occurs to the first power, not to an odd power at least three.

This resolves the moving single-prime regime left by [Littlewood's two-rail reduction](https://github.com/eliottcassidy2000/math/blob/4d6ade5477f4645d7d3c0a087651a0fb163e577f/research/littlewood-erdos935-prime-twist-two-pell-rails.md). An independent proof appeared in [Euler's note](https://github.com/eliottcassidy2000/math/blob/4b4abb92969c0cb73cfd81ef9373dbb8a00091b4/research/erdos935-complete-single-odd-prime-twist-classification.md). The reverse argument here uses the Pell double-square theorem directly. As a further sector, if the center is square and the kernel is twice an odd prime, the only start is 48, with kernel 6. General moving twists with more than one prime remain unresolved.

## Reduction

If n is odd the three entries are pairwise coprime. With at most one prime in the squarefree kernel, at least two entries would be squares at distance one or two, impossible for positive squares. If n is even, the center is coprime to both endpoints, and the only shared prime between the endpoints is 2. One endpoint has 2-adic valuation one. When the kernel is odd, the other endpoint has odd 2-adic valuation as well. With kernel 1 both endpoints would therefore be twice squares at distance two, impossible. With kernel an odd prime p, it cannot occur at the center (else the same endpoints obstruction holds). Thus the center is x² and the endpoints have squareclasses 2 and 2p in some order. Finally, when the kernel is 2, the center is square and the endpoint with even 2-adic valuation is square too, impossible at distance one.

Use (1+√2)^t=Q_t+P_t√2 with Pell sequence P_0=0, P_1=1, P_(t+1)=2P_t+P_(t−1). The Pell square and double-square classification is [McDaniel, Theorems 1.2 and 1.4](https://www.fq.math.ca/Papers1/49-2/McDaniel.pdf#page=2): the positive squares occur at indices 1 and 7, and the only positive twice-square is P_2=2. Cassini gives P_(t−1)P_(t+1)=P_t²+(−1)^t. Consecutive Pell terms are coprime by the recurrence, and P_t is odd iff t is odd.

## Forward orientation

If n=2P_t² and then n+1=Q_t², the Pell norm is +1 so t is even. Since n+2=2p z², Cassini gives
```
p z² = P_t²+1 = P_(t−1) P_(t+1).
```
The two odd factors are coprime: their gcd divides 2P_t and each is coprime to P_t. Hence one is a square, so either t−1 or t+1 is 1 or 7. The only positive even candidates are t=2,6,8. Their other Pell factors are 5,29,985=5·197 respectively, so t=2 and t=6 give the two examples and t=8 has two kernel primes.

## Reverse orientation

If n+2=2P_t² and n+1=Q_t² then t is odd. The case t=1 gives n=0, outside the theorem. Now n=2p z² implies
```
p z² = P_t²−1 = P_(t−1) P_(t+1).
```
The two even factors have gcd exactly 2: their gcd is gcd(P_(t−1),2P_t)=2. Therefore z is even and dividing both factors by 2 gives a coprime product p(z/2)². One half is square. By the Pell double-square theorem, one index is 2, hence t=3. But P_2/2=1 and P_4/2=6, whose product has squarefree kernel 6, not an odd prime. The reverse orientation contributes no examples.

## One more complete sector: square center and kernel 2p

Suppose the center n+1 is square and the kernel is 2p with p an odd prime. Because the kernel is even, n is even. The endpoint not bearing p must be twice a square (it cannot be an ordinary square next to the center). It cannot be the first endpoint: the forward orientation just proved has (n+2)/2=P_t²+1 odd since t is even, giving an odd kernel for the product. So n+2=2P_t², n+1=Q_t² with t odd, and the first endpoint is p z². Again put A=P_(t−1)/2 and B=P_(t+1)/2, coprime. Now p z²=8AB, hence 4|z and AB=2p(z/4)². One of A,B is odd: of the two even indices t−1 and t+1, one is 2 modulo 4, and the Pell recurrence modulo 4 shows that its Pell number is 2 modulo 4. The odd factor is either square or p times a square. If it is p times a square, the even factor is twice a square, so its Pell number is an ordinary square divisible by four; there is no positive such Pell square. Thus the odd factor is square, and the double-square classification again forces t=3. This time t=3 works: n=48 and the squarefree kernel is 6. This does not exclude kernel 2p when the center is not square.

This proof needs no search cutoff on the varying prime. The sources of the exact transfer are the [old square-offset Pell product](https://github.com/eliottcassidy2000/math/blob/7156baa9e111965b31b6ae96173bdc330ac077e8/research/fermat-erdos367-935-pell-growing-prime-obstruction.md), fixed-gap overlap and the archived distinction between a named return index and its local valuation. Direct replay: first Pell terms P_1 through P_9 are 1,2,5,12,29,70,169,408,985. The two starts give n(n+1)(n+2)=5·12² and 29·180180² respectively.
