# Twice a prime as the squarefree kernel of a consecutive triple

Let sf denote the product of primes occurring to odd valuation. The team classified [prime kernels](https://github.com/eliottcassidy2000/math/blob/9387f85b853ac294e16cc903a1a2ce623ca47a91/research/erdos-935-prime-squareclass-exact-two-starts-pell-squares.md) and [twice an odd prime with a square center](https://github.com/eliottcassidy2000/math/blob/eed05b9164b5d73a7960aaf5404d5dbe55cf0a2b/research/weil-erdos935-complete-single-prime-twist-classification.md). Here is the reduction of every other twice-prime case, including a complete odd-start result.

Define (1+√2)^r=A_r+P_r√2. For sf(n(n+1)(n+2))=2p with p an odd prime, the possibilities are precisely:
- The explicitly checked starts n=1,2,7,48,98, with p=3,3,7,3,11 respectively.
- n=4P_r² for even r≥2, when sf(A_(2r)) is an odd prime p. Such a p necessarily satisfies p≡1 mod 2^(v₂(r)+3). This one family remains to be evaluated. Examples are n=16,576,665856.

## Odd starts: precisely 1 and 7

For n odd the three terms are pairwise coprime. The prime p cannot be in the center, since the two odd endpoints would both be squares two apart. Thus the center is 2y², one endpoint is x², and the other is p times a square. If the left endpoint is x², then x²−2y²=−1; if the right is x², then x²−2y²=+1. Write x=A_r, y=P_r with odd r in the first case and even r in the second. The non-square endpoint is exactly
```
A_r² − 2(−1)^r = A_(r−1) A_(r+1).
```
Indeed A_(r−1)=2P_r−A_r and A_(r+1)=2P_r+A_r. The factors are odd and coprime: a common prime divides both A_r and P_r, contrary to the Pell equation. Hence one factor must be a square.

For odd index A_j=z² requires z⁴+1=2P_j², whose only positive solution is z=P_j=1, so j=1. This classical quartic fact is stated in [Panda and Davala, Perfect Balancing Numbers, Lemma 3.1 proof](https://www.mathstat.dal.ca/FQ/Papers1/53-3/PandaDavala04232015.pdf#page=3). For even index, A_j=z² forces (z²−1)((z²+1)/2)=P_j²; z is odd and the two factors are coprime, so if z>1 then z²−1 must be a positive square, impossible. This leaves only A_0=1 in the even-index case. Thus r=1 if x² is the left endpoint, and r=2 if it is the right endpoint, giving n=1 and 7.

**Four-slot consequence.** Every block of four consecutive integers starting at n≥8 contains an odd-start triple. Its squarefree kernel has at least two distinct odd primes: it cannot have zero (that would give two endpoint squares), and the just-proved odd case excludes one. This improves the [earlier six-slot guarantee](https://github.com/eliottcassidy2000/math/blob/17cf576dbf3ad024e2ecfbc31d5c2f447e335026/research/erdos-935-prime-kernel-exact-two-starts-and-parity-fence.md). Four is the smallest width that works already from start 8: the triple starting at 8 has kernel 5. No claim is made here about the valuation of the two primes beyond its being odd.

## Even starts with nonsquare center

Since the center is coprime to both endpoints, it must carry p, and the endpoints must be a square and a twice-square, in some order. Indeed the endpoint 2-adic valuations consist of one 1 and one even valuation, since their sum is odd. The square endpoint is (2P_r)² and the twice-square endpoint is 2A_r², because their difference is ±2 and A_r²−2P_r²=(−1)^r. Their center is A_(2r)=4P_r²+(−1)^r.

If r is even, n=4P_r²; the condition sf(A_(2r))=p is now sufficient as well as necessary. Since 2P_r is divisible by 4, p≡1 mod8 follows from A_(2r)=(2P_r)²+1 and the exact squareclass (or use the Pell identity A_(2r)=2A_r²−1 to get (2/p)=1 in addition to (−1/p)=1). In F_p take a root of 2 and set α=1+√2. The condition A_(2r)=0 modulo p gives α^(4r)=−1 (the conjugate of α is −α^−1). Thus v₂(ord_p(α))=v₂(r)+3; the order divides p−1, giving the asserted gate. The same gate holds for every odd prime divisor of A_(2r) on this rail.

If r is odd, n=4P_r²−2. The center is (2P_r−1)(2P_r+1), coprime factors. The odd-index P_r are 1 mod4, by the two-step recurrence P_(r+2)=6P_r−P_(r−2) or its period mod4. Hence 2P_r+1≡3 mod8 and cannot be square. Write the other factor 2P_r−1=z². The Pell equation gives 2A_r²=z⁴+2z²−1. Thus
```
(u,v)=(2z²+1, 4z A_r)
v² = u³+u²−9u+7.
```
The [LMFDB integral-point table for 128.a1 / Cremona 128a2](https://www.lmfdb.org/EllipticCurve/Q/128/a/1#integral_points) lists only u=3 and 19 of that positive marked form. We use the published complete table here, not a bounded search or a standalone recomputation of its integral points. They give z=1 or 3, P_r=1 or 5, and n=2 or 98. Both satisfy the required squareclass: the nonsquare centers are 3 and 99.

The previous square-center classification supplies n=48 with p=3. A squarefree-kernel scan through 1,000,000 verifies the five listed exceptional starts and finds the three indicated even-forward examples. The infinite odd-start exclusion comes from the quartic theorem, and the reverse exclusion from the complete integral-point list, not from the scan. This does not settle the remaining even-forward prime-squareclass problem or the all-start assertions of #367 and #935.
