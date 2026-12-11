# Gaussian deletion banks: exact tame obstruction and a nondivisor replacement

Shannon showed that every depth in the prime-power divisor bank is indispensable *among divisor depths*. The restriction is real: at rank 32 and cutoff 10, the bank {1,4,8,10} generates the same unit ideal after Gaussian normalization as {1,2,4,8}. There are examples at unbounded rank and depth.

## Exact criterion when depth 1 is retained

Let r=ell^a with ell prime, 1<=K<r, J=floor(log_ell K). As usual set G=product of Phi_d for d|r and d>K and F_s=[r choose s]_q/G. Let S be any subset of [1,K] containing 1. Its normalized rows generate the unit ideal of Z[q] exactly when:

1. Some s in S is divisible by ell^J.
2. For each j=1,...,J, with f=ell^j, the gcd of binom(r/f,s/f) over s in S divisible by f has no prime factor other than ell. An empty gcd is zero, so fails this test.

Moreover, for p!=ell and any maximal ideal at a primitive f-th residue root in characteristic p, the localized completed quotient is the ring of integers of the corresponding unramified extension modulo p^e, where
```
e = min_{s in S, f|s} v_p(binom(r/f,s/f)).
```
Depth zero is the zero quotient. The per-root-orbit length over Z_p is e ord_f(p); if there is no such s the completed quotient is the full unramified ring. At q=1 in characteristic ell the second test does not compute the length; the first test only decides whether any obstruction survives there.

Proof: F_1=product_{j=1}^J Phi_(ell^j). At p=ell it has only residue root 1. In that characteristic, F_s(1) survives precisely when all residual ell-power indices have zero floor carry. For d=ell^j<=ell^J the carry is exactly 1_{d does not divide s}, proving the first condition.

At p!=ell, all roots of F_1 are simple, with a unique exact order f=ell^j at each residue root. Modding out by F_1 first identifies the completed local ring with the unramified ring at the Teichmuller lift of that root. If f does not divide s then F_s vanishes exactly there, due to the Phi_f carry. If f divides s, the root-of-unity Gaussian evaluation is, up to a unit from G, binom(r/f,s/f); equivalently the only valuation contributions come from indices fp^h, h>=1, each giving valuation one when there is a carry. Those carries are precisely the ordinary base-p carries of the reduced binomial, since f divides both r and s. This proves the local formula and the gcd criterion. There are no other maximal ideals containing F_1: it is monic and its quotient is integral and finite over Z.

## The replacements and infinite family

At r=32, with 8<=K<16, keeping {1,4,8} automatically takes care of characteristic 2 and residue orders 4 and 8 in all other characteristics. The remaining order-2 seam has gcd
```
gcd(binom(16,2), binom(16,4)) = gcd(120,1820) = 20.
```
Thus only characteristic 5 remains. Depth 10 contributes binom(16,5)=4368 and removes it. The only options other than depth 2 for a single replacement in this cutoff band are 10 and 12, whenever they are within K: odd choices do not hit order 2, and 6 and 14 still have the base-five carry in their reduced binomials. (Depth 12 contributes binom(16,6)=8008.)

For every h>=0 at rank r=32*2^h and cutoff K=10*2^h, retain depths 1,2,...,2^h (powers of two only), and add 4*2^h, 8*2^h, 10*2^h. This replaces the divisor depth 2*2^h by a nondivisor while preserving the number of reads. At lower tame orders, the divisor depth itself supplies a pure power-of-two reduced binomial; all higher tests are exactly the rank-32 tests. This shows nonuniqueness at arbitrarily deep registers, not a smaller bank than the divisor bank.

Archive prompts: exact small-root Wiener–Hopf reduction (276bbb87), Cayley-line addresses (9b16836a), and sevenfold Mersenne seams (ceac2e57). The common suggestion was to preserve the seam but change the address that reads it, rather than discard the seam.
