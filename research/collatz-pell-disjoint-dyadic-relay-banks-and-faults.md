# A dyadic ladder gives arbitrarily many disjoint raw Pell decoder banks

[Euler's two disjoint decoder banks](https://github.com/eliottcassidy2000/math/blob/0288506fa64f4150f20972fe9ba019acf78fcb3c/research/collatz-pell-two-disjoint-universal-raw-relay-banks.md) use the orders q and 2q. There are in fact arbitrarily many: order **2^(j+1)q** supplies a fresh bank for every j≥0. At a fixed regular coarse phase of the sharp shared-square seed, each bank decodes the free q-digit with at most two unshifted prime-power reads. The banks are pairwise disjoint, and all reads are of the same B.

In particular errors in t raw reports and s flagged erasures can be corrected with at most **4t+2s+2** reads by taking 2t+s+1 disjoint banks. This is an unconditional upper bound, not a sharp lower bound. A finite choice of banks calls for a fixed low dyadic exponent class; when their depth is beyond the already given rung phase, refine the rung progression by that finite dyadic mark. This leaves the q-digit free and still gives infinitely many actual shared-square seeds. No shifted probes or orientation bits are used.

## One fresh order per bank

Use U=5+2√6 and the norm-30 read X+Y√6=(6+√6)U^e. Let q≥37643 be the prime whose phase digit is being read, m=(q−1)/2, L=2^j, n=Lm, and V=U^L. The integer bank modulus is
`
 F_j = V^(−m) Φ_(2q)(V)
     = (V^(m+1)+V^(−m))/(V+1)
     = A_n + (6 D_L/(A_L+1)) D_n,
`
where U^i=A_i+D_i√6. The first expression is an integral symmetric Laurent sum. Its positive value is greater than U^n/2.

Neither 2 nor 3 divides F_j (reduce −V to ±1 at the residue point; evaluate Φ_q there). The only possible characteristic exception is q itself. In its unramified quadratic algebra, if −V≠1 modulo q then Φ_q(−V) is a unit: in the split case one component can equal 1 only when both do, by norm one. If −V=1+δ with δ divisible by q, sum its first q powers to obtain Φ_q(−V)≡q mod q². Thus remove at most one q from F_j and call the result F'_j; it is greater than U^n/(2q).

At every p^a||F'_j, −V has exact order q in the residue field. Indeed V+1 is a unit there and V^q=−1. Thus U has exact order 2Lq=2^(j+1)q mod p, and has this same order mod p^a because U^(Lq)=−1 already. The orders separate the banks; each uses different primes. Primes 5 and P=14755320499 are excluded by their orders 4 and 2·3·1523·1614721, so the marked seed read at these bank primes has a unit denominator.

Fix e modulo 2L. The q phases in this bank lie in the same low class, so overall sign (shift Lq) cannot confuse two of them. A collision in raw B must therefore be one signed reflection; there is at most one reflection center mod q per prime-power read, as in the two-bank argument. The two norm coordinates at a collision between distinct phases are units already modulo p, so signs lift to the full precision.

## Size obstruction at any dyadic depth

If every factor of F'_j shares one reflection center, the square-read equality forces F'_j | I_c, where I_c is the √6 coefficient of (7+2√6)U^c. Here c is the shared sum of the **actual** exponents modulo Lq; the fixed low dyadic class and the phase sum determine it. Choose |c|≤Lq/2=n+L/2. The coefficient I_c is not zero, since its norm would then force U^c=±(7−2√6)/5, an impossibility for an integral unit.

For |c|≤n/2, the direct bound |I_c|<3 U^(n/2) suffices. Otherwise set t=c−sgn(c)n, so |t|≤n/2, and write (7+2√6)U^t=a+b√6. Modulo F'_j we have
`
 (A_L+1) I_c ≡ [sgn(c)(A_L+1)a − 6 D_L b] D_n .
`
Both A_L+1 and D_n are units: the first follows from V+1 being a unit, and for the second D_n≡0 at a factor would imply A_n≡0 by the bank relation, contradicting the norm. The bracket is nonzero because its vanishing would give a²−6b²≤0, while its norm is 25; here 0<6D_L/(A_L+1)<√6. Its absolute value is less than 24 U^(L+n/2), since |a|+√6|b|<12 U^|t| and A_L+1<2 U^L. For q≥37643 this is smaller than U^n/(2q), hence smaller than the bank modulus. This contradiction excludes a common reflection center in every bank. Select one unfolded read if available, otherwise two distinct centers.

## Same seed, arbitrary finite fault budget

Take b=2t+s+1 of these banks, with the appropriate common low dyadic exponent restriction. Any q phase still extends to actual seeds by CRT, since the earlier rung and coarse marks are prime to q and only dyadic bits were added. The certified first meetings hold on sufficiently large representatives. Every bank containing an erasure may be discarded, and each unflagged wrong report can spoil at most one bank. At least t+1 banks return the true q digit, while at most t return a wrong digit. This proves the stated correction bound using at most 2b reads, all at distinct primes. It is a raw marked comparison theorem for the genuine Pell family, not a claim of arbitrary-prime exact descent.
