# The uniform four-gate sieve does not need a squarefree modulus

The [uniform sieve for sharp cubic lag](https://github.com/eliottcassidy2000/math/blob/48982a91cd4d77966855374798aa420f7e254822/research/twin-chowla-sharp-lag-uniform-primitive-gate-range.md) imposes that q be squarefree. The unit-slope argument does not need this. At any odd prime power p^k|q the named root places the **entire** p^k on one shore. After dividing by the named quotient, that shore has p-unit slope, regardless of k. This gives the same uniform survival range for all odd moduli and an exact local product.

Fix odd q, an even lag h, and roots r, r+h of n(n+2) modulo q. Put u=gcd(q,r), v=gcd(q,r+2), u'=gcd(q,r+h), v'=gcd(q,r+h+2). Write n=n₀+2qt for the odd progression, restricting both n and n+h to (X,2X]. Its four readings are

    n/u, (n+2)/v, (n+h)/u', (n+h+2)/v'.

Let B=max of these four readings on the interval, and let T count the starts in it. If p|q, only one shore at each of the two starts can have a bad p² divisor: the unselected shore is a p-unit even after division. Let e_p,f_p in {0,2} name the two selected shores, measured from starts n and n+h respectively. Then for exact k=v_p(q), the two bad classes in t modulo p² coincide precisely when

    h + f_p − e_p ≡ 0 mod p^(k+2).

Indeed the two numerators are n+e_p and n+h+f_p; after dividing them by p^k they differ by the fixed number (h+f_p−e_p)/p^k. Their slope is 2q/p^k, a unit at p. The remaining parts of the named quotients are units here. Thus the local gate removes one residue or two, according to this two-digit test. If p∤q, the number of bad classes is the number of distinct elements of {0,−2,−h,−h−2} modulo p², at most four. At 2 there is no loss, since the readings are odd.

Writing ν_p for these counts, put ρ=∏_(p odd)(1−ν_p/p²). Uniformly ρ≥∏_(p odd)(1−4/p²)>0. For a fixed integer M≥3, sieve the primes up to M by CRT, with period P_M=∏_(3≤p≤M) p² over primes. Any discarded bad prime exceeds M and is ≤sqrt B. There are at most four corresponding classes for each prime, so the exact gated count on the octave is

    ρ T + O(T/M + P_M + π(sqrt B)),

with an absolute constant. Keeping the prime count rather than bounding it by sqrt B gives the Chebyshev saving O(sqrt B/log(2B)). In particular, for any fixed c>0, if all four named factors are at least c sqrt q and |h|≤X/2, then B≤(2/c) X/sqrt q and T=X/(2q)+O(1) up to absolute factors. A fixed positive fraction survives for X≥C(c) q^(3/2), and the product gives a uniform asymptotic whenever X/q^(3/2)→∞. Thus the squarefree-modulus restriction can be dropped entirely and the result also applies away from the cubic family. The Chebyshev saving gives the enlarged uniform range q≤c₁(c) X^(2/3)(log X)^(4/3), for c₁ sufficiently small; indeed B is also bounded below by a constant times X/sqrt q since the opposite factor of every named divisor is at least c sqrt q. No Möbius sign cancellation is estimated.

The two-digit test is a direct relative of the [valuation-step gluing rule](https://github.com/eliottcassidy2000/math/blob/2d84add80375edd91c9bf712118b875bad7265b4/research/twin-quotient-mobius-squarefree-gate-gluing-and-random-gram.md). In this two-start version the named shores may switch, so the additional digits belong to the signed offset h+f_p−e_p, not to h unconditionally.
