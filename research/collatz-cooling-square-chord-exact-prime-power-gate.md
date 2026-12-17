# Exact square-chord gate on a long odd-run cooling rail

[Shannon’s mod-17 veto](https://github.com/eliottcassidy2000/math/blob/77e3ca0f1d2b1674d3bda0fa6530acdb99cd203f/research/collatz-mod17-cooling-square-chord-exact-phase-veto.md) tests a prime at which the forward coefficient vanishes. Taking all prime powers of that coefficient gives a necessary **and sufficient** test for the square chord on the exact forward cylinder, before using any reverse word. It does not imply that a square rival occurs.

Use the positive shortcut rule. Let k,r≥1 and n=2^k m−1, m>0. Require exactly k initial odd steps followed by exactly r halvings; the odd landing is y=(3^k m−1)/2^r. Put A=2^(k+r)+3^k and B=2^r+1. The square chord n+y=z² exists exactly when

    z² ≡ −2^(−r) B (mod A).

Indeed m=(2^r z²+B)/A, and z must be even since n,y are odd. Conversely A is odd and any residue solution has infinitely many positive even lifts. Such a lift makes m odd and
     
    3^k m−1 = 2^r [3^k(z²+1)−2^k]/A,
     
where the bracket is odd. Thus the parity certificate holds exactly, not just modulo 2^r. When 3^k>2^(k+r), the landing is above n on every lift (and all earlier coolings are above it). This is a pre-drop square chord, not a descent proof.

For p^v exactly dividing A let w=v_p(B). The exact local count of z classes mod p^v is
     
    p^floor(v/2)     if w≥v;
    2p^(w/2)         if w<v is even and (−2^(−r) B/p^w | p)=+1;
    0                otherwise.
     
For a nonzero residue, equality forces matching valuations, then the unit square root lifts uniquely at every further level for either unit sign. The nilpotent case is z divisible by p^ceil(v/2). Multiply local counts by CRT to obtain ρ. As m varies up to X the number of square chords is ρ √X/(2√(2^r A))+O_(k,r)(1): positive even roots occupy ρ classes modulo 2A and m is strictly increasing in z. For r even the 2 part of the Legendre symbol is already a square.

Two exact reasons to keep the factors separate:
     
- k=12,r=2 gives A=547825 and B=5. Mod 5 the chord equation has the zero root; mod 25 there is no root since the right hand side has odd valuation 1. This veto is invisible to a field-only check at 5. In fact the same check kills every k≡2 (mod 10) with r=2: 3/2 has order 10 modulo 25 and its square is −4.
- k=10,r=4 gives A=75433=241·313 and B=17. The Jacobi symbol of −17 is +1, yet its Legendre symbol is −1 at both 241 and 313. Two forbidden factors cannot cancel in the square-root bank.
- A live control has k=4,r=2, A=145, z=50, m=69. The actual odd endpoints 1103 and 1397 sum to 2500, with no earlier drop.

A useful modular pre-pass on each landing: first test residue units at the primes dividing A; if the residue is zero, don't accept the field result until comparing valuations of B and A. Further square-rival tests must restrict to the surviving root progressions, not choose a different m. The infinitude and counting statements here are for chords alone.

Archive transfers: [Fermat/Bott integer lift](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed); [prime-layer phase gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923); [Frobenius cluster precision](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd). The first suggests keeping the integral lift, the second not aggregating local signs, and the third testing at the first nonzero digit rather than at the special fiber.
