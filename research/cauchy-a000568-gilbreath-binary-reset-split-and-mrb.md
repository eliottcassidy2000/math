# A000568, Gilbreath and MRB: the same binary difference test gives two opposite answers

**Proved:** the bit at position m of the actual count A000568(2m) has no finite global absolute-difference reset, even after discarding any finite prefix. By contrast, selected normalized fixed-excess cycle sectors have an exact finite reset depth for every bit. The same test reads the length of a named root's orbit in the first MRB residue polynomial. This does not settle Gilbreath on the primes or the MRB constant's analytic properties.

## One operator, three inputs

For a binary row, absolute difference is XOR. Write S for the unit shift and D=1+S over F₂. Thus D^(2^k)=1+S^(2^k). If D^h kills a row, choose any 2^k≥h: that row must already have period dividing 2^k. Conversely a row of such a period vanishes by that many steps. If S^(2^k)b=b+1, then D^(2^k)b=1 and D^(2^k+1)b=0, with no earlier reset. Here a reset means an identically zero row, not a single zero on an edge.

### The actual tournament count does not reset

Take m≥2 and b(m) to be bit m (zero-indexed) of A000568(2m). [Euclid's sector arrival theorem](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md) gives b(m)=φ(2m)/2 mod 2. Equivalently b(m)=1 precisely at m=2 or m=p^a for a prime p≡3 mod 4. For every proposed power-of-two period 2^k and any tail, take m=3^a deep in that tail. At m'=m(1+2^k m) the digit is zero: the factor in parentheses is >1 and coprime to 3. But m'≡m mod 2^k, so the proposed period fails. No tail can reset. This uses a moving digit of the full integer count, not just a Burnside summand.

### A named sector resets exactly

Take [Littlewood's reduced fixed-excess polynomial P_d(c)](https://github.com/eliottcassidy2000/math/blob/f7a1995ad3836e5383453b2c37916fe3b99f3a8a/research/littlewood-a000568-fixed-excess-cycle-polynomial.md) with c=2m. In his profile sum mod 2, repeats vanish because their gcd bonus pays strictly more than the factorial's valuation; a distinct profile with a nontrivial gcd also vanishes. For a surviving h-loop profile the derivative at c=0 of (c−1)…(c−h+1) is odd exactly at h=2,3,4: for h=2, differentiate the only factor; for h=3,4 exactly one of the constants is even; for h≥5 at least two are even. The h=1 term is constant. Thus P'_d(0) is odd exactly when the number of surviving profiles with h=2,3,4 is odd.

If P'_d(0) is odd, define F_d(m)=(P_d(2m)−P_d(2))/2. Its first-degree coefficient is odd and all coefficients of degree ≥2 are even, because P_d has coefficients with odd denominator. Therefore (F_d(m+t)−F_d(m))/t is odd for all nonzero integer t. In particular with t=2^k, bit k of F_d complements, regardless of the starting m. Its exact absolute-difference reset depth is 2^k+1. If P'_d(0) is even the same difference quotient is even, so that bit-k read is already fixed by the shift 2^k and resets by 2^k. The same dichotomy applies directly to bit k+1 of P_d(2m), without subtracting its constant value, by comparing P_d at the two arguments modulo 2^(k+2).

Example d=6: P₆(c)=1/7+(c−1)/15+32(c−1)(c−2)/81. The derivative at zero is odd, so its bits 1,2,3,4 on the even c ladder reset at depths 2,3,5,9. For d=4 the derivative is even, so that sharper lower depth cannot transfer. Exact modular replay through d=72 gave odd derivatives at 6, 8, 10, 12, 14, 16, 22, 24, 26, 28, 32, 34, 40, 42, 44, 48, 50, 58, 60, 64, 66, 70, 72; 9720 valuation comparisons and 2576 bit flips checked using the profile sum mod 4096.

### The named MRB root

For the [MRB A(8) polynomial](https://github.com/eliottcassidy2000/math/blob/a2144e6f194bb5af5b3f4822f428669d3d1b780e/research/cauchy-mrb-a8-exact-frobenius-factor-register.md), choose one root in a Frobenius orbit and mark exactly the times its iterates return to that root. If the orbit has size 2^s, this is a one-hot cyclic binary word. Since (1+S)^(2^s−1) is the sum of all 2^s cyclic shifts, the penultimate row is all ones, and the exact reset depth is 2^s. Thus at good primes ℓ≡3 versus 5 mod 8, the resets are 2 versus 8, despite the same quadratic branch swap. Unmarked parity cannot recover this: marking a constant gives zero after one step regardless of orbit size.

## What transfers from the archives

- [Gilbreath's shifted-mask register](https://github.com/eliottcassidy2000/abstract-structures/blob/84ddea2c6c943065f972a45c48467469f25966e3/abstract-concepts/gilbreath-bounded-charge-odd-frequency-veto.md): the same characteristic-two difference operator gives the power-of-two shift rule. A parity reset says nothing by itself about positive even integer heights.
- [Level eleven's dyadic zero law](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/level11_short_20260922.md): hold the correct parameter fixed. The tournament sector is a fixed-excess diagonal, not the full count; here interchanging the two reverses the answer to the reset question.
- [Rule 30 center rank](https://github.com/eliottcassidy2000/math/blob/cbe249cd3fdd7aef13c1b918ecec94f8033e8552/research/rule30-rank-ferrers.md): a named observation can expose hidden dynamics, while a coarser one does not. The MRB claim is exact for a named root, not an unmarked covariance or prime-tail measurement.
