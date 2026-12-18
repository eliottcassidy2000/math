# The exact worst Hasse reconstruction loss for any marked center bank

The [two-center inverse shortcut](riemann-witt-two-center-extremal-loss-inverse-and-flat-threshold.md) has a general multicenter form. Let c_i be distinct points in Z_p, with m_i>0 consecutive Hasse reads at center i, starting from order zero. The input polynomial has degree below Σm_i. Put
```
P_i(x)=∏_(l≠i)(x−c_l)^(m_l),
B_i=v_p(P_i(c_i)),
Q_i(z)=∏_(l≠i)(1+z/(c_i−c_l))^(−m_l).
```
Then the largest Smith exponent of the full evaluation map is exactly
```
max_i [ B_i − min_(0≤j<m_i) v_p([z^j]Q_i(z)) ].
```
Take the valuation of a zero coefficient to be +∞. This gives the worst uniform precision bill with one **local reciprocal** at each center, without computing all minors. It does not in general give the rest of the Smith profile.

## Proof

The inverse column for the order-j input at center i is the polynomial
```
P_i(x)(x−c_i)^j [1/P_i(c_i+z)]_(<m_i−j) evaluated at z=x−c_i.
```
It vanishes to the required orders at all other centers and has residue z^j modulo z^m_i at its own center. Its degree is at most Σm_i−1; uniqueness follows over Q_p by the ordinary coprime-factor argument. Translation by c_i is an integral invertible coordinate change. Multiplying by the monic integral P_i has p-adic coefficient norm one and preserves the norm of a polynomial by Gauss's lemma; multiplication by the marked power z^j also preserves it. Hence the maximum denominator in the inverse columns at i comes from j=0, because the other columns use shorter truncations of the same reciprocal. The largest forward Smith exponent is the negative of the least valuation in the inverse. This proves the formula.

## A collective cancellation with no two-center analogue

Take the p centers c_a=p a, a=0,…,p−1 for p odd, each with exactly two reads. Every B_a=2(p−1). A coefficientwise bound would add another digit, since all center differences have valuation one. But [z]Q_a=−2p^(−1)Σ_(b≠a)1/(a−b), and the sum is zero modulo p (the inverses of the nonzero residues run through all nonzero residues). Thus [z]Q_a is integral at every center, and the exact worst loss is **2p−2**, not 2p−1. In particular centers 0,3,6 at p=3 with two reads each cost exactly four digits.

More generally set c_a=p^v a and use equal lengths m≤p−1. Modulo p the local normalized reciprocal Q_a(p^v z) is (1−z^(p−1))^(−m). All coefficients of degrees 1 through m−1 vanish, saving at least one digit against the usual largest-distance cap B_a+(m−1)v when m≥2. The cancellation is only inside a local prime cluster; it neither identifies a comparison map between primes nor establishes an absolute shtuka.
