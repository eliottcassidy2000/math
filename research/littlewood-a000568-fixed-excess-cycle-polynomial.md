# Every fixed-excess tournament cycle sector is an exact polynomial

This extends [Euclid's first-two-bit sector recurrence](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md) in a different direction. It gives every bit at fixed **excess** d=n−c, not the whole A000568 sequence at fixed n. All powers of two here are ordinary exact rational normalizations.

Let d>0 and c≥2 be even. Let U_c(c+d) be the contribution of permutations with c cycles to A000568(c+d)/2^((c+d)/2). Set b_c=c(c−2)/2. Then
```
(c−1)! · 2^(−b_c) · U_c(c+d) = P_d(c).
```
The left-hand side is exactly Euclid's divided sector multiplied by the odd part of (c−1)!. The polynomial P_d is over the rationals with odd denominator, and its degree is **exactly d/2−1**. It is given by
```
P_d(X) = Σ_H [(X−1)(X−2)...(X−h+1)] · 2^G(H) / [∏ a_i · ∏ m_a!]
G(H) = Σ_(i<j) (gcd(a_i,a_j)−1).
```
Here H=(a_1,...,a_h) is an unordered multiset of odd lengths ≥3 with Σ(a_i−1)=d. The m_a are the multiplicities in H. Thus H is just an ordinary partition of d/2 with parts mapped by k↦2k+1. The missing cycles are all length one. The product is empty for h=1.

## Why the recurrence is exact

For a cycle type with c cycles and odd lengths l_i, orbit variables are Σ(l_i−1)/2 inside cycles plus Σ gcd(l_i,l_j) across cycles. Subtract the normalization (c+d)/2: the exponent is b_c+Σ(gcd−1). Any length-one cycle has zero gcd excess against everything. Grouping the Burnside average by type leaves denominator (c−h)!∏a_i∏m_a!. Multiplication by (c−1)! gives the displayed falling product. If h>c, that product contains c−c=0, so the same polynomial works before some profiles have even appeared.

For a repeated a≥3 of multiplicity m, its internal pairs contribute at least 2 binom(m,2) to G, which covers the entire power of two in m!. Hence each coefficient of the falling-product expression has odd denominator after cancellation. The unique largest h=d/2 comes from all 3s, giving nonzero leading coefficient. Small cases:
```
P_2(X)=1/3
P_4(X)=1/5+(2/9)(X−1)
P_6(X)=1/7+(1/15)(X−1)+(32/81)(X−1)(X−2)
```

## A bounded-coherence stencil for any number of bits

A falling product at integer X is divisible by (h−1)!. Thus for precision mod 2^k, every h with v2((h−1)!)≥k disappears independently of d. Any fixed number of bits needs only a bounded number of nonunit lengths, even as order increases in both axes. Also, P_d(c) modulo 2^k depends only on c modulo 2^k, without holding the parity of the factorial normalizer fixed (that unit has already been removed). In particular, along any two even c of matching residue the *same* reduced sector appears at orders c+d. The sector can also be advanced by a constant d/2-th difference equal to zero along the even c ladder. These are exact recursions along a diagonal of the cycle diagram, not a level-11 newform identity.

Checked mod 256 for all 162 pairs c=2,4,...,18 and d=2,4,...,36, comparing direct odd partitions of c+d with partitions of d/2. This includes h>c profiles that vanish by the falling product.
