# The 2-adic Smith read of the twice-odd tournament packet

Extend the [twice-odd mode constraints](./frobenius-tournament-twice-odd-composite-skew-mode-constraints.md) and compare the [dyadic Smith staircase](./weil-dyadic-sheet-tournaments-two-adic-smith-staircase.md). Put n=2m with m odd and tie only antipodal pairs. Write the marked row on C₂×C_m as r,s, according to the C₂ coordinate. Both rows are skew and have entries ±1 at every nonzero C_m position and 0 at the origin. Put g=(r+s)/2, h=(r−s)/2. These are the two complementary character rows before their factor of 2.

**Exact invariant factors at 2.** For each nonidentity m-th root ζ in an unramified splitting ring, the two Smith valuations contributed are
```
0,   2 + v₂(g(ζ)) + v₂(h(ζ)),
```
with infinity denoting a zero invariant factor. At least one of v₂(g(ζ)),v₂(h(ζ)) is zero. The identity root contributes two zero factors. Consequently there are exactly m−1 odd Smith factors, none of valuation one, and all possible extra 2-adic valuation is carried by the nonunit character row at each marked odd root. This retains strictly more than the skew rank.

## Proof with the integral seam left in place

Over a finite unramified extension of Z₂ containing all m-th roots, the discrete Fourier matrix in C_m is unimodular (its inverse divides only by the odd unit m). Do **not** diagonalize the C₂ factor: the usual two-by-two Fourier change on it would divide by 2. The integral block at ζ is
```
[ r(ζ)  s(ζ) ]
[ s(ζ)  r(ζ) ].
```
At each nonidentity ζ, reduction modulo 2 of either r(ζ) or s(ζ) is the sum of all nonzero-position powers of ζ, which equals 1. Thus this block has a unit pivot. Its remaining Smith factor has the valuation of the determinant r(ζ)^2−s(ζ)^2=4g(ζ)h(ζ). The sum g(ζ)+h(ζ)=r(ζ) is a unit, so the two valuations cannot both be positive. At ζ=1 skew symmetry gives a zero block. Extension of scalars along an unramified DVR extension preserves integer Smith lengths, so this finds the original valuations with their correct multiplicities.

## Forced order-three contribution

If 3 divides m, the two roots of order three contribute second factors of valuation at least 3 or infinity: modulo 2, every skew polynomial becomes symmetric under inversion, and on an order-three root inversion equals residue Frobenius. Thus both character values reduce to F₂, and their sum is 1. One is zero. In particular a rank census that sees both order-three modes live still cannot treat those factors as just one power of four.

For example m=9, use g=z−z^8+z^2−z^7 (two marked difference pairs), and h=z^3−z^6+z^4−z^5. At an order-three root g=0 and h is a unit. To see both order-three rows live but one even, instead choose g=z−z^8+z^4−z^5 and h=z^2−z^7+z^3−z^6. There g=2(ζ−ζ²) and h=−(ζ−ζ²), with valuations 1 and 0, so the second factor has valuation exactly 3 at each of the two roots. Both examples have precisely the same forced antipodal ties.

These are Smith invariants of the marked tournament matrix, not of the transported arithmetic lattice.
