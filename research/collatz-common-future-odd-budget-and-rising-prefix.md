# Common-future joins have a sharp odd-step budget on rising Collatz prefixes

This extends the [two-way delay for direct and reverse receipts](https://github.com/eliottcassidy2000/math/blob/794889c5d7d584ec3b41306689ab6b4360156392/research/collatz-reverse-receipt-haar-aperture-and-two-way-delay.md) to a class of common-future receipts. Count odd-to-odd steps and suppose a positive odd seed n first follows L successive valuations one. At the endpoint z after i≤L such steps, **no smaller positive odd seed reaches z in at most i odd steps**. Thus moving the meeting point farther along this rising prefix does not buy a shortcut from a smaller source of the same odd budget.

Use the shifted coordinate m=x+1. The forward valuation-one branch is exactly multiplication by 3/2. Every positive odd inverse step from y to x=(2^a y−1)/3, with a≥1, satisfies
```
x+1 ≥ (2/3)(y+1),
```
with equality iff a=1. Hence any positive odd seed b reaching z in j odd steps satisfies b+1≥(2/3)^j(z+1)=(3/2)^(i−j)(n+1). For j≤i this is at least n+1, with equality only when j=i and the inverse repeats the actual route. There is no modular lift ambiguity.

The boundary is sharp on infinitely many seeds for every L. Choose n≡−1 mod 2^(L+1) and n≡2 mod 3, possible by CRT. Its first L valuations are one, and it has the smaller odd predecessor b=(2n−1)/3. Concatenate that predecessor step with the actual i-step prefix to get a common-future receipt of exactly i+1 odd steps. Thus no stronger uniform lower bound on the competing odd length holds even with arbitrarily long ascent. These sharp examples do not satisfy the independent no-smaller-reverse condition n≡1 mod 3^J; for those delayed seeds a longer competing path must either deviate inside the reversed rising prefix or return through an even longer genuinely different earlier segment.

The shifted multiplier is the needed mark: a fixed local triangle authenticates a single comparison, whereas a sequence of such comparisons in the same shifted coordinate controls the height globally along the named prefix. This result concerns receipts with the stated meeting point and step budgets; it does not force Collatz termination.
