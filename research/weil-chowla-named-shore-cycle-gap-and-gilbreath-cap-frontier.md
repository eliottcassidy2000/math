# Near-equal named shores lengthen the two-live cycle clock

This sharpens the arithmetic part of the [two-live path/cycle law](https://github.com/eliottcassidy2000/math/blob/203f5c412b8c4bd86d82e1b60aa4ea57d569ab3c/research/twin-rough-double-live-exact-cycles-and-girth.md) on a restricted set of roots. The cycles below are cycles of actual prime factors in a fixed CRT class. Independence refers only to random prime signs; the deterministic Liouville estimate remains open.

Fix an odd q>1 and one root of n(n+2)=0 mod q. Write its ordered coprime factors r,s (r|n, s|n+2), q=rs. Let Y>sqrt(2X+2) and 2qY≥X. In the octave (X,2X], a two-live edge has

    n_i=r c_i p_i,      n_i+2=s d_i p_(i+1),      p_i,p_(i+1)>Y, coprime to q.

Retaining the named factors gives c_i d_i≤M:=(2X+2)²/(qY²). In particular if M≤1 the sector is empty (the live inequalities are strict), as in the [visibility ceiling](https://github.com/eliottcassidy2000/math/blob/980dee235d2a37bef04217bba73abc478ed28687/research/twin-chowla-live-prime-visibility-ceiling-short-shores.md).

## Cycle gap with the named quotient removed

For a k-cycle write C=∏c_i, D=∏d_i and δ=|log(s/r)|+2/X. Cancelling the live primes yields

    log(D/C) = Σ_i log(1+2/n_i) − k log(s/r),
    |log(D/C)| ≤ kδ,       CD≤M^k.

If max(r,s)≤X/2, equality C=D is impossible: it would require 0<log(s/r)<2/X, whereas unequal positive integers satisfy |log(s/r)|≥1/max(r,s). The pair r,s cannot be equal since it is coprime and q>1. Hence |D−C|≥1. By integrating 1/t between the two integers,

    kδ ≥ 1/max(C,D)
       ≥ exp(−kδ/2) M^(−k/2).

Thus every cycle satisfies **k δ exp(kδ/2) M^(k/2) ≥ 1**. Unlike the original cofactor-product bound, this charges for the *imbalance* of the named CRT factors, not their absolute size. If M is bounded and δ≪X^(−γ) for fixed γ>0, the first possible cycle is at least of order log X (and when M=1 no edge is possible). If M≪X^μ, any fixed k with kμ/2<γ is excluded for sufficiently large X.

Example: take odd coprime r,s separated by a fixed nonzero gap, with each of size comparable to X^(37/76), and Y comparable to sqrt X but above sqrt(2X+2). Then μ=1/38, γ=37/76, so all fixed lengths k<37 are excluded. The random signs are at least 36-wise independent in the **two-live** subbank, conditional on the other signs, by the path/cycle law. This example does not claim that such roots fill the high-modulus frontier, or that the subbank is large. Nearly equal shores here are much stricter than both shores having comparable power scales. There is also no claim about the one-live or fully frozen sectors.

The proof uses the [marked divisor/unit quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) move of removing named multiplicative parts before measuring what remains, and [registered CRT columns](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) for the distinction between assigned sides and an unmarked product. The [two-collar Gilbreath collision](https://github.com/eliottcassidy2000/abstract-structures/blob/832f3aa5c14d5379080398e73e704ec3802fda3e/research/gilbreath-two-pintz-collars-exact-collision-and-pascal-parity.md) has an additive counterpart: the first meeting is controlled by the signed mismatch after paying both named boundary sums. Large input magnitudes alone do not control either comparison.

## Gilbreath: invert the finite reserve to find the largest certified gap cap

For the actual prime-side test, use the [one-child weighted Pascal decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/21d1744c51cf03752dc72097ac38f5148d25dbb9/abstract-concepts/gilbreath-binary-aftershock-cap-one-pascal-decoder.md) and the [moving-cut certificate](https://github.com/eliottcassidy2000/math/blob/ad7d94d2e5656c2bc4ecfb831ce00c05db9f3d43/research/weil-gilbreath-exact-pascal-inverse-prefix-reserve.md). Instead of fixing H, binary-search the largest full-gap cap 2H for a prescribed number K of guarded appends. This inversion is exact **for that greedy inverse certificate**: if the current cut moves later or H increases, the earliest next passing cut cannot move earlier. The string of passes is therefore nested. Only H≥the largest old half-driver are eligible.

The wall at each starting prime is 1. Cuts are relative to the beginning of the longest known binary tail.

    start    K    largest gap cap    final cut    actual max gap    end
    38873   17          208             3998           32          39079
    38873   26          124             4049           32          39157
    38873   32           96             4075           32          39209
    38873   64           28             4064           42          39541
    84047   17          434             8166           32          84221
    84047   26          266             8119           36          84317
    84047   32          206             8126           36          84391
    84047   64           78             8021           40          84731

In particular the one test covers all 64 actual appends at the second start but not at the first. This is an example of a capped certificate failing to apply despite the true gaps being modest, not a failed leading wall.

Replay: roll the exact half-edge from prime 5. At step k use zero right-hand-side entries on the first k positions, then the stored old tail, and apply inclusive prefix XORs at strides given by the set bits of k. Aggregate the resulting Hamming costs by residue modulo the least power of two ≥k (use 1 at k=0); contract the costs with the linked Pascal decoder. Bisect for the first passing prefix, then for the largest eligible H. Use an independent prime sieve for the actual gap column. The new implementation also matched the [periodic syndrome decoder](https://github.com/eliottcassidy2000/math/blob/4b7650bfa11d67a6aa64065a4c0fe6b6a62e0c3b/research/weil-gilbreath-periodic-syndrome-tail-reserve.md) on every binary word of lengths 1–10, every 0≤k≤length, and every reserve target from 1 to length. Finite certificate coverage does not supply a uniform bound on genuine future gaps.

### Lower live thresholds after removing the CRT factors

The proof only needs (Y^2>(2X+2)/min(r,s)), not (Y^2>2X+2). Indeed a live prime is coprime to q, so one tests uniqueness on the named quotient first, as in the [quotient-scale path law](https://github.com/eliottcassidy2000/math/blob/9c78563e828a8997d6c85630238feba8863c3b74/research/twin-rough-prime-quotient-scale-frontier-path-law.md). The same inequality forbids repeated high prime powers in either quotient. The CRT spacing condition (2qY\ge X) and the cycle inequality are unchanged. For the nearly equal example above, taking (Y=X^{49/100}) gives (mu=22/475) and (2\gamma=37/38). The ratio (2\gamma/\mu=925/44>21) excludes every cycle through length 21. This extends the girth gain to a below-square-root live threshold. It still makes no independence assertion for doubly pinned paths in the one-live extension.
