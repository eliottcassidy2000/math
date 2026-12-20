# Endpoint profiles miss the five-site edge by at least a cubic-root gap

Near the [sharp five-letter edge](https://github.com/eliottcassidy2000/math/blob/c8021dac8a59eab19b83ed69f2b6be10ce9c752b/research/pascal-five-site-composite-sharp-capacity-threshold.md), the [three-profile theorem](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) leaves one central and two endpoint possibilities. The endpoint branches cannot run within bounded distance of 4h/3. In fact, for all sufficiently large h, either endpoint sign satisfies

    Δ := 4h/3−s  ≥  c₀ h^(1/3)

with an absolute c₀>0. There is also an independent divisor-allocation lower bound Δ+1 ≳ B₄(q), where B₄(q) is the smallest possible largest factor in an ordered decomposition q=d₁d₂d₃d₄. For q=p^r this is p^ceil(r/4). In particular a prime-square endpoint, if it approaches the edge at all, has gap at least a constant times sqrt(q). These statements do not assert an attainable endpoint sequence at any rate.

## Reduce both signs to one named endpoint

For a word (a,−b,c,−d,e), combine sign reversal with the cyclic reflection fixing its first position, obtaining

    (−a,−e,d,−c,b).

Trace zero is preserved: the cyclic matching expansion is invariant under the reflection and changes sign under global negation at odd length. The new ledger is (s−a,−s+a). Thus endpoint −1 is equivalent to endpoint +1 with an additive one shift in the gap. A cyclic reversal alone would not give this ledger transfer.

For a=1 write P=q/6 and put

    b=P+B,  d=3P+D,  e=3P+E,  c=P+C,  C=B+D−E−1.

In the regimes of interest the quantitative profile theorem bounds |B|,|C|,|D|,|E| by O(|Δ|+1). Away from the edge, Δ is already of linear size, so these near-edge bounds suffice. All offsets lie on the 1/6 lattice; none can vanish since q is odd, including when q is divisible by 3. The upper capacity makes D,E≤−1/2.

By the exact trace identity mod q, q divides bcde, hence divides the nonzero product of the four integers

    (6b−q)(6c−q)(2d−q)(2e−q).

Assign each prime-power slot of q among the four marked offsets according to their valuations. This gives a decomposition with each factor bounded by the magnitude of its assigned offset and proves the B₄ bound. The proof uses the [marked divisor-slot idea](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md) on the *offsets*, not the raw centered digits.

## The two leading coefficient conditions cannot both hold near the edge

After substitution the trace condition is F=P³ L₃+P² L₂+P L₁+L₀=0 (the P⁴ coefficient disappears). The exact coefficients needed are

    L₃ = 54B−6E−78,
    L₂ = 54B²+72BD−48BE−84B−8DE−24D+6E²−12E+6,
    L₀ = 4BCDE.

Suppose by contradiction there is a sequence h→∞ with Δ=o(h^(1/3)). The existing O(1) upper bound on s−4h/3 ensures the same statement with |Δ|. Let M=1+max(|B|,|C|,|D|,|E|). Then M=o(P^(1/3)). The coefficients have rational denominators bounded by an absolute constant and orders O(M), O(M²), O(M³), O(M⁴), respectively. Dividing F first by P³ forces L₃=0 on the sequence for large h, by discreteness, and then dividing by P² forces L₂=0. Consequently

    E=9B−13,     D=−(108B²−972B+1176)/80.

If B stays bounded along a subsequence, these identities leave finitely many offset tuples. For each, P L₁+L₀ is either nonconstant linear or a nonzero constant, because L₀≠0. Therefore P cannot diverge. Otherwise pass to |B|→∞. With the displayed substitutions L₁ is a degree-four polynomial in B with leading coefficient −29403/200, while L₀ has degree six with leading coefficient 6561/100. For direct verification use

    L₁ = 18B²D+12B²E−6B²+18BD²−4BDE−24BD
         −12BE²−12BE+6B−2D²E+2DE²−4DE.

The nominal fifth degree cancels because 18B−2E=26. Thus F=0 now forces P=−L₀/L₁=Θ(B²), but |D|=Θ(B²), contrary to M=o(P^(1/3)). This rules out any sequence with gap o(h^(1/3)), which yields the asserted uniform lower bound.

The central profile c=2 is not covered by this obstruction and still attains the limiting 4h/3 ratio by the [explicit factor family](https://github.com/eliottcassidy2000/math/blob/5dd4028aff6de2a21ac61ee05948a9931a7b2a61/research/pascal-composite-shortest-antidiagonal-five-site-families.md). As in the [archive's same-frame capacity tests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), vanishing of a normalized coordinate does not permit discarding its exact offset. This is a formal carry result, not a statement about prime gaps.
