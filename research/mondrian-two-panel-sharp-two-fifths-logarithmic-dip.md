# The two-fifths logarithmic saving is optimal in the two-panel grammar

For a perfect N-tile square in the two-24-panel full-cut grammar let d be the exponent of 2 in an integer side. We prove the **uniform** lower bound

    5d ≥ N − 2 log₂ N − O(1).

Together with [Euler's actual dip family](https://github.com/eliottcassidy2000/math/blob/6f9d36b42be53423d09e7f0b05e26477beb647c2/research/mondrian-two-panel-logarithmic-digit-sum-saving.md), this gives the exact limit inferior −2/5 for (d_N−N/5)/log₂ N. The exhibited squares are optimal to O(1) in dyadic exponent at those counts. This is not a pointwise minimum side theorem or a statement about the odd part.

## Normalize the endpoint of each spine

The [three alternating spines](https://github.com/eliottcassidy2000/math/blob/25c5a31ff01e288833eac033989b5e4638f87aa6/research/mondrian-two-24-panels-alternating-spines-all-counts.md) have inner terminal counts a,b and outer initial count m=a+b. Put

    x=floor((a−1)/2), y=floor((b−1)/2), z=floor(m/2).

In each inner spine all vertical valuation changes have the same sign. On a positive spine take the absolute full change E_a; a final vertical strip has odd denominator and valuation zero, and a final horizontal strip has width 1. On a negative spine, if the last cut is vertical, omit that last change from E_a, and compare a native width against the preceding horizontal strip. The omitted change affects their valuations equally. If the last cut is horizontal no change is omitted. In all cases the largest included halved even index is x (possibly with an empty range at the native endpoint). Its first index is 12 or 13 at a fixed native panel. Consequently

    E_a = 2x − s₂(x) + O(1) = a − s₂(x) + O(1).

The same formula holds for E_b with y. A native width and the indicated strip witness a width valuation difference of E_a or E_b up to a fixed constant. At the outer host, width valuations lie in [−d,d−v₂(N)], so E_a,E_b≤2d+O(1). This comparison is independent of all ancestor scalings.

For the outer spine, anchor the first strip. If horizontal, its final valuation records the entire later change. If vertical at odd m, its valuation also includes that first change since its numerator m is odd. If vertical at even m, discard the first change: the width 1/(m+1) of the first strip has zero valuation before subsequent scalings. Thus the absolute witnessed change E_o starts at halved even index z+1, and ends at some u with 2u=N+O(1). In a zero-length spine take u=z. This gives

    E_o = (N−m) − s₂(u) + s₂(z) + O(1),     E_o ≤ d.

These choices remove the endpoint jumps without hiding them in an O(log N) error.

## Charge a double carry to real budget left unused

Put Δ=|x−y|. The inequality s₂(v+Δ)≤s₂(v)+s₂(Δ) implies

    |E_a−E_b| ≥ 2Δ−s₂(Δ)−O(1) ≥ Δ−O(1).

Because neither arm uses more than 2d+O(1), together they use at most 4d−Δ+O(1). Thus

    E_a+E_b+E_o ≤ 5d−Δ+O(1).

Also z=x+y+c with c=1 unless both a,b are even, in which case c=2. For c=1, the addition x+y+c has only ordinary binary carries. For c=2, a carry of size 2 can start only at bit 1, and only after a carry from bit 0. If it continues for ℓ positions, both x and y have their lowest ℓ+1 bits all equal to 1. Hence if x≠y then 2^(ℓ+1) divides Δ and ℓ≤Δ. The digit-sum deficit is the sum of carry sizes, up to the fixed s₂(c). Ordinary carries cost at most one per column, so

    s₂(x)+s₂(y)−s₂(z) ≤ log₂ N + ℓ + O(1).

With s₂(u)≤log₂ N+O(1), the exact spine budgets give

    N ≤ E_a+E_b+E_o + 2 log₂ N + ℓ + O(1)
      ≤ 5d+2 log₂ N+O(1).

If x=y and c=1, there is no double carry and no further case. If x=y and c=2 then a=b even. Equal arm sizes with equal starting cut choice duplicate a strip width at the junction, whatever the two panel orientations (the widths of strips do not depend on the panel orientation). If the arms have opposite starting choices, their native widths exhibit opposite total signed valuation changes, while the junction scales them equally. Their combined spread is therefore at least E_a+E_b−O(1); the possibly discarded negative last change can only increase it. Consequently E_a+E_b≤2d+O(1), not 4d, and the other ledger gives the stronger bound 3d≥N−O(log N). The case of no inner strips has x=y=11 and no growing double-carry run.

The archive transfer from [residue precision and marked allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is that carry *multiplicity* must be retained where contacts overlap (A03); a guarded address can force a whole common suffix (C06); and the unused capacity must be charged on the actual shared shore (C12). Here a double-carry suffix of length ℓ enforces a spacing on the two marked arm sizes unless they coincide. At coincidence, geometry supplies a stronger ledger instead of a missing digit estimate.