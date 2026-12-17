# The sharp positive logarithmic envelope: counts 5·2^k

Let d_N be the minimum v₂ of the integer side in the two-24-panel full-cut grammar. [The negative envelope](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md) is −2/5; [Euler's pure powers of two](https://github.com/eliottcassidy2000/math/blob/01842b45a87fd13e1cff6d8ebfd288aeeb31d836/research/mondrian-two-panel-power-of-two-logarithmic-rise.md) have coefficient +3/10. The **upper envelope over all integers** is larger:

    limsup (d_N − N/5)/log₂ N = 1,
    d_(5·2^k) = 2^k + k + O(log k).

The difference is the long dyadic address of 2N/5. At these counts it is exactly a binary breakpoint, so the native width and the terminal strip must both be retained: a single range-length bound cannot decide the outcome.

## Universal upper envelope

Use the [consecutive-arm construction](https://github.com/eliottcassidy2000/math/blob/97339aaabf67098f20921d6e4f81e692747d1a52/research/mondrian-two-panel-one-fifth-logarithmic-error-one-late-prime.md), with even a within one of 2N/5 and F=floor(N/2). Set v=v₂(N). Its exact cost is the maximum of

    2F−2a−s₂(F)+s₂(a),
    3a−2F−19+s₂(F)−2s₂(a)+v.

The first is at most N/5+log₂N+O(1). For the second, v+s₂(F)≤log₂N+O(1) because the trailing v−1 zeros in F do not contribute (if v=0 use the trivial digit bound). This proves the global upper envelope. At N=5Q, Q=2^k, take a=2Q. Then the terms are Q−1 and Q+k−19, so an actual square gives d_N≤Q+k−19 for k≥18.

## Lower envelope at the binary breakpoint, with the actual junction

Consider a minimizer at N=5Q. The [exact spine ledger](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md), the valuation window [−d,d−k], and the upper bound just proved put the two inner arm counts a,b within O(k) of 2Q: each inner change is at most 2d−k+O(1), and the outer change is at most d. Write m=a+b=4Q+r.

For r<0, z=floor(m/2) lies strictly below 2Q at distance O(k), so s₂(z)=k+1−O(log k). The outer anchored ledger has E_o+s₂(u)≤d+O(1), because a negative outer swing ends at u=F with s₂(F)=2 whereas a positive swing ends at u=F−1 with s₂(F−1)=k and consumes the upper endpoint d−k. Thus
d≥N−m+s₂(z)−O(1)≥Q+k−O(log k).

We now have r≥0. At least one inner arm has n=2Q+δ with 1≤δ=O(k), unless both arms equal 2Q. Identical starting directions at equal sizes repeat a strip; opposite directions force both large signed swings into the single interval [−d,d−k], contradicting near-optimality. So retain a high arm n>2Q.

For that arm the full signed valuation shift on a native tile is ±n+O(log k): the last halved even index is Q+O(k) with O(log k) set bits, and any trailing negative cut has valuation v₂(n)=O(log k). On a terminal strip the *inner* valuation is only O(log k). (The strip is either a horizontal width of valuation 0, or a vertical width of valuation −v₂(n).) Both marks share the junction shift s, equal to 0 for a horizontal junction and v₂(n)−v₂(m) for a vertical one. They then share the **full** signed outer shift. Its magnitude is, by the same consecutive-even valuation identity,

| Outer sign | r>0 | r=0 |
|---|---:|---:|
| negative | Q−r+O(log k) | Q+O(1) |
| positive | Q−r−k+O(log k) | Q+1 |

Indeed a negative run starts after floor(m/2) in the halved even index and ends at F. A positive run starts after floor((m−1)/2), ends at F−1 and, when r=0, starts immediately after the binary all-ones address 2Q−1. The inner sign must oppose the outer sign, or the native tile would land at valuation of magnitude 3Q+O(k).

* **r>0:** the high arm's junction shift is O(log k), since neither n nor m is exactly at its power-of-two breakpoint. If the outer sign is negative, the native tile ends at valuation at least Q+r+δ−O(log k), which costs another k at the **upper** edge. If the outer sign is positive, the native tile ends at valuation at most −Q−r−δ−k+O(log k), and the lower edge costs the same.
* **r=0, horizontal junction:** with a negative outer shift the native tile hits the upper edge at Q+δ−O(log k). With a positive outer shift the terminal strip, not the native tile, hits it at Q−O(log k).
* **r=0, vertical junction:** s=−k+O(log k). With a negative outer shift the terminal strip now hits the lower edge at −Q−k+O(log k). With a positive outer shift the native tile hits it at −Q−k−δ+O(log k).

In every case d≥Q+k−O(log k). Thus the upper logarithmic envelope is 1, attained at the 5-times-power-of-two counts, and differs from the behavior of pure powers of two. This is about the dyadic exponent in the named grammar only.

The transfers from the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) are the named pencil marks retained after Smith reduction (A09), the separate archimedean and local rows in one marked frame (A02), and the fixed root/coarse fiber distinction (B07). Here switching the junction moves the obstruction between the terminal strip and the native tile rather than removing it.