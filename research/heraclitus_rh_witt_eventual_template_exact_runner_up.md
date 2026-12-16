# The exact runner-up gap beyond the Witt template threshold

[Shannon's sharp onset](https://github.com/eliottcassidy2000/math/blob/688cb2d45dbe1b250e8432b9d1c2550a422ccca2/research/rh-witt-exact-first-order-of-eventual-full-bank-template.md) determines the first arity with the eventual minimum-degree profile. How far is the next best bank, and does it keep that valuation profile?

Fix a prime p and precision k≥3, with b=k−1 and P=p^k. A tap at i has deficit k−min(k,v_p(i)); keep only banks of distinct positive multiples of p whose total deficit is ≤b. In arity b+m let c_j be the jth cheapest deficit-one tap and
```
S = c_b+c_(b−1)−p^(k−2),   Δ=P(m+1)−S,   δ=c_(b+1)−c_b .
```
At every m≥floor(S/P) the optimal bank uses the first b deficit-one taps and the first m deficit-zero taps. The exact degree difference to the second best bank is **min(Δ,δ)**. No tie between Δ and δ is possible. The runner-up is:
- If Δ<δ, unique: replace the last two deficit-one taps by the first deficit-two tap and an additional cheapest unused deficit-zero tap.
- If δ<Δ, the runner-up keeps the valuation profile and replaces c_b by c_(b+1). There is exactly one additional tied runner-up when p=2 and m≥1: upgrade the last of the m deficit-zero taps to the next one instead.

In particular only the first optimal arity can still have a valuation-changing runner-up. The lowest degree of a different valuation profile is always exactly optimum+Δ, even when the runner-up keeps the optimal profile; this is a sharp robustness margin for preserving the named shell counts rather than recovering the exact tap list.

## Proof

Use the same pointwise bound as the sharp onset. For a bank with b−s positive-deficit taps, s≥1, the low-degree saving from the canonical block is ≤sS, while the minimum price for s new deficit-zero taps is P[s(m+1)+s(s−1)/2]. Its increase is at least sΔ+P s(s−1)/2. Thus s≥2 cannot be closest, since Δ>0. For s=1 the options are all deficit-one taps or exactly one deficit-two tap and b−2 deficit-one taps. Only the latter using the smallest slots attains Δ. If s=0, all positive deficits have to be one. Within either shell the cheapest distinct list after the prefix raises the final chosen index by one; any list altering an earlier index costs strictly more than this single upgrade. This gives the least cost δ for the first shell and P for the unit shell when nonempty. Now δ∈{p^(k−1),2p^(k−1)}≤P, with equality iff p=2. The comparison is strict between types because Δ≡p^(k−2) mod p^(k−1), while δ is a multiple of p^(k−1). Increasing m by one adds P to Δ, so no later runner-up changes valuation type.

For p=2,k=9, at the newly sharp onset arity 21, the unique runner-up costs 128 more degrees. At arity 22, the exact gap is 512, attained by two different one-shell swaps; the first competing valuation profile costs 640 more. This distinction survives counting at fixed degree and does not improve the hypothesized RH height estimate.

Independently checked 1,050 parameter choices, p=2,3,5,7,11, k=3,…,12, and the first 21 arities at or above onset, by enumerating all deficit multiplicity profiles and the two least degree lists for each profile. The count involved named lists, not just possible degree values.
